/* Constrained Delaunay tetrahedralization of a closed trimesh, following
 * L. Diazzi, D. Panozzo, A. Vaxman, M. Attene, "Constrained Delaunay
 * Tetrahedrization: A Robust and Practical Approach", ACM TOG 42(6), 2023
 * ("the paper" below; "the reference" = its published implementation).
 * Four stages: segment recovery (every mesh edge becomes a DT edge, by
 * splitting segments at Steiner points), facet recovery (every mesh triangle
 * becomes a union of DT faces: cavity expansion, gift-wrapping fallback),
 * interior/exterior classification (flood fill from the sentinels), and repair of
 * the interior tets that the rounding of Steiner points flattens or inverts
 * (swaps as in the paper's Sec 5.1, then moves; can lose Delaunay there). */

#include "dt.h"
#include "scplx.h"
#include "trimesh.h"
#include "./hlibs/dynarray.h"
#include "./hlibs/hash.h"
#include "gtests.h"
#include "points.h"
#include "gtests_implicit.h"
#include <math.h>
#include <limits.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <stdbool.h>
#include <assert.h>


/* LNC: LiNear Combination, a point implicitly defined as a lin. comb. of 2 explicit points */
typedef struct {
    int    v1, v2;  /* DT indices of explicit points, v1==-1 means explicit vertex. */
    double t;
} s_lnc_info;

/* One (sub)segment of the constraint set (segment recovery).
 * ep[] are the CURRENT endpoints (DT ids; either may be a Steiner point).
 * oei indexes the ORIGINAL mesh edge this segment is a piece of, and [u0,u1] is
 * the piece it covers along that edge (u=0 at orig_edges[oei][0], u=1 at [1]).
 * Splitting a segment SUBDIVIDES it in place (left half) plus one new segment
 * (right half): it never creates a new constraint.  Keeping the constraint set
 * fixed under splitting is what makes segment recovery terminate -- splitting
 * the trimesh instead manufactures two new constrained edges per split and
 * diverges.
 *
 * shell encodes the acute-vertex state (see split_u):
 *   -1  neither original endpoint is acute: Si's category-1 rule applies
 *    0  shell hub = orig_edges[oei][0]
 *    1  shell hub = orig_edges[oei][1]
 *    2  both endpoints are acute, edge still whole: it is split at its midpoint,
 *       and each half takes its own endpoint as hub (reference middleEdgeSplit)
 * States 0 and 1 are inherited by every sub-segment: the Steiners of a half lie
 * on spheres centered at its hub. One hub for a whole both-acute edge would not
 * do: two edges that meet at the other end could split each other for ever.
 *
 * next links the segments that start (ep[0]) at the same vertex; a split never
 * changes ep[0]. dirty: the segment may be missing, look it up (see
 * mark_dirty_segments). */
typedef struct {
    int    ep[2];
    int    oei;
    double u0, u1;
    int    shell;
    int    next;
    bool   dirty;
} s_seg;

/* Half-cavity from splitting the region Tf by the constraint plane.
 * All indices are DT indices. */
typedef struct {
    s_dynarray tets;      /* s_ncell*, tets with >=1 vertex on this side */
    s_dynarray verts;     /* int, DT indices of vertices on/above (C1) or on/below (C2) */
    s_dynarray boundary;  /* int[4], {sorted face triple, interior_v} of bound(Ci) */
} s_half_cavity;

static void half_cavity_free(s_half_cavity *c)
{
    dynarray_free(&c->tets);
    dynarray_free(&c->verts);
    dynarray_free(&c->boundary);
}

/* Memory buffers used throughout */
typedef struct {
    s_dynarray ring;      /* s_ncell* -- face_in_dt, find_region_R seed, vertex stars */
    s_dynarray out_ids;   /* int      -- mark_dirty_segments neighbor ids */
    s_dynarray stack;     /* s_ncell* -- find_region_R BFS */
    s_dynarray in_R;      /* s_ncell* -- build_half_cavities */
    s_dynarray queue;     /* s_ncell* -- label_interior_exterior */
    s_dynarray new_tets;  /* s_ncell* -- commit_cavity_expansion, gift_wrap_face */
    s_dynarray orig_bnd;  /* int[3]   -- snapshot of initial cavity boundary for sees_tet */
    s_dynarray usable;    /* int      -- usable1/2 in gift_wrap_face */
    s_dynarray active;    /* int[3]   -- active faces per gw_half iteration */
    s_dynarray lnc_info;  /* s_lnc_info -- segment_recovery, indexed by DT point id */
    s_dynarray comm_cur;  /* int[3]   -- gw_half current deferred on-plane faces */
    s_dynarray sweep;     /* int[3]   -- gw_half faces of the current sweep */

    /* Segment-recovery constraint set (fixed under splitting; see s_seg). */
    s_dynarray segs;         /* s_seg    -- current (sub)segments                  */
    s_dynarray miss;         /* int      -- indices into segs, missing this pass   */
    s_dynarray seg_head;     /* int      -- per DT point, first segment starting at it (-1: none) */
    s_dynarray nbr_stamp;    /* int      -- per DT point, last Steiner it was a neighbor of       */
    s_dynarray orig_edges;   /* int[2]   -- original mesh edges, DT ids            */
    s_dynarray face_edges;   /* int[3]   -- per input face, its 3 orig_edges ids   */
    s_dynarray edge_steiner; /* s_dynarray of int -- Steiner ids per original edge */

    /* Facet-recovery scratch (rebuilt per facet; see facet_ring / facet_conforming). */
    s_dynarray f_ring;    /* int    -- facet boundary vertices, in order        */
    s_dynarray f_lines;   /* int    -- per ring vertex, bitmask of edges it lies on */
    s_dynarray f_cover;   /* int[3] -- DT faces currently covering the facet    */
    s_dynarray fl1, fl2;  /* s_ncell* -- ldt tets inside each half-cavity       */

    /* Why the build failed, for the message: facet (-1: none) and reason
     * ("": unexpected, or out of memory). */
    int  fail_fi;
    char fail_reason[128];
} s_cdt_scratch;

/* edge_steiner holds one dynarray per original edge; free those first. */
static void edge_steiner_free(s_cdt_scratch *sc)
{
    for (unsigned i = 0; i < sc->edge_steiner.N; i++)
        dynarray_free((s_dynarray *)dynarray_get_ptr(&sc->edge_steiner, i));
    dynarray_clear(&sc->edge_steiner);
}

static void cdt_scratch_free(s_cdt_scratch *sc)
{
    dynarray_free(&sc->ring);
    dynarray_free(&sc->out_ids);
    dynarray_free(&sc->stack);
    dynarray_free(&sc->in_R);
    dynarray_free(&sc->queue);
    dynarray_free(&sc->new_tets);
    dynarray_free(&sc->orig_bnd);
    dynarray_free(&sc->usable);
    dynarray_free(&sc->active);
    dynarray_free(&sc->lnc_info);
    dynarray_free(&sc->comm_cur);
    dynarray_free(&sc->sweep);
    edge_steiner_free(sc);
    dynarray_free(&sc->edge_steiner);
    dynarray_free(&sc->segs);
    dynarray_free(&sc->miss);
    dynarray_free(&sc->seg_head);
    dynarray_free(&sc->nbr_stamp);
    dynarray_free(&sc->orig_edges);
    dynarray_free(&sc->face_edges);
    dynarray_free(&sc->f_ring);
    dynarray_free(&sc->f_lines);
    dynarray_free(&sc->f_cover);
    dynarray_free(&sc->fl1);
    dynarray_free(&sc->fl2);
}

static void cdt_fail(s_cdt_scratch *sc, const char *reason)
{
    snprintf(sc->fail_reason, sizeof sc->fail_reason, "%s", reason);
}

static size_t ncell_ptr_hash(const void *key)
{
    uintptr_t p; memcpy(&p, key, sizeof(p));
    p ^= p >> 16; p *= (uintptr_t)0x45d9f3b3u; p ^= p >> 16;
    return (size_t)p;
}

static bool ncell_ptr_eq(const void *a, const void *b)
{
    return memcmp(a, b, sizeof(s_ncell *)) == 0;
}

static size_t int_hash(const void *key)
{
    unsigned v; memcpy(&v, key, sizeof(v));
    return (size_t)(v * 2654435761u);
}

static bool int_eq(const void *a, const void *b)
{
    return memcmp(a, b, sizeof(int)) == 0;
}

static int int_cmp_asc(const void *a, const void *b)
{
    int x = *(const int *)a, y = *(const int *)b;
    return (x > y) - (x < y);
}

static inline int ncell_local_id(const s_ncell *nc, int v)
{
    for (int k = 0; k < 4; k++) if (nc->vertex_id[k] == v) return k;
    return -1;
}


/* Push onto sc->ring every tet incident to v, stopping early at the first one
 * that also has vertex stop (-1: none). 1 found stop, 0 not found, -1 out of memory. */
static int vertex_star(s_scplx *dt, int v, int stop, s_cdt_scratch *sc)
{
    dynarray_clear(&sc->ring);
    s_ncell *nc = dt->point2tet[v];
    if (!nc) return 0;

    const int stamp = ++dt->mark_stamp;
    nc->mark_token2 = stamp;
    if (!dynarray_push(&sc->ring, &nc)) return -1;
    for (unsigned i = 0; i < sc->ring.N; i++) {
        dynarray_get_value(&sc->ring, i, &nc);
        if (stop >= 0 && ncell_local_id(nc, stop) >= 0) return 1;
        for (int k = 0; k < 4; k++) {
            s_ncell *o = nc->opposite[k];
            if (nc->vertex_id[k] == v || !o || o->mark_token2 == stamp) continue;
            o->mark_token2 = stamp;
            if (!dynarray_push(&sc->ring, &o)) return -1;
        }
    }
    return 0;
}

/* 1 edge (va,vb) is in the DT, 0 it is not, -1 out of memory. */
static int edge_in_dt(s_scplx *dt, int va, int vb, s_cdt_scratch *sc)
{
    return vertex_star(dt, va, vb, sc);
}

static size_t edge_pair_hash(const void *key)
{
    const int *k = (const int *)key;
    size_t h = 2166136261u;
    h ^= (size_t)(unsigned int)k[0]; h *= 16777619u;
    h ^= (size_t)(unsigned int)k[1]; h *= 16777619u;
    return h;
}

static bool edge_pair_eq(const void *a, const void *b)
{
    return memcmp(a, b, 2 * sizeof(int)) == 0;
}

/* Angle at V in triangle V-A-B, in radians. Returns 0 for degenerate inputs. */
static double interior_angle(s_point v, s_point a, s_point b)
{
    if (vec_is_degenerate(v, a) || vec_is_degenerate(v, b)) return 0.0;
    double ux = a.x - v.x, uy = a.y - v.y, uz = a.z - v.z;
    double wx = b.x - v.x, wy = b.y - v.y, wz = b.z - v.z;
    double lu = sqrt(ux*ux + uy*uy + uz*uz);
    double lw = sqrt(wx*wx + wy*wy + wz*wz);
    double cosA = (ux*wx + uy*wy + uz*wz) / (lu * lw);
    if (cosA >  1.0) cosA =  1.0;
    if (cosA < -1.0) cosA = -1.0;
    return acos(cosA);
}

/* Return the DT index of the vertex most deeply inside the diametric circumsphere
 * of segment [va_dt, vb_dt], i.e. the one with the largest interior angle to AB
 * (equivalently: the largest circumradius of (A,B,V) -- the reference point of
 * Si's rules, findEncroachingPoint in the reference).
 * A vertex V is inside the diametric sphere iff dot(A-V, B-V) < 0.
 * Skips sentinels (indices 0-3) and the endpoints themselves.
 * Returns -1 if no encroaching vertex exists. */
static int scout_refpt(const s_scplx *dt, int va_dt, int vb_dt)
{
    s_point A = dt->points.p[va_dt];
    s_point B = dt->points.p[vb_dt];
    int    refpt  = -1;
    double angmax = 0.0;

    for (int i = 4; i < dt->points.N; i++) {
        if (i == va_dt || i == vb_dt) continue;
        s_point V = dt->points.p[i];
        double ax = A.x - V.x, ay = A.y - V.y, az = A.z - V.z;
        double bx = B.x - V.x, by = B.y - V.y, bz = B.z - V.z;
        if (ax*bx + ay*by + az*bz >= 0.0) continue; /* outside diametric sphere */
        double ang = interior_angle(V, A, B);
        if (ang > angmax) { angmax = ang; refpt = i; }
    }
    return refpt;
}

/* Squared distance between two points (split-point placement heuristics). */
static inline double pt_dist2(s_point a, s_point b)
{
    double dx = a.x - b.x, dy = a.y - b.y, dz = a.z - b.z;
    return dx*dx + dy*dy + dz*dz;
}

/* Choose the split position u (on the ORIGINAL edge, strictly inside the
 * current span (u0,u1)) for a missing sub-segment.
 *
 * Segments with a hub (shell 0/1) use the sphere centered at the hub through
 * refpt, the deepest encroacher (reference splitStrategy2): two points at equal
 * distance from a common hub never encroach each other's sub-segments, whatever
 * the angle between the edges. If that sphere crosses the segment within 20% of
 * an end, the midpoint is used instead.
 *
 * Segments with no acute endpoint use Si's category-1 rule (reference
 * splitStrategy1): if |ep0-r| < |ep|/2 the
 * Steiner goes at distance |ep0-r| from ep0; else mirrored; else midpoint. */
static double split_u(const s_scplx *dt, const s_seg *sg, const int oe[2],
                      int refpt)
{
    const double um = 0.5 * (sg->u0 + sg->u1);
    if (refpt < 0) return um;

    if (sg->shell == 0 || sg->shell == 1) {
        const s_point H = dt->points.p[(sg->shell == 0) ? oe[0] : oe[1]];
        const double L2 = pt_dist2(dt->points.p[oe[0]], dt->points.p[oe[1]]);
        if (L2 <= 0.0) return um;
        const double L  = sqrt(L2);
        const double dv = 0.2 * (sg->u1 - sg->u0);
        const double a  = sg->u0 + dv, b = sg->u1 - dv;    /* banded u interval */
        const double rlo = ((sg->shell == 0) ? a : 1.0 - b) * L;  /* hub radii  */
        const double rhi = ((sg->shell == 0) ? b : 1.0 - a) * L;
        const double rho = sqrt(pt_dist2(H, dt->points.p[refpt]));
        if (!(rho > rlo && rho < rhi)) return um;
        const double q = rho / L;
        const double u = (sg->shell == 0) ? q : 1.0 - q;
        return (u > sg->u0 && u < sg->u1) ? u : um;
    }

    /* No acute endpoint: anchor at the nearest current endpoint (Si cat. 1). */
    const s_point O0 = dt->points.p[oe[0]];
    const s_point O1 = dt->points.p[oe[1]];
    const s_point R  = dt->points.p[refpt];
    const double L2 = pt_dist2(O0, O1);
    if (L2 <= 0.0) return um;
    const s_point E0 = dt->points.p[sg->ep[0]];
    const s_point E1 = dt->points.p[sg->ep[1]];
    const double e2 = pt_dist2(E0, E1);
    const double d0 = pt_dist2(E0, R);
    const double d1 = pt_dist2(E1, R);
    if (4.0 * d0 < e2) {
        const double u = sg->u0 + sqrt(d0 / L2);
        return (u < sg->u1) ? u : um;
    }
    if (4.0 * d1 < e2) {
        const double u = sg->u1 - sqrt(d1 / L2);
        return (u > sg->u0) ? u : um;
    }
    return um;
}

/* Divergence guard for segment recovery: an input that needs far too many Steiner
 * points fails cleanly. The budget is RIDGE_STEINER_RATIO per input vertex plus
 * RIDGE_STEINER_BASE. Large meshes need few per vertex (0.5 measured), small ones
 * with thin parts many (56 measured), hence the constant. Every pass that does
 * not end the loop inserts a point, so no limit on the passes is needed.
 * NOTE: do NOT add a "missing set grew for k passes -> diverging" heuristic.
 * A healthy recovery routinely grows for several passes before it decays
 * (measured: 123 -> 159 -> 197 -> 223 -> 188 -> ... -> 0), because each Steiner
 * can break neighbouring segments before fixing its own. */
#define RIDGE_STEINER_RATIO 16
#define RIDGE_STEINER_BASE  10000

/* Enumerate the unique undirected edges of the input mesh into sc->orig_edges
 * (as DT ids), record each face's three edge ids in sc->face_edges, and seed
 * sc->segs with one full-length segment per original edge.
 * Edge ei of a face is the one OPPOSITE its local vertex ei, matching the
 * convention used elsewhere in this file. */
static int build_segments(const s_trimesh *mesh, s_cdt_scratch *sc)
{
    s_hash_table emap;
    if (!hash_init(&emap, sizeof(int[2]), sizeof(int),
                   (size_t)(mesh->Nf * 4 + 1), (size_t)(mesh->Nf * 2),
                   edge_pair_hash, edge_pair_eq, NULL)) return 0;

    dynarray_clear(&sc->orig_edges);
    dynarray_clear(&sc->face_edges);
    dynarray_clear(&sc->segs);
    edge_steiner_free(sc);

    int ok = 1;
    for (int fi = 0; fi < mesh->Nf && ok; fi++) {
        int fe[3];
        for (int ei = 0; ei < 3; ei++) {
            int va = mesh->faces[fi*3 + (ei+1)%3];
            int vb = mesh->faces[fi*3 + (ei+2)%3];
            int key[2] = { va < vb ? va : vb, va < vb ? vb : va };

            int *found = (int *)hash_get(&emap, key);
            if (found) { fe[ei] = *found; continue; }

            int idx = (int)sc->orig_edges.N;
            int e_dt[2] = { key[0] + 4, key[1] + 4 };
            s_seg seg = { .ep = { e_dt[0], e_dt[1] }, .oei = idx,
                          .u0 = 0.0, .u1 = 1.0, .shell = -1, .next = -1, .dirty = true };
            s_dynarray st = dynarray_initialize(sizeof(int), 2);
            if (!st.items ||
                hash_insert(&emap, key, &idx) != 1 ||
                !dynarray_push(&sc->orig_edges, e_dt) ||
                !dynarray_push(&sc->segs, &seg) ||
                !dynarray_push(&sc->edge_steiner, &st)) { ok = 0; break; }
            fe[ei] = idx;
        }
        if (ok && !dynarray_push(&sc->face_edges, fe)) ok = 0;
    }

    hash_free(&emap);
    if (!ok) return 0;

    /* Acute-vertex classification (reference: PLCx::isAcute / isAcuteAngle):
     * a vertex is ACUTE when two of its incident constraint edges form an
     * angle below 90 degrees (positive dot product).  Each whole segment then
     * gets its shell state from its endpoints' acuteness (see s_seg/split_u).
     * NOTE: unlike the reference, ALL mesh edges are segments here (per-
     * triangle facets, no coplanar merging), so most vertices classify acute
     * and most segments use shell splitting -- the conservative direction. */
    {
        const int nv = mesh->points.N;
        const unsigned ne = sc->orig_edges.N;
        int  *deg   = (int *)calloc((size_t)nv, sizeof(int));
        int  *off   = (int *)malloc(((size_t)nv + 1) * sizeof(int));
        int  *adj   = (int *)malloc((size_t)ne * 2 * sizeof(int));
        char *acute = (char *)calloc((size_t)nv, 1);
        if (!deg || !off || !adj || !acute) {
            free(deg); free(off); free(adj); free(acute); return 0;
        }
        for (unsigned i = 0; i < ne; i++) {
            const int *e = (const int *)dynarray_get_ptr(&sc->orig_edges, i);
            deg[e[0] - 4]++; deg[e[1] - 4]++;
        }
        off[0] = 0;
        for (int v = 0; v < nv; v++) off[v + 1] = off[v] + deg[v];
        memset(deg, 0, (size_t)nv * sizeof(int));
        for (unsigned i = 0; i < ne; i++) {
            const int *e = (const int *)dynarray_get_ptr(&sc->orig_edges, i);
            int a = e[0] - 4, b = e[1] - 4;
            adj[off[a] + deg[a]++] = b;
            adj[off[b] + deg[b]++] = a;
        }
        for (int v = 0; v < nv; v++) {
            const s_point P = mesh->points.p[v];
            for (int i = off[v]; i < off[v + 1] && !acute[v]; i++) {
                const s_point A = mesh->points.p[adj[i]];
                double ax = A.x - P.x, ay = A.y - P.y, az = A.z - P.z;
                for (int j = off[v]; j < i && !acute[v]; j++) {
                    const s_point B = mesh->points.p[adj[j]];
                    double bx = B.x - P.x, by = B.y - P.y, bz = B.z - P.z;
                    acute[v] = (ax*bx + ay*by + az*bz > 0.0);
                }
            }
        }
        for (unsigned i = 0; i < sc->segs.N; i++) {
            s_seg *sg = (s_seg *)dynarray_get_ptr(&sc->segs, i);
            const int *e = (const int *)dynarray_get_ptr(&sc->orig_edges, (size_t)sg->oei);
            const int v0 = e[0] - 4, v1 = e[1] - 4;
            sg->shell = (acute[v0] && acute[v1]) ? 2 : acute[v0] ? 0 : acute[v1] ? 1 : -1;
        }
        free(deg); free(off); free(adj); free(acute);
    }
    return 1;
}

/* Fill sc->miss with the segments that are not in the DT, by increasing index:
 * looks up the dirty ones, or all of them, and clears their flag.
 * Returns 0 if out of memory. */
static int find_missing_segments(s_scplx *dt, s_cdt_scratch *sc, bool all)
{
    dynarray_clear(&sc->miss);
    s_seg *segs = (s_seg *)sc->segs.items;
    for (int i = 0; i < (int)sc->segs.N; i++) {
        if (!all && !segs[i].dirty) continue;
        segs[i].dirty = false;
        int found = edge_in_dt(dt, segs[i].ep[0], segs[i].ep[1], sc);
        if (found < 0) return 0;
        if (!found && !dynarray_push(&sc->miss, &i)) return 0;
    }
    return 1;
}

/* Mark dirty every segment that inserting p can have removed from the DT. The
 * flips of an insertion only remove edges of faces opposite p, and never one at
 * p: both ends of a removed edge are neighbors of p. Returns 0 if out of memory. */
static int mark_dirty_segments(s_scplx *dt, int p, s_cdt_scratch *sc)
{
    if (vertex_star(dt, p, -1, sc) < 0) return 0;

    int *stamp = (int *)sc->nbr_stamp.items;
    dynarray_clear(&sc->out_ids);
    for (unsigned i = 0; i < sc->ring.N; i++) {
        s_ncell *nc; dynarray_get_value(&sc->ring, i, &nc);
        for (int k = 0; k < 4; k++) {
            int v = nc->vertex_id[k];
            if (stamp[v] == p) continue;
            stamp[v] = p;
            if (!dynarray_push(&sc->out_ids, &v)) return 0;
        }
    }

    const int *head = (const int *)sc->seg_head.items;
    s_seg *segs = (s_seg *)sc->segs.items;
    for (unsigned i = 0; i < sc->out_ids.N; i++) {
        int v; dynarray_get_value(&sc->out_ids, i, &v);
        for (int s = head[v]; s >= 0; s = segs[s].next)
            if (stamp[segs[s].ep[1]] == p) segs[s].dirty = true;
    }
    return 1;
}

/* Segment recovery.
 * Every segment of the constraint set must be an edge of the DT: that is the
 * edge-protection precondition a CDT needs (Shewchuk; paper Sec 3.2-3.3).  A
 * missing segment is split by inserting a Steiner point ON IT, which subdivides
 * that segment and nothing else -- the trimesh is NOT retriangulated, so the
 * constraint set never grows (as PLCx::edgeSplit in the reference).
 *
 * The Steiner is registered as an LNC of the ORIGINAL edge endpoints (which are
 * explicit input vertices), so it lies exactly on the original segment no matter
 * how deep the subdivision goes -- u composes along the parent, it does not
 * accumulate rounding through intermediate Steiners.
 *
 * A pass only looks up the dirty segments. When none of them is missing, all the
 * segments are looked up once more, so a wrong flag cannot leave one unprotected. */
static int segment_recovery(s_dt_builder *b, const s_trimesh *mesh, s_cdt_scratch *sc)
{
    /* Registry: in exact mode dt_builder_begin_exact already created and
     * registered every initial point; in coordinate mode we must create and
     * populate one here (facet recovery consumes it regardless of how the DT was
     * built). */
    if (!b->dt.exact_ids) {
        b->dt.exact_ids = 1;
        b->dt.pred_reg = itest_registry_create();
        for (int i = 0; i < b->dt.points.N; i++) {
            s_point *p = &b->dt.points.p[i];
            itest_point_set_explicit(b->dt.pred_reg, i, *p);
        }
    }

    /* lnc_info[dt_point_id]: v1==-1 for explicit vertices, else the ORIGINAL
     * edge endpoints the Steiner sits on, with its parameter u (used by
     * facet_ring to order a facet edge's Steiners along the edge). */
    dynarray_clear(&sc->lnc_info);
    s_lnc_info explicit_entry = { .v1 = -1, .v2 = 0, .t = 0.0 };
    for (int i = 0; i < b->dt.points.N; i++)
        if (!dynarray_push(&sc->lnc_info, &explicit_entry)) return 0;

    if (!build_segments(mesh, sc)) return 0;

    const int none = -1;
    dynarray_clear(&sc->seg_head);
    dynarray_clear(&sc->nbr_stamp);
    for (int i = 0; i < b->dt.points.N; i++)
        if (!dynarray_push(&sc->seg_head, &none) ||
            !dynarray_push(&sc->nbr_stamp, &none)) return 0;
    for (int i = 0; i < (int)sc->segs.N; i++) {
        s_seg *sg = (s_seg *)dynarray_get_ptr(&sc->segs, (size_t)i);
        int *head = (int *)dynarray_get_ptr(&sc->seg_head, (size_t)sg->ep[0]);
        sg->next = *head;
        *head = i;
    }

    const int n_points_0  = b->dt.points.N;                  /* sentinels included */
    const int max_steiner = RIDGE_STEINER_RATIO * (n_points_0 - 4) + RIDGE_STEINER_BASE;
    int       pass        = 0;

    for (pass = 0; ; pass++) {
        if (!find_missing_segments(&b->dt, sc, false)) return 0;
        if (sc->miss.N == 0 && pass > 0 && !find_missing_segments(&b->dt, sc, true)) return 0;
        if (sc->miss.N == 0) break;

        for (unsigned k = 0; k < sc->miss.N; k++) {
            int si; dynarray_get_value(&sc->miss, k, &si);

            /* Copy: pushing the right half below may realloc sc->segs. */
            s_seg cur = *(const s_seg *)dynarray_get_ptr(&sc->segs, (size_t)si);

            /* An insertion earlier in this pass may already have recovered it. */
            int found = edge_in_dt(&b->dt, cur.ep[0], cur.ep[1], sc);
            if (found < 0) return 0;
            if (found) continue;

            int oe[2]; dynarray_get_value(&sc->orig_edges, (size_t)cur.oei, oe);

            const int refpt_id = (cur.shell == 2) ? -1 : scout_refpt(&b->dt, cur.ep[0], cur.ep[1]);
            /* u is a position on the ORIGINAL edge, so the LNC below is exact
             * w.r.t. the original endpoints at any subdivision depth. */
            const double u = split_u(&b->dt, &cur, oe, refpt_id);

            /* Tolerance 0 below: the input's duplicate tolerance is for input
             * points.  It would drop Steiners that come close to a vertex, and
             * their segment would stay missing. */
            const int new_id = b->dt.points.N;
            /* Point = (1-u)*V[oe0] + u*V[oe1].  itest_point_set_lnc's convention is
             * s*V[v1] + (1-s)*V[v2], hence s = 1-u. */
            if (b->dt.exact_ids) {
                if (!dt_builder_extend_lnc(b, oe[0], oe[1], 1.0 - u, 0.0)) return 0;
            } else {
                s_point A = b->dt.points.p[oe[0]];
                s_point B = b->dt.points.p[oe[1]];
                s_point M = { .x = (1.0-u)*A.x + u*B.x,
                              .y = (1.0-u)*A.y + u*B.y,
                              .z = (1.0-u)*A.z + u*B.z };
                s_points single = { .N = 1, .p = &M };
                if (!dt_builder_extend(b, &single, 0.0)) return 0;
                if (b->dt.points.N > new_id)
                    itest_point_set_lnc(b->dt.pred_reg, new_id, oe[0], oe[1], 1.0 - u);
            }

            /* Dropped, its rounded coordinates being those of a vertex: the segment
             * would stay missing forever, so fail rather than spin. */
            if (b->_ignored[new_id]) {
                snprintf(sc->fail_reason, sizeof sc->fail_reason,
                         "edge recovery: a Steiner point on edge (%d,%d) coincides with a vertex",
                         oe[0] - 4, oe[1] - 4);
                return 0;
            }

            s_lnc_info info = { .v1 = oe[0], .v2 = oe[1], .t = u };
            if (!dynarray_push(&sc->lnc_info, &info)) return 0;

            /* Subdivide: this segment becomes the left half, push the right
             * half. The shell state is inherited, see s_seg. */
            s_seg right = { .ep = { new_id, cur.ep[1] }, .oei = cur.oei,
                            .u0 = u, .u1 = cur.u1, .shell = (cur.shell == 2) ? 1 : cur.shell,
                            .next = -1, .dirty = true };
            int right_id = (int)sc->segs.N;
            if (!dynarray_push(&sc->segs, &right) ||
                !dynarray_push(&sc->seg_head, &right_id) ||
                !dynarray_push(&sc->nbr_stamp, &none)) return 0;
            s_seg *left = (s_seg *)dynarray_get_ptr(&sc->segs, (size_t)si);
            left->ep[1] = new_id;
            left->u1    = u;
            if (cur.shell == 2) left->shell = 0;
            left->dirty = true;
            if (!mark_dirty_segments(&b->dt, new_id, sc)) return 0;

            s_dynarray *st = (s_dynarray *)dynarray_get_ptr(&sc->edge_steiner, (size_t)cur.oei);
            if (!dynarray_push(st, &new_id)) return 0;

            if (b->dt.points.N - n_points_0 > max_steiner) {
                snprintf(sc->fail_reason, sizeof sc->fail_reason,
                         "edge recovery needs too many Steiner points (%d for %d vertices)",
                         b->dt.points.N - n_points_0, n_points_0 - 4);
                return 0;
            }
        }
    }

    return 1;
}


/* ----------------------------------------------------------------------- */


static s_ncell *face_in_dt(const s_scplx *dt, int va, int vb, int vc, s_cdt_scratch *sc)
{
    s_ncell *start = dt->point2tet[va];
    if (!start) return NULL;
    int va_lid = ncell_local_id(start, va);
    if (va_lid < 0) return NULL;
    int comp[3]; for (int i = 0, k = 0; i < 4; i++) if (i != va_lid) comp[k++] = i;

    dynarray_clear(&sc->ring);
    ncells_incident_face((s_scplx *)dt, start, 0, comp, &sc->ring);

    for (unsigned i = 0; i < sc->ring.N; i++) {
        s_ncell *nc; dynarray_get_value(&sc->ring, i, &nc);
        bool has_vb = false, has_vc = false;
        for (int j = 0; j < 4; j++) {
            if (nc->vertex_id[j] == vb) has_vb = true;
            if (nc->vertex_id[j] == vc) has_vc = true;
        }
        if (has_vb && has_vc) return nc;
    }
    return NULL;
}

static size_t face_triple_hash(const void *key)
{
    const int *k = (const int *)key;
    size_t h = 2166136261u;
    for (int i = 0; i < 3; i++) {
        h ^= (size_t)(unsigned int)k[i];
        h *= 16777619u;
    }
    return h;
}

static bool face_triple_eq(const void *a, const void *b)
{
    return memcmp(a, b, 3 * sizeof(int)) == 0;
}

static void sort3(int *a, int *b, int *c)
{
    if (*a > *b) { int t = *a; *a = *b; *b = t; }
    if (*b > *c) { int t = *b; *b = *c; *c = t; }
    if (*a > *b) { int t = *a; *a = *b; *b = t; }
}

/* Collect the 3 vertex ids of face fi of nc into fids[3]. */
#define FACE_IDS(nc, fi, fids) do { \
    int _k = 0; \
    for (int _j = 0; _j < 4; _j++) if (_j != (fi)) (fids)[_k++] = (nc)->vertex_id[_j]; \
} while (0)

static bool is_constrained_face(s_hash_table *ht, int va, int vb, int vc)
{
    int key[3] = {va, vb, vc};
    sort3(&key[0], &key[1], &key[2]);
    return hash_get(ht, key) != NULL;
}

static void mark_constrained_face(s_hash_table *ht, int va, int vb, int vc)
{
    int key[3] = {va, vb, vc};
    sort3(&key[0], &key[1], &key[2]);
    int val = 1;
    hash_insert(ht, key, &val);
}



/* ----------------------------------------------------------------------- */

/* --- facets (facet-recovery constraint units) ---------------------------
 *
 * A FACET is one input triangle plus the Steiner points that segment recovery
 * put on its three edges.  Every one of those Steiners lies exactly ON an edge
 * of the triangle (it is an LNC of that edge's original endpoints), so:
 *   - the facet is a CONVEX polygon whose vertices all lie on the triangle's
 *     boundary, and its REGION is still exactly the triangle (va,vb,vc).  The
 *     blocker test, the plane, and the half-cavity split therefore keep working
 *     on the corner triple, unchanged;
 *   - orient3d(va,vb,vc, s) == 0 EXACTLY for every facet vertex s, so routing
 *     on-plane vertices into both half-cavities is sound, not a tolerance call.
 * What changes is only that the facet is no longer a single triangle of the DT:
 * it is the union of several DT faces, and ANY in-plane tiling of its region is
 * acceptable (the paper: "each facet of P is the union of some triangular
 * facets of T").  Conformity is TESTED (facet_conforming), never enforced: no
 * tiling is prescribed to the recovery, whose middle wall emerges from the
 * cavity fills.
 *
 * This is what lets segment recovery leave the input triangulation alone (see
 * s_seg): a split edge no longer needs the surface to be re-triangulated. */

/* Which of the facet's three edges a ring vertex lies on, as a bitmask.
 * A corner lies on two of them; a Steiner on exactly one. */
#define FACET_EDGE_BIT(e) (1 << (e))

/* Build the facet of input face fi: its boundary ring (corners interleaved with
 * each edge's Steiners, in order along the edge) and the per-vertex edge mask.
 * corner[] are the triangle's three DT ids in face order. */
static int facet_ring(s_cdt_scratch *sc, int fi, const int corner[3])
{
    dynarray_clear(&sc->f_ring);
    dynarray_clear(&sc->f_lines);

    int fe[3]; dynarray_get_value(&sc->face_edges, (size_t)fi, fe);

    for (int e = 0; e < 3; e++) {
        /* Edge e of the face runs corner[e] -> corner[(e+1)%3]; it is the
         * original edge fe[k] whose two endpoints are those corners. */
        int ca = corner[e], cb = corner[(e+1)%3];
        int oei = -1;
        for (int k = 0; k < 3 && oei < 0; k++) {
            int oe[2] = {-1, -1}; dynarray_get_value(&sc->orig_edges, (size_t)fe[k], oe);
            if ((oe[0]==ca && oe[1]==cb) || (oe[0]==cb && oe[1]==ca)) oei = fe[k];
        }
        if (oei < 0) return 0;

        int oe[2]; dynarray_get_value(&sc->orig_edges, (size_t)oei, oe);
        const bool forward = (oe[0] == ca);   /* u increases from ca to cb */

        /* corner[e], with the bits of the edge that ends here and the one that starts */
        int prev_e = (e + 2) % 3;
        int cmask = FACET_EDGE_BIT(e) | FACET_EDGE_BIT(prev_e);
        if (!dynarray_push(&sc->f_ring, &ca) ||
            !dynarray_push(&sc->f_lines, &cmask)) return 0;

        /* This edge's Steiners, ordered along ca -> cb by their LNC parameter. */
        s_dynarray *st = (s_dynarray *)dynarray_get_ptr(&sc->edge_steiner, (size_t)oei);
        int ns = (int)st->N;
        if (ns == 0) continue;

        int *ids = (int *)malloc((size_t)ns * sizeof(int));
        if (!ids) return 0;
        for (int i = 0; i < ns; i++) dynarray_get_value(st, (size_t)i, &ids[i]);

        /* insertion sort by u (the LNC parameter along the ORIGINAL edge) */
        const s_lnc_info *lnc = (const s_lnc_info *)sc->lnc_info.items;
        for (int i = 1; i < ns; i++) {
            int key = ids[i];
            double ku = lnc[key].t;
            int j = i - 1;
            while (j >= 0 && ((forward && lnc[ids[j]].t > ku) ||
                              (!forward && lnc[ids[j]].t < ku))) {
                ids[j+1] = ids[j]; j--;
            }
            ids[j+1] = key;
        }

        int smask = FACET_EDGE_BIT(e);
        for (int i = 0; i < ns; i++) {
            if (!dynarray_push(&sc->f_ring, &ids[i]) ||
                !dynarray_push(&sc->f_lines, &smask)) { free(ids); return 0; }
        }
        free(ids);
    }
    return 1;
}

/* --- find_region_R ------------------------------------------------------ */

/* Exact test: does tet nc "block" constraint triangle (va,vb,vc), i.e. does
 * it improperly intersect the closed triangle so that f cannot be a face of
 * the DT while nc exists?  Three exact sub-tests (paper's Tf, extended with
 * the coplanar contacts our facet-region recovery requires):
 *   1. a tet edge strictly straddling the plane pierces f's interior;
 *   2. a coplanar tet edge crosses f's interior (2D);
 *   3. a coplanar tet vertex lies strictly inside f (2D).
 * Any other improper contact would imply a DT edge/face crossing one of f's
 * protected edges, which cannot happen in a valid complex. */
static bool tet_blocks_face(s_implicit_pred_reg *reg, int va, int vb, int vc, const s_ncell *nc)
{
    int ids[4], o[4];
    for (int j = 0; j < 4; j++) {
        ids[j] = nc->vertex_id[j];
        o[j]   = itest_orient3d(reg, va, vb, vc, ids[j]);
    }

    for (int j = 0; j < 4; j++) {
        for (int k = j + 1; k < 4; k++) {
            int u = ids[j], v = ids[k];
            bool u_corner = (u==va || u==vb || u==vc);
            bool v_corner = (v==va || v==vb || v==vc);
            if (u_corner && v_corner) continue; /* an edge/chord of f itself */

            if (o[j] * o[k] < 0) {
                /* Straddling edge piercing f's interior. */
                if (itest_inner_seg_crosses_inner_tri(reg, u, v, va, vb, vc))
                    return true;
            } else if (o[j] == 0 && o[k] == 0) {
                /* Coplanar edge vs f's interior (2D). */
                if (!u_corner && itest_point_in_inner_tri(reg, u, va, vb, vc)) return true;
                if (!v_corner && itest_point_in_inner_tri(reg, v, va, vb, vc)) return true;
                if (itest_inner_segs_cross(reg, u, v, va, vb)) return true;
                if (itest_inner_segs_cross(reg, u, v, vb, vc)) return true;
                if (itest_inner_segs_cross(reg, u, v, vc, va)) return true;
            }
        }
    }

    /* Coplanar vertex strictly inside f (vertex-only contact). */
    for (int j = 0; j < 4; j++) {
        if (o[j] != 0) continue;
        if (ids[j]==va || ids[j]==vb || ids[j]==vc) continue;
        if (itest_point_in_inner_tri(reg, ids[j], va, vb, vc)) return true;
    }
    return false;
}

/* Is v one of the facet's boundary vertices (corners + edge Steiners)? */
static bool vertex_on_facet(const s_dynarray *ring, int v)
{
    for (unsigned i = 0; i < ring->N; i++) {
        int rv; dynarray_get_value(ring, i, &rv);
        if (rv == v) return true;
    }
    return false;
}

/* Are x and y cyclically adjacent in the ring, i.e. is (x,y) one of the
 * facet's protected boundary sub-segments? */
static bool ring_adjacent(const s_dynarray *ring, int x, int y)
{
    unsigned n = ring->N;
    for (unsigned i = 0; i < n; i++) {
        int a; dynarray_get_value(ring, i, &a);
        int b; dynarray_get_value(ring, (i+1)%n, &b);
        if ((a==x && b==y) || (a==y && b==x)) return true;
    }
    return false;
}

/* MEMBERSHIP test (the paper's "each facet of P is the union of some
 * triangular facets of T" -- TESTED, not enforced).  Collects every DT face
 * whose three vertices are facet-boundary vertices into sc->f_cover, then
 * checks that those faces tile the facet region exactly, by edge counting:
 * a diagonal interior to the region is shared by exactly two covering faces,
 * so after toggling every face's edges the odd-count ones must be exactly the
 * facet's boundary sub-segments.
 *
 * The DT is free to tile the facet with ANY diagonals.  Demanding our own
 * precomputed tiling instead forces pointless -- and sometimes UNACHIEVABLE --
 * surgery on facets that already conform: e.g. when the DT picked the flipped
 * diagonal of the quad our ear-clip triangulated the other way, the cavity's
 * below-plane walls cut underneath our tiles and no tet can ever be seated
 * against them (gift-wrapping gets stuck).
 *
 * All covering faces are found in the stars of ring vertices: a covering
 * face's vertices ARE ring vertices.  Every face spanned by ring vertices lies
 * inside the region (they sit on the boundary of a convex polygon).
 * Returns 0 on allocation failure; *conforms is the verdict. */
static int facet_conforming(s_scplx *dt, const s_dynarray *ring,
                            s_cdt_scratch *sc, bool *conforms)
{
    *conforms = false;
    dynarray_clear(&sc->f_cover);

    size_t cap = ring->N * 8 + 16;
    s_hash_table seen, toggle;
    if (!hash_init(&seen, sizeof(int[3]), sizeof(int), cap, 0,
                   face_triple_hash, face_triple_eq, NULL)) return 0;
    if (!hash_init(&toggle, sizeof(int[2]), sizeof(int), cap, 0,
                   edge_pair_hash, edge_pair_eq, NULL)) { hash_free(&seen); return 0; }

    int ok = 1;
    for (unsigned e = 0; e < ring->N && ok; e++) {
        int p; dynarray_get_value(ring, e, &p);
        if (!dt->point2tet[p]) continue;
        s_ncell *start = dt->point2tet[p];
        int p_lid = ncell_local_id(start, p);
        if (p_lid < 0) continue;
        int comp[3]; for (int i = 0, k = 0; i < 4; i++) if (i != p_lid) comp[k++] = i;

        dynarray_clear(&sc->ring);
        ncells_incident_face(dt, start, 0, comp, &sc->ring);
        for (unsigned i = 0; i < sc->ring.N && ok; i++) {
            s_ncell *nc; dynarray_get_value(&sc->ring, i, &nc);
            for (int fi = 0; fi < 4 && ok; fi++) {
                int fids[3]; FACE_IDS(nc, fi, fids);
                if (!vertex_on_facet(ring, fids[0]) ||
                    !vertex_on_facet(ring, fids[1]) ||
                    !vertex_on_facet(ring, fids[2])) continue;
                sort3(&fids[0], &fids[1], &fids[2]);
                if (hash_get(&seen, fids)) continue;
                int one = 1;
                if (hash_insert(&seen, fids, &one) != 1 ||
                    !dynarray_push(&sc->f_cover, fids)) { ok = 0; break; }
                for (int k = 0; k < 3; k++) {
                    int u = fids[k], v = fids[(k+1)%3];
                    int key[2] = { u < v ? u : v, u < v ? v : u };
                    int *cnt = (int *)hash_get_or_create(&toggle, key);
                    if (!cnt) { ok = 0; break; }
                    (*cnt)++;
                }
            }
        }
    }

    if (ok) {
        bool good = sc->f_cover.N >= 1;
        /* every boundary sub-segment covered an odd number of times ... */
        for (unsigned i = 0; i < ring->N && good; i++) {
            int a; dynarray_get_value(ring, i, &a);
            int b; dynarray_get_value(ring, (i+1)%ring->N, &b);
            int key[2] = { a < b ? a : b, a < b ? b : a };
            int *cnt = (int *)hash_get(&toggle, key);
            if (!cnt || (*cnt % 2) == 0) good = false;
        }
        /* ... and every odd-count edge is a boundary sub-segment. */
        for (size_t b = 0; b < toggle.nbuckets && good; b++)
            for (s_hash_entry *e = toggle.buckets[b]; e && good; e = e->next) {
                int cnt = *(int *)entry_value(&toggle, e);
                if (cnt % 2 == 0) continue;
                const int *k = (const int *)entry_key(e);
                if (!ring_adjacent(ring, k[0], k[1])) good = false;
            }
        *conforms = good;
    }

    hash_free(&seen); hash_free(&toggle);
    return ok;
}

/* Collect the tets improperly intersecting constraint triangle (va,vb,vc).
 * Seeds: blockers among the tets incident to f's corners.  Growth: neighbors
 * that block.  The blocked part of f's region is tiled by blockers, so the
 * set is face-connected across f's region and reachable from the corners.
 * Returns 1 on success, 0 on allocation failure. */
static int find_region_R(s_scplx *dt,
                          int va, int vb, int vc,
                          const s_dynarray *ring,
                          s_dynarray *in_R,
                          s_cdt_scratch *sc)
{
    dt->mark_stamp++;
    int stamp = dt->mark_stamp;

    /* sc->stack doubles as the result vector (iterated by index). */
    dynarray_clear(&sc->stack);

    /* Seed from the star of EVERY facet-boundary vertex, not just the corners:
     * a blocker (or an on-facet tet) may touch only an edge Steiner. */
    for (unsigned e = 0; e < ring->N; e++) {
        int p; dynarray_get_value(ring, e, &p);
        if (!dt->point2tet[p]) continue;
        s_ncell *start = dt->point2tet[p];
        int p_lid = ncell_local_id(start, p);
        if (p_lid < 0) continue;
        int comp[3]; for (int i = 0, k = 0; i < 4; i++) if (i != p_lid) comp[k++] = i;

        dynarray_clear(&sc->ring);
        ncells_incident_face(dt, start, 0, comp, &sc->ring);
        for (unsigned i = 0; i < sc->ring.N; i++) {
            s_ncell *nc; dynarray_get_value(&sc->ring, i, &nc);
            if (nc->mark_token == stamp) continue;
            if (!tet_blocks_face(dt->pred_reg, va, vb, vc, nc)) continue;
            nc->mark_token = stamp;
            if (!dynarray_push(&sc->stack, &nc)) return 0;
        }
    }

    /* Fallback for a blocked region not touching any facet vertex. */
    if (sc->stack.N == 0) {
        for (s_ncell *nc = dt->head; nc; nc = nc->next) {
            if (tet_blocks_face(dt->pred_reg, va, vb, vc, nc)) {
                nc->mark_token = stamp;
                if (!dynarray_push(&sc->stack, &nc)) return 0;
                break;
            }
        }
    }

    for (unsigned k = 0; k < sc->stack.N; k++) {
        s_ncell *cur; dynarray_get_value(&sc->stack, k, &cur);
        for (int fi = 0; fi < 4; fi++) {
            s_ncell *nb = cur->opposite[fi];
            if (!nb || nb->mark_token == stamp) continue;
            if (!tet_blocks_face(dt->pred_reg, va, vb, vc, nb)) continue;
            nb->mark_token = stamp;
            if (!dynarray_push(&sc->stack, &nb)) return 0;
        }
    }

    for (unsigned k = 0; k < sc->stack.N; k++) {
        s_ncell *nc; dynarray_get_value(&sc->stack, k, &nc);
        if (!dynarray_push(in_R, &nc)) return 0;
    }
    return 1;
}


/* Split Tf by the facet plane, producing two half-cavities C1 (above) and C2
 * (below).  va_dt/vb_dt/vc_dt are the facet's corner DT indices (they define
 * the plane and the region; the facet's own triangulation is NOT represented
 * here -- the middle wall emerges from the fills, see gw_half_cavity).
 * C1->tets: Tf tets with >=1 vertex strictly above.
 * C2->tets: Tf tets with >=1 vertex strictly below.
 * C1->verts: DT indices of vertices on or above the plane.
 * C2->verts: DT indices of vertices on or below the plane.
 * C1->boundary / C2->boundary: sorted int[3] face triples of dCi (walls only,
 * no separating-surface entry). */
static int build_half_cavities(s_scplx *dt,
                                int va_dt, int vb_dt, int vc_dt,
                                const s_dynarray *ring,
                                s_half_cavity *C1, s_half_cavity *C2,
                                s_cdt_scratch *sc)
{
    dynarray_clear(&sc->in_R);

    if (!find_region_R(dt, va_dt, vb_dt, vc_dt, ring, &sc->in_R, sc))
        return 0;


    C1->tets     = dynarray_initialize(sizeof(s_ncell *), 32);
    C1->verts    = dynarray_initialize(sizeof(int), 32);
    C1->boundary = dynarray_initialize(sizeof(int[4]), 32);
    C2->tets     = dynarray_initialize(sizeof(s_ncell *), 32);
    C2->verts    = dynarray_initialize(sizeof(int), 32);
    C2->boundary = dynarray_initialize(sizeof(int[4]), 32);
    if (!C1->tets.items || !C1->verts.items || !C1->boundary.items ||
        !C2->tets.items || !C2->verts.items || !C2->boundary.items) {
        return 0;
    }

    size_t cap = sc->in_R.N * 2 + 1;
    int dummy = 1;
    s_hash_table in_R_set;
    if (!hash_init(&in_R_set, sizeof(s_ncell *), sizeof(int), cap, sc->in_R.N,
                   ncell_ptr_hash, ncell_ptr_eq, NULL)) return 0;
    for (unsigned i = 0; i < sc->in_R.N; i++) {
        s_ncell *nc; dynarray_get_value(&sc->in_R, i, &nc);
        hash_insert(&in_R_set, &nc, &dummy);
    }

    s_hash_table v1_set, v2_set;
    if (!hash_init(&v1_set, sizeof(int), sizeof(int),
                   sc->in_R.N * 8 + 1, sc->in_R.N * 4, int_hash, int_eq, NULL)) {
        hash_free(&in_R_set); return 0;
    }
    if (!hash_init(&v2_set, sizeof(int), sizeof(int),
                   sc->in_R.N * 8 + 1, sc->in_R.N * 4, int_hash, int_eq, NULL)) {
        hash_free(&v1_set); hash_free(&in_R_set); return 0;
    }

    /* Split R into half-cavities and collect per-side vertices in one pass. */
    for (unsigned i = 0; i < sc->in_R.N; i++) {
        s_ncell *nc; dynarray_get_value(&sc->in_R, i, &nc);
        bool above = false, below = false;
        for (int j = 0; j < 4; j++) {
            int o = itest_orient3d(dt->pred_reg, va_dt, vb_dt, vc_dt, nc->vertex_id[j]);
            if (o > 0) above = true;
            if (o < 0) below = true;
        }
        if (above) dynarray_push(&C1->tets, &nc);
        if (below) dynarray_push(&C2->tets, &nc);

        for (int j = 0; j < 4; j++) {
            int v = nc->vertex_id[j];
            int o = itest_orient3d(dt->pred_reg, va_dt, vb_dt, vc_dt, v);
            if (o >= 0 && !hash_get(&v1_set, &v)) {
                hash_insert(&v1_set, &v, &dummy);
                dynarray_push(&C1->verts, &v);
            }
            if (o <= 0 && !hash_get(&v2_set, &v)) {
                hash_insert(&v2_set, &v, &dummy);
                dynarray_push(&C2->verts, &v);
            }
        }
    }
    hash_free(&v1_set); hash_free(&v2_set);

    for (unsigned i = 0; i < sc->in_R.N; i++) {
        s_ncell *nc; dynarray_get_value(&sc->in_R, i, &nc);
        for (int fi = 0; fi < 4; fi++) {
            s_ncell *nb = nc->opposite[fi];
            if (nb && hash_get(&in_R_set, &nb)) continue; /* internal to R */

            int fids[3]; FACE_IDS(nc, fi, fids);
            sort3(&fids[0], &fids[1], &fids[2]);
            /* NOTE: constrained faces are NOT skipped here.  A previously
             * recovered face adjacent to the cavity is still a wall of the
             * cavity; dropping it leaves the boundary open and gift-wrapping
             * can never close it (facet recovery aborts). */

            int o0 = itest_orient3d(dt->pred_reg, va_dt, vb_dt, vc_dt, fids[0]);
            int o1 = itest_orient3d(dt->pred_reg, va_dt, vb_dt, vc_dt, fids[1]);
            int o2 = itest_orient3d(dt->pred_reg, va_dt, vb_dt, vc_dt, fids[2]);
            int fids4[4] = {fids[0], fids[1], fids[2], nc->vertex_id[fi]};

            bool all_ge0 = (o0 >= 0 && o1 >= 0 && o2 >= 0);
            bool all_le0 = (o0 <= 0 && o1 <= 0 && o2 <= 0);

            if (all_ge0 && all_le0) {
                /* Plane face: route to one half only based on interior vertex side. */
                int oi = itest_orient3d(dt->pred_reg, va_dt, vb_dt, vc_dt, nc->vertex_id[fi]);
                if      (oi > 0) { if (!dynarray_push(&C1->boundary, fids4)) goto err; }
                else if (oi < 0) { if (!dynarray_push(&C2->boundary, fids4)) goto err; }
                /* oi == 0: all 4 verts coplanar -- degenerate, skip. */
            } else {
                if (all_ge0) if (!dynarray_push(&C1->boundary, fids4)) goto err;
                if (all_le0) if (!dynarray_push(&C2->boundary, fids4)) goto err;
            }
        }
    }

    /* NOTE: no separating-surface entry is pushed.  The middle wall is NOT
     * prescribed -- it EMERGES from the fills (each half local DT induces the
     * 2D Delaunay triangulation of the shared on-plane vertices; the gift-wrap
     * builds it via the comm mechanism).  Prescribing a wall triangulation here
     * would force pointless or unachievable surgery whenever the DT prefers
     * different diagonals; membership (facet_conforming) verifies the result. */
    hash_free(&in_R_set);
    return 1;

err:
    hash_free(&in_R_set);
    return 0;
}

/* -----------------------------------------------------------------------
 * Cavity expansion (paper Sec 3.4)
 * ----------------------------------------------------------------------- */

/* Adjacency info for a pre-removal boundary face -> external global neighbor. */
typedef struct { s_ncell *nb; int opp_lid; } s_face_adj_entry;
/* Used during inner adjacency pairing of new tets. */
typedef struct { s_ncell *nc; int fi;     } s_face_nc_entry;
/* Toggle hash value: count (odd=active) + void_sign (precomputed orient3d side of the cavity). */
typedef struct { int count; int void_sign; } s_bnd_face_val;

/* Rebuild C->boundary by face-count of all C->tets (count==1 -> boundary).
 * Only faces on this half's side of the constraint plane are kept (side=+1
 * keeps all-o>=0 faces, side=-1 all-o<=0; plane faces are routed by the
 * interior vertex), mirroring build_half_cavities: the wrong-side faces of
 * straddling tets belong to the OTHER half-cavity.
 * Like build_half_cavities, no separating-surface entry is appended. */
static int rebuild_half_boundary(s_implicit_pred_reg *reg, s_half_cavity *C,
                                  int va_dt, int vb_dt, int vc_dt, int side)
{
    typedef struct { int count; int interior_v; } s_cnt_val;
    s_hash_table cnt;
    if (!hash_init(&cnt, sizeof(int[3]), sizeof(s_cnt_val),
                   C->tets.N * 8 + 1, C->tets.N * 4,
                   face_triple_hash, face_triple_eq, NULL)) return 0;

    for (unsigned i = 0; i < C->tets.N; i++) {
        s_ncell *nc; dynarray_get_value(&C->tets, i, &nc);
        for (int fi = 0; fi < 4; fi++) {
            int fids[3]; FACE_IDS(nc, fi, fids);
            sort3(&fids[0], &fids[1], &fids[2]);
            s_cnt_val *p = (s_cnt_val *)hash_get_or_create(&cnt, fids);
            if (!p) { hash_free(&cnt); return 0; }
            if (p->count == 0) p->interior_v = nc->vertex_id[fi];
            p->count++;
        }
    }

    dynarray_free(&C->boundary);
    C->boundary = dynarray_initialize(sizeof(int[4]), 32);
    if (!C->boundary.items) { hash_free(&cnt); return 0; }

    for (size_t b = 0; b < cnt.nbuckets; b++) {
        for (s_hash_entry *e = cnt.buckets[b]; e; e = e->next) {
            s_cnt_val *val = (s_cnt_val *)entry_value(&cnt, e);
            if (val->count == 1) {
                const int *key3 = (const int *)entry_key(e);
                int o0 = itest_orient3d(reg, va_dt, vb_dt, vc_dt, key3[0]);
                int o1 = itest_orient3d(reg, va_dt, vb_dt, vc_dt, key3[1]);
                int o2 = itest_orient3d(reg, va_dt, vb_dt, vc_dt, key3[2]);
                bool keep;
                if (o0 == 0 && o1 == 0 && o2 == 0) {
                    /* Plane face: belongs to the half its interior vertex is on. */
                    keep = (itest_orient3d(reg, va_dt, vb_dt, vc_dt, val->interior_v) == side);
                } else if (side > 0) {
                    keep = (o0 >= 0 && o1 >= 0 && o2 >= 0);
                } else {
                    keep = (o0 <= 0 && o1 <= 0 && o2 <= 0);
                }
                if (!keep) continue;
                int fids4[4] = {key3[0], key3[1], key3[2], val->interior_v};
                if (!dynarray_push(&C->boundary, fids4)) {
                    hash_free(&cnt); return 0;
                }
            }
        }
    }
    hash_free(&cnt);

    return 1;
}

/* Try to expand half-cavity C until every face in dC appears in the local DT
 * of Vi, or fail if a wrong-side vertex is encountered.
 * side: +1 = C1 (above), -1 = C2 (below).
 * On success writes *ldt_out (caller must free_complex), *l2g_out (caller must
 * free), *n_out = vertex count of the expanded local DT (real vertices = [4 .. 4+n-1]).
 * On failure returns 0; output pointers are untouched. */
static int try_cavity_expansion(s_scplx *dt,
                                 s_half_cavity *C,
                                 int va_dt, int vb_dt, int vc_dt,
                                 int side,
                                 s_hash_table *constrained,
                                 s_scplx *ldt_out,
                                 int **l2g_out,
                                 int *n_out,
                                 s_cdt_scratch *sc)
{
    int n = (int)C->verts.N;
    int *l2g = malloc((size_t)n * sizeof(int));
    if (!l2g) return 0;

    s_hash_table g2l;
    if (!hash_init(&g2l, sizeof(int), sizeof(int), (size_t)(n*4+1), 0,
                   int_hash, int_eq, NULL)) {
        free(l2g); return 0;
    }
    /* The local vertex order MUST be the restriction of the global order
     * (paper Sec 4.4): exact cospherical ties are broken symbolically by
     * INDEX ORDER (itest_perturbed_insphere), and both half-cavities share
     * their on-plane vertices.  If each half enumerates them in its own
     * arbitrary cavity-scan order, ties break differently and the two local
     * DTs induce DIFFERENT middle walls (measured on sliver facets, whose
     * matched shell radii make cocircular in-plane sets common).  Sorting
     * l2g ascending makes the tie-breaking identical in both halves. */
    for (int i = 0; i < n; i++) {
        int g = -1; dynarray_get_value(&C->verts, i, &g);
        l2g[i] = g;
    }
    qsort(l2g, (size_t)n, sizeof(int), int_cmp_asc);
    for (int i = 0; i < n; i++)
        hash_insert(&g2l, &l2g[i], &i);

    /* Track the growing set of C-tets to identify external neighbors. */
    s_hash_table removal_set;
    if (!hash_init(&removal_set, sizeof(s_ncell *), sizeof(int),
                   C->tets.N * 4 + 1, 0, ncell_ptr_hash, ncell_ptr_eq, NULL)) {
        hash_free(&g2l); free(l2g); return 0;
    }
    int dummy = 1;
    for (unsigned i = 0; i < C->tets.N; i++) {
        s_ncell *nc; dynarray_get_value(&C->tets, i, &nc);
        hash_insert(&removal_set, &nc, &dummy);
    }

    s_scplx ldt = {0};
    int ret = 0;
    int n_iter = 0;

    for (;;) {
        /* Build local DT of the current Vi. */
        if (ldt.head) { free_complex(&ldt); ldt = (s_scplx){0}; }

        s_point *lpts_arr = malloc((size_t)n * sizeof(s_point));
        if (!lpts_arr) goto done;
        for (int i = 0; i < n; i++) lpts_arr[i] = dt->points.p[l2g[i]];

        s_points lpts = { .N = n, .p = lpts_arr };
        /* Sentinels ~1e6x beyond the cavity bbox: a near-degenerate slab
         * cavity (thickness h, extent L) has sliver circumspheres of radius
         * ~L^2/h; bbox-scale sentinels fall INSIDE those spheres and the
         * local Delaunay complex then legitimately contains no real tets at
         * all (the flat-slab failure below).  Far sentinels behave like
         * points at infinity for every realistic h.  Exactness is unaffected
         * (sentinel coordinates are explicit registry points). */
        s_point bb_lo = lpts_arr[0], bb_hi = lpts_arr[0];
        for (int i = 1; i < n; i++) {
            s_point q = lpts_arr[i];
            if (q.x < bb_lo.x) bb_lo.x = q.x;
            if (q.x > bb_hi.x) bb_hi.x = q.x;
            if (q.y < bb_lo.y) bb_lo.y = q.y;
            if (q.y > bb_hi.y) bb_hi.y = q.y;
            if (q.z < bb_lo.z) bb_lo.z = q.z;
            if (q.z > bb_hi.z) bb_hi.z = q.z;
        }
        {
            const double inflate = 1e6;
            double cx = 0.5 * (bb_lo.x + bb_hi.x), sx = 0.5 * (bb_hi.x - bb_lo.x);
            double cy = 0.5 * (bb_lo.y + bb_hi.y), sy = 0.5 * (bb_hi.y - bb_lo.y);
            double cz = 0.5 * (bb_lo.z + bb_hi.z), sz = 0.5 * (bb_hi.z - bb_lo.z);
            /* a flat axis (coplanar cavity) still gets a box of non-zero thickness */
            double smin = GEOM_EPS_REL * fmax(sx, fmax(sy, sz));
            sx = fmax(sx, smin); sy = fmax(sy, smin); sz = fmax(sz, smin);
            bb_lo = (s_point){ .x = cx - inflate * sx, .y = cy - inflate * sy, .z = cz - inflate * sz };
            bb_hi = (s_point){ .x = cx + inflate * sx, .y = cy + inflate * sy, .z = cz + inflate * sz };
        }
        /* Match the global DT's geometry: an exact global DT gets an exact local
         * cavity DT sharing the same registry (l2g maps local real ids -> global;
         * sentinels use scratch slots past the global point count).
         * TOL_dup is 0 HERE, unlike the input build: every cavity vertex is a
         * distinct vertex of the existing exact complex, and the duplicate
         * filter would SILENTLY DROP vertices that sit closer than TOL to each
         * other -- on near-degenerate sliver facets the strictly-off-plane
         * vertices are exactly such (1e-16 off-plane, laterally sub-TOL near an
         * acute hub), and dropping them flattens the local DT to zero real tets
         * (measured on fail_0058 fi=82: 73 cavity tets, every one with an
         * above-vertex, local DT empty). */
        s_dt_builder lb = dt->exact_ids
            ? dt_builder_begin_exact(&lpts, 0.0, &bb_lo, &bb_hi, dt->pred_reg, l2g,
                                     dt->points.N, false)
            : dt_builder_begin(&lpts, NULL, 0.0, &bb_lo, &bb_hi, NULL, NULL, false);
        free(lpts_arr);
        if (!lb._stack) { goto done; }
        ldt = dt_builder_end(&lb, true, NULL, NULL, 0);
        if (!ldt.head) { goto done; }

        /* Degenerate local DT: an ultra-flat vertex set (near-coplanar slab,
         * thickness ~1e-15) has sliver circumspheres of radius ~L^2/thickness
         * that SWALLOW the finite big-tetra corners, so its Delaunay complex
         * legitimately contains no real tet at all -- every tet touches a
         * sentinel.  The local-DT method cannot fill such a cavity, and the
         * wall checks below would fake success through ghost-tet faces.
         * Fail cleanly; the caller falls back to gift-wrapping, which works on
         * the global complex and has no sentinel exposure. */
        {
            bool any_real = false;
            for (const s_ncell *nc = ldt.head; nc && !any_real; nc = nc->next) {
                bool sent = false;
                for (int j = 0; j < 4; j++)
                    if (nc->vertex_id[j] < 4) { sent = true; break; }
                if (!sent) any_real = true;
            }
            if (!any_real) {
                goto done;
            }
        }

        /* Check every boundary (wall) face.  Nothing is demanded of the
         * facet itself: the local DT of this half's vertices induces SOME
         * in-plane triangulation of the cross-section (the 2D Delaunay of the
         * on-plane vertices), and any tiling is acceptable -- the caller
         * verifies agreement between the halves (middle_walls_agree) and
         * conformity afterwards (facet_conforming). */
        int expand_face[3] = {-1, -1, -1};
        bool missing_constrained = false;
        for (unsigned bi = 0; bi < C->boundary.N; bi++) {
            int *f = (int *)dynarray_get_ptr(&C->boundary, bi);
            int *pi0 = (int *)hash_get(&g2l, &f[0]);
            int *pi1 = (int *)hash_get(&g2l, &f[1]);
            int *pi2 = (int *)hash_get(&g2l, &f[2]);
            if (!pi0 || !pi1 || !pi2) {
                goto done;
            }
            if (face_in_dt(&ldt, *pi0+4, *pi1+4, *pi2+4, sc)) continue;
            /* A previously recovered constrained wall face may not be expanded
             * across; try the other missing faces first and fail (-> gift-
             * wrapping) if they never conform. */
            if (is_constrained_face(constrained, f[0], f[1], f[2])) {
                missing_constrained = true;
                continue;
            }
            expand_face[0] = f[0]; expand_face[1] = f[1]; expand_face[2] = f[2];
            break;
        }

        if (expand_face[0] < 0) {
            if (missing_constrained) {
                goto done;
            }
            *ldt_out = ldt; ldt = (s_scplx){0};
            *l2g_out = l2g; l2g = NULL;
            *n_out   = n;
            ret = 1;
            goto done;
        }

        /* Find which C-tet has expand_face with an external opposite. */
        s_ncell *expand_nb = NULL;
        for (unsigned ti = 0; ti < C->tets.N && !expand_nb; ti++) {
            s_ncell *nc; dynarray_get_value(&C->tets, ti, &nc);
            for (int fi = 0; fi < 4; fi++) {
                int fids[3]; FACE_IDS(nc, fi, fids);
                sort3(&fids[0], &fids[1], &fids[2]);
                if (fids[0]!=expand_face[0] || fids[1]!=expand_face[1] || fids[2]!=expand_face[2])
                    continue;
                s_ncell *nb = nc->opposite[fi];
                if (nb && !hash_get(&removal_set, &nb)) { expand_nb = nb; break; }
            }
        }
        if (!expand_nb) {
            goto done;
        }

        /* New vertex: 4th vertex of expand_nb not in expand_face. */
        int new_v = -1;
        for (int j = 0; j < 4; j++) {
            int v = expand_nb->vertex_id[j];
            if (v!=expand_face[0] && v!=expand_face[1] && v!=expand_face[2]) { new_v=v; break; }
        }
        if (new_v < 0) goto done;

        /* Side check: new vertex must not be on the wrong side of the plane. */
        int o = itest_orient3d(dt->pred_reg, va_dt, vb_dt, vc_dt, new_v);
        if (o != 0 && o != side) {
            goto done;
        }
        if (++n_iter > 2000) {
            goto done;
        }

        /* Grow Vi and the C-tet set.  Insert IN SORTED POSITION and remap
         * g2l: local order must stay the restriction of the global order
         * (see the tie-breaking note above). */
        if (!hash_get(&g2l, &new_v)) {
            int *nl2g = realloc(l2g, (size_t)(n+1) * sizeof(int));
            if (!nl2g) goto done;
            l2g = nl2g;
            int pos = n;
            while (pos > 0 && l2g[pos-1] > new_v) { l2g[pos] = l2g[pos-1]; pos--; }
            l2g[pos] = new_v;
            n++;
            hash_free(&g2l);
            if (!hash_init(&g2l, sizeof(int), sizeof(int), (size_t)(n*4+1), 0,
                           int_hash, int_eq, NULL)) goto done;
            for (int i = 0; i < n; i++)
                hash_insert(&g2l, &l2g[i], &i);
            if (!dynarray_push(&C->verts, &new_v)) goto done;
        }
        if (!dynarray_push(&C->tets, &expand_nb)) goto done;
        hash_insert(&removal_set, &expand_nb, &dummy);

        if (!rebuild_half_boundary(dt->pred_reg, C, va_dt, vb_dt, vc_dt, side)) goto done;
    }

done:
    if (ldt.head) free_complex(&ldt);
    hash_free(&g2l);
    hash_free(&removal_set);
    free(l2g);
    return ret;
}

/* Remove C1+C2 tets from dt, recording external adjacency in *adj_map (caller
 * must hash_free it on success).  Uses removal_set to avoid double-free of tets
 * that straddle both halves.  Returns 1 on success, 0 on allocation failure. */
static int remove_cavity_tets(s_scplx *dt,
                               s_half_cavity *C1, s_half_cavity *C2,
                               s_hash_table *adj_map)
{
    size_t total = C1->tets.N + C2->tets.N;
    int dummy = 1;

    s_hash_table removal_set;
    if (!hash_init(&removal_set, sizeof(s_ncell *), sizeof(int),
                   total*2+1, total, ncell_ptr_hash, ncell_ptr_eq, NULL)) return 0;
    for (int half = 0; half < 2; half++) {
        s_half_cavity *C = half ? C2 : C1;
        for (unsigned i = 0; i < C->tets.N; i++) {
            s_ncell *nc; dynarray_get_value(&C->tets, i, &nc);
            hash_insert(&removal_set, &nc, &dummy);
        }
    }

    if (!hash_init(adj_map, sizeof(int[3]), sizeof(s_face_adj_entry),
                   (C1->boundary.N + C2->boundary.N)*2+1, 0,
                   face_triple_hash, face_triple_eq, NULL)) {
        hash_free(&removal_set); return 0;
    }
    for (int half = 0; half < 2; half++) {
        s_half_cavity *C = half ? C2 : C1;
        for (unsigned ti = 0; ti < C->tets.N; ti++) {
            s_ncell *nc; dynarray_get_value(&C->tets, ti, &nc);
            for (int fi = 0; fi < 4; fi++) {
                s_ncell *nb = nc->opposite[fi];
                if (!nb || hash_get(&removal_set, &nb)) continue;
                int fids[3]; FACE_IDS(nc, fi, fids);
                sort3(&fids[0], &fids[1], &fids[2]);
                if (hash_get(adj_map, fids)) continue;
                int opp_lid = -1;
                for (int k2 = 0; k2 < 4; k2++)
                    if (nb->opposite[k2] == nc) { opp_lid = k2; break; }
                if (opp_lid < 0) continue;
                s_face_adj_entry fadj = {nb, opp_lid};
                hash_insert(adj_map, fids, &fadj);
            }
        }
    }

    for (int half = 0; half < 2; half++) {
        s_half_cavity *C = half ? C2 : C1;
        for (unsigned i = 0; i < C->tets.N; i++) {
            s_ncell *nc; dynarray_get_value(&C->tets, i, &nc);
            for (int fi = 0; fi < 4; fi++) {
                s_ncell *nb = nc->opposite[fi];
                if (!nb || hash_get(&removal_set, &nb)) continue;
                for (int k = 0; k < 4; k++)
                    if (nb->opposite[k] == nc) { nb->opposite[k] = NULL; break; }
            }
            for (int j = 0; j < 4; j++) {
                int v = nc->vertex_id[j];
                if (dt->point2tet[v] != nc) continue;
                s_ncell *rep = NULL;
                for (int fi = 0; fi < 4 && !rep; fi++) {
                    if (fi == j) continue;
                    s_ncell *nb = nc->opposite[fi];
                    if (nb && !hash_get(&removal_set, &nb)) rep = nb;
                }
                dt->point2tet[v] = rep;
            }
        }
    }
    /* Use removal_set to avoid double-free of tets straddling both halves. */
    for (size_t rb = 0; rb < removal_set.nbuckets; rb++) {
        for (s_hash_entry *e = removal_set.buckets[rb]; e; e = e->next) {
            s_ncell *nc; memcpy(&nc, entry_key(e), sizeof(s_ncell *));
            if (nc->prev) nc->prev->next = nc->next; else dt->head = nc->next;
            if (nc->next) nc->next->prev = nc->prev;
            dt->N_ncells--;
            free_ncell(dt, nc);
        }
    }
    hash_free(&removal_set);
    return 1;
}

/* Wire opposite pointers for new_tets: inner pairing first, then external via
 * adj_map.  Finishes with a safety pass that restores any still-null point2tet
 * entries (covers ghost tets pulled in by expansion).
 * Returns 1 on success, 0 on allocation failure. */
static int link_new_tets(s_scplx *dt, s_dynarray *new_tets, s_hash_table *adj_map)
{
    s_hash_table face_nc_map;
    if (!hash_init(&face_nc_map, sizeof(int[3]), sizeof(s_face_nc_entry),
                   new_tets->N * 8 + 1, 0, face_triple_hash, face_triple_eq, NULL))
        return 0;

    for (unsigned ti = 0; ti < new_tets->N; ti++) {
        s_ncell *nc; dynarray_get_value(new_tets, ti, &nc);
        for (int fi = 0; fi < 4; fi++) {
            int fids[3]; FACE_IDS(nc, fi, fids);
            sort3(&fids[0], &fids[1], &fids[2]);
            s_face_nc_entry *ex = (s_face_nc_entry *)hash_get(&face_nc_map, fids);
            if (ex) {
                ex->nc->opposite[ex->fi] = nc;
                nc->opposite[fi]         = ex->nc;
            } else {
                s_face_nc_entry entry = {nc, fi};
                hash_insert(&face_nc_map, fids, &entry);
            }
        }
    }
    for (unsigned ti = 0; ti < new_tets->N; ti++) {
        s_ncell *nc; dynarray_get_value(new_tets, ti, &nc);
        for (int fi = 0; fi < 4; fi++) {
            if (nc->opposite[fi]) continue;
            int fids[3]; FACE_IDS(nc, fi, fids);
            sort3(&fids[0], &fids[1], &fids[2]);
            s_face_adj_entry *fadj = (s_face_adj_entry *)hash_get(adj_map, fids);
            if (fadj) {
                nc->opposite[fi]                  = fadj->nb;
                fadj->nb->opposite[fadj->opp_lid] = nc;
            }
        }
    }
    hash_free(&face_nc_map);


    for (s_ncell *nc = dt->head; nc; nc = nc->next)
        for (int j = 0; j < 4; j++)
            if (!dt->point2tet[nc->vertex_id[j]]) dt->point2tet[nc->vertex_id[j]] = nc;

    return 1;
}

/* Commit both half-cavities: remove old Tf tets, insert local-DT tets, fix adjacency.
 * On failure, the DT is inconsistent; the caller must abort. */
/* Classify which tets of a half-cavity's local DT lie INSIDE the cavity.
 * The local DT covers conv(Vi), which for a non-convex cavity is strictly
 * larger: it contains hull-filler tets beyond the cavity walls.  Committing
 * those overlaps retained global tets (the reference prunes them explicitly,
 * Fig. 3: only the "used" tets fill the cavity; measured here as 33 phantom
 * in-plane faces on a sliver facet, wrecking wall agreement and the mixed
 * wrap).  Inside = reachable from a wall face's interior side without
 * crossing any cavity-boundary face.  C->boundary triples are all faces of
 * the local DT (expansion guarantees it), so the flood is well defined; the
 * plane needs no explicit wall (this half has no vertices beyond it).
 * The far corners of the local DT are finite: a real tet whose circumsphere holds
 * one is missing, and the fill has a hole there. It shows as a wall with no tet
 * of the fill, or a tet outside the fill across a face off the plane (va vb vc).
 * Pushes s_ncell* of ldt tets into out (cleared first).  Returns 1 on
 * success, 0 on failure (no seed / hole / allocation). */
static int ldt_cavity_tets(s_scplx *ldt, const int *l2g,
                           const s_half_cavity *C, int va, int vb, int vc,
                           s_dynarray *out)
{
    dynarray_clear(out);

    s_hash_table bnd;
    if (!hash_init(&bnd, sizeof(int[3]), sizeof(int),
                   C->boundary.N * 4 + 1, C->boundary.N,
                   face_triple_hash, face_triple_eq, NULL)) return 0;
    for (unsigned i = 0; i < C->boundary.N; i++) {
        const int *f = (const int *)dynarray_get_ptr_c(&C->boundary, i);
        int key[3] = { f[0], f[1], f[2] };   /* already sorted, global ids */
        int iv = f[3];
        hash_insert(&bnd, key, &iv);
    }

    /* Seeds: EVERY ldt tet incident to a wall face on the wall's interior
     * side.  The cavity's intersection with this half-space can be
     * DISCONNECTED (e.g. a blocker fan whose above-plane part is a pocket
     * bounded by walls + the plane, disjoint from the rest of the cavity);
     * a single seed then fills only its own component and the commit leaves
     * a geometric hole (observed on hang_0005 fi=1040).  Every component is
     * bounded by at least one wall (a 3D region cannot be bounded by the
     * plane alone), and any local tet seated on a wall's interior side lies
     * inside the cavity, so seeding from all walls reaches all components. */
    ldt->mark_stamp++;
    const int stamp = ldt->mark_stamp;
    int nseeds = 0;
    for (s_ncell *nc = ldt->head; nc; nc = nc->next) {
        if (nc->mark_token == stamp) continue;
        bool sent = false;
        for (int j = 0; j < 4; j++) if (nc->vertex_id[j] < 4) { sent = true; break; }
        if (sent) continue;
        for (int fi = 0; fi < 4; fi++) {
            int fids[3]; FACE_IDS(nc, fi, fids);
            int g[3] = { l2g[fids[0]-4], l2g[fids[1]-4], l2g[fids[2]-4] };
            sort3(&g[0], &g[1], &g[2]);
            int *iv = (int *)hash_get(&bnd, g);
            if (!iv) continue;
            int s_int = itest_orient3d(ldt->pred_reg, g[0], g[1], g[2], *iv);
            if (s_int == 0) continue;             /* degenerate wall: try others */
            int w = l2g[nc->vertex_id[fi] - 4];
            if (itest_orient3d(ldt->pred_reg, g[0], g[1], g[2], w) == s_int) {
                nc->mark_token = stamp;
                if (!dynarray_push(out, &nc)) { hash_free(&bnd); return 0; }
                nseeds++;
                break;
            }
        }
    }
    if (nseeds == 0) { hash_free(&bnd); return 0; }
    for (unsigned k = 0; k < out->N; k++) {
        s_ncell *cur; dynarray_get_value(out, k, &cur);
        for (int fi = 0; fi < 4; fi++) {
            int fids[3]; FACE_IDS(cur, fi, fids);
            if (fids[0] < 4 || fids[1] < 4 || fids[2] < 4) continue;
            int g[3] = { l2g[fids[0]-4], l2g[fids[1]-4], l2g[fids[2]-4] };
            sort3(&g[0], &g[1], &g[2]);
            int *iv = (int *)hash_get(&bnd, g);
            if (iv) { *iv = -1; continue; }       /* cavity wall: filled, do not cross */
            s_ncell *nb = cur->opposite[fi];
            if (!nb || nb->mark_token == stamp) continue;
            bool sent = false;
            for (int j = 0; j < 4; j++) if (nb->vertex_id[j] < 4) { sent = true; break; }
            if (sent) {                           /* ghost: outside the hull side */
                for (int j = 0; j < 3; j++)
                    if (itest_orient3d(ldt->pred_reg, va, vb, vc, g[j]) != 0) {
                        hash_free(&bnd); return 0;
                    }
                continue;
            }
            nb->mark_token = stamp;
            if (!dynarray_push(out, &nb)) { hash_free(&bnd); return 0; }
        }
    }
    for (unsigned i = 0; i < C->boundary.N; i++) {
        const int *f = (const int *)dynarray_get_ptr_c(&C->boundary, i);
        int key[3] = { f[0], f[1], f[2] };
        const int *iv = (const int *)hash_get(&bnd, key);
        if (!iv || *iv != -1) { hash_free(&bnd); return 0; }   /* wall with no tet */
    }
    hash_free(&bnd);
    return 1;
}

/* The two half local DTs triangulate the SAME on-plane vertex set from their
 * respective sides, so their induced in-plane (middle wall) faces normally
 * agree: each is the 2D Delaunay triangulation of those points.  They can
 * disagree when expansion added an on-plane vertex to one half only, or when an
 * exact cocircular tie breaks differently against different off-plane points.
 * Committing mismatched halves would leave cracks along the wall, so verify
 * agreement first and let the caller fall back to gift-wrapping when it fails.
 * Faces are compared as GLOBAL sorted triples of on-plane vertices. */
static int middle_walls_agree(s_implicit_pred_reg *reg,
                              const s_dynarray *fl1, const int *l2g1,
                              const s_dynarray *fl2, const int *l2g2,
                              const s_half_cavity *C1, const s_half_cavity *C2,
                              int va, int vb, int vc)
{
    s_hash_table set;
    if (!hash_init(&set, sizeof(int[3]), sizeof(int), 257, 0,
                   face_triple_hash, face_triple_eq, NULL)) return 0;

    /* Cavity WALL faces (either half) are excluded from the comparison: an
     * in-plane wall bounds the cavity against RETAINED tets, so it can appear
     * on one side only and is already conformed-to by construction (expansion
     * requires every wall in the local DT).  Only the EMERGENT faces -- the
     * true middle wall between the two removed halves -- must match. */
    s_hash_table walls;
    if (!hash_init(&walls, sizeof(int[3]), sizeof(int),
                   (C1->boundary.N + C2->boundary.N) * 4 + 1, 0,
                   face_triple_hash, face_triple_eq, NULL)) {
        hash_free(&set); return 0;
    }
    for (int half = 0; half < 2; half++) {
        const s_dynarray *bnd = half ? &C2->boundary : &C1->boundary;
        for (unsigned i = 0; i < bnd->N; i++) {
            const int *f = (const int *)dynarray_get_ptr_c(bnd, i);
            int one = 1;
            hash_insert(&walls, f, &one);     /* triples pre-sorted */
        }
    }

    int agree = 1;
    for (int half = 0; half < 2 && agree; half++) {
        const s_dynarray *fl  = half ? fl2 : fl1;
        const int        *l2g = half ? l2g2 : l2g1;
        for (unsigned ti = 0; ti < fl->N && agree; ti++) {
            const s_ncell *nc; dynarray_get_value(fl, ti, &nc);
            for (int fi = 0; fi < 4; fi++) {
                int fids[3]; FACE_IDS(nc, fi, fids);
                if (fids[0] < 4 || fids[1] < 4 || fids[2] < 4) continue; /* sentinel */
                int g[3] = { l2g[fids[0]-4], l2g[fids[1]-4], l2g[fids[2]-4] };
                if (itest_orient3d(reg, va, vb, vc, g[0]) != 0 ||
                    itest_orient3d(reg, va, vb, vc, g[1]) != 0 ||
                    itest_orient3d(reg, va, vb, vc, g[2]) != 0) continue;
                sort3(&g[0], &g[1], &g[2]);
                if (hash_get(&walls, g)) continue;   /* wall, not middle */
                int *v = (int *)hash_get_or_create(&set, g);
                if (!v) { agree = 0; break; }
                *v |= (1 << half);
            }
        }
    }
    if (agree) {
        for (size_t b = 0; b < set.nbuckets && agree; b++)
            for (s_hash_entry *e = set.buckets[b]; e && agree; e = e->next)
                if (*(int *)entry_value(&set, e) != 3) agree = 0;
    }
    hash_free(&walls);
    hash_free(&set);
    return agree;
}

static int commit_cavity_expansion(s_scplx *dt,
                                    s_half_cavity *C1, const s_dynarray *fl1, int *l2g1,
                                    s_half_cavity *C2, const s_dynarray *fl2, int *l2g2,
                                    s_cdt_scratch *sc)
{
    s_hash_table adj_map;
    if (!remove_cavity_tets(dt, C1, C2, &adj_map)) return 0;

    /* Insert the INSIDE tets of both local DTs (ldt_cavity_tets): the local
     * DT covers conv(Vi), and its hull-filler tets beyond the cavity walls
     * would overlap retained global tets. */
    dynarray_clear(&sc->new_tets);

    for (int half = 0; half < 2; half++) {
        const s_dynarray *fl  = half ? fl2 : fl1;
        int              *l2g = half ? l2g2 : l2g1;
        for (unsigned ti = 0; ti < fl->N; ti++) {
            s_ncell *lnc; dynarray_get_value(fl, ti, &lnc);

            s_ncell *nc = malloc_ncell(dt);
            if (!nc) { hash_free(&adj_map); return 0; }
            memset(nc, 0, sizeof(s_ncell));
            for (int j = 0; j < 4; j++) nc->vertex_id[j] = l2g[lnc->vertex_id[j] - 4];

            nc->next = dt->head; nc->prev = NULL;
            if (dt->head) dt->head->prev = nc;
            dt->head = nc;
            dt->N_ncells++;

            for (int j = 0; j < 4; j++)
                if (!dt->point2tet[nc->vertex_id[j]]) dt->point2tet[nc->vertex_id[j]] = nc;

            if (!dynarray_push(&sc->new_tets, &nc)) {
                hash_free(&adj_map); return 0;
            }
        }
    }

    if (!link_new_tets(dt, &sc->new_tets, &adj_map)) {
        hash_free(&adj_map); return 0;
    }
    hash_free(&adj_map);
    return 1;
}

/* -----------------------------------------------------------------------
 * Gift-wrapping fallback (paper Sec 4.4)
 * ----------------------------------------------------------------------- */

/* Exact segment-triangle intersection test covering all cases:
 * both endpoints coplanar, one endpoint coplanar, and non-coplanar.
 * Returns 1 if the interior of s1-s2 intersects the interior of <v0,v1,v2>
 * (including coplanar interior crossings). */
static int seg_tri_exact(s_implicit_pred_reg *reg, int s1, int s2, int v0, int v1, int v2)
{
    int o1 = itest_orient3d(reg, v0, v1, v2, s1);
    int o2 = itest_orient3d(reg, v0, v1, v2, s2);

    if (o1 == 0 && o2 == 0) {
        /* Both coplanar: check if either endpoint is inside the triangle,
         * or if the segment crosses any triangle edge. */
        if (itest_point_in_inner_tri(reg, s1, v0, v1, v2)) return 1;
        if (itest_point_in_inner_tri(reg, s2, v0, v1, v2)) return 1;
        if (itest_inner_segs_cross(reg, s1, s2, v0, v1))   return 1;
        if (itest_inner_segs_cross(reg, s1, s2, v1, v2))   return 1;
        if (itest_inner_segs_cross(reg, s1, s2, v2, v0))   return 1;
        return 0;
    }
    if (o1 == 0) return itest_point_in_inner_tri(reg, s1, v0, v1, v2);
    if (o2 == 0) return itest_point_in_inner_tri(reg, s2, v0, v1, v2);
    if (o1 == o2) return 0;
    return itest_inner_seg_crosses_inner_tri(reg, s1, s2, v0, v1, v2);
}

/* --- Visibility -----------------------------------------------------------
 *
 * v sees tet T = <t0,t1,t2,t3> iff some segment from v to a point of T crosses
 * no wall of the cavity (paper Sec 4.4; v is hidden only from ALL of T).  Seen
 * from v, T covers a convex region of the sphere of directions and every wall in
 * front of T shadows a triangle of it: v sees T iff the shadows do not cover T.
 * A wall is in front of all of T or of none of it (both are convex and their
 * interiors are disjoint).  The uncovered part is open, so if it is not empty it
 * contains a small sector at one of its corners, and only these can be corners:
 *   (a) a vertex of T;
 *   (b) a vertex of a shadow;
 *   (c) a proper crossing of two edges (of T's outline or of shadows).
 * Testing every sector at every candidate corner decides exactly.  A sector is
 * a symbolic direction, "start, then a bit towards d1, then a much smaller bit
 * towards d2", so each of its signs is the first nonzero of three. */

/* The 24 symbolic points of T: vertex, along an edge, along a face, inwards. */
static const int VIS_PERM4[24][4] = {
    {0,1,2,3}, {0,1,3,2}, {0,2,1,3}, {0,2,3,1}, {0,3,1,2}, {0,3,2,1},
    {1,0,2,3}, {1,0,3,2}, {1,2,0,3}, {1,2,3,0}, {1,3,0,2}, {1,3,2,0},
    {2,0,1,3}, {2,0,3,1}, {2,1,0,3}, {2,1,3,0}, {2,3,0,1}, {2,3,1,0},
    {3,0,1,2}, {3,0,2,1}, {3,1,0,2}, {3,1,2,0}, {3,2,0,1}, {3,2,1,0} };
static const int VIS_PERM3[6][3] = { {0,1,2}, {0,2,1}, {1,0,2}, {1,2,0}, {2,0,1}, {2,1,0} };
/* Face k of T, then the vertex opposite to it. */
static const int VIS_FACE[4][4] = { {1,2,3,0}, {0,2,3,1}, {0,1,3,2}, {0,1,2,3} };

/* Signs of a wall u against v and T. */
typedef struct {
    bool facing;         /* may shadow part of T */
    signed char hv;      /* orient3d(u0,u1,u2, v)                  */
    signed char h[4];    /* orient3d(u0,u1,u2, t_k)                */
    signed char e[3][4]; /* orient3d(u_j,u_j+1,t_k, v): is t_k's direction inside
                          * the shadow's edge j (sign hv) */
} s_vis_wall;

/* Triangle of directions: directed edges as (edge id, +-1), sign of its det. */
typedef struct { int v[3], e[3], flip[3], det; } s_vis_tri;

typedef struct {
    s_implicit_pred_reg *reg;
    int v;
    double *work;
    int *pt;  int np;        /* registry ids; 0..3 are T's vertices           */
    int (*ed)[2];  int ne;   /* pairs of indices into pt; 0..5 are T's edges  */
    signed char *side;       /* ne x np cache of vis_side; 2 = unknown        */
    signed char *cross;      /* per edge, cache of vis_cross_side             */
    int xi, xj, xsign;       /* current crossing, of edges xi and xj          */
} s_vis;

typedef struct { int d0, d1, d2, sgn2; } s_vis_dir;   /* d0 = -1: the crossing */

static int vis_orient(s_vis *q, int a, int b, int c, int d)
{
    *q->work += 1.0;
    return itest_orient3d(q->reg, a, b, c, d);
}

/* Index of point id in q->pt, added if new. */
static int vis_point(s_vis *q, int id)
{
    for (int i = 0; i < q->np; i++) if (q->pt[i] == id) return i;
    q->pt[q->np] = id;
    return q->np++;
}

/* Index of edge (a,b) in q->ed, added if new; *flip = -1 if stored as (b,a). */
static int vis_edge(s_vis *q, int a, int b, int *flip)
{
    for (int i = 0; i < q->ne; i++) {
        if (q->ed[i][0] == a && q->ed[i][1] == b) { *flip = +1; return i; }
        if (q->ed[i][0] == b && q->ed[i][1] == a) { *flip = -1; return i; }
    }
    q->ed[q->ne][0] = a; q->ed[q->ne][1] = b;
    *flip = +1;
    return q->ne++;
}

/* Side of plane (v, edge k) on which point p lies. */
static int vis_side(s_vis *q, int k, int p)
{
    int a = q->ed[k][0], b = q->ed[k][1];
    if (p == a || p == b) return 0;
    signed char *s = &q->side[(size_t)k * (size_t)q->np + (size_t)p];
    if (*s == 2) *s = (signed char)vis_orient(q, q->pt[a], q->pt[b], q->pt[p], q->v);
    return *s;
}

/* Side of plane (v, edge k) on which the current crossing lies.  The crossing
 * is between the endpoints of both its edges: the exact predicate is needed
 * only if plane k separates the endpoints of each. */
static int vis_cross_side(s_vis *q, int k)
{
    if (k == q->xi || k == q->xj) return 0;
    if (q->cross[k] != 2) return q->cross[k];
    const int *f = q->ed[q->xi], *e = q->ed[q->xj];
    int r, s0 = vis_side(q, k, e[0]), s1 = vis_side(q, k, e[1]);
    if (s0 * s1 >= 0) r = s0 ? s0 : s1;
    else {
        s0 = vis_side(q, k, f[0]); s1 = vis_side(q, k, f[1]);
        if (s0 * s1 >= 0) r = s0 ? s0 : s1;
        else {
            *q->work += 8.0;
            r = q->xsign * itest_normals_det(q->reg, q->v, q->pt[f[0]], q->pt[f[1]],
                                             q->pt[e[0]], q->pt[e[1]],
                                             q->pt[q->ed[k][0]], q->pt[q->ed[k][1]]);
        }
    }
    q->cross[k] = (signed char)r;
    return r;
}

/* Do the open arcs i, j cross?  Returns s != 0 such that the crossing is along
 * s * (n_i x n_j), n = normal of plane (v, edge); 0 if they do not cross. */
static int vis_arcs_cross(s_vis *q, int i, int j)
{
    const int *a = q->ed[i], *p = q->ed[j];
    if (a[0] == p[0] || a[0] == p[1] || a[1] == p[0] || a[1] == p[1]) return 0;
    int ip = vis_side(q, i, p[0]);
    if (ip == 0 || vis_side(q, i, p[1]) != -ip) return 0;
    if (vis_side(q, j, a[0]) != -ip || vis_side(q, j, a[1]) != ip) return 0;
    return -ip;
}

static int vis_dir_side(s_vis *q, int k, const s_vis_dir *d)
{
    int s = d->d0 < 0 ? vis_cross_side(q, k) : vis_side(q, k, d->d0);
    if (s == 0) s = vis_side(q, k, d->d1);
    if (s == 0) s = d->sgn2 * vis_side(q, k, d->d2);
    return s;
}

/* Is direction d strictly inside the triangle?  (Three equal signs would also
 * accept the opposite direction: they must be the triangle's own.) */
static bool vis_dir_in_tri(s_vis *q, const s_vis_tri *t, const s_vis_dir *d)
{
    for (int i = 0; i < 3; i++)
        if (t->flip[i] * vis_dir_side(q, t->e[i], d) != t->det) return false;
    return true;
}

/* Is direction d inside T and outside every shadow? */
static bool vis_dir_open(s_vis *q, const s_vis_tri *faces, int nf,
                         const s_vis_tri *shadows, int ns, const s_vis_dir *d)
{
    bool in = false;
    *q->work += 0.1 * (nf + ns);
    for (int i = 0; i < nf && !in; i++) in = vis_dir_in_tri(q, &faces[i], d);
    for (int i = 0; i < ns && in; i++) in = !vis_dir_in_tri(q, &shadows[i], d);
    return in;
}

static s_vis_tri vis_make_tri(s_vis *q, int a, int b, int c, int det)
{
    s_vis_tri t = { .v = { a, b, c }, .det = det };
    for (int k = 0; k < 3; k++) t.e[k] = vis_edge(q, t.v[k], t.v[(k+1)%3], &t.flip[k]);
    return t;
}

static int vis_sign_at(const signed char s[4], const int perm[4])
{
    for (int i = 0; i < 4; i++) if (s[perm[i]]) return s[perm[i]];
    return 0;
}

/* Does the symbolic point of T given by perm lie in the shadow of w? */
static bool vis_in_shadow(const s_vis_wall *w, const int perm[4])
{
    for (int j = 0; j < 3; j++) if (vis_sign_at(w->e[j], perm) != w->hv) return false;
    return true;
}

/* Is the facing wall u (signs w) between v and T?  One common direction is
 * enough to tell: a point of T inside the shadow, a vertex sector of u inside T,
 * or a crossing of an edge of T and an edge of u. */
static bool vis_wall_in_front(s_vis *q, const int u[3], const int t[4], const s_vis_wall *w)
{
    bool beyond = false, before = false;
    for (int k = 0; k < 4; k++) {
        if (w->h[k] == -w->hv) beyond = true;
        if (w->h[k] ==  w->hv) before = true;
    }
    if (!beyond) return false;
    if (!before) return true;

    for (int i = 0; i < 24; i++)
        if (vis_in_shadow(w, VIS_PERM4[i])) return vis_sign_at(w->h, VIS_PERM4[i]) == -w->hv;

    int in_sign[4];      /* side of face f on which T lies */
    int fv[4];           /* side on which v lies, times in_sign: -1 = face seen by v */
    for (int f = 0; f < 4; f++) {
        const int *F = VIS_FACE[f];
        in_sign[f] = vis_orient(q, t[F[0]], t[F[1]], t[F[2]], t[F[3]]);
        fv[f] = vis_orient(q, t[F[0]], t[F[1]], t[F[2]], q->v) * in_sign[f];
    }
    int te[4][4][3] = {0};   /* side of plane (v, t_a, t_b) on which u_k lies */
    for (int a = 0; a < 4; a++)
        for (int b = a + 1; b < 4; b++)
            for (int k = 0; k < 3; k++) {
                te[a][b][k] = vis_orient(q, t[a], t[b], u[k], q->v);
                te[b][a][k] = -te[a][b][k];
            }

    for (int p = 0; p < 6; p++) {
        const int *P = VIS_PERM3[p];
        bool in = false;
        for (int f = 0; f < 4 && !in; f++) {
            if (fv[f] == 0) continue;
            in = true;
            for (int i = 0; i < 3 && in; i++) {
                int a = VIS_FACE[f][i], b = VIS_FACE[f][(i+1)%3], s = 0;
                for (int l = 0; l < 3 && s == 0; l++) s = te[a][b][P[l]];
                in = (s == fv[f] * in_sign[f]);
            }
        }
        if (!in) continue;
        /* in front iff outside T through a face seen by v */
        for (int f = 0; f < 4; f++) {
            if (fv[f] >= 0) continue;
            const int *F = VIS_FACE[f];
            int s = 0;
            for (int l = 0; l < 3 && s == 0; l++)
                s = vis_orient(q, t[F[0]], t[F[1]], t[F[2]], u[P[l]]);
            if (s * in_sign[f] < 0) return true;
        }
        return false;
    }

    for (int i = 0; i < 4; i++)
        for (int j = i + 1; j < 4; j++)
            for (int k = 0; k < 3; k++) {
                int m = (k+1)%3, n = te[i][j][k];
                if (n == 0 || te[i][j][m] != -n || w->e[k][i] != -n || w->e[k][j] != n) continue;
                int o = vis_orient(q, t[i], t[j], u[k], u[m]);
                if (o != 0) return o == vis_orient(q, t[i], t[j], u[k], q->v);
            }
    return false;
}

/* Does v see some point of tet t behind the walls (int[3] each)?  wsigns: room
 * for walls->N entries.  Adds its work (see GW_MAX_WORK_BASE) to *work.
 * Returns 1 visible, 0 hidden, -1 if out of memory or if *work exceeds max_work. */
static int sees_tet(s_implicit_pred_reg *reg, int v, const int t[4],
                    const s_dynarray *walls, s_vis_wall *wsigns,
                    double *work, double max_work)
{
    s_vis vis = { .reg = reg, .v = v, .work = work }, *q = &vis;
    const unsigned n = walls->N, all = 0xFFFFFFu;
    unsigned blocked = 0;

    /* (a): is one of T's 24 symbolic points in no shadow? */
    for (unsigned i = 0; i < n; i++) {
        const int *u = (const int *)dynarray_get_ptr_c(walls, i);
        s_vis_wall *w = &wsigns[i];
        w->facing = false;
        w->hv = (signed char)vis_orient(q, u[0], u[1], u[2], v);
        if (w->hv == 0) continue;            /* seen edge-on: no shadow */
        bool beyond = false;
        for (int k = 0; k < 4; k++) {
            w->h[k] = (signed char)vis_orient(q, u[0], u[1], u[2], t[k]);
            if (w->h[k] == -w->hv) beyond = true;
        }
        if (!beyond) continue;
        bool apart = false;                  /* T entirely outside one edge of the shadow */
        for (int j = 0; j < 3 && !apart; j++) {
            apart = true;
            for (int k = 0; k < 4; k++) {
                w->e[j][k] = (signed char)vis_orient(q, u[j], u[(j+1)%3], t[k], v);
                if (w->e[j][k] == w->hv) apart = false;
            }
        }
        if (apart) continue;
        w->facing = true;
        for (int c = 0; c < 24 && blocked != all; c++)
            if (!(blocked >> c & 1) && vis_sign_at(w->h, VIS_PERM4[c]) == -w->hv &&
                vis_in_shadow(w, VIS_PERM4[c])) blocked |= 1u << c;
    }
    if (blocked != all) return 1;

    int res = -1;
    unsigned nfacing = 0;
    for (unsigned i = 0; i < n; i++) nfacing += wsigns[i].facing;
    const size_t max_pt = 4 + 3 * (size_t)nfacing, max_ed = 6 + 3 * (size_t)nfacing;
    s_vis_tri *shadows = (s_vis_tri *)malloc((nfacing + 1) * sizeof *shadows);
    q->pt = (int *)malloc(max_pt * sizeof(int));
    q->ed = malloc(max_ed * sizeof *q->ed);
    signed char *cache = NULL;
    if (!shadows || !q->pt || !q->ed) goto done;

    int ns = 0, flip;
    for (int k = 0; k < 4; k++) q->pt[q->np++] = t[k];
    for (int a = 0; a < 4; a++)
        for (int b = a + 1; b < 4; b++) vis_edge(q, a, b, &flip);
    for (unsigned i = 0; i < n; i++) {
        const int *u = (const int *)dynarray_get_ptr_c(walls, i);
        if (!wsigns[i].facing || !vis_wall_in_front(q, u, t, &wsigns[i])) continue;
        int a = vis_point(q, u[0]), b = vis_point(q, u[1]), c = vis_point(q, u[2]);
        shadows[ns++] = vis_make_tri(q, a, b, c, wsigns[i].hv);
    }
    const size_t cells = (size_t)q->ne * (size_t)q->np;
    cache = (signed char *)malloc(cells + (size_t)q->ne);
    if (!cache) goto done;
    memset(cache, 2, cells);
    q->side = cache;
    q->cross = cache + cells;

    s_vis_tri faces[4];
    int nf = 0;
    for (int f = 0; f < 4; f++) {
        faces[nf] = vis_make_tri(q, VIS_FACE[f][0], VIS_FACE[f][1], VIS_FACE[f][2], 0);
        faces[nf].det = faces[nf].flip[0] * vis_side(q, faces[nf].e[0], faces[nf].v[2]);
        if (faces[nf].det != 0) nf++;
    }

    /* (b): along each edge at a shadow's vertex, just outside the shadow (its
     * inside is hidden) */
    for (int i = 0; i < ns; i++)
        for (int p = 0; p < 6; p++) {
            const int *P = VIS_PERM3[p];
            s_vis_dir d = { shadows[i].v[P[0]], shadows[i].v[P[1]], shadows[i].v[P[2]], -1 };
            if (*work > max_work) goto done;
            if (vis_dir_open(q, faces, nf, shadows, ns, &d)) { res = 1; goto done; }
        }

    /* (c): the four sectors of each crossing.  Edges of T never cross each other
     * on T's outline, and only its outline matters. */
    for (int i = 0; i < q->ne; i++) {
        if (i < 6) {   /* an edge of T is on the outline unless it separates the other two vertices */
            int s[2], m = 0;
            for (int k = 0; k < 4; k++)
                if (k != q->ed[i][0] && k != q->ed[i][1]) s[m++] = vis_side(q, i, k);
            if (s[0] * s[1] < 0) continue;
        }
        for (int j = i < 6 ? 6 : i + 1; j < q->ne; j++) {
            *work += 0.1;
            if (*work > max_work) goto done;
            int x = vis_arcs_cross(q, i, j);
            if (x == 0) continue;
            q->xi = i; q->xj = j; q->xsign = x;
            memset(q->cross, 2, (size_t)q->ne);
            for (int k = 0; k < 4; k++) {
                s_vis_dir d = { -1, q->ed[i][k & 1], q->ed[j][k >> 1], +1 };
                if (vis_dir_open(q, faces, nf, shadows, ns, &d)) { res = 1; goto done; }
            }
        }
    }
    res = 0;

done:
    free(shadows); free(q->pt); free(q->ed); free(cache);
    return res;
}

/* Returns 1 if the tetrahedron <t0,t1,t2,t3> does NOT spuriously intersect
 * the boundary triangle <u0,u1,u2>. The sigma face is <t0,t1,t2>.
 * Mirrors the reference isTetIntersecting: 5 half-space early exits first,
 * then vertex-in-tet, apex edges vs triangle and its edges, triangle edges vs
 * non-sigma faces. */
static int no_spurious_intersect(s_implicit_pred_reg *reg, int t0, int t1, int t2, int t3,
                                  int u0, int u1, int u2)
{
    int uv[3] = {u0, u1, u2};

    /* Apex sign: orient3D(sigma, apex). Positive = apex on cavity side. */
    int apex_sign = itest_orient3d(reg, t0, t1, t2, t3);

    /* Half-space early exit 1 (sigma face, reference check 1, uses <=):
     * All u vertices on the non-apex side of sigma -> no intersection possible.
     * Shared u vertices have orient=0 which satisfies the condition. */
    {
        int s0 = itest_orient3d(reg, t0, t1, t2, u0);
        int s1 = itest_orient3d(reg, t0, t1, t2, u1);
        int s2 = itest_orient3d(reg, t0, t1, t2, u2);
        if (s0 * apex_sign <= 0 && s1 * apex_sign <= 0 && s2 * apex_sign <= 0)
            return 1;
    }

    /* Half-space early exits 2-4 (non-sigma faces, reference checks 2-4, use <):
     * For each face the opposite tet vertex lies on the apex_sign side;
     * all u on -apex_sign side means they're strictly outside T through that face.
     * orient3D(t2,t1,t3,t0) = apex_sign  (face opp t0)
     * orient3D(t0,t2,t3,t1) = apex_sign  (face opp t1)
     * orient3D(t1,t0,t3,t2) = apex_sign  (face opp t2) */
    {
        int e0 = itest_orient3d(reg, t2,t1,t3,u0), e1 = itest_orient3d(reg, t2,t1,t3,u1), e2 = itest_orient3d(reg, t2,t1,t3,u2);
        if (e0 * apex_sign < 0 && e1 * apex_sign < 0 && e2 * apex_sign < 0) return 1;
    }
    {
        int f0 = itest_orient3d(reg, t0,t2,t3,u0), f1 = itest_orient3d(reg, t0,t2,t3,u1), f2 = itest_orient3d(reg, t0,t2,t3,u2);
        if (f0 * apex_sign < 0 && f1 * apex_sign < 0 && f2 * apex_sign < 0) return 1;
    }
    {
        int g0 = itest_orient3d(reg, t1,t0,t3,u0), g1 = itest_orient3d(reg, t1,t0,t3,u1), g2 = itest_orient3d(reg, t1,t0,t3,u2);
        if (g0 * apex_sign < 0 && g1 * apex_sign < 0 && g2 * apex_sign < 0) return 1;
    }

    /* Half-space early exit 5 (triangle plane, reference check at lines 415-416):
     * All T vertices on the same side (or plane) of u -> no intersection. */
    {
        int h0 = itest_orient3d(reg, u0,u1,u2,t0), h1 = itest_orient3d(reg, u0,u1,u2,t1);
        int h2 = itest_orient3d(reg, u0,u1,u2,t2), h3 = itest_orient3d(reg, u0,u1,u2,t3);
        if ((h0 <= 0 && h1 <= 0 && h2 <= 0 && h3 <= 0) ||
            (h0 >= 0 && h1 >= 0 && h2 >= 0 && h3 >= 0)) return 1;
    }

    /* Triangle vertices strictly inside tet (skip vertices shared with tet). */
    for (int i = 0; i < 3; i++) {
        if (uv[i] == t0 || uv[i] == t1 || uv[i] == t2 || uv[i] == t3) continue;
        if (itest_orient3d(reg, t0, t1, t2, uv[i]) * apex_sign >= 0 &&
            itest_orient3d(reg, t0, t1, uv[i], t3) * apex_sign >= 0 &&
            itest_orient3d(reg, t0, uv[i], t2, t3) * apex_sign >= 0 &&
            itest_orient3d(reg, uv[i], t1, t2, t3) * apex_sign >= 0) return 0;
    }

    /* Apex edges (t0-t3, t1-t3, t2-t3) vs triangle. */
    if (seg_tri_exact(reg, t0, t3, u0, u1, u2)) return 0;
    if (seg_tri_exact(reg, t1, t3, u0, u1, u2)) return 0;
    if (seg_tri_exact(reg, t2, t3, u0, u1, u2)) return 0;

    /* Apex edges crossing a triangle edge at a point. */
    for (int i = 0; i < 3; i++) {
        int p = uv[i], q = uv[(i+1)%3], tt[3] = {t0, t1, t2};
        for (int j = 0; j < 3; j++)
            if (itest_orient3d(reg, p, q, tt[j], t3) == 0 &&
                itest_inner_segs_cross(reg, p, q, tt[j], t3)) return 0;
    }

    /* Triangle edges vs 3 non-sigma tet faces {t1,t2,t3}, {t0,t2,t3}, {t0,t1,t3}. */
    for (int ei = 0; ei < 3; ei++) {
        int a = uv[ei], b = uv[(ei+1)%3];
        if (seg_tri_exact(reg, a, b, t1, t2, t3)) return 0;
        if (seg_tri_exact(reg, a, b, t0, t2, t3)) return 0;
        if (seg_tri_exact(reg, a, b, t0, t1, t3)) return 0;
    }

    return 1;
}

/* 2D overlap test for two triangles lying in the same plane, by vertex ids.
 * Returns 1 if their interiors overlap improperly: identical triples and
 * triangles sharing only an edge/vertex return 0.  Needed because
 * no_spurious_intersect's half-space early exit cannot see coplanar overlap. */
static int coplanar_tris_improper_overlap(s_implicit_pred_reg *reg, int a0, int a1, int a2,
                                           int b0, int b1, int b2)
{
    int a[3] = {a0, a1, a2}, b[3] = {b0, b1, b2};
    int shared = 0;
    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++)
            if (a[i] == b[j]) { shared++; break; }
    if (shared == 3) return 0;

    for (int i = 0; i < 3; i++) {
        if (itest_point_in_inner_tri(reg, a[i], b0, b1, b2)) return 1;
        if (itest_point_in_inner_tri(reg, b[i], a0, a1, a2)) return 1;
    }
    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++)
            if (itest_inner_segs_cross(reg, a[i], a[(i+1)%3], b[j], b[(j+1)%3]))
                return 1;
    return 0;
}

/* a,b,c must already be sorted. void_sign = precomputed orient3d side of the cavity.
 * Refreshed on EVERY activation (even -> odd count), not just the first: a face
 * can be closed and later re-activated, and its remaining void then lies on the
 * side of the LATEST toggler.  Keeping the first sign sent the wrap back into
 * space it had already filled -- measured as an endless cycle creating
 * thousands of duplicate tets from a 36-vertex cavity on a degenerate sliver
 * facet (fail_0058). */
static int toggle_boundary_face(s_hash_table *toggle, int a, int b, int c, int void_sign)
{
    int f[3] = {a, b, c}; /* caller must pre-sort */
    s_bnd_face_val *p = (s_bnd_face_val *)hash_get_or_create(toggle, f);
    if (!p) return 0;
    if (p->count % 2 == 0) p->void_sign = void_sign;
    p->count++;
    return 1;
}

/* Relative orientation of a triangle (f0,f1,f2) lying in the constraint plane
 * wrt the constraint triangle (va,vb,vc): returns k in {-1,+1} such that
 * orient3d(f0,f1,f2,x) == k * orient3d(va,vb,vc,x) for any point x. */
static int coplanar_rel_orientation(s_implicit_pred_reg *reg, int f0, int f1, int f2,
                                     int va_dt, int vb_dt, int vc_dt)
{
    for (int s = 0; s < 4; s++) {  /* sentinels: at least one is off-plane */
        int os = itest_orient3d(reg, va_dt, vb_dt, vc_dt, s);
        if (os == 0) continue;
        int cs = itest_orient3d(reg, f0, f1, f2, s);
        return (cs == os) ? 1 : -1;
    }
    return 0; /* unreachable: the 4 sentinels cannot all lie in one plane */
}

/* A gift-wrap gives up after this much work since the last tet it placed: a base
 * plus so much per wall and vertex of the cavity.  Work is counted in sign
 * evaluations (about 0.3 us each).  The largest seen in a successful wrap is 40
 * per wall and vertex, for 80 walls and vertices; 15, for 2600. */
#define GW_MAX_WORK_BASE 2e5
#define GW_MAX_WORK_RATE 200.0

/* State of one gift-wrap (one half-cavity). */
typedef struct {
    s_scplx *dt;
    s_implicit_pred_reg *reg;
    s_hash_table *front;        /* face -> s_bnd_face_val; odd count = active */
    const s_dynarray *usable;   /* int, candidate apex vertices */
    const s_dynarray *walls;    /* int[3], initial boundary, for the visibility test */
    int va, vb, vc;             /* facet corners */
    bool defer;                 /* leave on-plane faces with their void below (upper fill) */
    s_cdt_scratch *sc;          /* active: faces to wrap; comm_cur: deferred ones */

    double pad;                 /* bounds the rounding of Steiner coordinates */
    int sigma[3], sign;         /* face being wrapped, side of its void */
    int stamp;                  /* identifies sigma in side_stamp */
    signed char *side;          /* per DT point, side of sigma (valid if stamped) */
    int *side_stamp;
    signed char *plane;         /* per DT point, side of the facet plane; 2 = unknown */
    bool *tried;                /* per usable vertex, already rejected for sigma */
    s_vis_wall *wsigns;         /* per wall, scratch of sees_tet */

    double work, max_work;      /* since the last tet */
    bool abort;                 /* out of work or of memory */
    bool work_limit;            /* it was the work */
} s_gw;

static void gw_free(s_gw *g)
{
    free(g->side); free(g->side_stamp); free(g->plane); free(g->tried); free(g->wsigns);
}

static bool gw_init(s_gw *g)
{
    const size_t np = (size_t)g->dt->points.N;
    g->side       = (signed char *)malloc(np);
    g->side_stamp = (int *)calloc(np, sizeof(int));
    g->plane      = (signed char *)malloc(np);
    g->tried      = (bool *)malloc((g->usable->N + 1) * sizeof(bool));
    g->wsigns     = (s_vis_wall *)malloc((g->walls->N + 1) * sizeof *g->wsigns);
    if (!g->side || !g->side_stamp || !g->plane || !g->tried || !g->wsigns) return false;
    memset(g->plane, 2, np);

    double m = 0.0;
    for (size_t i = 4; i < np; i++)
        for (int k = 0; k < 3; k++) m = fmax(m, fabs(g->dt->points.p[i].coords[k]));
    g->pad = 1e-12 * m;
    g->max_work = GW_MAX_WORK_BASE + GW_MAX_WORK_RATE * (double)(g->walls->N + g->usable->N);
    return true;
}

static int gw_side(s_gw *g, int v)
{
    const int *s = g->sigma;
    if (v == s[0] || v == s[1] || v == s[2]) return 0;
    if (g->side_stamp[v] != g->stamp) {
        g->side_stamp[v] = g->stamp;
        g->side[v] = (signed char)itest_orient3d(g->reg, s[0], s[1], s[2], v);
        g->work += 1.0;
    }
    return g->side[v];
}

static bool gw_on_plane(s_gw *g, int v)
{
    if (g->plane[v] == 2) g->plane[v] = (signed char)itest_orient3d(g->reg, g->va, g->vb, g->vc, v);
    return g->plane[v] == 0;
}

/* Is v inside the circumsphere of <sigma, w>?  w is on the void side of sigma. */
static bool gw_insphere(s_gw *g, int w, int v)
{
    g->work += 1.0;
    return itest_perturbed_insphere(g->reg, g->sigma[0], g->sigma[1], g->sigma[2], w, v) * g->sign == 1;
}

/* A face of the front that this fill must wrap (not closed, not deferred)? */
static bool gw_is_active(s_gw *g, const int f[3], const s_bnd_face_val *val)
{
    if (!val || val->count % 2 == 0) return false;
    if (!g->defer || !gw_on_plane(g, f[0]) || !gw_on_plane(g, f[1]) || !gw_on_plane(g, f[2])) return true;
    return val->void_sign == coplanar_rel_orientation(g->reg, f[0], f[1], f[2], g->va, g->vb, g->vc);
}

/* Split the front into sc->active and sc->comm_cur (deferred faces). */
static bool gw_collect_front(s_gw *g)
{
    dynarray_clear(&g->sc->active);
    dynarray_clear(&g->sc->comm_cur);
    for (size_t b = 0; b < g->front->nbuckets; b++)
        for (s_hash_entry *e = g->front->buckets[b]; e; e = e->next) {
            const s_bnd_face_val *val = (const s_bnd_face_val *)entry_value(g->front, e);
            if (val->count % 2 == 0) continue;
            const int *f = (const int *)entry_key(e);
            if (!dynarray_push(gw_is_active(g, f, val) ? &g->sc->active : &g->sc->comm_cur, f)) return false;
        }
    return true;
}

/* Does the tet <sigma, w> cross none of the faces?  lo, hi: its bounding box. */
static bool gw_clear_of(s_gw *g, int w, const s_dynarray *faces, const double lo[3], const double hi[3])
{
    const s_point *P = g->dt->points.p;
    for (unsigned i = 0; i < faces->N; i++) {
        const int *u = (const int *)dynarray_get_ptr_c(faces, i);
        bool apart = false;
        for (int k = 0; k < 3 && !apart; k++) {
            double a = P[u[0]].coords[k], b = P[u[1]].coords[k], c = P[u[2]].coords[k];
            apart = fmin(a, fmin(b, c)) > hi[k] + g->pad || fmax(a, fmax(b, c)) < lo[k] - g->pad;
        }
        g->work += 0.1;
        if (apart) continue;
        if (gw_side(g, u[0]) * g->sign <= 0 && gw_side(g, u[1]) * g->sign <= 0 &&
            gw_side(g, u[2]) * g->sign <= 0) continue;
        g->work += 20.0;
        if (!no_spurious_intersect(g->reg, g->sigma[0], g->sigma[1], g->sigma[2], w, u[0], u[1], u[2]))
            return false;
    }
    return true;
}

/* Does an on-plane face of <sigma, w> overlap improperly an on-plane face of the
 * front?  (no_spurious_intersect cannot see coplanar overlap.)  The middle wall
 * is NOT steered towards any prescribed tiling: it emerges from the fill, and
 * membership (facet_conforming) verifies the result afterwards. */
static bool gw_overlaps_on_plane(s_gw *g, int w)
{
    if (!gw_on_plane(g, w)) return false;
    for (int k = 0; k < 3; k++) {
        int p0 = g->sigma[k], p1 = g->sigma[(k+1)%3];
        if (!gw_on_plane(g, p0) || !gw_on_plane(g, p1)) continue;
        for (int half = 0; half < 2; half++) {
            const s_dynarray *faces = half ? &g->sc->comm_cur : &g->sc->active;
            for (unsigned i = 0; i < faces->N; i++) {
                const int *u = (const int *)dynarray_get_ptr_c(faces, i);
                if (!gw_on_plane(g, u[0]) || !gw_on_plane(g, u[1]) || !gw_on_plane(g, u[2])) continue;
                g->work += 20.0;
                if (coplanar_tris_improper_overlap(g->reg, p0, p1, w, u[0], u[1], u[2])) return true;
            }
        }
    }
    return false;
}

/* Can <sigma, w> be a tet of the fill?
 *   (i)   w is on the void side of sigma (the caller checks it);
 *   (ii)  it crosses no face of the front, active or deferred;
 *   (iii) it is constrained Delaunay: its circumsphere contains no vertex that
 *         sees it. */
static bool gw_accepts(s_gw *g, int w)
{
    const int t[4] = { g->sigma[0], g->sigma[1], g->sigma[2], w };
    double lo[3], hi[3];
    for (int k = 0; k < 3; k++) {
        lo[k] = hi[k] = g->dt->points.p[w].coords[k];
        for (int j = 0; j < 3; j++) {
            lo[k] = fmin(lo[k], g->dt->points.p[t[j]].coords[k]);
            hi[k] = fmax(hi[k], g->dt->points.p[t[j]].coords[k]);
        }
    }
    if (!gw_clear_of(g, w, &g->sc->active, lo, hi) ||
        !gw_clear_of(g, w, &g->sc->comm_cur, lo, hi) ||
        gw_overlaps_on_plane(g, w)) return false;

    for (unsigned i = 0; i < g->usable->N; i++) {
        int v; dynarray_get_value(g->usable, i, &v);
        if (v == t[0] || v == t[1] || v == t[2] || v == t[3]) continue;
        if (!gw_insphere(g, w, v)) continue;
        int sees = sees_tet(g->reg, v, t, g->walls, g->wsigns, &g->work, g->max_work);
        if (sees < 0) g->abort = true;
        if (sees != 0) return false;
    }
    return true;
}

/* Apex for sigma, or -1.  Candidates are tried nearest first, in the order in
 * which a sphere through sigma reaches them when it grows into the void: the
 * first one is almost always the answer. */
static int gw_find_apex(s_gw *g)
{
    memset(g->tried, 0, (g->usable->N + 1) * sizeof(bool));
    for (;;) {
        int w = -1;
        unsigned wi = 0;
        for (unsigned i = 0; i < g->usable->N; i++) {
            int v; dynarray_get_value(g->usable, i, &v);
            if (g->tried[i] || gw_side(g, v) != g->sign) continue;
            if (w < 0 || gw_insphere(g, w, v)) { w = v; wi = i; }
        }
        if (w < 0) return -1;
        if (gw_accepts(g, w)) return w;
        if (g->work > g->max_work) g->abort = g->work_limit = true;
        if (g->abort) return -1;
        g->tried[wi] = true;
    }
}

/* Add tet <sigma, w> to the DT and update the front. */
static bool gw_add_tet(s_gw *g, int w, s_dynarray *new_tets_out)
{
    s_scplx *dt = g->dt;
    const int *s = g->sigma;
    s_ncell *nc = malloc_ncell(dt);
    if (!nc) return false;
    memset(nc, 0, sizeof(s_ncell));
    nc->vertex_id[0] = s[0]; nc->vertex_id[1] = s[1];
    nc->vertex_id[2] = s[2]; nc->vertex_id[3] = w;
    nc->next = dt->head; nc->prev = NULL;
    if (dt->head) dt->head->prev = nc;
    dt->head = nc;
    dt->N_ncells++;
    for (int j = 0; j < 4; j++)
        if (!dt->point2tet[nc->vertex_id[j]])
            dt->point2tet[nc->vertex_id[j]] = nc;
    if (!dynarray_push(new_tets_out, &nc)) return false;

    /* sigma closes.  For each new face, the sigma vertex NOT in it is inside the
     * new tet, so the void is on the other side. */
    if (!toggle_boundary_face(g->front, s[0], s[1], s[2], 0)) return false;
    for (int k = 0; k < 3; k++) {
        int f[3] = { s[k], s[(k+1)%3], w };
        sort3(&f[0], &f[1], &f[2]);
        int vs = -itest_orient3d(g->reg, f[0], f[1], f[2], s[(k+2)%3]);
        if (!toggle_boundary_face(g->front, f[0], f[1], f[2], vs)) return false;
    }
    return true;
}

/* Gift-wrap one half-cavity.
 * toggle: face -> s_bnd_face_val {count, void_sign}; odd count = active.
 * usable_v: dynarray of int DT-indices of candidate apex vertices.
 * walls: snapshot of the initial boundary (int[3] sorted triples), for the
 *   visibility test.
 * comm_out: if non-NULL (upper-cavity fill), active faces lying entirely in
 *   the facet plane with their void BELOW the plane are not connected here;
 *   they are collected into comm_out and form the shared middle wall that the
 *   lower fill must consume (paper Sec 4.4: the triangulation induced on f by C1
 *   is inherited by C2).  This IS the emergent middle wall: no facet
 *   triangulation is prescribed anywhere. */
static int gw_half(s_scplx *dt,
                    s_hash_table *toggle,
                    const s_dynarray *usable_v,
                    int va_dt, int vb_dt, int vc_dt,
                    s_dynarray *new_tets_out,
                    const s_dynarray *walls,
                    s_dynarray *comm_out,
                    s_cdt_scratch *sc)
{
    s_gw g = { .dt = dt, .reg = dt->pred_reg, .front = toggle, .usable = usable_v, .walls = walls,
               .va = va_dt, .vb = vb_dt, .vc = vc_dt, .defer = (comm_out != NULL), .sc = sc };
    /* A fill of n vertices needs O(n) tets; far more means the front is
     * folding back into filled space (degenerate geometry).  Fail fast. */
    const unsigned max_tets = new_tets_out->N + 6u * usable_v->N + 32u;
    int ok = 0;

    if (!gw_init(&g)) goto done;
    for (;;) {
        /* One sweep over the faces active now; those it creates wait for the next. */
        if (!gw_collect_front(&g)) goto done;
        if (sc->active.N == 0) break;
        dynarray_clear(&sc->sweep);
        for (unsigned i = 0; i < sc->active.N; i++)
            if (!dynarray_push(&sc->sweep, dynarray_get_ptr(&sc->active, i))) goto done;

        bool progress = false;
        for (unsigned i = 0; i < sc->sweep.N; i++) {
            dynarray_get_value(&sc->sweep, i, g.sigma);
            const s_bnd_face_val *val = (const s_bnd_face_val *)hash_get(toggle, g.sigma);
            if (!gw_is_active(&g, g.sigma, val) || val->void_sign == 0) continue;
            g.sign = val->void_sign;
            g.stamp++;
            int w = gw_find_apex(&g);
            if (g.abort) {
                if (g.work_limit) cdt_fail(sc, "gift-wrapping reached its work limit");
                goto done;
            }
            if (w < 0) continue;
            if (!gw_add_tet(&g, w, new_tets_out) || !gw_collect_front(&g)) goto done;
            if (new_tets_out->N > max_tets) {
                cdt_fail(sc, "gift-wrapping makes too many tets");
                goto done;
            }
            g.work = 0.0;
            progress = true;
        }
        if (!progress) {
            cdt_fail(sc, "gift-wrapping is stuck");
            goto done;
        }
    }

    if (comm_out)
        for (unsigned i = 0; i < sc->comm_cur.N; i++)
            if (!dynarray_push(comm_out, dynarray_get_ptr(&sc->comm_cur, i))) goto done;
    ok = 1;

done:
    gw_free(&g);
    return ok;
}

/* Seed toggle and vertex lists for one half-cavity, then run gw_half.
 * comm_out: non-NULL for the upper fill -- receives the middle-wall faces.
 * comm_in:  non-NULL for the lower fill -- middle-wall faces produced by the
 *           upper fill, seeded here with their void on the lower side.
 * Returns 1 on success, 0 on allocation failure. */
static int gw_half_cavity(s_scplx *dt,
                           s_half_cavity *C,
                           int va_dt, int vb_dt, int vc_dt,
                           int side,
                           s_dynarray *new_tets_out,
                           s_dynarray *comm_out,
                           const s_dynarray *comm_in,
                           s_cdt_scratch *sc)
{
    size_t n_seed = C->boundary.N + (comm_in ? comm_in->N : 0);
    s_hash_table toggle;
    if (!hash_init(&toggle, sizeof(int[3]), sizeof(s_bnd_face_val),
                   n_seed * 4 + 1, 0,
                   face_triple_hash, face_triple_eq, NULL)) return 0;
    for (unsigned i = 0; i < C->boundary.N; i++) {
        const int *f = (const int *)dynarray_get_ptr(&C->boundary, i);
        /* Only walls are seeded (the boundary holds nothing else).  The middle
         * wall is not known a priori: it EMERGES as the on-plane faces created
         * by the upper fill, which are deferred to comm_out and seeded into
         * the lower fill via comm_in. */
        int vs = itest_orient3d(dt->pred_reg, f[0],f[1],f[2],f[3]);
        if (!toggle_boundary_face(&toggle, f[0], f[1], f[2], vs)) {
            hash_free(&toggle); return 0;
        }
    }
    if (comm_in) {
        for (unsigned i = 0; i < comm_in->N; i++) {
            const int *f = (const int *)dynarray_get_ptr_c(comm_in, i);
            /* Void side of a middle-wall face for this fill: on this fill's
             * side of the plane, i.e. side*krel
             * (orient3d(f,w) = krel * orient3d(corner-plane, w)). */
            int vs = side * coplanar_rel_orientation(dt->pred_reg, f[0], f[1], f[2],
                                                     va_dt, vb_dt, vc_dt);
            if (!toggle_boundary_face(&toggle, f[0], f[1], f[2], vs)) {
                hash_free(&toggle); return 0;
            }
        }
    }
    dynarray_clear(&sc->orig_bnd);
    for (unsigned i = 0; i < C->boundary.N; i++) {
        const int *f = (const int *)dynarray_get_ptr(&C->boundary, i);
        int key[3] = {f[0], f[1], f[2]};
        dynarray_push(&sc->orig_bnd, key);
    }
    dynarray_clear(&sc->usable);
    for (unsigned i = 0; i < C->verts.N; i++) {
        int v; dynarray_get_value(&C->verts, i, &v);
        dynarray_push(&sc->usable, &v);
    }
    int ok = gw_half(dt, &toggle, &sc->usable, va_dt, vb_dt, vc_dt,
                     new_tets_out, &sc->orig_bnd, comm_out, sc);
    hash_free(&toggle);
    return ok;
}

/* Gift-wrapping fallback for when cavity expansion fails.
 * C1/C2 still hold original Tf tets; they are removed here.
 * On success, Tf tets are replaced and the facet region is covered by the
 * emergent middle wall (facet_conforming verifies afterwards). */
static int gift_wrap_face(s_scplx *dt,
                           s_half_cavity *C1, s_half_cavity *C2,
                           int va_dt, int vb_dt, int vc_dt,
                           s_cdt_scratch *sc)
{

    s_hash_table adj_map;
    if (!remove_cavity_tets(dt, C1, C2, &adj_map)) return 0;

    dynarray_clear(&sc->new_tets);

    /* Upper fill first: it produces the middle-wall triangulation (comm),
     * which the lower fill inherits (paper Sec 4.4). */
    s_dynarray comm = dynarray_initialize(sizeof(int[3]), 16);
    if (!comm.items) { hash_free(&adj_map); return 0; }

    if (!gw_half_cavity(dt, C1, va_dt, vb_dt, vc_dt, +1, &sc->new_tets, &comm, NULL, sc)) {
        dynarray_free(&comm); hash_free(&adj_map); return 0;
    }
    if (!gw_half_cavity(dt, C2, va_dt, vb_dt, vc_dt, -1, &sc->new_tets, NULL, &comm, sc)) {
        dynarray_free(&comm); hash_free(&adj_map); return 0;
    }
    dynarray_free(&comm);

    if (!link_new_tets(dt, &sc->new_tets, &adj_map)) {
        hash_free(&adj_map); return 0;
    }
    hash_free(&adj_map);
    return 1;
}

/* Does the int-dynarray contain v?  (Half-cavity vertex lists are small.) */
static bool iarr_contains(const s_dynarray *a, int v)
{
    for (unsigned i = 0; i < a->N; i++) {
        int x; dynarray_get_value(a, i, &x);
        if (x == v) return true;
    }
    return false;
}

/* Mixed recovery for the walls-disagree case: cavity expansion succeeded on
 * BOTH halves but the two local DTs induced DIFFERENT middle walls.  (With
 * matched shell radii on a sliver facet, the in-plane vertex set contains
 * exactly-cocircular quadruples whose Delaunay ties break differently against
 * each half's off-plane points -- so this is not rare on degenerate facets.)
 * Discarding both fills and gift-wrapping the whole cavity from scratch
 * dead-ends in precisely these configurations; instead keep the KEPT half's
 * local DT verbatim and gift-wrap only the OTHER half against the wall the
 * kept half induced (comm seeding -- paper Sec 4.4: the wall triangulation of
 * one side is inherited by the other).
 * On failure the cavity tets are already removed, so the caller must abort
 * the whole build (same contract as gift_wrap_face). */
static int commit_mixed(s_scplx *dt,
                        s_half_cavity *Ckeep, const s_dynarray *flkeep, int *l2g,
                        s_half_cavity *Cwrap, int wrap_side,
                        int va_dt, int vb_dt, int vc_dt,
                        s_cdt_scratch *sc)
{
    /* The kept half's induced MIDDLE wall: the in-plane faces of its inside
     * tets, excluding cavity wall faces of either half (those bound retained
     * tets and are seeded into the wrap's toggle from Cwrap->boundary already;
     * seeding them twice would cancel them out). */
    s_hash_table walls;
    if (!hash_init(&walls, sizeof(int[3]), sizeof(int),
                   (Ckeep->boundary.N + Cwrap->boundary.N) * 4 + 1, 0,
                   face_triple_hash, face_triple_eq, NULL)) return 0;
    for (int half = 0; half < 2; half++) {
        const s_dynarray *bnd = half ? &Cwrap->boundary : &Ckeep->boundary;
        for (unsigned i = 0; i < bnd->N; i++) {
            const int *f = (const int *)dynarray_get_ptr_c(bnd, i);
            int one = 1;
            hash_insert(&walls, f, &one);
        }
    }

    s_dynarray comm = dynarray_initialize(sizeof(int[3]), 16);
    if (!comm.items) { hash_free(&walls); return 0; }
    for (unsigned ti = 0; ti < flkeep->N; ti++) {
        const s_ncell *lnc; dynarray_get_value(flkeep, ti, &lnc);
        for (int fi = 0; fi < 4; fi++) {
            int fids[3]; FACE_IDS(lnc, fi, fids);
            if (fids[0] < 4 || fids[1] < 4 || fids[2] < 4) continue;  /* sentinel */
            int g[3] = { l2g[fids[0]-4], l2g[fids[1]-4], l2g[fids[2]-4] };
            if (itest_orient3d(dt->pred_reg, va_dt, vb_dt, vc_dt, g[0]) != 0 ||
                itest_orient3d(dt->pred_reg, va_dt, vb_dt, vc_dt, g[1]) != 0 ||
                itest_orient3d(dt->pred_reg, va_dt, vb_dt, vc_dt, g[2]) != 0) continue;
            sort3(&g[0], &g[1], &g[2]);
            if (hash_get(&walls, g)) continue;       /* wall, not middle */
            bool dup = false;
            for (unsigned q = 0; q < comm.N && !dup; q++) {
                const int *e = (const int *)dynarray_get_ptr_c(&comm, q);
                if (e[0] == g[0] && e[1] == g[1] && e[2] == g[2]) dup = true;
            }
            if (!dup && !dynarray_push(&comm, g)) {
                hash_free(&walls); dynarray_free(&comm); return 0;
            }
        }
    }

    hash_free(&walls);

    s_hash_table adj_map;
    if (!remove_cavity_tets(dt, Ckeep, Cwrap, &adj_map)) {
        dynarray_free(&comm); return 0;
    }

    dynarray_clear(&sc->new_tets);

    /* Insert the kept half's INSIDE tets (same pruning as commit). */
    for (unsigned ti = 0; ti < flkeep->N; ti++) {
        s_ncell *lnc; dynarray_get_value(flkeep, ti, &lnc);
        s_ncell *nc = malloc_ncell(dt);
        if (!nc) { dynarray_free(&comm); hash_free(&adj_map); return 0; }
        memset(nc, 0, sizeof(s_ncell));
        for (int j = 0; j < 4; j++) nc->vertex_id[j] = l2g[lnc->vertex_id[j] - 4];
        nc->next = dt->head; nc->prev = NULL;
        if (dt->head) dt->head->prev = nc;
        dt->head = nc;
        dt->N_ncells++;
        for (int j = 0; j < 4; j++)
            if (!dt->point2tet[nc->vertex_id[j]]) dt->point2tet[nc->vertex_id[j]] = nc;
        if (!dynarray_push(&sc->new_tets, &nc)) {
            dynarray_free(&comm); hash_free(&adj_map); return 0;
        }
    }

    /* Gift-wrap only the other half, against the kept wall. */
    if (!gw_half_cavity(dt, Cwrap, va_dt, vb_dt, vc_dt, wrap_side,
                        &sc->new_tets, NULL, &comm, sc)) {
        dynarray_free(&comm); hash_free(&adj_map); return 0;
    }
    dynarray_free(&comm);

    int ok = link_new_tets(dt, &sc->new_tets, &adj_map);
    hash_free(&adj_map);
    return ok;
}


/* -----------------------------------------------------------------------
 * Ghost-vertex flood fill for interior/exterior (paper Sec 4.5)
 * ----------------------------------------------------------------------- */

static inline int ncell_has_sentinel(const s_ncell *nc)
{
    for (int j = 0; j < 4; j++) if (nc->vertex_id[j] < 4) return 1;
    return 0;
}

/* Tets removed by delete_exterior:
 *   keep_exterior=false: every externally-labelled tet (ghosts + pockets).
 *   keep_exterior=true : only ghost/sentinel tets, so the surviving complex is
 *                        the full convex-hull tetrahedralization (pockets kept,
 *                        flagged interior=false). */
static inline int ncell_is_deleted(const s_ncell *nc, bool keep_exterior, int ext_stamp)
{
    return keep_exterior ? ncell_has_sentinel(nc) : (nc->mark_token == ext_stamp);
}

/* Set every tet's mark_token to *ext_label or *int_label. */
static void label_interior_exterior(s_scplx *dt, s_hash_table *constrained,
                                    s_cdt_scratch *sc, int *ext_label, int *int_label)
{
    int ext_stamp = ++dt->mark_stamp;
    int int_stamp = ++dt->mark_stamp;
    *ext_label = ext_stamp;
    *int_label = int_stamp;

    dynarray_clear(&sc->queue);

    /* 1) Label all sentinel-incident tets as external. */
    for (s_ncell *nc = dt->head; nc; nc = nc->next) {
        for (int j = 0; j < 4; j++) {
            if (nc->vertex_id[j] < 4) { nc->mark_token = ext_stamp; break; }
        }
    }

    /* 2) Seed queue from real neighbors of ghost tets. */
    for (s_ncell *nc = dt->head; nc; nc = nc->next) {
        if (nc->mark_token != ext_stamp) continue;
        for (int fi = 0; fi < 4; fi++) {
            s_ncell *nb = nc->opposite[fi];
            if (!nb || nb->mark_token == ext_stamp || nb->mark_token == int_stamp) continue;
            int fids[3]; FACE_IDS(nc, fi, fids);
            sort3(&fids[0], &fids[1], &fids[2]);
            nb->mark_token = is_constrained_face(constrained, fids[0], fids[1], fids[2])
                             ? int_stamp : ext_stamp;
            dynarray_push(&sc->queue, &nb);
        }
    }

    /* 3) BFS -- propagate label, flip at constrained faces. */
    while (sc->queue.N > 0) {
        s_ncell *cur; dynarray_pop(&sc->queue, &cur);
        int cur_label = cur->mark_token;
        for (int fi = 0; fi < 4; fi++) {
            s_ncell *nb = cur->opposite[fi];
            if (!nb || nb->mark_token == ext_stamp || nb->mark_token == int_stamp) continue;
            int fids[3]; FACE_IDS(cur, fi, fids);
            sort3(&fids[0], &fids[1], &fids[2]);
            nb->mark_token = is_constrained_face(constrained, fids[0], fids[1], fids[2])
                             ? (cur_label == ext_stamp ? int_stamp : ext_stamp)
                             : cur_label;
            dynarray_push(&sc->queue, &nb);
        }
    }

}

/* Record the interior flag on every (labelled) tet, then delete the exterior ones. */
static void delete_exterior(s_scplx *dt, bool keep_exterior, int ext_stamp, int int_stamp)
{
    dt->has_exterior = keep_exterior;

    /* Tets are deleted per the keep_exterior policy (ghosts only, or ghosts + pockets). Done in TWO passes
     * so no tet is ever read after it is freed: a deleted tet inspects its
     * neighbours' deleted-status (ncell_is_deleted), and adjacent deleted tets
     * would otherwise read each other across a free. Pass 1 rewires surviving
     * neighbours + point2tet with nothing freed yet (every neighbour read valid);
     * pass 2 unlinks and frees, reading only the tet being freed. */

    /* Pass 1: set interior flag; for each deleted tet, null its back-pointers in
     * surviving neighbours and repoint point2tet to a surviving incident tet. */
    for (s_ncell *nc = dt->head; nc; nc = nc->next) {
        nc->interior = (nc->mark_token == int_stamp);
        if (!ncell_is_deleted(nc, keep_exterior, ext_stamp)) continue;
        for (int fi = 0; fi < 4; fi++) {
            s_ncell *nb = nc->opposite[fi];
            if (!nb || ncell_is_deleted(nb, keep_exterior, ext_stamp)) continue;
            for (int k = 0; k < 4; k++)
                if (nb->opposite[k] == nc) { nb->opposite[k] = NULL; break; }
        }
        for (int j = 0; j < 4; j++) {
            int v = nc->vertex_id[j];
            if (v < 4) { dt->point2tet[v] = NULL; continue; }
            if (dt->point2tet[v] != nc) continue;
            s_ncell *rep = NULL;
            for (int fi = 0; fi < 4 && !rep; fi++) {
                s_ncell *nb = nc->opposite[fi];
                if (nb && !ncell_is_deleted(nb, keep_exterior, ext_stamp)) rep = nb;
            }
            dt->point2tet[v] = rep;
        }
    }

    /* Pass 2: unlink and free the deleted tets (no neighbour reads). */
    s_ncell *nc = dt->head;
    while (nc) {
        s_ncell *next = nc->next;
        if (ncell_is_deleted(nc, keep_exterior, ext_stamp)) {
            if (nc->prev) nc->prev->next = nc->next; else dt->head = nc->next;
            if (nc->next) nc->next->prev = nc->prev;
            dt->N_ncells--;
            free_ncell(dt, nc);
        }
        nc = next;
    }
}

/* -----------------------------------------------------------------------
 * Repair of the tets that rounding flattens or inverts (paper Sec 5.1)
 * ----------------------------------------------------------------------- */

/* The complex is valid for the exact Steiner points, but a tet is WRONG if the
 * stored (rounded) coordinates do not give it its exact orientation. Wrong interior
 * tets are swapped away: every new tet must have the exact orientation of the tets
 * it replaces, so the exact complex stays valid, and the number of wrong tets must
 * drop, so the swaps end. Constrained faces are kept, and so are the labels.
 * Where no swap helps, the stored coordinates of Steiner vertices are moved by a few
 * ulps (the exact points stay); the number of wrong tets must drop here too. */
typedef struct {
    s_scplx       *dt;
    s_hash_table  *constrained;
    s_cdt_scratch *sc;
    int            int_label;
    s_dynarray     wrong;   /* s_ncell* -- wrong tets to visit (NULL: replaced) */
} s_swap;

/* Swaps consider edges with at most this many tets around them. */
enum { SWAP_MAX_RING = 32 };

enum { MOVE_MAX_ULPS = 16, MOVE_MAX_ROUNDS = 20 };

/* A tet and its exact orientation. */
typedef struct {
    s_ncell *nc;
    int      sign;
} s_signed_tet;

/* Orientation of the stored coordinates, with the sign convention of itest_orient3d. */
static int orient_rounded(const s_scplx *dt, int a, int b, int c, int d)
{
    const s_point *p = dt->points.p;
    return -test_orientation((s_point[3]){ p[a], p[b], p[c] }, p[d]);
}

static bool is_steiner(const s_swap *S, int v)
{
    s_lnc_info info;
    return dynarray_get_value(&S->sc->lnc_info, (size_t)v, &info) && info.v1 >= 0;
}

static bool tet_is_wrong(const s_swap *S, const s_ncell *nc)
{
    if (nc->mark_token != S->int_label) return false;
    const int *v = nc->vertex_id;
    bool steiner = false;
    for (int k = 0; k < 4; k++) if (is_steiner(S, v[k])) steiner = true;
    if (!steiner) return false;
    int o = orient_rounded(S->dt, v[0], v[1], v[2], v[3]);
    return o == 0 || o != itest_orient3d(S->dt->pred_reg, v[0], v[1], v[2], v[3]);
}

/* 0 if tet (a,b,c,d) would be right, 1 if wrong, -1 if its exact orientation is not g. */
static int swap_cost(const s_swap *S, int a, int b, int c, int d, int g)
{
    if (itest_orient3d(S->dt->pred_reg, a, b, c, d) != g) return -1;
    return orient_rounded(S->dt, a, b, c, d) != g;
}

/* Replace the n_old interior tets by the n_new tets nv, which fill the same region.
 * 1 done, -1 failure (the complex is then inconsistent; the caller must abort). */
static int swap_commit(s_swap *S, s_ncell **old, int n_old, int (*nv)[4], int n_new)
{
    s_scplx *dt = S->dt;
    int ok = -1;
    s_half_cavity C1 = { .tets = { .item_size = sizeof(s_ncell *) } }, C2 = {0};
    s_hash_table adj_map = {0};

    for (int i = 0; i < n_old; i++)
        if (!dynarray_push(&C1.tets, &old[i])) goto done;
    for (unsigned w = 0; w < S->wrong.N; w++) {
        s_ncell **slot = dynarray_get_ptr(&S->wrong, w);
        for (int i = 0; i < n_old; i++) if (*slot == old[i]) *slot = NULL;
    }
    if (!remove_cavity_tets(dt, &C1, &C2, &adj_map)) goto done;

    dynarray_clear(&S->sc->new_tets);
    for (int i = 0; i < n_new; i++) {
        s_ncell *nc = malloc_ncell(dt);
        if (!nc) goto done;
        memset(nc, 0, sizeof(s_ncell));
        memcpy(nc->vertex_id, nv[i], sizeof nc->vertex_id);
        nc->mark_token = S->int_label;

        nc->next = dt->head;
        if (dt->head) dt->head->prev = nc;
        dt->head = nc;
        dt->N_ncells++;

        for (int j = 0; j < 4; j++)
            if (!dt->point2tet[nc->vertex_id[j]]) dt->point2tet[nc->vertex_id[j]] = nc;
        if (!dynarray_push(&S->sc->new_tets, &nc)) goto done;
        if (tet_is_wrong(S, nc) && !dynarray_push(&S->wrong, &nc)) goto done;
    }
    if (link_new_tets(dt, &S->sc->new_tets, &adj_map)) ok = 1;

done:
    hash_free(&adj_map);
    dynarray_free(&C1.tets);
    return ok;
}

/* The tets around the edge of local vertices i, j of nc, and the ring of vertices
 * around it: tets[k] has ring[k] and ring[k+1]. Returns how many, 0 if the edge lies
 * on a constrained face or on the boundary of the interior, or has too many. */
static int edge_ring(const s_swap *S, s_ncell *nc, int i, int j,
                     s_ncell *tets[SWAP_MAX_RING], int ring[SWAP_MAX_RING])
{
    const int u = nc->vertex_id[i], w = nc->vertex_id[j];
    int from = -1, to = -1;
    for (int k = 0; k < 4; k++) {
        if (k == i || k == j) continue;
        if (from < 0) from = nc->vertex_id[k];
        else to = nc->vertex_id[k];
    }

    int n = 0;
    s_ncell *cur = nc;
    do {
        if (n == SWAP_MAX_RING || cur->mark_token != S->int_label ||
            is_constrained_face(S->constrained, u, w, from)) return 0;
        tets[n] = cur;
        ring[n++] = from;

        cur = cur->opposite[ncell_local_id(cur, from)];
        if (!cur) return 0;
        int next = -1;
        for (int k = 0; k < 4; k++) {
            int v = cur->vertex_id[k];
            if (v != u && v != w && v != to) next = v;
        }
        from = to;
        to = next;
    } while (cur != nc);
    return n;
}

/* The tets of both ends u, w of the edge over the triangles of ring[a..b]. */
static int ring_tets(const int *ring, int split[SWAP_MAX_RING][SWAP_MAX_RING],
                     int a, int b, int u, int w, int (*nv)[4], int n)
{
    if (b < a + 2) return n;
    int k = split[a][b], A = ring[a], B = ring[b], K = ring[k];
    memcpy(nv[n++], (int[4]){ u, A, K, B }, sizeof nv[0]);
    memcpy(nv[n++], (int[4]){ w, A, B, K }, sizeof nv[0]);
    n = ring_tets(ring, split, a, k, u, w, nv, n);
    return ring_tets(ring, split, k, b, u, w, nv, n);
}

/* Remove the edge of local vertices i, j of nc: its ring is triangulated, with the
 * fewest wrong tets, and each triangle is joined to both ends of the edge.
 * 1 done, 0 no triangulation lowers the number of wrong tets, -1 failure. */
static int swap_edge(s_swap *S, s_ncell *nc, int i, int j)
{
    s_ncell *tets[SWAP_MAX_RING];
    int ring[SWAP_MAX_RING];
    const int n = edge_ring(S, nc, i, j, tets, ring);
    if (n < 3) return 0;

    const int u = nc->vertex_id[i], w = nc->vertex_id[j];
    const int g = itest_orient3d(S->dt->pred_reg, u, w, ring[0], ring[1]);
    if (g == 0) return 0;
    int n_wrong = 0;
    for (int k = 0; k < n; k++) n_wrong += tet_is_wrong(S, tets[k]);

    /* cost[a][b]: fewest wrong tets over the polygon ring[a..b], cut at split[a][b];
     * n_wrong if that is not fewer than now, or not possible. */
    int cost[SWAP_MAX_RING][SWAP_MAX_RING], split[SWAP_MAX_RING][SWAP_MAX_RING];
    for (int d = 1; d < n; d++) for (int a = 0; a + d < n; a++) {
        const int b = a + d;
        cost[a][b] = d == 1 ? 0 : n_wrong;
        for (int k = a + 1; k < b; k++) {
            int c = cost[a][k] + cost[k][b];
            if (c >= cost[a][b]) continue;
            int cu = swap_cost(S, u, ring[a], ring[k], ring[b], g);
            if (cu < 0 || c + cu >= cost[a][b]) continue;
            int cw = swap_cost(S, w, ring[a], ring[b], ring[k], g);
            if (cw < 0 || c + cu + cw >= cost[a][b]) continue;
            cost[a][b] = c + cu + cw;
            split[a][b] = k;
        }
    }
    if (cost[0][n-1] >= n_wrong) return 0;

    int nv[2 * SWAP_MAX_RING][4];
    int n_new = ring_tets(ring, split, 0, n - 1, u, w, nv, 0);
    return swap_commit(S, tets, n, nv, n_new);
}

/* Replace nc and its neighbour across face fi by the three tets around the edge that
 * joins their apexes. Returns as swap_edge. */
static int swap_face(s_swap *S, s_ncell *nc, int fi)
{
    s_ncell *nb = nc->opposite[fi];
    int f[3]; FACE_IDS(nc, fi, f);
    if (!nb || nb->mark_token != S->int_label ||
        is_constrained_face(S->constrained, f[0], f[1], f[2])) return 0;

    int a = nc->vertex_id[fi], b = -1;
    for (int k = 0; k < 4; k++) if (nb->opposite[k] == nc) b = nb->vertex_id[k];
    if (b < 0) return 0;

    const int g = itest_orient3d(S->dt->pred_reg, a, f[0], f[1], f[2]);
    if (g == 0) return 0;
    const int n_wrong = tet_is_wrong(S, nc) + tet_is_wrong(S, nb);
    int nv[3][4], cost = 0;
    for (int k = 0; k < 3; k++) {
        int x = f[k], y = f[(k+1) % 3];
        int c = swap_cost(S, a, x, y, b, g);
        if (c < 0) return 0;
        cost += c;
        memcpy(nv[k], (int[4]){ a, x, y, b }, sizeof nv[k]);
    }
    if (cost >= n_wrong) return 0;
    return swap_commit(S, (s_ncell *[2]){ nc, nb }, 2, nv, 3);
}

/* Swap away the wrong interior tets, as far as swaps can; S->wrong ends with those
 * that are left. Returns 1, 0 on failure. */
static int swap_wrong_tets(s_swap *S)
{
    for (bool progress = true; progress; ) {
        progress = false;
        dynarray_clear(&S->wrong);
        for (s_ncell *nc = S->dt->head; nc; nc = nc->next)
            if (tet_is_wrong(S, nc) && !dynarray_push(&S->wrong, &nc)) return 0;

        for (unsigned w = 0; w < S->wrong.N; w++) {
            s_ncell *nc; dynarray_get_value(&S->wrong, w, &nc);
            if (!nc) continue;
            int r = 0;
            for (int i = 0; i < 4 && !r; i++)
                for (int j = i + 1; j < 4 && !r; j++) r = swap_edge(S, nc, i, j);
            for (int fi = 0; fi < 4 && !r; fi++) r = swap_face(S, nc, fi);
            if (r < 0) return 0;
            if (r > 0) progress = true;
        }
    }
    return 1;
}

/* The interior tets incident to v or w (v == w: just one vertex), with their exact
 * orientations. Returns 1, 0 on failure. */
static int signed_star(const s_swap *S, int v, int w, s_dynarray *star)
{
    dynarray_clear(star);
    for (int s = 0; s < (v == w ? 1 : 2); s++) {
        if (vertex_star(S->dt, s ? w : v, -1, S->sc) < 0) return 0;
        for (unsigned i = 0; i < S->sc->ring.N; i++) {
            s_signed_tet t; dynarray_get_value(&S->sc->ring, i, &t.nc);
            if (t.nc->mark_token != S->int_label || (s && ncell_local_id(t.nc, v) >= 0)) continue;
            const int *u = t.nc->vertex_id;
            t.sign = itest_orient3d(S->dt->pred_reg, u[0], u[1], u[2], u[3]);
            if (!dynarray_push(star, &t)) return 0;
        }
    }
    return 1;
}

/* How many tets of the star are wrong; stops counting at limit. */
static int star_wrong(const s_swap *S, const s_dynarray *star, int limit)
{
    const s_signed_tet *t = (const s_signed_tet *)star->items;
    int n = 0;
    for (unsigned i = 0; i < star->N && n < limit; i++) {
        const int *u = t[i].nc->vertex_id;
        int o = orient_rounded(S->dt, u[0], u[1], u[2], u[3]);
        n += o == 0 || o != t[i].sign;
    }
    return n;
}

/* Move Steiner vertices v and w (v == w: just one) by 0 or +-ulps ulps in each
 * coordinate, to the first place with fewer wrong tets around them.
 * 1 done, 0 there is none, -1 failure. */
static int move_vertices(const s_swap *S, int v, int w, int ulps, s_dynarray *star)
{
    static const int dir[3] = { 0, -1, 1 };
    s_point *p = S->dt->points.p;
    const s_point pv = p[v], pw = p[w];
    const double size = fmax(fabs(pv.x), fmax(fabs(pv.y), fabs(pv.z)));
    const double h = ulps * (nextafter(size, INFINITY) - size);

    if (!signed_star(S, v, w, star)) return -1;
    const int n_wrong = star_wrong(S, star, INT_MAX);
    for (int m = 1; m < (v == w ? 27 : 729); m++) {
        p[v] = (s_point){{{ pv.x + h * dir[m%3], pv.y + h * dir[m/3%3], pv.z + h * dir[m/9%3] }}};
        if (v != w)
            p[w] = (s_point){{{ pw.x + h * dir[m/27%3], pw.y + h * dir[m/81%3], pw.z + h * dir[m/243] }}};
        if (star_wrong(S, star, n_wrong) < n_wrong) return 1;
    }
    p[v] = pv;
    p[w] = pw;
    return 0;
}

/* Move Steiner vertices of each tet in S->wrong, one or two at a time, by as few ulps
 * as possible. 1 some moved, 0 none, -1 failure. */
static int move_wrong_tets(const s_swap *S)
{
    s_dynarray star = { .item_size = sizeof(s_signed_tet) };
    int moved = 0;
    for (unsigned i = 0; i < S->wrong.N; i++) {
        s_ncell *nc; dynarray_get_value(&S->wrong, i, &nc);
        if (!tet_is_wrong(S, nc)) continue;
        const int *v = nc->vertex_id;
        int r = 0;
        for (int ulps = 1; ulps <= MOVE_MAX_ULPS && !r; ulps *= 2)
            for (int k = 0; k < 4 && !r; k++)
                for (int l = k; l < 4 && !r; l++)
                    if (is_steiner(S, v[k]) && is_steiner(S, v[l]))
                        r = move_vertices(S, v[k], v[l], ulps, &star);
        if (r < 0) { moved = -1; break; }
        if (r > 0) moved = 1;
    }
    dynarray_free(&star);
    return moved;
}

/* Repair the wrong interior tets by swaps and moves; fails if some are left: a
 * rounding that keeps all the orientations need not exist. Returns 1, 0 on failure. */
static int repair_wrong_tets(s_scplx *dt, s_hash_table *constrained, s_cdt_scratch *sc, int int_label)
{
    s_swap S = { dt, constrained, sc, int_label, { .item_size = sizeof(s_ncell *) } };
    int ok = 0;

    for (int round = 0; swap_wrong_tets(&S); round++) {
        if (S.wrong.N == 0) { ok = 1; break; }
        int moved = round < MOVE_MAX_ROUNDS ? move_wrong_tets(&S) : 0;
        if (moved < 0) break;
        if (moved == 0) {
            char why[96];
            snprintf(why, sizeof why, "%u interior tet(s) flat or inverted once the Steiner points are rounded",
                     (unsigned)S.wrong.N);
            cdt_fail(sc, why);
            break;
        }
    }
    dynarray_free(&S.wrong);
    return ok;
}

/* -----------------------------------------------------------------------
 * Removal of segment Steiner points by edge collapse
 * ----------------------------------------------------------------------- */

/* Most Steiner points on the mesh edges are not needed once the interior is
 * tetrahedralized. A Steiner point s is collapsed onto a neighbour a on the same
 * mesh edge: the tets holding both are deleted, the others get a in place of s.
 * A collapse is done only if
 *   1. the link condition holds: every simplex in both Lk(s) and Lk(a) is in
 *      Lk(sa), the boundary being closed by a virtual vertex OMEGA, and
 *   2. every tet that keeps s keeps its orientation, nonzero, with a in its place.
 * The tets then still fill the interior, but they are no longer Delaunay. */
typedef struct {
    s_scplx       *dt;
    s_cdt_scratch *sc;
    s_dynarray     star_s, star_a;  /* s_ncell* -- the tets around s and a */
    s_dynarray     ls, la, lsa;     /* int[3] -- Lk(s), Lk(a), Lk(sa) */
} s_collapse;

/* Below every vertex id. A link simplex is a sorted int[3], unused slots INT_MAX. */
enum { OMEGA = -1 };

static int link_key_cmp(const void *a, const void *b)
{
    const int *x = a, *y = b;
    for (int k = 0; k < 3; k++) if (x[k] != y[k]) return (x[k] > y[k]) - (x[k] < y[k]);
    return 0;
}

/* Push the simplex {x, y, z} and all its faces; z (or y and z) INT_MAX for an
 * edge (a vertex). Returns 1, 0 out of memory. */
static int push_closure(s_dynarray *link, int x, int y, int z)
{
    int v[3] = { x, y, z };
    sort3(&v[0], &v[1], &v[2]);
    for (int subset = 1; subset < 8; subset++) {
        int key[3] = { INT_MAX, INT_MAX, INT_MAX }, n = 0;
        for (int k = 0; k < 3; k++) if (subset >> k & 1) key[n++] = v[k];
        if (key[n - 1] != INT_MAX && !dynarray_push(link, key)) return 0;
    }
    return 1;
}

static void sort_unique(s_dynarray *link)
{
    if (link->N == 0) return;
    int (*k)[3] = link->items;
    qsort(k, link->N, sizeof k[0], link_key_cmp);
    size_t n = 1;
    for (size_t i = 1; i < link->N; i++)
        if (link_key_cmp(k[i], k[n - 1]) != 0) memcpy(k[n++], k[i], sizeof k[0]);
    link->N = n;
}

/* The tets around v, into out. Returns 1, 0 out of memory. */
static int star_into(s_collapse *C, int v, s_dynarray *out)
{
    if (vertex_star(C->dt, v, -1, C->sc) < 0) return 0;
    dynarray_clear(out);
    for (unsigned i = 0; i < C->sc->ring.N; i++)
        if (!dynarray_push(out, dynarray_get_ptr(&C->sc->ring, i))) return 0;
    return 1;
}

/* Lk(v): the face opposite v in each tet of its star and, for each boundary face
 * through v, OMEGA with the edge opposite v. Returns 1, 0 out of memory. */
static int link_of_vertex(const s_dynarray *star, int v, s_dynarray *link)
{
    dynarray_clear(link);
    for (unsigned i = 0; i < star->N; i++) {
        const s_ncell *nc = ((s_ncell **)star->items)[i];
        int kv = ncell_local_id(nc, v);
        int f[3]; FACE_IDS(nc, kv, f);
        if (!push_closure(link, f[0], f[1], f[2])) return 0;
        for (int k = 0; k < 4; k++) {
            if (k == kv || nc->opposite[k]) continue;
            int e[2], n = 0;
            for (int j = 0; j < 4; j++) if (j != k && j != kv) e[n++] = nc->vertex_id[j];
            if (!push_closure(link, OMEGA, e[0], e[1])) return 0;
        }
    }
    sort_unique(link);
    return 1;
}

/* Lk(sa), the same way: the edge opposite sa in each tet holding both, and OMEGA
 * with the third vertex of each boundary face through sa. Returns 1, 0 out of memory. */
static int link_of_edge(const s_dynarray *star_s, int s, int a, s_dynarray *link)
{
    dynarray_clear(link);
    for (unsigned i = 0; i < star_s->N; i++) {
        const s_ncell *nc = ((s_ncell **)star_s->items)[i];
        if (ncell_local_id(nc, a) < 0) continue;
        int e[2], n = 0;
        for (int k = 0; k < 4; k++)
            if (nc->vertex_id[k] != s && nc->vertex_id[k] != a) e[n++] = k;
        if (!push_closure(link, nc->vertex_id[e[0]], nc->vertex_id[e[1]], INT_MAX)) return 0;
        for (int m = 0; m < 2; m++)
            if (!nc->opposite[e[m]] && !push_closure(link, OMEGA, nc->vertex_id[e[1 - m]], INT_MAX))
                return 0;
    }
    sort_unique(link);
    return 1;
}

/* Every simplex in both Lk(s) and Lk(a) is in Lk(sa). */
static bool link_condition_holds(const s_collapse *C)
{
    const int (*ls)[3] = C->ls.items, (*la)[3] = C->la.items;
    size_t i = 0, j = 0;
    while (i < C->ls.N && j < C->la.N) {
        int c = link_key_cmp(ls[i], la[j]);
        if (c < 0) i++;
        else if (c > 0) j++;
        else {
            if (!bsearch(ls[i], C->lsa.items, C->lsa.N, sizeof ls[0], link_key_cmp)) return false;
            i++; j++;
        }
    }
    return true;
}

/* Every tet around s without a keeps its orientation, nonzero, with a in place of s. */
static bool orientations_kept(const s_scplx *dt, const s_dynarray *star_s, int s, int a)
{
    for (unsigned i = 0; i < star_s->N; i++) {
        const s_ncell *nc = ((s_ncell **)star_s->items)[i];
        if (ncell_local_id(nc, a) >= 0) continue;
        int v[4]; memcpy(v, nc->vertex_id, sizeof v);
        int before = orient_rounded(dt, v[0], v[1], v[2], v[3]);
        v[ncell_local_id(nc, s)] = a;
        if (before == 0 || orient_rounded(dt, v[0], v[1], v[2], v[3]) != before) return false;
    }
    return true;
}

static void replace_neighbour(s_ncell *nc, const s_ncell *old, s_ncell *new)
{
    if (!nc) return;
    for (int k = 0; k < 4; k++) if (nc->opposite[k] == old) nc->opposite[k] = new;
}

/* Collapse s onto a, C->star_s holding the tets around s. Returns 1 done,
 * 0 rejected (nothing changed), -1 out of memory. */
static int collapse_edge(s_collapse *C, int s, int a)
{
    s_scplx *dt = C->dt;
    /* The orientations first: far cheaper than the links, and they reject most. */
    if (!orientations_kept(dt, &C->star_s, s, a)) return 0;
    if (!star_into(C, a, &C->star_a) ||
        !link_of_vertex(&C->star_s, s, &C->ls) || !link_of_vertex(&C->star_a, a, &C->la) ||
        !link_of_edge(&C->star_s, s, a, &C->lsa))
        return -1;
    if (!link_condition_holds(C)) return 0;

    /* Delete the tets holding s and a. The face of one without s and its face
     * without a become the same face: glue their outer neighbours, which hold
     * neither s and a together, so are never deleted here. The link condition
     * leaves at least one of them. */
    s_ncell **star = C->star_s.items;
    for (unsigned i = 0; i < C->star_s.N; i++) {
        s_ncell *nc = star[i];
        int ka = ncell_local_id(nc, a);
        if (ka < 0) continue;
        s_ncell *without_s = nc->opposite[ncell_local_id(nc, s)], *without_a = nc->opposite[ka];
        replace_neighbour(without_s, nc, without_a);
        replace_neighbour(without_a, nc, without_s);
        for (int k = 0; k < 4; k++)
            if (nc->vertex_id[k] != s) dt->point2tet[nc->vertex_id[k]] = without_s ? without_s : without_a;
        if (nc->prev) nc->prev->next = nc->next; else dt->head = nc->next;
        if (nc->next) nc->next->prev = nc->prev;
        dt->N_ncells--;
        free_ncell(dt, nc);
        star[i] = NULL;
    }

    for (unsigned i = 0; i < C->star_s.N; i++)
        if (star[i]) star[i]->vertex_id[ncell_local_id(star[i], s)] = a;
    dt->point2tet[s] = NULL;
    return 1;
}

/* The nearest vertices of s's star on s's mesh edge, below and above s along it
 * (-1: none). The endpoints of the edge are at 0 and 1. */
static void segment_neighbours(const s_collapse *C, int s, int *lo, int *hi)
{
    const s_lnc_info *lnc = C->sc->lnc_info.items;
    const s_lnc_info e = lnc[s];
    double t_lo = -1.0, t_hi = 2.0;
    *lo = *hi = -1;
    for (unsigned i = 0; i < C->star_s.N; i++) {
        const s_ncell *nc = ((s_ncell **)C->star_s.items)[i];
        for (int k = 0; k < 4; k++) {
            int w = nc->vertex_id[k];
            double t;
            if (w == e.v1) t = 0.0;
            else if (w == e.v2) t = 1.0;
            else if (lnc[w].v1 == e.v1 && lnc[w].v2 == e.v2) t = lnc[w].t;
            else continue;
            if (t < e.t && t > t_lo) { t_lo = t; *lo = w; }
            if (t > e.t && t < t_hi) { t_hi = t; *hi = w; }
        }
    }
}

/* Collapse Steiner points of the interior tets until no collapse is done. The
 * removed ones stay in dt->points, unused. Returns 1, 0 out of memory. */
static int collapse_steiner_points(s_scplx *dt, s_cdt_scratch *sc)
{
    s_collapse C = { dt, sc,
                     { .item_size = sizeof(s_ncell *) }, { .item_size = sizeof(s_ncell *) },
                     { .item_size = sizeof(int[3]) }, { .item_size = sizeof(int[3]) },
                     { .item_size = sizeof(int[3]) } };
    int ok = 0;

    /* One tet of each vertex in point2tet, NULL for the unused ones. */
    for (int v = 0; v < dt->points.N; v++) dt->point2tet[v] = NULL;
    for (s_ncell *nc = dt->head; nc; nc = nc->next)
        for (int k = 0; k < 4; k++) dt->point2tet[nc->vertex_id[k]] = nc;

    const s_lnc_info *lnc = sc->lnc_info.items;
    for (bool changed = true; changed; ) {
        changed = false;
        for (int s = 4; s < dt->points.N; s++) {
            if (lnc[s].v1 < 0 || !dt->point2tet[s]) continue;
            if (!star_into(&C, s, &C.star_s)) goto done;
            int lo, hi;
            segment_neighbours(&C, s, &lo, &hi);
            int r = lo >= 0 ? collapse_edge(&C, s, lo) : 0;
            if (r == 0 && hi >= 0) r = collapse_edge(&C, s, hi);
            if (r < 0) goto done;
            if (r > 0) changed = true;
        }
    }
    ok = 1;

done:
    dynarray_free(&C.star_s); dynarray_free(&C.star_a);
    dynarray_free(&C.ls); dynarray_free(&C.la); dynarray_free(&C.lsa);
    return ok;
}

/* -----------------------------------------------------------------------
 * Public entry point
 * ----------------------------------------------------------------------- */

static s_scplx cdt_build(s_trimesh *working, double TOL, s_cdt_scratch *sc,
                         bool keep_exterior, bool collapse_steiner);

/* keep_exterior: which tets are kept (see ncell_is_deleted).  On failure, prints
 * the reason and returns an empty complex. */
s_scplx cdt_tetrahedralize(const s_trimesh *mesh, double TOL, bool keep_exterior)
{
    return cdt_tetrahedralize_with_steiner_edges(mesh, TOL, keep_exterior, false, NULL);
}

/* collapse_steiner: see collapse_steiner_points. */
s_scplx cdt_tetrahedralize_with_steiner_edges(const s_trimesh *mesh, double TOL, bool keep_exterior,
                                              bool collapse_steiner, int **out_steiner_edge)
{
    if (out_steiner_edge) *out_steiner_edge = NULL;
    if (!trimesh_is_valid(mesh)) return (s_scplx){0};

    s_trimesh working = copy_trimesh(mesh);
    if (!trimesh_is_valid(&working)) return (s_scplx){0};

    /* Lazy: each array allocates on its first push. */
    s_cdt_scratch sc = {
        .ring         = { .item_size = sizeof(s_ncell *) },
        .out_ids      = { .item_size = sizeof(int) },
        .stack        = { .item_size = sizeof(s_ncell *) },
        .in_R         = { .item_size = sizeof(s_ncell *) },
        .queue        = { .item_size = sizeof(s_ncell *) },
        .new_tets     = { .item_size = sizeof(s_ncell *) },
        .orig_bnd     = { .item_size = sizeof(int[3]) },
        .usable       = { .item_size = sizeof(int) },
        .active       = { .item_size = sizeof(int[3]) },
        .lnc_info     = { .item_size = sizeof(s_lnc_info) },
        .comm_cur     = { .item_size = sizeof(int[3]) },
        .sweep        = { .item_size = sizeof(int[3]) },
        .segs         = { .item_size = sizeof(s_seg) },
        .miss         = { .item_size = sizeof(int) },
        .seg_head     = { .item_size = sizeof(int) },
        .nbr_stamp    = { .item_size = sizeof(int) },
        .orig_edges   = { .item_size = sizeof(int[2]) },
        .face_edges   = { .item_size = sizeof(int[3]) },
        .edge_steiner = { .item_size = sizeof(s_dynarray) },
        .f_ring       = { .item_size = sizeof(int) },
        .f_lines      = { .item_size = sizeof(int) },
        .f_cover      = { .item_size = sizeof(int[3]) },
        .fl1          = { .item_size = sizeof(s_ncell *) },
        .fl2          = { .item_size = sizeof(s_ncell *) },
        .fail_fi      = -1,
    };

    s_scplx result = cdt_build(&working, TOL, &sc, keep_exterior, collapse_steiner);
    if (!result.head) {
        const char *why = sc.fail_reason[0] ? sc.fail_reason : "internal error or out of memory";
        if (sc.fail_fi >= 0) {
            const int *f = &mesh->faces[3 * sc.fail_fi];
            fprintf(stderr, "cdt_tetrahedralize: face %d (vertices %d, %d, %d) could not be recovered: %s\n",
                    sc.fail_fi, f[0], f[1], f[2], why);
        } else fprintf(stderr, "cdt_tetrahedralize: failed: %s\n", why);
    }

    /* Steiner point 4 + Nin + k lies on the input edge of lnc_info[4 + Nin + k]. */
    if (result.head && out_steiner_edge) {
        const int first = 4 + mesh->points.N, n = result.points.N - first;
        int *se = (n >= 0 && sc.lnc_info.N == (unsigned)result.points.N)
                ? malloc(sizeof(int) * (size_t)(2 * n + 1)) : NULL;
        for (int k = 0; se && k < n; k++) {
            const s_lnc_info *info = (const s_lnc_info *)dynarray_get_ptr(&sc.lnc_info, (size_t)(first + k));
            se[2*k] = info->v1;
            se[2*k+1] = info->v2;
        }
        if (se) *out_steiner_edge = se;
        else free_complex(&result);
    }

    cdt_scratch_free(&sc);
    free_trimesh(&working);

    /* The build ran in exact_ids mode against a s_implicit_pred_reg that is
     * destroyed once construction finishes (see cdt_build). Reset the
     * returned complex to coordinate predicates so it is safe to walk /
     * point-locate afterwards (dtp_orient in exact mode would dereference the
     * freed registry). */
    result.exact_ids = 0;
    result.pred_reg = NULL;
    return result;
}

s_tetmesh tetrahedralize_trimesh(const s_vor3d_opts *opts, const s_trimesh *mesh)
{
    s_scplx C = cdt_tetrahedralize(mesh, opts ? opts->tol_dup : 0.0, false);
    return tetmesh_from_scplx(&C, NULL);
}

/* Recover one missing facet (corners va,vb,vc; boundary vertices ring): cavity
 * expansion when the two half local DTs agree on the middle wall, a mixed commit
 * when they do not, gift-wrapping when an expansion fails. On success the DT
 * faces now tiling the facet are marked constrained. Returns 1 on success, 0 on
 * failure (the caller abandons the build). */
static int recover_facet(s_scplx *dt, s_hash_table *constrained,
                         int va, int vb, int vc, const s_dynarray *ring,
                         s_cdt_scratch *sc)
{
    int ok = 0;
    s_half_cavity C1 = {0}, C2 = {0};
    s_scplx ldt1 = {0}, ldt2 = {0};
    int *l2g1 = NULL, *l2g2 = NULL, n1 = 0, n2 = 0;
    int ok1 = 0, ok2 = 0;
    bool walls_agree = false;
    s_dynarray onp = {0};

    if (!build_half_cavities(dt, va, vb, vc, ring, &C1, &C2, sc)) goto done;
    if (C1.tets.N == 0 || C2.tets.N == 0) {
        /* In a valid mesh some tet crosses a missing facet, on both sides. */
        cdt_fail(sc, "no tet crosses it (does the mesh intersect itself?)");
        goto done;
    }

    /* Expansion + wall-agreement loop.  The two half local DTs induce
     * the same middle wall iff they triangulate the SAME on-plane
     * vertex set in the same (global, sorted) order: expansion can add
     * an on-plane vertex to one half only, making the walls disagree
     * legitimately.  When that happens, inject the union of on-plane
     * vertices into both pristine halves and re-expand: both 2D point
     * sets then match and the tie-breaking (sorted l2g + symbolic
     * insphere) is identical, so the walls must agree. */
    onp = dynarray_initialize(sizeof(int), 16);
    if (!onp.items) goto done;
    for (int sync_try = 0; sync_try < 3; sync_try++) {
        if (sync_try > 0) {
            /* fresh pristine cavities + the on-plane union */
            if (ldt1.head) { free_complex(&ldt1); ldt1 = (s_scplx){0}; }
            if (ldt2.head) { free_complex(&ldt2); ldt2 = (s_scplx){0}; }
            free(l2g1); l2g1 = NULL;
            free(l2g2); l2g2 = NULL;
            half_cavity_free(&C1); half_cavity_free(&C2);
            if (!build_half_cavities(dt, va, vb, vc, ring, &C1, &C2, sc)) goto done;
            for (unsigned q = 0; q < onp.N; q++) {
                int v; dynarray_get_value(&onp, q, &v);
                if (!iarr_contains(&C1.verts, v) && !dynarray_push(&C1.verts, &v)) goto done;
                if (!iarr_contains(&C2.verts, v) && !dynarray_push(&C2.verts, &v)) goto done;
            }
        }

        ok1 = try_cavity_expansion(dt, &C1, va, vb, vc, +1, constrained,
                                   &ldt1, &l2g1, &n1, sc);
        ok2 = ok1 ? try_cavity_expansion(dt, &C2, va, vb, vc, -1, constrained,
                                         &ldt2, &l2g2, &n2, sc)
                  : 0;
        if (!(ok1 && ok2)) break;

        /* Prune each local DT to its inside-the-cavity tets; failure
         * here means the walls do not close (treat like a failed
         * expansion -> gift-wrap path). */
        if (!ldt_cavity_tets(&ldt1, l2g1, &C1, va, vb, vc, &sc->fl1) ||
            !ldt_cavity_tets(&ldt2, l2g2, &C2, va, vb, vc, &sc->fl2)) {
            ok2 = 0;
            break;
        }

        walls_agree = middle_walls_agree(dt->pred_reg, &sc->fl1, l2g1, &sc->fl2, l2g2,
                                         &C1, &C2, va, vb, vc);
        if (walls_agree) break;

        /* Collect the on-plane union; if it grew, sync and retry. */
        bool grew = false;
        for (int half = 0; half < 2; half++) {
            const int *l2g = half ? l2g2 : l2g1;
            const int  n  = half ? n2 : n1;
            for (int q = 0; q < n; q++) {
                int v = l2g[q];
                if (itest_orient3d(dt->pred_reg, va, vb, vc, v) != 0) continue;
                if (iarr_contains(&onp, v)) continue;
                if (!dynarray_push(&onp, &v)) goto done;
                /* growth only counts if the OTHER half lacks it */
                const s_dynarray *other = half ? &C1.verts : &C2.verts;
                if (!iarr_contains(other, v)) grew = true;
            }
        }
        if (!grew) break;   /* sets already equal: give up to mixed commit */
    }
    dynarray_free(&onp);

    int face_ok;
    if (ok1 && ok2 && walls_agree) {
        face_ok = commit_cavity_expansion(dt, &C1, &sc->fl1, l2g1,
                                          &C2, &sc->fl2, l2g2, sc);
    } else if (ok1 && ok2) {
        /* On failure the cavity is already removed; abandoning the whole
         * build is the only sound continuation. */
        face_ok = commit_mixed(dt, &C1, &sc->fl1, l2g1, &C2, -1, va, vb, vc, sc);
    } else {
        /* try_cavity_expansion GROWS C1/C2 in place (appends verts/tets,
         * rebuilds boundary) -- so after a partial success (e.g. ok1=1,
         * ok2=0) they no longer hold the original Tf region gift_wrap_face
         * expects; an expansion that crossed a mesh-surface face even
         * pulls a ghost/sentinel vertex into the usable set and dead-ends
         * the gift-wrap.  Rebuild the pristine half-cavities first. */
        half_cavity_free(&C1); half_cavity_free(&C2);
        if (!build_half_cavities(dt, va, vb, vc, ring, &C1, &C2, sc)) goto done;
        face_ok = gift_wrap_face(dt, &C1, &C2, va, vb, vc, sc);
    }
    if (ldt1.head) free_complex(&ldt1);
    free(l2g1); l2g1 = NULL;
    if (ldt2.head) free_complex(&ldt2);
    free(l2g2); l2g2 = NULL;
    if (!face_ok) goto done;

    /* Safety net: a "successful" recovery that did not actually produce the
     * facet would make the outer loop retry the same cavity forever. */
    bool conforms = false;
    if (!facet_conforming(dt, ring, sc, &conforms)) goto done;
    if (!conforms) {
        cdt_fail(sc, "its recovery did not produce it");
        goto done;
    }

    /* facet_conforming just refilled f_cover with the DT faces tiling the facet. */
    for (unsigned ci = 0; ci < sc->f_cover.N; ci++) {
        const int *t = (const int *)dynarray_get_ptr(&sc->f_cover, ci);
        mark_constrained_face(constrained, t[0], t[1], t[2]);
    }
    ok = 1;

done:
    if (ldt1.head) free_complex(&ldt1);
    if (ldt2.head) free_complex(&ldt2);
    free(l2g1); free(l2g2);
    dynarray_free(&onp);
    half_cavity_free(&C1); half_cavity_free(&C2);
    return ok;
}

/* The CDT (all three stages) of the working mesh.  On failure returns an empty
 * complex; sc->fail_fi and sc->fail_reason say why.  The working mesh is mutated:
 * its points become the DT's (Steiner points added). */
static s_scplx cdt_build(s_trimesh *working, double TOL, s_cdt_scratch *sc,
                         bool keep_exterior, bool collapse_steiner)
{
    s_scplx dt = {0};
    s_hash_table constrained = {0};

    /* DT + segment recovery, in exact-id mode -- ONE exact geometry
     * end-to-end.  The builder and facet recovery (blocker test, cavity expansion,
     * gift-wrap) all reason on a s_implicit_pred_reg by vertex id, over
     * the true implicit LNC Steiner positions.  (The float DT builder remains
     * for the Voronoi seed / weighted paths; only the CDT is exact.) */
    itest_init();  /* FPU rounding mode; idempotent */
    s_dt_builder b = dt_builder_begin_exact(&working->points, TOL, NULL, NULL, NULL, NULL, 0, true);
    if (!b._stack) return (s_scplx){0};

    /* A duplicate vertex was dropped, maybe the copy the faces use: insert in mesh
     * order instead, which keeps the first one. */
    bool dropped = false;
    for (int i = 4; i < b.dt.points.N && !dropped; i++) dropped = b._ignored[i];
    if (dropped) {
        dt = dt_builder_end(&b, true, NULL, NULL, 0);
        itest_registry_destroy(dt.pred_reg);
        free_complex(&dt);
        dt = (s_scplx){0};
        b = dt_builder_begin_exact(&working->points, TOL, NULL, NULL, NULL, NULL, 0, false);
        if (!b._stack) return (s_scplx){0};
    }

    if (!segment_recovery(&b, working, sc)) {
        dt = dt_builder_end(&b, false, NULL, NULL, 0);
        goto fail;
    }

    /* Keep the big tetra: the CDT relies on sentinels staying at indices 0-3
     * (real vertices at working_vertex+4) for the +4 indexing convention and
     * for the classification's ghost-tet detection (vertex_id < 4).  Building with
     * keep_big_tetra=false would compact point indices to 0-based and shrink
     * point2tet, making every +4 access out of bounds. */
    dt = dt_builder_end(&b, true, NULL, NULL, 0);
    if (!dt.head) goto fail;

    /* Sync working->points with the DT point set (0-based: skip sentinels),
     * so faces indices stay aligned and segment-recovery Steiner coords are present. */
    {
        int n_real = dt.points.N - 4;
        s_point *p = malloc((size_t)n_real * sizeof(s_point));
        if (!p) goto fail;
        memcpy(p, dt.points.p + 4, (size_t)n_real * sizeof(s_point));
        free(working->points.p);
        working->points.p = p;
        working->points.N = n_real;
    }

    /* Facet recovery: the paper's Algorithm 2 outer loop. */
    if (!hash_init(&constrained, sizeof(int[3]), sizeof(int),
                   (size_t)(working->Nf * 4 + 1), (size_t)(working->Nf * 2),
                   face_triple_hash, face_triple_eq, NULL))
        goto fail;

    int pass = 0;
    bool any_missing = true;
    while (any_missing) {
        any_missing = false;

        /* Guard against surgeries ping-ponging (face A's recovery breaking
         * face B and vice versa). */
        if (++pass > 30) {
            cdt_fail(sc, "too many recovery passes");
            for (int fi = 0; fi < working->Nf && sc->fail_fi < 0; fi++) {
                int corner[3] = { working->faces[fi*3]   + 4,
                                  working->faces[fi*3+1] + 4,
                                  working->faces[fi*3+2] + 4 };
                if (!facet_ring(sc, fi, corner)) continue;
                bool conf = false;
                if (!facet_conforming(&dt, &sc->f_ring, sc, &conf) || !conf) sc->fail_fi = fi;
            }
            goto fail;
        }

        for (int fi = 0; fi < working->Nf; fi++) {
            /* working->faces is 0-based; DT vertex indices are +4 (sentinels at 0-3). */
            int corner[3] = { working->faces[fi*3]   + 4,
                              working->faces[fi*3+1] + 4,
                              working->faces[fi*3+2] + 4 };

            /* The constraint unit is the FACET: this triangle plus the Steiners
             * segment recovery put on its edges.  Its region is still exactly
             * the triangle, but in the DT it may be tiled by several faces, and
             * ANY tiling is acceptable (membership below), so no tiling is
             * prescribed anywhere -- the recovery walls emerge from the fills. */
            bool conforms = false;
            if (!facet_ring(sc, fi, corner) ||
                !facet_conforming(&dt, &sc->f_ring, sc, &conforms)) {
                sc->fail_fi = fi;
                goto fail;
            }
            if (conforms) {
                for (unsigned ci = 0; ci < sc->f_cover.N; ci++) {
                    const int *t = (const int *)dynarray_get_ptr(&sc->f_cover, ci);
                    mark_constrained_face(&constrained, t[0], t[1], t[2]);
                }
                continue;
            }
            any_missing = true;
            if (!recover_facet(&dt, &constrained, corner[0], corner[1], corner[2],
                               &sc->f_ring, sc)) {
                sc->fail_fi = fi;
                goto fail;
            }
        }
    }

    /* Interior/exterior classification. */
    int ext_label, int_label;
    label_interior_exterior(&dt, &constrained, sc, &ext_label, &int_label);
    if (!repair_wrong_tets(&dt, &constrained, sc, int_label)) goto fail;
    delete_exterior(&dt, keep_exterior, ext_label, int_label);
    if (collapse_steiner && !keep_exterior && !collapse_steiner_points(&dt, sc)) {
        cdt_fail(sc, "out of memory");
        goto fail;
    }

    hash_free(&constrained);
    itest_registry_destroy(dt.pred_reg);
    return dt;

fail:
    hash_free(&constrained);
    itest_registry_destroy(dt.pred_reg);
    free_complex(&dt);
    return (s_scplx){0};
}
