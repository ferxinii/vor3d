/* Non-convex route of vdiagram_from_seeds: clip every cell against the domain's
 * CDT tets, then (optionally) merge stray components into neighbouring cells. */
#include "clip.h"
#include "hlibs/dynarray.h"
#include "trimesh.h"
#include "lp.h"                    /* lp3_feasible, lp3_point_*, lp3_vcell_maybe_hits_* (geometry) */
#include "predicates_lp.h"         /* raw lp2_* / lp3_* predicates */
#include "predicates_lp_power.h"   /* raw power_lp2_* / power_lp3_* predicates */
#include "predicates_basic.h"      /* orient3d */
#include "surf_vkey.h"             /* combinatorial vertex keys + per-cell surface assembly */
#include "piece_comb.h"            /* exact piece face lattice from incidence */

#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

/* Exact incidence of a candidate vertex of (cell s) ^ tet: s_vlabel.fmask (the tet
 * faces it lies on) + s_vlabel.bis (EVERY neighbour bisector of s it lies on).
 * Each category fills both completely from its exact evidence; inc_key then derives
 * the key from the incidence alone (minimal CDT simplex x minimal Voronoi feature),
 * so every construction of one point in every tet/piece of the cell gets one key. */
/* Memo of completed clusters: within a cell, the local reference set (k4 or c3) fixes
 * the sphere/circle, so the walk runs once per cluster per cell. Kept for the whole
 * clip, because the main loop visits a cell once per tet. */
struct inc_memo {
    int *head;                    /* [N] (owned): the cell's first entry + 1, 0 none */
    s_dynarray e;                 /* int32[10]: next + 1, rank, local ref[4], global ref[4] */
};

struct inc_ctx {
    int s;
    const s_points *seeds; const double *w;
    const int *nbr; int NB;
    const int *tet_vids;          /* NULL: no tet (interior whole-cell hull) */
    int coinc[4];                 /* partner whose bisector contains tet face f, -1 none */
    long *ovf;                    /* per-call count of labels that overflowed bis[] */
    const s_cell_adjacency *adj;   /* cluster walk (inc_cluster_walk) */
    const uint8_t *degen;         /* [seed] in a >= 5-cospherical Delaunay cell (NULL: none) */
    struct inc_memo *memo;
};

/* Close the incidence under tet face f == bisector {s, coinc[f]}.  Assumes
 * that no two bisectors of s coincide: the middle one of the three collinear
 * seeds would have a flat power cell, and the DT tie rule makes it redundant. */
static void inc_close(s_vlabel *lb, const struct inc_ctx *X)
{
    if (!X->tet_vids) return;
    for (int f = 0; f < 4; f++) {
        int t = X->coinc[f];
        if (t < 0) continue;
        if (lb->fmask & (1u << f)) vlabel_add_bis(lb, t);
        else if (vlabel_has_bis(lb, t)) lb->fmask |= (uint8_t)(1u << f);
    }
}

/* Is seed u exactly on the cluster's sphere (rank 3, through ref[0..3]) or circle
 * (rank 2, through ref[0..2])? Weighted: orthosphere / orthocircle. */
static int inc_on_cluster(int u, int rank, const int32_t ref[4], const struct inc_ctx *X)
{
    const s_point *P = X->seeds->p;
    if (rank == 3) {
        s_point sph[4] = { P[ref[0]], P[ref[1]], P[ref[2]], P[ref[3]] };
        if (!X->w) return test_insphere(sph, P[u]) == 0;
        double w[4] = { X->w[ref[0]], X->w[ref[1]], X->w[ref[2]], X->w[ref[3]] };
        return test_orthosphere(4, sph, w, P[u], X->w[u]) == 0;
    }
    if (!X->w) return test_points_concyclic(P[ref[0]], P[ref[1]], P[ref[2]], P[u]);
    return test_points_coorthocircular(P[ref[0]], X->w[ref[0]], P[ref[1]], X->w[ref[1]],
                                       P[ref[2]], X->w[ref[2]], P[u], X->w[u]);
}

/* Complete a degenerate cluster C[0..n) (all on the sphere/circle through ref) by a
 * walk over DT edges: the Delaunay cell (polytope) or face (polygon) of the cluster
 * is triangulated by the DT, so its boundary edges connect every member. Members
 * that are not neighbours of the cell's seed are found this way, which makes the
 * key independent of the cell. Returns the new count, -1 if over INC_CLUSTER_MAX. */
#define INC_CLUSTER_MAX 64
static int inc_cluster_walk(int32_t *C, int n, int rank, const int32_t ref[4],
                            const struct inc_ctx *X)
{
    const s_cell_adjacency *adj = X->adj;
    for (int h = 0; h < n; h++) {
        int m = C[h];
        for (int k = adj->offset[m]; k < adj->offset[m + 1]; k++) {
            int u = adj->neighbor[k], seen = 0;
            for (int i = 0; i < n && !seen; i++) seen = (C[i] == u);
            if (seen || !inc_on_cluster(u, rank, ref, X)) continue;
            if (n == INC_CLUSTER_MAX) return -1;
            C[n++] = u;
        }
    }
    return n;
}

/* Replace the cell-local reference set ref of a degenerate cluster (rank 3: the
 * independent 4 of E; rank 2: s + two smallest partners, ref[3] = -1) by the
 * cluster's canonical one: complete E by inc_cluster_walk, then the smallest
 * independent 4 (sphere) or the 3 smallest members (circle). Memoised per cell.
 * Returns 0 if the cluster exceeds INC_CLUSTER_MAX (printed). */
static int inc_cluster_canon(int32_t ref[4], int rank, const int32_t *E, int ne,
                             const struct inc_ctx *X)
{
    struct inc_memo *M = X->memo;
    for (int i = M->head[X->s]; i; ) {
        const int32_t *m = (const int32_t *)M->e.items + 10 * (size_t)(i - 1);
        if (m[1] == rank && !memcmp(m + 2, ref, 4 * sizeof(int32_t))) {
            memcpy(ref, m + 6, 4 * sizeof(int32_t));
            return 1;
        }
        i = m[0];
    }
    int32_t m[10] = { M->head[X->s], rank, ref[0], ref[1], ref[2], ref[3] };
    int32_t C[INC_CLUSTER_MAX];
    memcpy(C, E, (size_t)ne * sizeof(int32_t));
    int n = inc_cluster_walk(C, ne, rank, ref, X);
    if (n < 0) {
        fprintf(stderr, "vdiagram_from_seeds: seed %d: degenerate cluster > %d seeds\n", X->s, INC_CLUSTER_MAX);
        return 0;
    }
    for (int i = 1; i < n; i++) {                         /* sort ascending */
        int32_t x = C[i]; int j = i - 1;
        while (j >= 0 && C[j] > x) { C[j+1] = C[j]; j--; }
        C[j+1] = x;
    }
    if (rank == 3) seed_indep4(C, n, X->seeds, ref);
    else { ref[0] = C[0]; ref[1] = C[1]; ref[2] = C[2]; ref[3] = -1; }
    memcpy(m + 6, ref, 4 * sizeof(int32_t));
    if (dynarray_push(&M->e, m))                          /* on failure: no memo, still correct */
        M->head[X->s] = (int)M->e.N;
    return 1;
}

/* Key + cdt[] from the incidence (fmask, bis) alone:
 *   CDT simplex  = the tet vertices on every face in fmask (vertex/edge/face/none);
 *   Voronoi feature = rank of the partner normals {t - s}: 3 vertex, 2 edge, 1 face.
 *   CDT vertex          -> TV(v)
 *   Voronoi vertex      -> VV(lexicographically smallest affinely independent 4-subset
 *                             of the cluster; exact orient3d; need not contain s)
 *   CDT edge x V. edge  -> EE(three smallest cluster members, edge)
 *   CDT face x V. edge  -> EF(three smallest cluster members, face)
 *   CDT edge x V. face  -> VB(edge, s, t)
 * Cluster = {s} + bis, completed by inc_cluster_walk when s is degen (bis only holds
 * the neighbours of s), so the same point gets the same key in every cell.
 * Any other combination is not a vertex (inconsistent incidence): returns 0 and
 * leaves the key unchanged (the caller pre-sets its construction key). */
static int inc_key(s_vlabel *lb, const struct inc_ctx *X)
{
    int32_t E[SV_NBIS + 1];
    int ne = 0;
    E[ne++] = X->s;
    for (int k = 0; k < SV_NBIS; k++) if (lb->bis[k] >= 0) E[ne++] = lb->bis[k];
    for (int i = 1; i < ne; i++) {                        /* sort ascending */
        int32_t x = E[i]; int j = i - 1;
        while (j >= 0 && E[j] > x) { E[j+1] = E[j]; j--; }
        E[j+1] = x;
    }
    int32_t P[SV_NBIS]; int np = 0;                       /* partners, ascending */
    for (int i = 0; i < ne; i++) if (E[i] != X->s) P[np++] = E[i];

    uint8_t fm = X->tet_vids ? (uint8_t)(lb->fmask & 0xF) : 0;
    int pc = __builtin_popcount(fm);
    int32_t c[3] = { -1, -1, -1 }; int nc = 0;
    if (pc) for (int j = 0; j < 4; j++) if (!(fm & (1u << j))) c[nc++] = X->tet_vids[j];
    vk_sort3(&c[0], &c[1], &c[2]);                        /* -1s first ... */
    int32_t cs[3] = { -1, -1, -1 };                       /* ... so compact them */
    for (int i = 0, k = 0; i < 3; i++) if (c[i] >= 0) cs[k++] = c[i];

    s_vkey key;
    if (pc == 3) {
        key = vkey_TV(cs[0]);
    } else {
        int32_t k4[4] = { 0 };
        int vv = seed_indep4(E, ne, X->seeds, k4);
        int rank = vv ? 3 : (np >= 2 ? 2 : np);
        int32_t c3[3] = { X->s, np > 0 ? P[0] : -1, np > 1 ? P[1] : -1 };
        if (rank >= 2 && X->degen && X->degen[X->s]) {
            int32_t ref[4] = { k4[0], k4[1], k4[2], k4[3] };
            if (rank == 2) { ref[0] = c3[0]; ref[1] = c3[1]; ref[2] = c3[2]; ref[3] = -1; }
            if (!inc_cluster_canon(ref, rank, E, ne, X)) {  /* fails the surface (as bis[] ovf) */
                lb->ovf = 255;
                return 0;
            }
            if (rank == 3) memcpy(k4, ref, sizeof(k4));
            else memcpy(c3, ref, sizeof(c3));
        }
        if      (rank == 3)              key = vkey_VV(k4[0], k4[1], k4[2], k4[3]);
        else if (rank == 2 && pc == 2)   key = vkey_EE(c3[0], c3[1], c3[2], cs[0], cs[1]);
        else if (rank == 2 && pc == 1)   key = vkey_EF(c3[0], c3[1], c3[2], cs[0], cs[1], cs[2]);
        else if (rank == 1 && pc == 2)   key = vkey_VB(cs[0], cs[1], X->s, P[0]);
        else return 0;
    }
    lb->key = key;
    memcpy(lb->cdt, cs, sizeof(cs));
    return 1;
}

/* Close + key in one call (every candidate goes through this). A label whose
 * partner list overflowed is reported here, where the context is known: the first
 * 10 per clip_cdt_domain call get a detail line, all are counted for the summary. */
static void inc_finish(s_vlabel *lb, const struct inc_ctx *X, const char *what)
{
    inc_close(lb, X);
    inc_key(lb, X);
    if (!lb->ovf || !X->ovf) return;
    if (++*X->ovf > 10) return;
    if (X->tet_vids)
        fprintf(stderr, "SV_NBIS overflow: seed %d tet %d %d %d %d %s: %d%s partners, kept %d\n",
                X->s, X->tet_vids[0], X->tet_vids[1], X->tet_vids[2], X->tet_vids[3], what,
                SV_NBIS + lb->ovf, lb->ovf == 255 ? "+" : "", SV_NBIS);
    else
        fprintf(stderr, "SV_NBIS overflow: seed %d interior cell %s: %d%s partners, kept %d\n",
                X->s, what, SV_NBIS + lb->ovf, lb->ovf == 255 ? "+" : "", SV_NBIS);
}

/* Per-cell scratch of the non-convex clip, created once per clip_cdt_domain call
 * and emptied by each cell (avoids 4 mallocs per cell/tet). */
struct clip_cellbuf {
    s_dynarray pts;    /* s_point: candidate vertices */
    s_dynarray cand;   /* s_vlabel: labels aligned with pts */
    s_dynarray vsg;    /* int8: tet-vertex x bisector signs */
    s_dynarray fsg;    /* int8: Voronoi-vertex x tet-face signs, 4 per vertex */
    int **e2v;         /* [N] (owned): per boundary cell, see cell_arrays */
    s_dynarray pool;   /* int32: stored clusters, see cluster_store */
    long ovf;          /* labels whose partner list overflowed SV_NBIS (inc_finish) */
    const s_cell_adjacency *adj;
    uint8_t *degen;    /* [N] (owned): seed_degenerate_flags */
    struct inc_memo memo;
};
#define CLIP_CELLBUF_INIT { { .item_size = sizeof(s_point) }, { .item_size = sizeof(s_vlabel) }, \
                            { .item_size = 1 }, { .item_size = 1 }, NULL, \
                            { .item_size = sizeof(int32_t) }, 0, NULL, NULL, \
                            { NULL, { .item_size = 10 * sizeof(int32_t) } } }
#define CLIP_CELLBUF_FREE(cb) do { dynarray_free(&(cb).pts); dynarray_free(&(cb).cand);  \
        dynarray_free(&(cb).vsg); dynarray_free(&(cb).fsg); \
        dynarray_free(&(cb).pool); \
        if ((cb).e2v) for (int i_ = 0; i_ < (cb).adj->N; i_++) free((cb).e2v[i_]); \
        free((cb).e2v); (cb).e2v = NULL; free((cb).degen); (cb).degen = NULL; \
        free((cb).memo.head); (cb).memo.head = NULL; dynarray_free(&(cb).memo.e); } while (0)

/* Emit the outward facet fans of an exact piece lattice (pts/L = the candidates
 * it was built from) into the cell accumulator `acc`: its vertices, then the fans, each
 * triangle tagged with its supporting plane: bisector {seed_id, t} or the GLOBAL
 * CDT face of local tet face f (tet_vids; NULL for an interior whole cell, whose
 * facets are all bisectors). Interior faces cancel in build_cell_surface. nbr:
 * the bisector partner, -1 on tet faces with bit set in bmask (domain boundary),
 * also when the face lies in a bisector. Returns 1 OK, 0 allocation error. */
static int pcomb_emit(const s_pcomb *C, const s_point *pts, const s_vlabel *L,
                      int seed_id, const int *tet_vids, unsigned bmask, s_surf_acc *acc)
{
    int base = (int)acc->vtx.N;
    for (int v = 0; v < C->nv; v++) {
        int r = C->vrep[v];
        int nb = 0;
        for (int k = 0; k < SV_NBIS; k++) nb += L[r].bis[k] >= 0;
        s_surf_vtx sv = { .key = L[r].key, .p = pts[r], .nbis = (uint8_t)nb };
        if (!dynarray_push(&acc->vtx, &sv)) return 0;
    }
    for (int f = 0; f < C->nf; f++) {
        int c = C->fplane[f];
        s_pkey plane;
        if (c >= 0) plane = pkey_bis(seed_id, c);
        else {
            int fv[3]; lp3_face_idx(-1 - c, fv);
            plane = pkey_face(tet_vids[fv[0]], tet_vids[fv[1]], tet_vids[fv[2]]);
        }
        int o = C->foff[f], k = C->foff[f+1] - o;
        for (int i = 1; i + 1 < k; i++) {
            s_surf_tri tri;
            tri.plane = plane;
            tri.nbr   = c >= 0 && !(C->fcoinc[f] >= 0 && (bmask >> C->fcoinc[f] & 1u)) ? c : -1;
            tri.v[0] = base + C->fv[o]; tri.v[1] = base + C->fv[o+i]; tri.v[2] = base + C->fv[o+i+1];
            if (!dynarray_push(&acc->tri, &tri)) return 0;
        }
    }
    return 1;
}

/* A piece whose exact lattice could not be built: surfaces would be wrong, so
 * the whole vdiagram_from_seeds call fails (never return output known to be wrong). */
static void pcomb_fail_msg(const s_pcomb *C, int seed_id, const int *tet_vids)
{
    const char *why = C->status == PC_INCOMPLETE ? "a vertex has more than SV_NBIS bisector partners"
                    : C->why ? C->why : "?";
    if (tet_vids)
        fprintf(stderr, "vdiagram_from_seeds: exact surface of cell %d in tet %d %d %d %d failed (%s); "
                "no diagram returned\n", seed_id, tet_vids[0], tet_vids[1], tet_vids[2], tet_vids[3], why);
    else
        fprintf(stderr, "vdiagram_from_seeds: exact surface of interior cell %d failed (%s); "
                "no diagram returned\n", seed_id, why);
}

enum { SIGN_UNSET = 2 };     /* cached sign not computed yet */

/* Per-cell arrays, built on the cell's first clip. One block owned by cb->e2v[seed_id]. */
struct cell_arrays {
    int *e2v;         /* [2*n_edge] the two ends of every Voronoi edge as local Voronoi-vertex
                         indices (-1: infinite or not listed) */
    int *vcl, *ecl;   /* [n_vtx], [n_edge] lazy cluster slots, see cluster_store */
    int8_t *delta;    /* [n_vtx] lazy signs of orient3d(t1,t2,t3,s) of the Voronoi vertices */
};

/* Returns 0 on allocation error. */
static int cell_arrays(struct clip_cellbuf *cb, int seed_id,
                       const int *vor_vtx, int n_vtx, const int *vor_edge, int n_edge,
                       struct cell_arrays *out)
{
    size_t nv = (size_t)n_vtx, ne = (size_t)n_edge;
    int *e2v = cb->e2v[seed_id];
    int built = e2v != NULL;
    if (!built && !(e2v = malloc((3*ne + nv) * sizeof(int) + nv + 1))) return 0;
    out->e2v = e2v;
    out->vcl = e2v + 2*ne;
    out->ecl = out->vcl + nv;
    out->delta = (int8_t *)(out->ecl + ne);
    if (built) return 1;
    for (int ei = 0; ei < n_edge; ei++) for (int q = 0; q < 2; q++) {
        int j1 = vor_edge[4*ei+0], j2 = vor_edge[4*ei+1], ap = vor_edge[4*ei+2+q];
        int end = -1;
        for (int vi = 0; vi < n_vtx && ap >= 0 && end < 0; vi++) {
            int m = 0;
            for (int k = 0; k < 3; k++) {
                int t = vor_vtx[3*vi+k];
                m += (t == j1 || t == j2 || t == ap);
            }
            if (m == 3) end = vi;
        }
        e2v[2*ei+q] = end;
    }
    for (int i = 0; i < n_vtx + n_edge; i++) out->vcl[i] = -1;     /* vcl and ecl */
    memset(out->delta, SIGN_UNSET, nv);
    cb->e2v[seed_id] = e2v;
    return 1;
}

/* Store a cluster's extra partners x[0..n) and the number dropped by SV_NBIS. *slot:
 * -1 not computed, 0 none, else the offset in cb->pool of {n, ndrop, x...}. Returns 0 on
 * allocation error. */
static int cluster_store(struct clip_cellbuf *cb, const int32_t *x, int n, int ndrop, int *slot)
{
    if (n == 0 && ndrop == 0) { *slot = 0; return 1; }
    s_dynarray *P = &cb->pool;
    if (!dynarray_ensure_capacity(P, (size_t)P->N + 3 + (size_t)n)) return 0;
    int32_t *it = P->items;
    if (P->N == 0) it[P->N++] = 0;                        /* offset 0 = none */
    int off = (int)P->N;
    it[off] = n; it[off+1] = ndrop;
    memcpy(it + off + 2, x, (size_t)n * sizeof(int32_t));
    P->N += 2 + (unsigned)n;
    *slot = off;
    return 1;
}

static void cluster_add(s_vlabel *lb, const struct clip_cellbuf *cb, int slot)
{
    if (slot <= 0) return;
    const int32_t *c = (const int32_t *)cb->pool.items + slot;
    for (int i = 0; i < c[0]; i++) vlabel_add_bis(lb, c[2+i]);
    vlabel_add_ovf(lb, c[1]);
}

/* vlabel_add_sphere_cluster with its extra partners stored in *slot (of the Voronoi
 * vertex {s,j1,j2,j3}, in any order). lb holds nothing but j1,j2,j3. Returns 0 on
 * allocation error. */
static int vertex_cluster(s_vlabel *lb, struct clip_cellbuf *cb, int *slot,
                          int s, int j1, int j2, int j3, const s_points *seeds,
                          const double *weights, const int *nbr, int NB)
{
    if (*slot < 0) {
        s_vlabel c = vlabel_make3(lb->key, 0, -1, -1, -1);
        vlabel_add_sphere_cluster(&c, s, j1, j2, j3, seeds, weights, nbr, NB);
        int n = 0;
        while (n < SV_NBIS - 3 && c.bis[3+n] >= 0) n++;
        if (!cluster_store(cb, c.bis + 3, n, c.ovf, slot)) return 0;
    }
    vlabel_add_bis(lb, j1); vlabel_add_bis(lb, j2); vlabel_add_bis(lb, j3);
    cluster_add(lb, cb, *slot);
    return 1;
}

/* Add canonical_edge_cluster, stored in *slot (of the Voronoi edge {s,j1,j2}), to a
 * label that holds j1 and j2. Returns 0 on allocation error. */
static int edge_cluster(s_vlabel *lb, struct clip_cellbuf *cb, int *slot,
                        int s, int j1, int j2, const s_points *seeds,
                        const double *weights, const int *nbr, int NB)
{
    if (*slot < 0) {
        int32_t cl[SV_NBIS], x[SV_NBIS];
        int ndrop = 0, n = 0;
        int ncl = canonical_edge_cluster(s, j1, j2, seeds, weights, nbr, NB, cl, &ndrop);
        for (int i = 0; i < ncl; i++) if (cl[i] != j1 && cl[i] != j2) x[n++] = cl[i];
        if (!cluster_store(cb, x, n, ndrop, slot)) return 0;
    }
    cluster_add(lb, cb, *slot);
    return 1;
}

/* Side of Voronoi vertex {s, vtx[0..2]} w.r.t. tet face f: the value of lp3_feasible
 * (SSS vs T), > 0 inside. *sgn and *delta are its caches: per (cell, tet) pair and
 * per cell. */
static int vtx_face_sign(const s_point tet[4], const int sigma_f[4], int f, s_point s,
                         const s_points *seeds, const double *weights, double s_w,
                         const int vtx[3], int8_t *sgn, int8_t *delta)
{
    if (*sgn != SIGN_UNSET) return *sgn;
    s_point t1 = seeds->p[vtx[0]], t2 = seeds->p[vtx[1]], t3 = seeds->p[vtx[2]];
    if (*delta == SIGN_UNSET)
        *delta = (int8_t)orient3d(t1.x,t1.y,t1.z, t2.x,t2.y,t2.z, t3.x,t3.y,t3.z, s.x,s.y,s.z);
    int r = sigma_f[f] * *delta;
    if (r != 0) {
        int fv[3]; lp3_face_idx(f, fv);
        s_point A = tet[fv[0]], Q = tet[fv[1]], R = tet[fv[2]];
        r *= weights
            ? power_lp3_gamma_SSS_T(s.x,s.y,s.z, t1.x,t1.y,t1.z, t2.x,t2.y,t2.z, t3.x,t3.y,t3.z,
                                    A.x,A.y,A.z, Q.x,Q.y,Q.z, R.x,R.y,R.z,
                                    s_w, weights[vtx[0]], weights[vtx[1]], weights[vtx[2]])
            : lp3_gamma_SSS_T(s.x,s.y,s.z, t1.x,t1.y,t1.z, t2.x,t2.y,t2.z, t3.x,t3.y,t3.z,
                              A.x,A.y,A.z, Q.x,Q.y,Q.z, R.x,R.y,R.z);
    }
    return *sgn = (int8_t)r;
}

/* Coordinates of Voronoi vertex {s, j1, j2, j3}; 0 iff the four seeds are coplanar. */
static int voronoi_vertex(int s, int j1, int j2, int j3, const s_points *seeds,
                          const double *w, s_point *out)
{
    return lp3_point_3bisectors(seeds->p[s], seeds->p[j1], seeds->p[j2], seeds->p[j3],
                                w ? w[s] : 0.0, w ? w[j1] : 0.0, w ? w[j2] : 0.0, w ? w[j3] : 0.0, out);
}

/* Sign of lp3_D_TSS for tet face f (vertices ascending) and bisectors s/t1, s/t2. */
static int face_D_sign(const s_point tet[4], int f, s_point s, s_point t1, s_point t2)
{
    int fv[3]; lp3_face_idx(f, fv);
    s_point A = tet[fv[0]], Q = tet[fv[1]], R = tet[fv[2]];
    return lp3_D_TSS(A.x,A.y,A.z, Q.x,Q.y,Q.z, R.x,R.y,R.z,
                     s.x,s.y,s.z, t1.x,t1.y,t1.z, t2.x,t2.y,t2.z);
}

/* Sign of det_TTS for tet edge AE and bisectors s/t1, s/t2. */
static int edge_det_sign(s_point A, s_point E, s_point s, s_point t1, s_point t2,
                         bool weighted, double s_w, double wt1, double wt2)
{
    if (weighted)
        return power_lp3_det_TTS(A.x,A.y,A.z, E.x,E.y,E.z, s.x,s.y,s.z,
                                 t1.x,t1.y,t1.z, t2.x,t2.y,t2.z, s_w, wt1, wt2);
    return lp3_det_TTS(A.x,A.y,A.z, E.x,E.y,E.z, s.x,s.y,s.z,
                       t1.x,t1.y,t1.z, t2.x,t2.y,t2.z);
}

/* Exact clip of the Voronoi cell of seed `seed_id` against one tetrahedron.
 * Enumerates the four vertex categories of (cell ^ tet) directly on the constraint
 * set { 4 tet faces T ; neighbour bisectors S }, keeping each candidate iff it is
 * feasible (lp3_feasible) against every other constraint, and hulls the survivors:
 *   (b) tet vertex in cell        (TTT vs every S)
 *   (d) tet edge ^ bisector       (TTS vs every other S; faces automatic)
 *   (a) Voronoi vertex in tet      (SSS vs 4 faces + every other S) -- circumcentre
 *   (c) Voronoi edge ^ tet face    (TSS vs other 3 faces + every other S)
 * (a)/(c) are enumerated brute-force over neighbour triples/pairs; DT-dual
 * (output-sensitive) enumeration is a later optimization. Coordinates are float;
 * every keep/drop decision is exact. pc_out: the exact face lattice of the piece
 * from the candidates' incidence (piece_comb.h), status PC_OK / PC_FLAT (empty) /
 * failure; its vrep[] index cb->pts / cb->cand, valid until the next clip with cb.
 * The caller pcomb_free()s it. Returns 1 (pc_out filled), -1 (allocation error). */
static int clip_cell_tet(int seed_id, const s_points *seeds,
                         const double *seed_weights,
                         const s_cell_adjacency *adj,
                         const int *vor_vtx, int n_vtx,   /* n_vtx * {t1,t2,t3}     */
                         const int *vor_edge, int n_edge, /* n_edge * {a,b,ap1,ap2} */
                         const s_point tet[4], const int tet_vids[4],
                         const int *owner, const char *tie,
                         int *resolved_vtx, int tet_id,
                         s_pcomb *pc_out, struct clip_cellbuf *cb)
{
    memset(pc_out, 0, sizeof(*pc_out)); pc_out->status = PC_NOMEM;
    s_point s = seeds->p[seed_id];
    double s_w = seed_weights ? seed_weights[seed_id] : 0.0;
    int NB = adj->offset[seed_id + 1] - adj->offset[seed_id];
    const int *nbr = NB ? adj->neighbor + adj->offset[seed_id] : NULL;  /* NB neighbour seed indices */

    int sigma_f[4];
    lp3_tet_face_orient(tet, sigma_f);

    s_cid3 FC[4];
    for (int f = 0; f < 4; f++) { FC[f].type = LP3_TET; FC[f].idx = f; }

    s_dynarray *pts  = &cb->pts;  pts->N  = 0;
    s_dynarray *cand = &cb->cand; cand->N = 0;   /* labels aligned with pts */
#define PUSH_CAND(PT, LB) do {                                                     \
        if (!dynarray_push(pts, &(PT)) || !dynarray_push(cand, &(LB))) goto err;  \
    } while (0)

    /* Exact side of every tet vertex w.r.t. every bisector, shared by (b), (d) and
     * the plane classes: vs[4k+j] = sign(|V-s|^2 - |V-t|^2) (power), V = tet[j],
     * t = nbr[k]; > 0 outside, 0 on (the same predicate as lp3_feasible TTT vs S).
     * coinc[f] = the partner whose bisector contains tet face f (all 3 vertices on). */
    if (!dynarray_ensure_capacity(&cb->vsg, (size_t)(4 * (NB ? NB : 1)))) goto err;
    int8_t *vs = cb->vsg.items;
    struct inc_ctx X = { seed_id, seeds, seed_weights, nbr, NB, tet_vids, { -1, -1, -1, -1 },
                         &cb->ovf, cb->adj, cb->degen, &cb->memo };
    for (int k = 0; k < NB; k++) {
        s_point t = seeds->p[nbr[k]];
        double wt = seed_weights ? seed_weights[nbr[k]] : 0.0;
        for (int j = 0; j < 4; j++) {
            s_point V = tet[j];
            vs[4*k+j] = (int8_t)-(seed_weights
                ? power_lp2_feasible_T0_T1_S(V.x,V.y,V.z, s.x,s.y,s.z, t.x,t.y,t.z, s_w, wt)
                : lp2_feasible_T0_T1_S(V.x,V.y,V.z, s.x,s.y,s.z, t.x,t.y,t.z));
        }
        for (int f = 0; f < 4; f++) {
            int z = 1;
            for (int j = 0; j < 4; j++) if (j != f && vs[4*k+j] != 0) z = 0;
            if (z && X.coinc[f] < 0) X.coinc[f] = nbr[k];
        }
    }

    /* ---- (b) tet vertices inside the cell (owner[] memo) ---- */
    for (int j = 0; j < 4; j++) {
        int V = tet_vids[j];
        int keep = 1;
        if (!tie[V]) keep = (owner[V] == seed_id);   /* exact: V in cell iff its owner is s */
        else for (int k = 0; k < NB && keep; k++)    /* boundary vertex: exact per bisector */
            if (vs[4*k+j] > 0) keep = 0;
        if (!keep) continue;
        /* Bisectors through V (e.g. a CDT Steiner vertex hit dead-on): without them
         * every facet face touching V is skipped as "no common bisector". */
        s_vlabel lb = vlabel_make3(vkey_TV(V), (uint8_t)(0xF ^ (1 << j)), -1, -1, -1);
        for (int k = 0; k < NB; k++) if (vs[4*k+j] == 0) vlabel_add_bis(&lb, nbr[k]);
        inc_finish(&lb, &X, "(b) tet vertex");
        PUSH_CAND(tet[j], lb);
    }

    /* ---- (d) tet edge ^ bisector: 1D LP on each of the 6 edges ----
     * On edge [A,B] the cell is an interval; its interior endpoints are the
     * tightest LO (max lambda) and HI (min lambda) bisector crossings. One O(N)
     * pass (exact slope classification + ordering) vs the O(N^2) per-crossing
     * feasibility filter. Ends at lambda=0/1 are tet vertices (category b). */
    for (int f = 0; f < 4; f++) for (int g = f + 1; g < 4; g++) {
        int e[2]; lp3_shared_edge(f, g, e);
        s_point A = tet[e[0]], B = tet[e[1]];
        int lo_k = -1, hi_k = -1, empty = 0;   /* binding LO/HI neighbour index (-1 = segment end) */
        /* Exact ties: other bisectors through the same LO/HI crossing, and
         * bisectors containing the whole edge -- all go into the incidence. */
        int lo_tie[SV_NBIS], hi_tie[SV_NBIS], n_lo_tie = 0, n_hi_tie = 0;
        int on_k[SV_NBIS], n_on = 0;
        int lo_drop = 0, hi_drop = 0, on_drop = 0;   /* ties beyond SV_NBIS (-> lb.ovf) */
        for (int k = 0; k < NB && !empty; k++) {
            s_point t = seeds->p[nbr[k]];
            double wt = seed_weights ? seed_weights[nbr[k]] : 0.0;
            int sA = vs[4*k+e[0]], sB = vs[4*k+e[1]];    /* > 0 == outside this bisector */
            if (sA == 0 && sB == 0) { if (n_on < SV_NBIS) on_k[n_on++] = k; else on_drop++; }
            if (sA <= 0 && sB <= 0) continue;            /* edge inside (boundary counts as in) */
            if (sA >= 0 && sB >= 0) { empty = 1; continue; }  /* interior fully outside: also the
                 * endpoint-ON-bisector case (sX==0, other end out) -- the interior is infeasible,
                 * so the constraint must EMPTY the edge, not be skipped */
            /* strict straddle -> crossing in (0,1); sA > 0 (g decreasing) => LO bound.
             * Order of two crossings = -det_TTS * sA_1 * sA_2: the sign of the slope
             * g_A - g_B is sA. */
            if (sA > 0) {
                int cmp = lo_k < 0 ? 1 : -edge_det_sign(A, B, s, t, seeds->p[nbr[lo_k]],
                        seed_weights != NULL, s_w, wt, seed_weights ? seed_weights[nbr[lo_k]] : 0.0);
                if (cmp > 0) { lo_k = k; n_lo_tie = 0; lo_drop = 0; }
                else if (cmp == 0) { if (n_lo_tie < SV_NBIS) lo_tie[n_lo_tie++] = k; else lo_drop++; }
            } else {
                int cmp = hi_k < 0 ? -1 : -edge_det_sign(A, B, s, t, seeds->p[nbr[hi_k]],
                        seed_weights != NULL, s_w, wt, seed_weights ? seed_weights[nbr[hi_k]] : 0.0);
                if (cmp < 0) { hi_k = k; n_hi_tie = 0; hi_drop = 0; }
                else if (cmp == 0) { if (n_hi_tie < SV_NBIS) hi_tie[n_hi_tie++] = k; else hi_drop++; }
            }
        }
        if (empty) continue;
        int lohi = lo_k >= 0 && hi_k >= 0 ?
            edge_det_sign(A, B, s, seeds->p[nbr[lo_k]], seeds->p[nbr[hi_k]],
                seed_weights != NULL, s_w,
                seed_weights ? seed_weights[nbr[lo_k]] : 0.0,
                seed_weights ? seed_weights[nbr[hi_k]] : 0.0) : -1;
        if (lohi > 0) continue;                          /* empty interval */
        for (int side = 0; side < 2; side++) {
            int kk = side ? hi_k : lo_k;
            if (kk < 0) continue;                        /* this end is a tet vertex (category b) */
            if (lohi == 0 && side) continue;             /* point interval: emitted once */
            s_point t = seeds->p[nbr[kk]];
            double wt = seed_weights ? seed_weights[nbr[kk]] : 0.0;
            s_point Pt;
            if (!lp3_point_bisector_line(s, t, s_w, wt, A, B, &Pt)) {   /* strict straddle: exists */
                fprintf(stderr, "vdiagram_from_seeds: edge %d %d and bisector %d %d: no crossing point\n",
                        tet_vids[e[0]], tet_vids[e[1]], seed_id, nbr[kk]);
                goto err;
            }
            s_vlabel lb = vlabel_make3(vkey_VB(tet_vids[e[0]], tet_vids[e[1]], seed_id, nbr[kk]),
                                       (uint8_t)((1 << f) | (1 << g)), nbr[kk], -1, -1);
            for (int i = 0; i < (side ? n_hi_tie : n_lo_tie); i++)
                vlabel_add_bis(&lb, nbr[side ? hi_tie[i] : lo_tie[i]]);
            for (int i = 0; i < n_on; i++) vlabel_add_bis(&lb, nbr[on_k[i]]);
            vlabel_add_ovf(&lb, (side ? hi_drop : lo_drop) + on_drop);
            if (lohi == 0) {                             /* LO == HI: the HI side ties too */
                vlabel_add_bis(&lb, nbr[hi_k]);
                for (int i = 0; i < n_hi_tie; i++) vlabel_add_bis(&lb, nbr[hi_tie[i]]);
                vlabel_add_ovf(&lb, hi_drop);
            }
            inc_finish(&lb, &X, "(d) edge crossing");
            PUSH_CAND(Pt, lb);
        }
    }

    /* ---- (a) Voronoi vertices (circumcentres) inside the tet ----
     * Candidates are the DT-dual Voronoi vertices of this cell (one per all-real
     * incident DT tet), not all C(N,3) neighbour triples. The feasibility filter
     * (inside 4 faces + all other bisectors) is retained. fsg[4*vi+f] = side of
     * vertex vi w.r.t. face f, lazy, shared with (c). */
    struct cell_arrays ca;
    if (!cell_arrays(cb, seed_id, vor_vtx, n_vtx, vor_edge, n_edge, &ca) ||
        !dynarray_ensure_capacity(&cb->fsg, (size_t)(4 * (n_vtx ? n_vtx : 1)))) goto err;
    const int *e2v = ca.e2v;
    int8_t *delta = ca.delta;
    int8_t *fsg = cb->fsg.items;
    memset(fsg, SIGN_UNSET, (size_t)(4 * n_vtx));
    for (int vi = 0; vi < n_vtx; vi++) {
        int j1 = vor_vtx[3*vi+0], j2 = vor_vtx[3*vi+1], j3 = vor_vtx[3*vi+2];
        /* A DT-dual circumcentre is a Voronoi vertex, so by the empty-sphere
         * property it is inside every bisector -- only the 4 tet faces need
         * testing (no O(N) bisector filter).
         * A Voronoi vertex is strictly inside exactly one tet. resolved_vtx[vi]
         * caches that tet (0 = unresolved). Resolved elsewhere -> skip, no
         * predicates; resolved here -> keep, no predicates; else test the 4 faces
         * and memoize only on strict containment (a dual ON a face is in 2 tets,
         * left unresolved so both keep it -- exactly as the raw test does). */
        int R = resolved_vtx[vi];
        if (R && R != tet_id) continue;                 /* strictly inside another tet */
        int keep = 1;
        uint8_t on_f = 0;                               /* faces the vertex lies exactly ON */
        if (R != tet_id) {                              /* R == 0: unresolved -> test */
            int strict = 1;
            for (int f = 0; f < 4 && keep; f++) {
                int fe = vtx_face_sign(tet, sigma_f, f, s, seeds, seed_weights, s_w,
                                       vor_vtx + 3*vi, &fsg[4*vi+f], &delta[vi]);
                if (fe < 0) keep = 0;
                else if (fe == 0) { strict = 0; on_f |= (uint8_t)(1 << f); }
            }
            if (keep && strict) resolved_vtx[vi] = tet_id;
        }
        if (keep) {
            s_point Pt;
            if (voronoi_vertex(seed_id, j1, j2, j3, seeds, seed_weights, &Pt)) {   /* 0: flat DT tet */
                s_vlabel lb = vlabel_make3(vkey_VV(seed_id, j1, j2, j3), on_f, -1, -1, -1);
                if (!vertex_cluster(&lb, cb, &ca.vcl[vi], seed_id, j1, j2, j3,
                                    seeds, seed_weights, nbr, NB)) goto err;
                inc_finish(&lb, &X, "(a) Voronoi vertex");
                PUSH_CAND(Pt, lb);
            }
        }
    }

    /* ---- (c) Voronoi edge ^ tet face ----
     * Candidates are the DT-dual Voronoi edges of this cell (one per all-real
     * incident DT triangle), not all C(N,2) neighbour pairs. Feasibility filter
     * (inside other 3 faces + all other bisectors -> confirms the crossing lies on
     * the real edge segment) is retained.
     * Other faces: lp3_feasible(f;g) = D_TSS(A,E,tet[g]) * det_TTS(A,E), {A,E} = the
     * edge shared by f and g. D depends only on f (up to the parity of (A,E,g) -> ascending)
     * and det only on the edge, so both are kept per Voronoi edge. Flat tet: always 0.
     * Ends first: the caps cut the line to the segment between its two Voronoi
     * vertices (the DT is exactly regular) and a face function is affine on it. Both
     * ends strictly outside a face: no crossing is feasible. Both strictly inside: no
     * crossing with that face. Strictly opposite: the crossing is strictly between
     * them, so the caps hold strictly. A zero (also from a flat DT tet) or a missing
     * end decides nothing: the crossing is tested in full. */
    const int flat = sigma_f[0] == 0;
    for (int ei = 0; ei < n_edge; ei++) {
        int j1 = vor_edge[4*ei+0], j2 = vor_edge[4*ei+1];
        int cap[2] = { vor_edge[4*ei+2], vor_edge[4*ei+3] };
        int same_side[4] = {0}, crosses[4] = {0}, drop = 0;
        int end0 = e2v[2*ei+0], end1 = e2v[2*ei+1];
        for (int f = 0; f < 4 && !drop && end0 >= 0 && end1 >= 0; f++) {
            int s0 = vtx_face_sign(tet, sigma_f, f, s, seeds, seed_weights, s_w,
                                   vor_vtx + 3*end0, &fsg[4*end0+f], &delta[end0]);
            if (s0 == 0) continue;
            int s1 = vtx_face_sign(tet, sigma_f, f, s, seeds, seed_weights, s_w,
                                   vor_vtx + 3*end1, &fsg[4*end1+f], &delta[end1]);
            if (s0 < 0 && s1 < 0) drop = 1;
            same_side[f] = s0 > 0 && s1 > 0;
            crosses[f]   = s0 * s1 < 0;
        }
        if (drop) continue;
        s_point t1 = seeds->p[j1], t2 = seeds->p[j2];
        double wt1 = seed_weights ? seed_weights[j1] : 0.0;
        double wt2 = seed_weights ? seed_weights[j2] : 0.0;
        int8_t D[4], K[4][4];    /* D[f]; K[A][E], A < E */
        memset(D, SIGN_UNSET, sizeof(D)); memset(K, SIGN_UNSET, sizeof(K));
        for (int f = 0; f < 4; f++) {
            if (same_side[f]) continue;
            s_cid3 a = FC[f], b = { LP3_SEED, j1 }, c = { LP3_SEED, j2 };
            int keep = 1;
            int zf[3], nzf = 0;      /* other faces the crossing lies exactly ON */
            for (int g = 0; g < 4 && keep; g++) {
                if (g == f) continue;
                int fe = 0;
                if (!flat) {
                    int e[2]; lp3_shared_edge(f, g, e);
                    int8_t *k = &K[e[0]][e[1]];
                    if (D[f] == SIGN_UNSET) D[f] = (int8_t)face_D_sign(tet, f, s, t1, t2);
                    if (*k == SIGN_UNSET)
                        *k = (int8_t)edge_det_sign(tet[e[0]], tet[e[1]], s, t1, t2,
                                                   seed_weights != NULL, s_w, wt1, wt2);
                    int odd = (g < e[0]) ^ (g < e[1]);   /* (A,E,g) -> ascending */
                    fe = (odd ? -D[f] : D[f]) * *k;
                }
                if (fe < 0) keep = 0;
                else if (fe == 0) zf[nzf++] = g;
            }
            /* On the real Voronoi edge iff on s's side of its (<=2) capping
             * bisectors (the adjacent DT tets' apexes) -- duality replaces the
             * O(N) all-bisector filter with O(1). */
            int zcap = -1, zend = -1;   /* cap the crossing coincides with exactly, its vertex */
            for (int ci2 = 0; ci2 < 2 && keep && !crosses[f]; ci2++) {
                if (cap[ci2] < 0) continue;
                s_cid3 q = { LP3_SEED, cap[ci2] };
                int fe = lp3_feasible(tet, sigma_f, s, seeds, seed_weights, s_w, a, b, c, q);
                if (fe < 0) keep = 0;
                else if (fe == 0) { zcap = cap[ci2]; zend = e2v[2*ei+ci2]; }
            }
            if (keep) {
                int fv[3]; lp3_face_idx(f, fv);
                s_point A = tet[fv[0]], Q = tet[fv[1]], R = tet[fv[2]];
                /* Exact degeneracy screen: lp3_D_TSS == sign det[n_T; t1-s; t2-s],
                 * which is 0 iff the Voronoi edge (perpendicular to triangle
                 * {s,t1,t2}) is parallel to the tet face -- then the crossing does
                 * not exist, but the feasibility test may still accept it. This robust
                 * (indirect) sign is consistent across the three cells sharing the
                 * edge, so it can't leave one cell's piece overlapping another's. */
                if (D[f] == SIGN_UNSET) D[f] = (int8_t)face_D_sign(tet, f, s, t1, t2);
                if (D[f] == 0) continue;
                s_point Pt;
                if (!lp3_point_2bisectors_plane(s, t1, t2, s_w, wt1, wt2, A, Q, R, &Pt)) {
                    fprintf(stderr, "vdiagram_from_seeds: Voronoi edge %d %d %d and face %d %d %d: "
                            "no crossing point\n", seed_id, j1, j2,
                            tet_vids[fv[0]], tet_vids[fv[1]], tet_vids[fv[2]]);
                    goto err;
                }
                /* Incidence: faces f + zf; bisectors = every partner through the
                 * point, by where it sits on the Voronoi edge:
                 *   zcap  == 0 -> ON the Voronoi vertex {s,j1,j2,zcap}: its
                 *                 (cospherical) cluster;
                 *   nzf >= 2   -> ON the tet vertex common to f, zf[0], zf[1]:
                 *                 the bisectors through that vertex (as in b);
                 *   otherwise  -> interior of the Voronoi edge: its cocircular
                 *                 cluster. */
                uint8_t fm = (uint8_t)(1 << f);
                for (int zi = 0; zi < nzf; zi++) fm |= (uint8_t)(1 << zf[zi]);
                s_vlabel lb = vlabel_make3(vkey_EF(seed_id, j1, j2, tet_vids[fv[0]],
                                                   tet_vids[fv[1]], tet_vids[fv[2]]),
                                           fm, j1, j2, -1);
                if (zcap >= 0) {
                    if (zend < 0)        /* vertex not listed */
                        vlabel_add_sphere_cluster(&lb, seed_id, j1, j2, zcap, seeds, seed_weights, nbr, NB);
                    else if (!vertex_cluster(&lb, cb, &ca.vcl[zend], seed_id, j1, j2, zcap,
                                             seeds, seed_weights, nbr, NB)) goto err;
                } else if (nzf >= 2) {
                    int vloc = 6 - f - zf[0] - zf[1];
                    for (int k = 0; k < NB; k++)
                        if (vs[4*k+vloc] == 0) vlabel_add_bis(&lb, nbr[k]);
                } else {
                    if (!edge_cluster(&lb, cb, &ca.ecl[ei], seed_id, j1, j2,
                                      seeds, seed_weights, nbr, NB)) goto err;
                }
                inc_finish(&lb, &X, "(c) face crossing");
                PUSH_CAND(Pt, lb);
            }
        }
    }
#undef PUSH_CAND

    {
        s_pc_geom G = { tet, s, seeds, { X.coinc[0], X.coinc[1], X.coinc[2], X.coinc[3] }, NULL, NULL, 0 };
        if (pcomb_build((const s_point *)pts->items, (const s_vlabel *)cand->items, (int)pts->N,
                        &G, pc_out) == PC_NOMEM) goto err;
        return 1;
    }
err:
    return -1;
}

/* Emit an INTERIOR cell as its whole convex Voronoi cell -- the lattice
 * of its dual circumcentres (Voronoi vertices). Valid because an interior cell
 * lies entirely inside the domain, so it is not carved by any tet. pc_out: exact
 * face lattice, as in clip_cell_tet. Returns 1 (pc_out filled), -1
 * (allocation error). */
static int interior_cell_lattice(int seed_id, const s_points *seeds,
                                 const double *seed_weights,
                                 const int *nbr, int NB,
                                 const int *vor_vtx, int n_vtx,
                                 s_pcomb *pc_out, struct clip_cellbuf *cb)
{
    memset(pc_out, 0, sizeof(*pc_out)); pc_out->status = PC_NOMEM;
    s_dynarray *pts  = &cb->pts;  pts->N  = 0;
    s_dynarray *cand = &cb->cand; cand->N = 0;
    s_point s = seeds->p[seed_id];
    struct inc_ctx X = { seed_id, seeds, seed_weights, nbr, NB, NULL, { -1, -1, -1, -1 },
                         &cb->ovf, cb->adj, cb->degen, &cb->memo };
    for (int vi = 0; vi < n_vtx; vi++) {
        int j1 = vor_vtx[3*vi+0], j2 = vor_vtx[3*vi+1], j3 = vor_vtx[3*vi+2];
        s_point Pt;
        if (voronoi_vertex(seed_id, j1, j2, j3, seeds, seed_weights, &Pt)) {
            /* interior cell: all faces are Voronoi walls, so every vertex is a
             * VV point on the bisectors of its (possibly cospherical) cluster. */
            s_vlabel lb = vlabel_make3(vkey_VV(seed_id, j1, j2, j3), 0, -1, -1, -1);
            vlabel_add_sphere_cluster(&lb, seed_id, j1, j2, j3, seeds, seed_weights, nbr, NB);
            inc_finish(&lb, &X, "Voronoi vertex");
            if (!dynarray_push(pts, &Pt) || !dynarray_push(cand, &lb)) return -1;
        }
    }
    s_pc_geom G = { NULL, s, seeds, { -1, -1, -1, -1 }, NULL, NULL, 0 };   /* no tet: bisectors only */
    if (pcomb_build((const s_point *)pts->items, (const s_vlabel *)cand->items, (int)pts->N,
                    &G, pc_out) == PC_NOMEM) return -1;
    return 1;
}

/* A face f of interior tet nc is on the domain boundary iff it faces outside the
 * domain: either no tet lies across it (interior-only CDT) or the tet across it
 * is an exterior pocket (flagged CDT). Makes the clip accept either CDT form. */
static inline int face_is_domain_boundary(const s_ncell *nc, int f)
{
    return !nc->opposite[f] || !nc->opposite[f]->interior;
}

/* =================== Stray-component merge post-pass =======================
 * A non-convex domain can leave a Voronoi cell as
 * several disconnected pieces (a stray component across a concavity). This pass
 * reassigns every stray component to a neighbouring seed so that each seed owns exactly
 * one spatially-connected region, re-extracted as a single closed trimesh with
 * volume conserved. It reads the per-cell piece accumulators `pcs`, surface
 * accumulators `surf`, and the triangle-range map `piece_tri_off` built during
 * the clip, and OVERWRITES vcells[] with the merged pieces/volume/surface.
 * On success the convex-hull pieces in pcs[] are MOVED into vcells (the caller
 * frees the emptied pcs[] buffers with dynarray_free). On failure vcells is
 * left zeroed and the pieces stay owned by pcs[] (caller frees them).
 * A stray given to an INTERIOR cell is not merged: that cell's facets are single
 * polygons while the stray's are split per tet, so their interface would not
 * cancel. The pass then sets receive[j] = 1 for each such cell j and returns 2
 * with nothing changed; the caller clips those cells per tet and calls it again.
 * Such a cell stays whole in the component graph (one node, its interfaces summed
 * from the other side), so the labels are the same in every call.
 * Masked clip (clipped != NULL, per cell): cells not clipped have no pieces. The
 * pass first checks that every cell the wanted cells depend on is clipped
 * (merge_closure); if not, it sets todo[j] = 1 for each missing cell j and
 * returns 3 with nothing changed, and the caller clips them and calls it again. */

static int  ms_find(int *p, int x) { while (p[x] != x) { p[x] = p[p[x]]; x = p[x]; } return x; }
static void ms_union(int *p, int a, int b)
{
    a = ms_find(p, a); b = ms_find(p, b);
    if (a != b) { if (a < b) p[b] = a; else p[a] = b; }
}

typedef struct { int cell; int comp; int is_seed; double volume; } s_ms_node;
typedef struct { int u, v; double w; int seq; } s_ms_edge;   /* seq: emission order */
typedef struct { double w; int owner; int o; int r; } s_ms_heap;

/* (plane, slot) record: per-cell PK_FACE adjacency grouping (piece components). */
typedef struct { s_pkey plane; int piece; } s_ms_fr;   /* piece = slot index */
/* Per-cell piece slot (filled by clip_cdt_domain): start of its surface ranges + piece index,
 * and the CDT tet it was clipped from (tet[0] = -1: none). */
typedef struct { int tri_off, vtx_off; int piece; double vol; int tet[4]; } s_piece_slot;
/* A merged piece's tet, before the CSR by origin cell. */
typedef struct { int origin; s_moved_tet m; } s_ms_moved;
static int ms_fr_cmp(const void *A, const void *B)
{
    const s_ms_fr *a = (const s_ms_fr *)A, *b = (const s_ms_fr *)B;
    int c = memcmp(&a->plane, &b->plane, sizeof(s_pkey));
    return c ? c : (a->piece - b->piece);
}

/* Dedup key for the final undirected node-node edges. */
static int ms_edge_cmp(const void *A, const void *B)
{
    const s_ms_edge *a = (const s_ms_edge *)A, *b = (const s_ms_edge *)B;
    if (a->u != b->u) return a->u - b->u;
    return a->v - b->v;
}

/* Sort order: by node pair, then in emission order, so an interface area is always
 * summed in the same order (qsort is not stable). */
static int ms_edge_order(const void *A, const void *B)
{
    int c = ms_edge_cmp(A, B);
    return c ? c : ((const s_ms_edge *)A)->seq - ((const s_ms_edge *)B)->seq;
}

/* Max priority by (w desc, owner seed asc, stray node asc): a<b means a is
 * LOWER priority (pops later). Deterministic tie-break for reproducibility. */
static int ms_heap_lower(s_ms_heap a, s_ms_heap b)
{
    if (a.w != b.w)         return a.w < b.w;
    if (a.owner != b.owner) return a.owner > b.owner;
    return a.o > b.o;
}
static void ms_heap_push(s_ms_heap *h, int *n, s_ms_heap e)
{
    int i = (*n)++;
    h[i] = e;
    while (i > 0) {
        int par = (i - 1) / 2;
        if (ms_heap_lower(h[par], h[i])) { s_ms_heap t = h[par]; h[par] = h[i]; h[i] = t; i = par; }
        else break;
    }
}
static s_ms_heap ms_heap_pop(s_ms_heap *h, int *n)
{
    s_ms_heap top = h[0];
    h[0] = h[--(*n)];
    int i = 0;
    for (;;) {
        int l = 2*i+1, r = 2*i+2, b = i;
        if (l < *n && ms_heap_lower(h[b], h[l])) b = l;
        if (r < *n && ms_heap_lower(h[b], h[r])) b = r;
        if (b == i) break;
        s_ms_heap t = h[b]; h[b] = h[i]; h[i] = t; i = b;
    }
    return top;
}

/* Neighbour labels after the merge pass. A triangle of cell i on bisector {i,j}
 * faces the final owner of the j-component across it:
 *  - (j, plane) -> owner, when ALL of j's triangles on that plane end up with one
 *    owner (always the case when i or j is an interior cell: its facet is one
 *    polygon, not split per tet, so triangle twins do not exist);
 *  - otherwise the twin: (j, plane, sorted corner keys) -> owner. Two boundary
 *    cells are clipped against the same tets, so their facets conform. */
typedef struct { int32_t cell; s_pkey plane; } s_ms_cpkey;               /* all int32 */
static size_t ms_cp_hash(const void *k)
{
    const unsigned char *p = (const unsigned char *)k;
    size_t h = 1469598103934665603ULL;
    for (size_t i = 0; i < sizeof(s_ms_cpkey); i++) { h ^= p[i]; h *= 1099511628211ULL; }
    return h;
}
static bool ms_cp_equals(const void *a, const void *b) { return memcmp(a, b, sizeof(s_ms_cpkey)) == 0; }
typedef struct { int32_t cell; s_pkey plane; s_vkey v[3]; } s_ms_twkey;   /* all int32 */
static size_t ms_tw_hash(const void *k)
{
    const unsigned char *p = (const unsigned char *)k;
    size_t h = 1469598103934665603ULL;
    for (size_t i = 0; i < sizeof(s_ms_twkey); i++) { h ^= p[i]; h *= 1099511628211ULL; }
    return h;
}
static bool ms_tw_equals(const void *a, const void *b) { return memcmp(a, b, sizeof(s_ms_twkey)) == 0; }
static s_ms_twkey ms_tw_key(int cell, const s_surf_tri *tr, const s_surf_vtx *sv)
{
    s_ms_twkey k;
    memset(&k, 0, sizeof k);
    k.cell = cell; k.plane = tr->plane;
    s_vkey v[3] = { sv[tr->v[0]].key, sv[tr->v[1]].key, sv[tr->v[2]].key };
    for (int a = 0; a < 2; a++)
        for (int b = 0; b < 2 - a; b++)
            if (sv_vkey_cmp(v[b], v[b+1]) > 0) { s_vkey t = v[b]; v[b] = v[b+1]; v[b+1] = t; }
    k.v[0] = v[0]; k.v[1] = v[1]; k.v[2] = v[2];
    return k;
}

/* Push the non-seed nodes next to node nd that are not dep yet (merge_closure). */
static void push_strays(int nd, const s_ms_node *nodes, const int *adj_off, const int *adj_nbr,
                        char *dep, int *stk, int *ns)
{
    for (int k = adj_off[nd]; k < adj_off[nd + 1]; k++) {
        int nb = adj_nbr[k];
        if (nodes[nb].is_seed || dep[nb]) continue;
        dep[nb] = 1;
        stk[(*ns)++] = nb;
    }
}

/* Masked clip: the nodes the wanted cells depend on (dep) and the cells that must be
 * clipped for them. dep = the nodes of the wanted cells, the stray clusters
 * (connected non-seed nodes) touching a dep node, and the strays next to the seed
 * node of a whole cell next to dep (receiving one re-clips that cell, which changes
 * the shared vertices of its neighbours). The labels of dep, and the surfaces built
 * from them, are those of the full clip when every cell with a dep node and every
 * cell near one is clipped: a cluster's flood reads only its own edges and
 * the seed nodes around it, and a surface vertex has copies only in near cells
 * (seed_near_cells: Voronoi neighbours, or mates in a degenerate Delaunay cell).
 * Sets todo[c] = 1 for each such cell not clipped yet. Returns their number, -1 on
 * no memory; *out_dep (per node, owned by the caller) is set iff 0. */
static int merge_closure(int N, int Nnode, const s_ms_node *nodes, const int *node_off,
                         const int *seed_comp, const char *interior,
                         const int *adj_off, const int *adj_nbr, const bool *want,
                         const int *near_off, const int *near_cell,
                         const char *clipped, char *todo, char **out_dep)
{
    char *dep      = calloc((size_t)(Nnode ? Nnode : 1), 1);
    char *cell_dep = calloc((size_t)N, 1);                   /* cell has a dep node */
    char *is_near  = calloc((size_t)N, 1);                   /* ... or is near one */
    int  *stk      = malloc((size_t)(Nnode ? Nnode : 1) * sizeof(int));
    if (!dep || !cell_dep || !is_near || !stk) {
        free(dep); free(cell_dep); free(is_near); free(stk);
        return -1;
    }
    int ns = 0, n_todo = 0;
    for (int nd = 0; nd < Nnode; nd++)
        if (want[nodes[nd].cell]) { dep[nd] = 1; stk[ns++] = nd; }
    while (ns > 0) {
        int nd = stk[--ns], c = nodes[nd].cell;
        push_strays(nd, nodes, adj_off, adj_nbr, dep, stk, &ns);
        if (cell_dep[c]) continue;
        cell_dep[c] = 1;
        for (int k = near_off[c] - 1; k < near_off[c + 1]; k++) {   /* c, then near cells */
            int d = k < near_off[c] ? c : near_cell[k];
            if (is_near[d]) continue;
            is_near[d] = 1;
            if (!clipped[d]) { todo[d] = 1; n_todo++; continue; }
            if (interior[d] && seed_comp[d] >= 0)
                push_strays(node_off[d] + seed_comp[d], nodes, adj_off, adj_nbr, dep, stk, &ns);
        }
    }
    free(cell_dep); free(is_near); free(stk);
    if (n_todo) free(dep);
    else *out_dep = dep;
    return n_todo;
}

static int merge_stray_components(const s_points *real_seeds, const s_points *cdt_pts,
                                  const s_domain_regions *R,
                                  int N, s_surf_acc *surf, s_dynarray *pcs,
                                  s_dynarray *piece_tri_off, bool skip_surfaces,
                                  const bool *want, s_vcell *vcells,
                                  s_dynarray *moved, char *receive,
                                  const char *clipped, const int *near_off, const int *near,
                                  char *todo)
{
    int rc = 0;
    char *interior = NULL;                                      /* whole at the clip */
    char *dep = NULL;                                           /* masked: merge_closure */

    for (int i = 0; i < N; i++) { vcells[i] = (s_vcell){0}; vcells[i].seed_id = i; }

    /* ---- per-cell piece components (union-find over PK_FACE walls) ---- */
    s_ms_node *nodes      = NULL;                               /* freed once, in cleanup     */
    int      **piece_comp = calloc((size_t)N, sizeof(int *));   /* [i][p] -> local comp id  */
    int       *ncomp      = calloc((size_t)N, sizeof(int));     /* components per cell        */
    int       *seed_comp  = calloc((size_t)N, sizeof(int));     /* the seed-owning component  */
    int       *node_off   = calloc((size_t)N + 1, sizeof(int)); /* prefix sum of nodes        */
    if (!piece_comp || !ncomp || !seed_comp || !node_off) goto cleanup;

    for (int i = 0; i < N; i++) {
        int np = (int)piece_tri_off[i].N - 1;                  /* slots */
        if (np <= 0) { ncomp[i] = 0; seed_comp[i] = -1; continue; }
        const s_convh *pieces = (const s_convh *)pcs[i].items;
        const s_piece_slot *sl = (const s_piece_slot *)piece_tri_off[i].items;   /* np+1 */
        int *par = malloc((size_t)np * sizeof(int));
        piece_comp[i] = malloc((size_t)np * sizeof(int));
        if (!par || !piece_comp[i]) { free(par); goto cleanup; }
        for (int p = 0; p < np; p++) par[p] = p;

        /* Gather (PK_FACE plane, piece) records, sort, union pieces sharing a plane. */
        size_t nt = surf[i].tri.N;
        s_ms_fr *fr = malloc((nt ? nt : 1) * sizeof(s_ms_fr));
        if (!fr) { free(par); goto cleanup; }
        int nfr = 0, p = 0;
        for (size_t t = 0; t < nt; t++) {
            while (p + 1 < np && (int)t >= sl[p + 1].tri_off) p++;   /* slot owning triangle t */
            const s_surf_tri *tr = (const s_surf_tri *)dynarray_get_ptr_c(&surf[i].tri, t);
            if (tr->plane.tag == PK_FACE) fr[nfr++] = (s_ms_fr){ tr->plane, p };
        }
        qsort(fr, (size_t)nfr, sizeof(s_ms_fr), ms_fr_cmp);
        for (int a = 0; a < nfr; ) {
            int b = a + 1;
            while (b < nfr && memcmp(&fr[b].plane, &fr[a].plane, sizeof(s_pkey)) == 0) b++;
            for (int k = a + 1; k < b; k++)          /* union all distinct pieces on this plane */
                if (fr[k].piece != fr[a].piece) ms_union(par, fr[a].piece, fr[k].piece);
            a = b;
        }
        free(fr);

        /* Compress roots to local comp ids 0..ncomp-1. */
        int *root2comp = malloc((size_t)np * sizeof(int));
        if (!root2comp) { free(par); goto cleanup; }
        for (int q = 0; q < np; q++) root2comp[q] = -1;
        int nc = 0;
        for (int q = 0; q < np; q++) {
            int r = ms_find(par, q);
            if (root2comp[r] < 0) root2comp[r] = nc++;
            piece_comp[i][q] = root2comp[r];
        }
        free(root2comp); free(par);
        ncomp[i] = nc;

        /* Seed-component: the piece containing the seed (interior, else boundary,
         * else the largest-volume piece as a defensive fallback). */
        int sp = -1, sp_bdy = -1, sp_big = 0;
        double big = -1.0;
        for (int q = 0; q < np; q++) {
            if (sl[q].piece < 0) continue;
            const s_convh *pq = &pieces[sl[q].piece];
            e_geom_test tp = test_point_in_convhull(pq, real_seeds->p[i], 0.0);
            if (tp == TEST_IN) { sp = q; break; }
            if (tp == TEST_BOUNDARY && sp_bdy < 0) sp_bdy = q;
            double v = volume_convhull(pq);
            if (v > big) { big = v; sp_big = q; }
        }
        if (sp < 0) sp = (sp_bdy >= 0) ? sp_bdy : sp_big;
        if (sp < 0) { fprintf(stderr, "merge_stray_components: cell %d seed in no piece\n", i); sp = 0; }
        seed_comp[i] = piece_comp[i][sp];
    }
    for (int i = 0; i < N; i++) node_off[i + 1] = node_off[i] + ncomp[i];
    int Nnode = node_off[N];

    nodes = calloc((size_t)(Nnode ? Nnode : 1), sizeof(s_ms_node));
    if (!nodes) goto cleanup;
    for (int i = 0; i < N; i++) {
        int np = (int)piece_tri_off[i].N - 1;
        const s_convh *pieces = (const s_convh *)pcs[i].items;
        const s_piece_slot *sl = (const s_piece_slot *)piece_tri_off[i].items;
        for (int c = 0; c < ncomp[i]; c++) {
            int nd = node_off[i] + c;
            nodes[nd].cell = i; nodes[nd].comp = c;
            nodes[nd].is_seed = (c == seed_comp[i]);
            nodes[nd].volume = 0.0;
        }
        for (int q = 0; q < np; q++)
            if (sl[q].piece >= 0)
                nodes[node_off[i] + piece_comp[i][q]].volume += volume_convhull(&pieces[sl[q].piece]);
    }

    /* ---- component-adjacency graph, weight = shared bisector area ----
     * An interior cell (one slot, no tet; or re-clipped per tet after receiving a
     * stray, which keeps the weights unchanged) is one component whose facet on a
     * bisector is one polygon, so a triangle of a clipped cell i on {i,j}, j interior,
     * faces j's only node. Two clipped cells are clipped against the same tets and their
     * fans start at the min-key vertex, so the region across a triangle is the
     * component of its twin (same plane, same corner keys) in j. Each interface is
     * counted once: from the clipped side, or from the lower cell of a clipped pair.
     * Two disjoint patches of one bisector plane are never cross-linked.
     * With no stray node the graph stays empty: the flood labels every seed node
     * with its own cell and merge_closure follows edges only to strays, so no edge
     * is ever read. */
    int n_stray = 0;
    for (int nd = 0; nd < Nnode; nd++) n_stray += !nodes[nd].is_seed;
    if (!(interior = calloc((size_t)N, 1))) goto cleanup;
    size_t n_cbis = 0;
    for (int i = 0; i < N; i++) {
        const s_piece_slot *sl = (const s_piece_slot *)piece_tri_off[i].items;
        interior[i] = (piece_tri_off[i].N == 2 && sl[0].tet[0] < 0) || receive[i] == 2;
        if (interior[i] || n_stray == 0) continue;
        for (size_t t = 0; t < surf[i].tri.N; t++)
            if (((const s_surf_tri *)dynarray_get_ptr_c(&surf[i].tri, t))->plane.tag == PK_BIS) n_cbis++;
    }
    s_hash_table twn;                                    /* (cell, plane, keys) -> node + 1 */
    if (!hash_init(&twn, sizeof(s_ms_twkey), sizeof(int), 2 * n_cbis + 1, n_cbis + 1,
                   ms_tw_hash, ms_tw_equals, NULL)) goto cleanup;
    s_dynarray raw = dynarray_initialize(sizeof(s_ms_edge), 64);
    int graph_ok = raw.items != NULL;
    for (int pass = 0; pass < 2 && graph_ok && n_stray > 0; pass++)    /* 0: fill twn, 1: link */
        for (int i = 0; i < N && graph_ok; i++) {
            int np = (int)piece_tri_off[i].N - 1;
            if (np <= 0 || interior[i]) continue;
            const s_piece_slot *sl = (const s_piece_slot *)piece_tri_off[i].items;
            const s_surf_vtx *sv = (const s_surf_vtx *)surf[i].vtx.items;
            int p = 0;
            for (size_t t = 0; t < surf[i].tri.N && graph_ok; t++) {
                while (p + 1 < np && (int)t >= sl[p + 1].tri_off) p++;
                const s_surf_tri *tr = (const s_surf_tri *)dynarray_get_ptr_c(&surf[i].tri, t);
                if (tr->plane.tag != PK_BIS) continue;
                int nd = node_off[i] + piece_comp[i][p];
                if (pass == 0) {
                    s_ms_twkey k = ms_tw_key(i, tr, sv);
                    int *o = (int *)hash_get_or_create(&twn, &k);
                    if (!o) { graph_ok = 0; break; }
                    *o = nd + 1;
                    continue;
                }
                int j = tr->plane.a == i ? tr->plane.b : tr->plane.a, v;
                if (clipped && !clipped[j]) continue;     /* merge_closure asks for j */
                if (interior[j]) v = node_off[j] + seed_comp[j];
                else {
                    if (j < i) continue;
                    s_ms_twkey k = ms_tw_key(j, tr, sv);
                    const int *o = (const int *)hash_get(&twn, &k);
                    if (!o) {
                        fprintf(stderr, "vdiagram_from_seeds: merge_stray_components: bisector triangle of cell %d "
                                        "has no twin in cell %d; no diagram returned\n", i, j);
                        graph_ok = 0; break;
                    }
                    v = *o - 1;
                }
                s_point A = sv[tr->v[0]].p, B = sv[tr->v[1]].p, C = sv[tr->v[2]].p;
                double w = 0.5 * norm(cross_prod(subtract_points(B, A), subtract_points(C, A)));
                s_ms_edge ed = { nd < v ? nd : v, nd < v ? v : nd, w, (int)raw.N };
                if (!dynarray_push(&raw, &ed)) graph_ok = 0;
            }
        }
    hash_free(&twn);
    if (!graph_ok) { dynarray_free(&raw); goto cleanup; }

    /* Dedup raw edges by node pair, summing weights (interface area). */
    qsort(raw.items, raw.N, sizeof(s_ms_edge), ms_edge_order);
    s_dynarray edges = dynarray_initialize(sizeof(s_ms_edge), 64);
    if (!edges.items) { dynarray_free(&raw); goto cleanup; }
    for (unsigned a = 0; a < raw.N; ) {
        s_ms_edge *e0 = (s_ms_edge *)dynarray_get_ptr(&raw, a);
        double w = 0;
        unsigned b = a;
        while (b < raw.N && ms_edge_cmp(dynarray_get_ptr(&raw, b), e0) == 0) {
            w += ((s_ms_edge *)dynarray_get_ptr(&raw, b))->w; b++;
        }
        s_ms_edge ed = { e0->u, e0->v, w, 0 };
        if (!dynarray_push(&edges, &ed)) { dynarray_free(&raw); dynarray_free(&edges); goto cleanup; }
        a = b;
    }
    dynarray_free(&raw);

    /* CSR adjacency over nodes. */
    int Nedge = (int)edges.N;
    const s_ms_edge *ea = (const s_ms_edge *)edges.items;
    int    *adj_off = calloc((size_t)Nnode + 1, sizeof(int));
    int    *adj_nbr = malloc((size_t)(Nedge ? 2 * Nedge : 1) * sizeof(int));
    double *adj_w   = malloc((size_t)(Nedge ? 2 * Nedge : 1) * sizeof(double));
    if (!adj_off || !adj_nbr || !adj_w) { dynarray_free(&edges); free(adj_off); free(adj_nbr); free(adj_w); goto cleanup; }
    for (int e = 0; e < Nedge; e++) { adj_off[ea[e].u + 1]++; adj_off[ea[e].v + 1]++; }
    for (int i = 0; i < Nnode; i++) adj_off[i + 1] += adj_off[i];
    { int *cur = calloc((size_t)Nnode + 1, sizeof(int));
      if (!cur) { dynarray_free(&edges); free(adj_off); free(adj_nbr); free(adj_w); goto cleanup; }
      for (int e = 0; e < Nedge; e++) {
          int u = ea[e].u, v = ea[e].v; double w = ea[e].w;
          int iu = adj_off[u] + cur[u]++; adj_nbr[iu] = v; adj_w[iu] = w;
          int iv = adj_off[v] + cur[v]++; adj_nbr[iv] = u; adj_w[iv] = w;
      }
      free(cur);
    }
    dynarray_free(&edges);

    if (clipped) {
        int n_todo = merge_closure(N, Nnode, nodes, node_off, seed_comp, interior, adj_off, adj_nbr,
                                   want, near_off, near, clipped, todo, &dep);
        if (n_todo != 0) {
            free(adj_off); free(adj_nbr); free(adj_w);
            if (n_todo > 0) rc = 3;
            goto cleanup;
        }
    }

    /* ---- priority flood (watershed) ---- */
    int *label = malloc((size_t)(Nnode ? Nnode : 1) * sizeof(int));
    s_ms_heap *heap = malloc((size_t)(2 * Nedge + 1) * sizeof(s_ms_heap));
    if (!label || !heap) { free(adj_off); free(adj_nbr); free(adj_w); free(label); free(heap); goto cleanup; }
    for (int nd = 0; nd < Nnode; nd++) label[nd] = nodes[nd].is_seed ? nodes[nd].cell : -1;
    int hn = 0;
    for (int nd = 0; nd < Nnode; nd++) {
        if (label[nd] < 0) continue;
        for (int k = adj_off[nd]; k < adj_off[nd + 1]; k++)
            if (label[adj_nbr[k]] < 0)
                ms_heap_push(heap, &hn, (s_ms_heap){ adj_w[k], label[nd], adj_nbr[k], nd });
    }
    while (hn > 0) {
        s_ms_heap top = ms_heap_pop(heap, &hn);
        if (label[top.o] >= 0) continue;
        label[top.o] = top.owner;
        for (int k = adj_off[top.o]; k < adj_off[top.o + 1]; k++)
            if (label[adj_nbr[k]] < 0)
                ms_heap_push(heap, &hn, (s_ms_heap){ adj_w[k], top.owner, adj_nbr[k], top.o });
    }
    for (int nd = 0; nd < Nnode; nd++)          /* masked: a node not in dep may miss edges */
        if (label[nd] < 0) {
            if (!clipped || dep[nd])
                fprintf(stderr, "merge_stray_components: node %d (cell %d) unreachable; keeping own seed\n",
                        nd, nodes[nd].cell);
            label[nd] = nodes[nd].cell;
        }

    free(adj_off); free(adj_nbr); free(adj_w); free(heap);

    int n_recv = 0;
    for (int nd = 0; nd < Nnode; nd++)
        if (!nodes[nd].is_seed && interior[label[nd]] && receive[label[nd]] != 2) {
            receive[label[nd]] = 1; n_recv++;
        }
    if (n_recv) { free(label); rc = 2; goto cleanup; }
    if (!skip_surfaces && !surf_acc_unify_coords(surf, N)) { free(label); goto cleanup; }

    /* ---- re-extract merged surfaces + reassign pieces/volume ---- */
    s_surf_acc *merged = calloc((size_t)N, sizeof(s_surf_acc));
    int        *own_n  = calloc((size_t)N, sizeof(int));
    double     *own_v  = calloc((size_t)N, sizeof(double));
    s_convh   **newp   = calloc((size_t)N, sizeof(s_convh *));
    s_vcell_surface **news = calloc((size_t)N, sizeof(s_vcell_surface *));
    int        *newsn  = calloc((size_t)N, sizeof(int));
    if (!merged || !own_n || !own_v || !newp || !news || !newsn) {
        free(label); free(merged); free(own_n); free(own_v); free(newp); free(news); free(newsn);
        goto cleanup;
    }
    int merged_ok = 1;
    for (int s = 0; s < N && merged_ok; s++) merged_ok = surf_acc_init(&merged[s]);

    /* Twin table: final owner of every bisector triangle, keyed by its emitting
     * cell, so each triangle's nbr can be rewritten to the owner across it. */
    size_t n_bis = 0;
    for (int i = 0; i < N; i++)
        for (size_t t = 0; t < surf[i].tri.N; t++)
            if (((const s_surf_tri *)dynarray_get_ptr_c(&surf[i].tri, t))->plane.tag == PK_BIS) n_bis++;
    s_hash_table tw, cp;
    int tw_ok = hash_init(&tw, sizeof(s_ms_twkey), sizeof(int), 2 * n_bis + 1, n_bis + 1,
                          ms_tw_hash, ms_tw_equals, NULL);
    int cp_ok = hash_init(&cp, sizeof(s_ms_cpkey), sizeof(int), 2 * n_bis + 1, n_bis + 1,
                          ms_cp_hash, ms_cp_equals, NULL);
    int passA_ok = merged_ok && tw_ok && cp_ok;
    for (int i = 0; i < N && passA_ok; i++) {
        int np = (int)piece_tri_off[i].N - 1;
        const s_surf_vtx *sv = (const s_surf_vtx *)surf[i].vtx.items;
        const s_piece_slot *sl = (const s_piece_slot *)piece_tri_off[i].items;
        for (int q = 0; q < np && passA_ok; q++) {
            int s = label[node_off[i] + piece_comp[i][q]];
            for (int t = sl[q].tri_off; t < sl[q + 1].tri_off; t++) {
                const s_surf_tri *tr = (const s_surf_tri *)dynarray_get_ptr_c(&surf[i].tri, (size_t)t);
                if (tr->plane.tag != PK_BIS) continue;
                s_ms_twkey k = ms_tw_key(i, tr, sv);
                int *o = (int *)hash_get_or_create(&tw, &k);
                s_ms_cpkey kc = { i, tr->plane };
                int *oc = (int *)hash_get_or_create(&cp, &kc);
                if (!o || !oc) { passA_ok = 0; break; }
                *o = s + 1;                                   /* 0 = unset */
                if (*oc == 0) *oc = s + 1;
                else if (*oc != s + 1) *oc = -1;              /* split: owners differ */
            }
        }
    }

    /* Pass A: tally owned pieces/volume and concatenate owned triangles per seed
     * (only for a seed that gets a surface). */
    for (int i = 0; i < N && passA_ok; i++) {
        int np = (int)piece_tri_off[i].N - 1;
        const s_surf_vtx *sv = (const s_surf_vtx *)surf[i].vtx.items;
        const s_piece_slot *sl = (const s_piece_slot *)piece_tri_off[i].items;
        for (int q = 0; q < np && passA_ok; q++) {
            int s = label[node_off[i] + piece_comp[i][q]];
            if (sl[q].piece >= 0) {
                own_n[s]++;
                own_v[s] += sl[q].vol;
            }
            if (!cell_gets_surface(skip_surfaces, want, s)) continue;
            int shift = (int)merged[s].vtx.N - sl[q].vtx_off;
            for (int v = sl[q].vtx_off; v < sl[q + 1].vtx_off && passA_ok; v++)
                passA_ok = dynarray_push(&merged[s].vtx, &sv[v]);
            for (int t = sl[q].tri_off; t < sl[q + 1].tri_off && passA_ok; t++) {
                s_surf_tri tr = *(const s_surf_tri *)dynarray_get_ptr_c(&surf[i].tri, (size_t)t);
                if (tr.plane.tag == PK_BIS) {
                    int j = tr.plane.a == i ? tr.plane.b : tr.plane.a;
                    s_ms_cpkey kc = { j, tr.plane };
                    const int *o = (const int *)hash_get(&cp, &kc);
                    if (!o || *o <= 0) {
                        s_ms_twkey k = ms_tw_key(j, &tr, sv);
                        o = (const int *)hash_get(&tw, &k);
                    }
                    if (!o || *o <= 0) {
                        fprintf(stderr, "vdiagram_from_seeds: merge_stray_components: bisector triangle of cell %d "
                                        "has no twin in cell %d; no diagram returned\n", i, j);
                        passA_ok = 0; break;
                    }
                    tr.nbr = *o - 1;
                }
                for (int k = 0; k < 3; k++) tr.v[k] += shift;
                if (!dynarray_push(&merged[s].tri, &tr)) { passA_ok = 0; break; }
            }
        }
    }
    if (tw_ok) hash_free(&tw);
    if (cp_ok) hash_free(&cp);

    /* Pass B: build each seed's surface and pre-allocate its pieces array. */
    int passB_ok = passA_ok;
    for (int s = 0; s < N && passB_ok; s++) {
        if (own_n[s] == 0) continue;
        newp[s] = malloc((size_t)own_n[s] * sizeof(s_convh));
        if (!newp[s]) { passB_ok = 0; break; }
        if (!cell_gets_surface(skip_surfaces, want, s)) continue;
        s_vcell_surface *sm = NULL; int sn = 0;
        int r = build_cell_surface(&merged[s], R, s, &sm, &sn);
        if (r < 0) { passB_ok = 0; break; }
        news[s] = sm; newsn[s] = sn;   /* r==0 -> sm NULL, sn 0 (empty surface) */
    }

    for (int s = 0; s < N; s++) surf_acc_free(&merged[s]);
    free(merged);

    /* Tets whose part of cell i went to another owner (for point location). */
    for (int i = 0; i < N && passB_ok; i++) {
        int np = (int)piece_tri_off[i].N - 1;
        const s_piece_slot *sl = (const s_piece_slot *)piece_tri_off[i].items;
        for (int q = 0; q < np && passB_ok; q++) {
            int s = label[node_off[i] + piece_comp[i][q]];
            if (s == i || sl[q].tet[0] < 0) continue;
            s_ms_moved r = { .origin = i, .m.owner = s };
            for (int k = 0; k < 4; k++) r.m.v[k] = cdt_pts->p[sl[q].tet[k]];
            passB_ok = dynarray_push(moved, &r);
        }
    }

    if (passB_ok) {
        /* Finalize (infallible): move pieces into their owner's array, set vcells. */
        int *cur = calloc((size_t)N, sizeof(int));
        if (cur) {
            for (int i = 0; i < N; i++) {
                int np = (int)piece_tri_off[i].N - 1;
                s_convh *pieces = (s_convh *)pcs[i].items;
                const s_piece_slot *sl = (const s_piece_slot *)piece_tri_off[i].items;
                for (int q = 0; q < np; q++) {
                    if (sl[q].piece < 0) continue;
                    int s = label[node_off[i] + piece_comp[i][q]];
                    newp[s][cur[s]++] = pieces[sl[q].piece];   /* move (shallow): pcs no longer owns it */
                }
            }
            for (int s = 0; s < N; s++) {
                vcells[s].seed_id   = s;
                vcells[s].N_pieces  = own_n[s];
                vcells[s].pieces    = own_n[s] ? newp[s] : (free(newp[s]), (s_convh *)NULL);
                vcells[s].volume    = own_v[s];
                vcells[s].surface   = news[s];
                vcells[s].N_surface = newsn[s];
            }
            free(cur);
            rc = 1;
        }
    }

    if (rc != 1) {   /* failure: drop anything we built; pieces stay owned by pcs */
        for (int s = 0; s < N; s++) {
            free(newp[s]);
            for (int k = 0; k < newsn[s]; k++) { free_trimesh(&news[s][k].mesh); free(news[s][k].nbr); }
            free(news[s]);
        }
        for (int i = 0; i < N; i++) { vcells[i] = (s_vcell){0}; vcells[i].seed_id = i; }
    }
    free(own_n); free(own_v); free(newp); free(news); free(newsn);
    free(label);

cleanup:
    free(nodes); free(interior); free(dep);
    for (int i = 0; piece_comp && i < N; i++) free(piece_comp[i]);
    free(piece_comp); free(ncomp); free(seed_comp); free(node_off);
    return rc;
}

/* Merged tets grouped by origin cell (CSR, size N+1). 1 OK, 0 no memory. */
static int moved_to_csr(const s_dynarray *moved, int N, int **out_off, s_moved_tet **out)
{
    const s_ms_moved *r = (const s_ms_moved *)moved->items;
    int *off = calloc((size_t)N + 1, sizeof(int));
    s_moved_tet *m = malloc(moved->N * sizeof(s_moved_tet));
    int *cur = calloc((size_t)N, sizeof(int));
    if (!off || !m || !cur) { free(off); free(m); free(cur); return 0; }
    for (unsigned k = 0; k < moved->N; k++) off[r[k].origin + 1]++;
    for (int i = 0; i < N; i++) off[i + 1] += off[i];
    for (unsigned k = 0; k < moved->N; k++) m[off[r[k].origin] + cur[r[k].origin]++] = r[k].m;
    free(cur);
    *out_off = off; *out = m;
    return 1;
}

/* Keep one piece of cell i from its exact lattice pc (cb holds its candidates):
 * the public piece, its outward facet triangles in surf_i, its volume in *vol_i.
 * An exactly non-flat piece whose float volume is <= 0 (sub-ulp sliver) is kept
 * with volume 0, so pieces and surface always describe the same set. slots_i
 * (nullable, merge_strays) records the piece's triangle range. Returns 1 kept,
 * 0 flat (nothing kept), -1 error (message printed for a failed lattice). */
static int keep_lattice_piece(const s_pcomb *pc, const struct clip_cellbuf *cb, int i,
                              const int *tet_vids, unsigned bmask,
                              s_surf_acc *surf_i, s_dynarray *pcs_i,
                              s_dynarray *slots_i, double *vol_i)
{
    if (pc->status == PC_NOMEM) return -1;
    if (pc->status == PC_FLAT)  return 0;
    if (pc->status != PC_OK) { pcomb_fail_msg(pc, i, tet_vids); return -1; }
    s_convh piece;
    if (!pcomb_to_convh(pc, (const s_point *)cb->pts.items, &piece)) return -1;
    double v = pc->volume > 0.0 ? pc->volume : 0.0;
    if (slots_i) {
        s_piece_slot sl = { (int)surf_i->tri.N, (int)surf_i->vtx.N, (int)pcs_i->N, v, { -1, -1, -1, -1 } };
        if (tet_vids) for (int k = 0; k < 4; k++) sl.tet[k] = tet_vids[k];
        if (!dynarray_push(slots_i, &sl)) { free_convhull(&piece); return -1; }
    }
    if (!pcomb_emit(pc, (const s_point *)cb->pts.items, (const s_vlabel *)cb->cand.items,
                    i, tet_vids, bmask, surf_i) ||
        !dynarray_push(pcs_i, &piece)) { free_convhull(&piece); return -1; }
    *vol_i += v;
    return 1;
}

static size_t ptr_hash(const void *k)
{
    uintptr_t x = (uintptr_t)*(void *const *)k;
    return (size_t)(x ^ (x >> 17)) * 0x9E3779B97F4A7C15ULL;
}
static bool ptr_equals(const void *a, const void *b) { return *(void *const *)a == *(void *const *)b; }

/* Clip interior cell j per tet, as a boundary cell, replacing its whole-cell
 * piece (a stray merged into it needs facets split per tet). The cell lies in the
 * domain and the tets meeting it with volume are face-connected, so a face flood
 * from a tet holding the seed, kept by the one-sided filter, reaches them all.
 * seen maps a visited tet to j + 1; tq is scratch. Returns 1 OK, 0 error
 * (message printed unless out of memory). */
static int reclip_cell_per_tet(const s_scplx *cdt, int j, const s_points *real_seeds,
                               const double *seed_weights, const s_cell_adjacency *adj,
                               const int *owner, const char *tie, int *resolved,
                               int *tet_stamp, s_hash_table *seen, s_dynarray *tq,
                               struct clip_cellbuf *cb, s_surf_acc *surf_j,
                               s_dynarray *pcs_j, s_dynarray *slots_j, double *vol_j)
{
    s_point s = real_seeds->p[j], tv[4];
    s_ncell *start = NULL;
    for (s_ncell *nc = cdt->head; nc && !start; nc = nc->next) {
        if (!nc->interior) continue;
        extract_vertices_ncell(cdt, nc, tv);
        e_geom_test t = test_point_in_tetrahedron(tv, s, 0.0);   /* exact; flat tets DEGENERATE */
        if (t == TEST_IN || t == TEST_BOUNDARY) start = nc;
    }
    if (!start) {
        fprintf(stderr, "vdiagram_from_seeds: seed of interior cell %d in no tet; no diagram returned\n", j);
        return 0;
    }

    double old = *vol_j;
    for (unsigned q = 0; q < pcs_j->N; q++) { s_convh pp; dynarray_get_value(pcs_j, q, &pp); free_convhull(&pp); }
    pcs_j->N = 0; surf_j->tri.N = 0; surf_j->vtx.N = 0; slots_j->N = 0; *vol_j = 0.0;

    int NB = adj->offset[j+1] - adj->offset[j];
    const int *nbr = NB ? adj->neighbor + adj->offset[j] : NULL;
    double wj = seed_weights ? seed_weights[j] : 0.0;
    int n_vtx  = adj->vtx_off[j+1]  - adj->vtx_off[j];
    int n_edge = adj->edge_off[j+1] - adj->edge_off[j];
    const int *vv = n_vtx  ? adj->vtx  + 3 * adj->vtx_off[j] : NULL;
    const int *ve = n_edge ? adj->edge + 4 * adj->edge_off[j] : NULL;
    int *rv = resolved ? resolved + adj->vtx_off[j] : NULL;

    tq->N = 0;
    int *m = (int *)hash_get_or_create(seen, &start);
    if (!m || !dynarray_push(tq, &start)) return 0;
    *m = j + 1;
    for (unsigned qh = 0; qh < tq->N; qh++) {
        s_ncell *nc; dynarray_get_value(tq, qh, &nc);
        extract_vertices_ncell(cdt, nc, tv);
        if (!lp3_vcell_maybe_hits_tet(tv, s, real_seeds, seed_weights, wj, nbr, NB)) continue;
        if (orient3d(tv[0].x,tv[0].y,tv[0].z, tv[1].x,tv[1].y,tv[1].z,
                     tv[2].x,tv[2].y,tv[2].z, tv[3].x,tv[3].y,tv[3].z) != 0) {   /* flat: crossed only */
            s_pcomb pc;
            int r = clip_cell_tet(j, real_seeds, seed_weights, adj, vv, n_vtx, ve, n_edge,
                                  tv, nc->vertex_id, owner, tie, rv, ++*tet_stamp, &pc, cb);
            unsigned bm = 0;
            for (int f = 0; f < 4; f++) if (face_is_domain_boundary(nc, f)) bm |= 1u << f;
            int k = r == 1 ? keep_lattice_piece(&pc, cb, j, nc->vertex_id, bm, surf_j, pcs_j, slots_j, vol_j)
                           : -1;
            pcomb_free(&pc);
            if (k < 0) return 0;
        }
        for (int f = 0; f < 4; f++) {
            s_ncell *nb = nc->opposite[f];
            if (!nb || !nb->interior) continue;
            if (!(m = (int *)hash_get_or_create(seen, &nb))) return 0;
            if (*m == j + 1) continue;
            *m = j + 1;
            if (!dynarray_push(tq, &nb)) return 0;
        }
    }
    if (!(fabs(*vol_j - old) <= 1e-9 * old)) {
        fprintf(stderr, "vdiagram_from_seeds: interior cell %d clipped per tet has volume %.17g, "
                        "whole cell %.17g; no diagram returned\n", j, *vol_j, old);
        return 0;
    }
    return 1;
}

/* One clip round of clip_cdt_domain: every cell i with todo[i] is clipped against
 * the tets it meets, in tet order (interior ones are emitted whole). Interior cells
 * and cells outside the round are skipped but still expanded through (to every
 * neighbour), so the flood stays connected and reaches every cell it reaches when
 * all cells are clipped: a cell gets the same pieces in the same order in any
 * round. slots (nullable, merge_strays): per-cell piece slots. stamp, queue,
 * tet_stamp and cb are the caller's. Returns 1 OK, 0 error. */
static int clip_round(const s_vor3d_domain *domain, const s_points *real_seeds,
                      s_scplx *seed_dt, const s_cell_adjacency *adj, const char *cellkind,
                      const char *todo, const int *owner, const char *tie, int *resolved,
                      int *stamp, s_dynarray *queue, int *tet_stamp, struct clip_cellbuf *cb,
                      s_surf_acc *surf, s_dynarray *pcs, s_dynarray *slots, double *vol)
{
    int N = real_seeds->N;
    const double *seed_weights = seed_dt->weights;        /* NULL = unweighted */
    for (s_ncell *nc = domain->cdt->head; nc; nc = nc->next) {
        if (!nc->interior) continue;              /* skip exterior pockets (flagged CDT) */
        int ts = ++*tet_stamp;
        s_point tv[4];
        extract_vertices_ncell(domain->cdt, nc, tv);

        /* Skip exactly flat tets (no interior: every piece would be flat). */
        if (orient3d(tv[0].x,tv[0].y,tv[0].z, tv[1].x,tv[1].y,tv[1].z,
                     tv[2].x,tv[2].y,tv[2].z, tv[3].x,tv[3].y,tv[3].z) == 0) continue;

        s_point c = { .x = (tv[0].x+tv[1].x+tv[2].x+tv[3].x)*0.25,
                      .y = (tv[0].y+tv[1].y+tv[2].y+tv[3].y)*0.25,
                      .z = (tv[0].z+tv[1].z+tv[2].z+tv[3].z)*0.25 };
        queue->N = 0;
        int o = nearest_seed(seed_dt, real_seeds, seed_weights, adj, N, c);
        if (o >= 0) { stamp[o] = ts; if (!dynarray_push(queue, &o)) return 0; }

        for (unsigned qh = 0; qh < queue->N; qh++) {
            int i; dynarray_get_value(queue, qh, &i);
            int NB = adj->offset[i+1] - adj->offset[i];
            const int *nbr = NB ? adj->neighbor + adj->offset[i] : NULL;
            double wi = seed_weights ? seed_weights[i] : 0.0;
            if (!lp3_vcell_maybe_hits_tet(tv, real_seeds->p[i], real_seeds, seed_weights, wi, nbr, NB))
                continue;                                 /* frontier */

            int do_expand = 0;
            if (!cellkind[i] || !todo[i]) {               /* INTERIOR (emitted whole later), */
                do_expand = 1;                            /* or not clipped in this round */
            } else {                                      /* BOUNDARY: clip against this tet */
                int n_vtx  = adj->vtx_off[i+1]  - adj->vtx_off[i];
                int n_edge = adj->edge_off[i+1] - adj->edge_off[i];
                const int *vv = n_vtx  ? adj->vtx  + 3 * adj->vtx_off[i] : NULL;
                const int *ve = n_edge ? adj->edge + 4 * adj->edge_off[i] : NULL;
                int *rv = resolved ? resolved + adj->vtx_off[i] : NULL;
                s_pcomb pc;
                int r = clip_cell_tet(i, real_seeds, seed_weights, adj, vv, n_vtx, ve, n_edge,
                                      tv, nc->vertex_id, owner, tie, rv, ts, &pc, cb);
                unsigned bm = 0;
                for (int f = 0; f < 4; f++) if (face_is_domain_boundary(nc, f)) bm |= 1u << f;
                int k = r == 1 ? keep_lattice_piece(&pc, cb, i, nc->vertex_id, bm, &surf[i], &pcs[i],
                                                    slots ? &slots[i] : NULL, &vol[i])
                               : -1;
                /* Unweighted: only across the piece's bisector facets. The pieces of a tet
                 * are connected through them, and a facet lying in a tet face has nothing
                 * of this tet behind it. Weighted: expand to every neighbour. */
                int by_facet = k == 1 && !seed_weights, ok = 1;
                for (int q = 0; by_facet && ok && q < pc.nf; q++) {
                    int j = pc.fplane[q];
                    if (j < 0 || pc.fcoinc[q] >= 0 || stamp[j] == ts) continue;
                    stamp[j] = ts;
                    ok = dynarray_push(queue, &j);
                }
                pcomb_free(&pc);
                if (k < 0 || !ok) return 0;
                do_expand = k && !by_facet;
            }
            if (do_expand)
                for (int k = adj->offset[i]; k < adj->offset[i+1]; k++) {
                    int j = adj->neighbor[k];
                    if (j >= 0 && j < N && stamp[j] != ts) {
                        stamp[j] = ts;
                        if (!dynarray_push(queue, &j)) return 0;
                    }
                }
        }
    }

    /* Interior cells: build the single whole-cell hull into their accumulator, so
     * the caller handles interior and boundary cells uniformly. */
    for (int i = 0; i < N; i++) {
        if (cellkind[i] || !todo[i]) continue;
        int n_vtx = adj->vtx_off[i+1] - adj->vtx_off[i];
        const int *vv = n_vtx ? adj->vtx + 3 * adj->vtx_off[i] : NULL;
        s_pcomb pc;
        int nnb = adj->offset[i+1] - adj->offset[i];
        int r = interior_cell_lattice(i, real_seeds, seed_weights,
                                      nnb ? adj->neighbor + adj->offset[i] : NULL, nnb,
                                      vv, n_vtx, &pc, cb);
        int k = r == 1 ? keep_lattice_piece(&pc, cb, i, NULL, 0, &surf[i], &pcs[i],
                                            slots ? &slots[i] : NULL, &vol[i])
                       : -1;
        pcomb_free(&pc);
        if (k < 0) return 0;
    }
    return 1;
}

/* Cells of the first clip round, in todo: every cell (want NULL), or the wanted
 * cells and the cells near them (seed_near_cells), which hold every copy of a
 * vertex of a wanted cell's surface. */
static void first_clip_set(const bool *want, const int *near_off, const int *near, int N,
                           char *todo)
{
    for (int i = 0; i < N; i++) todo[i] = !want || want[i];
    for (int i = 0; i < N && want; i++) {
        if (!want[i]) continue;
        for (int k = near_off[i]; k < near_off[i+1]; k++) todo[near[k]] = 1;
    }
}

/* Inverse (tet-outer) clip of the whole domain. For each interior CDT tet, find
 * the Voronoi cells that carve it (seed-DT point location of the tet centroid +
 * vertices, then a flood fill over Voronoi adjacency from every cell whose clip is
 * non-empty, see clip_round for which neighbours) and clip each, scattering the
 * pieces into per-cell accumulators. Fills vcells[0..N-1]. No AABBs, no candidate lists.
 * The domain CDT may be interior-only or flagged (exterior pockets are skipped).
 * With want, only the cells a wanted cell depends on are clipped, and the wanted
 * cells come out as in the full clip (the caller empties the others).
 * Returns 1 on success, 0 on allocation error. */
int clip_cdt_domain(const s_vor3d_domain *domain, const s_points *real_seeds,
                    s_scplx *seed_dt, const s_cell_adjacency *adj,
                    bool merge_strays, bool skip_surfaces, const bool *want,
                    s_vcell *vcells, int **out_moved_off, s_moved_tet **out_moved)
{
    int N = real_seeds->N;
    *out_moved_off = NULL; *out_moved = NULL;
    s_dynarray moved = {0};
    const double *seed_weights = seed_dt->weights;        /* NULL = unweighted */
    int  *owner    = NULL;                                /* per-CDT-vertex owner cell */
    char *tie      = NULL;
    int  *resolved = NULL;                                /* per-dual containing tet id */
    char *cellkind = NULL;                                /* 0 interior, 1 boundary */
    s_dynarray *pcs   = calloc((size_t)N, sizeof(s_dynarray));
    s_surf_acc *surf  = calloc((size_t)N, sizeof(s_surf_acc));
    /* merge_strays: per-cell s_piece_slot array. One slot per piece that
     * has a hull (pcs) and/or exact surface triangles (the two can differ at
     * sub-ulp features); slot p's triangles are [tri_off[p], tri_off[p+1]) in surf[i].tri,
     * its vertices the same range of vtx_off in surf[i].vtx,
     * its hull is pcs[i][hull] (-1 none). A final slot (piece -1) closes it. */
    s_dynarray *piece_tri_off = merge_strays ? calloc((size_t)N, sizeof(s_dynarray)) : NULL;
    double     *vol   = calloc((size_t)N, sizeof(double));
    int        *stamp = calloc((size_t)N, sizeof(int));   /* per-cell visit stamp */
    s_dynarray  queue = dynarray_initialize(sizeof(int), 64);
    struct clip_cellbuf cb = CLIP_CELLBUF_INIT;
    char *receive = NULL;                                 /* merge_strays: interior cells re-clipped */
    char *todo    = NULL;                                 /* per cell: clipped in this round */
    char *clipped = NULL;                                 /* per cell: clipped in an earlier round */
    int  *near_off = NULL, *near = NULL;                  /* want: seed_near_cells */
    s_hash_table seen; int seen_ok = 0;
    s_dynarray tq = {0};
    if (!pcs || !surf || (merge_strays && !piece_tri_off) ||
        !vol || !stamp || !queue.items) goto err_early;
    for (int i = 0; i < N; i++) {
        pcs[i]  = dynarray_initialize(sizeof(s_convh), 2);
        if (!surf_acc_init(&surf[i])) goto err;
        if (merge_strays) piece_tri_off[i] = dynarray_initialize(sizeof(s_piece_slot), 4);
    }

    if (!compute_vertex_owners(&domain->cdt->points, real_seeds, seed_dt, adj, N,
                               &owner, &tie))
        goto err;
    int NVD = adj->vtx_off[N];                            /* total Voronoi-vertex duals */
    if (NVD > 0 && !(resolved = calloc((size_t)NVD, sizeof(int)))) goto err;
    if (!(cellkind = calloc((size_t)N, 1))) goto err;
    cb.adj = adj;
    if (!(cb.e2v = calloc((size_t)N, sizeof(int *)))) goto err;
    if (!(cb.memo.head = calloc((size_t)N, sizeof(int)))) goto err;
    if (!(cb.degen = seed_degenerate_flags(seed_dt, N))) goto err;

    /* Cell classification. A cell is BOUNDARY if it is unbounded (an unbounded
     * Voronoi edge -> apex == -1) or it can reach the domain surface; otherwise
     * INTERIOR (its whole convex Voronoi cell lies inside the domain and is emitted
     * directly, skipping all per-tet clips). The reach test uses the one-sided
     * triangle filter against boundary faces, so a cell that truly touches the
     * surface is never mis-classified interior; false positives just take the
     * slow (clipped) path.
     *
     * GUARD: the reach test (reach flood below) is a flood seeded from boundary
     * tets and expanded through cell adjacency -- it can fail to ever visit a
     * seed that sits outside the domain (or in an exterior CDT pocket): such a
     * seed's raw bisector cell is finite (no unbounded edge) and, if the flood
     * never reaches it, silently falls into "interior" and gets emitted whole,
     * uncapped by the domain surface at all (single huge piece bounded only by
     * neighbouring bisectors -- observed as a multi-order-of-magnitude volume
     * outlier on real, non-convex anatomy). Close that gap directly: a seed that
     * fails the exact containment test of the domain can never be safely
     * treated as interior, regardless of what the flood does or doesn't reach.
     * (A walk in domain->cdt is no substitute: it stops at the first concavity
     * and misses inside seeds.)
     *
     * Weighted (power) cells need one more condition: the seed must also lie in
     * its OWN cell. Unweighted, that always holds; with weights a heavier
     * neighbour can own the seed's location, and the cell may then lie wholly
     * outside the domain without touching its surface (never flagged by the
     * reach flood, yet the seed passes the location test). A convex cell that contains a
     * domain point (its seed) and never meets the surface lies inside the
     * domain, so these two tests together make INTERIOR safe. Exact check over
     * the DT neighbours (the cell is the intersection of their half-spaces):
     * sign(pow_j(s) - pow_i(s)) < 0 means s lies strictly in j's cell. */
    for (int i = 0; i < N; i++) {
        int ne = adj->edge_off[i+1] - adj->edge_off[i];
        const int *ed = ne ? adj->edge + 4 * adj->edge_off[i] : NULL;
        for (int e = 0; e < ne; e++)
            if (ed[4*e+2] == -1 || ed[4*e+3] == -1) { cellkind[i] = 1; break; }
        if (!cellkind[i]) {
            if (!vor3d_domain_contains(domain, real_seeds->p[i])) cellkind[i] = 1;
        }
        if (!cellkind[i] && seed_weights) {
            s_point s = real_seeds->p[i];
            for (int k = adj->offset[i]; k < adj->offset[i+1]; k++) {
                int j = adj->neighbor[k];
                if (j < 0 || j >= N) continue;
                s_point t = real_seeds->p[j];
                if (power_lp2_feasible_T0_T1_S(s.x,s.y,s.z, s.x,s.y,s.z, t.x,t.y,t.z,
                                               seed_weights[i], seed_weights[j]) < 0) {
                    cellkind[i] = 1; break;
                }
            }
        }
    }

    int tet_stamp = 0;

    /* Reach flood: flood each boundary tet (one with a surface face) and flag every
     * reachable interior-so-far cell that may touch a boundary face. */
    for (s_ncell *nc = domain->cdt->head; nc; nc = nc->next) {
        if (!nc->interior) continue;              /* skip exterior pockets (flagged CDT) */
        int has_bf = 0;
        for (int f = 0; f < 4; f++) if (face_is_domain_boundary(nc, f)) { has_bf = 1; break; }
        if (!has_bf) continue;
        tet_stamp++;
        s_point tv[4];
        extract_vertices_ncell(domain->cdt, nc, tv);
        s_point c = { .x = (tv[0].x+tv[1].x+tv[2].x+tv[3].x)*0.25,
                      .y = (tv[0].y+tv[1].y+tv[2].y+tv[3].y)*0.25,
                      .z = (tv[0].z+tv[1].z+tv[2].z+tv[3].z)*0.25 };
        queue.N = 0;
        int o = nearest_seed(seed_dt, real_seeds, seed_weights, adj, N, c);
        if (o >= 0) { stamp[o] = tet_stamp; if (!dynarray_push(&queue, &o)) goto err; }
        for (unsigned qh = 0; qh < queue.N; qh++) {
            int i; dynarray_get_value(&queue, qh, &i);
            int NB = adj->offset[i+1] - adj->offset[i];
            const int *nbr = NB ? adj->neighbor + adj->offset[i] : NULL;
            double wi = seed_weights ? seed_weights[i] : 0.0;
            if (!lp3_vcell_maybe_hits_tet(tv, real_seeds->p[i], real_seeds, seed_weights, wi, nbr, NB))
                continue;
            if (!cellkind[i]) {
                for (int f = 0; f < 4; f++) {
                    if (!face_is_domain_boundary(nc, f)) continue;   /* interior face */
                    int fv[3]; lp3_face_idx(f, fv);
                    s_point tri[3] = { tv[fv[0]], tv[fv[1]], tv[fv[2]] };
                    if (lp3_vcell_maybe_hits_tri(tri, real_seeds->p[i], real_seeds, seed_weights, wi, nbr, NB)) {
                        cellkind[i] = 1; break;
                    }
                }
            }
            for (int k = adj->offset[i]; k < adj->offset[i+1]; k++) {
                int j = adj->neighbor[k];
                if (j >= 0 && j < N && stamp[j] != tet_stamp) {
                    stamp[j] = tet_stamp;
                    if (!dynarray_push(&queue, &j)) goto err;
                }
            }
        }
    }

    /* Clip rounds. A masked clip starts from first_clip_set and clips the cells
     * merge_stray_components asks for in further rounds (each adds cells, so they
     * end); otherwise one round clips every cell. */
    if (!(todo = calloc((size_t)N, 1)) || !(clipped = calloc((size_t)N, 1))) goto err;
    if (want && !seed_near_cells(seed_dt, adj, N, &near_off, &near)) goto err;
    first_clip_set(want, near_off, near, N, todo);
    if (merge_strays) {
        moved = dynarray_initialize(sizeof(s_ms_moved), 16);
        if (!moved.items || !(receive = calloc((size_t)N, 1))) goto err;
    }
    for (;;) {
        if (!clip_round(domain, real_seeds, seed_dt, adj, cellkind, todo, owner, tie, resolved,
                        stamp, &queue, &tet_stamp, &cb, surf, pcs,
                        merge_strays ? piece_tri_off : NULL, vol)) goto err;
        if (!merge_strays) break;

        /* Close each clipped cell's piece_tri_off with the final offset (= end of
         * the last piece's triangles), now that all its pieces are emitted. */
        for (int i = 0; i < N; i++) {
            if (!todo[i]) continue;
            s_piece_slot sl = { (int)surf[i].tri.N, (int)surf[i].vtx.N, -1, 0.0, { -1, -1, -1, -1 } };
            if (!dynarray_push(&piece_tri_off[i], &sl)) goto err;
            todo[i] = 0; clipped[i] = 1;
        }
        /* Reassign stray components so each seed owns one connected
         * region. Fills vcells[] and MOVES the pieces out of pcs[] on success. */
        int r;
        for (;;) {   /* ends: each pass re-clips at least one more interior cell */
            r = merge_stray_components(real_seeds, &domain->cdt->points, domain->regions,
                                       N, surf, pcs, piece_tri_off, skip_surfaces, want,
                                       vcells, &moved, receive, want ? clipped : NULL,
                                       near_off, near, todo);
            if (r != 2) break;
            if (!seen_ok) {
                if (!(seen_ok = hash_init(&seen, sizeof(s_ncell *), sizeof(int), 4096, 1024,
                                          ptr_hash, ptr_equals, NULL))) goto err;
                tq = dynarray_initialize(sizeof(s_ncell *), 64);
                if (!tq.items) goto err;
            }
            int n_new = 0;
            for (int j = 0; j < N; j++) {
                if (receive[j] != 1) continue;
                receive[j] = 2; n_new++;
                if (!reclip_cell_per_tet(domain->cdt, j, real_seeds, seed_weights, adj, owner, tie,
                                         resolved, &tet_stamp, &seen, &tq, &cb, &surf[j], &pcs[j],
                                         &piece_tri_off[j], &vol[j]))
                    goto err;
                s_piece_slot sl = { (int)surf[j].tri.N, (int)surf[j].vtx.N, -1, 0.0, { -1, -1, -1, -1 } };
                if (!dynarray_push(&piece_tri_off[j], &sl)) goto err;
            }
            if (!n_new) goto err;
        }
        if (r == 1) break;
        if (r != 3) goto err;   /* pieces still owned by pcs[]; err path frees them */
    }

    if (merge_strays) {
        for (int i = 0; i < N; i++) {
            dynarray_free(&pcs[i]);          /* buffer only; s_convh moved into vcells */
            surf_acc_free(&surf[i]);
            dynarray_free(&piece_tri_off[i]);
        }
        if (moved.N > 0 && !moved_to_csr(&moved, N, out_moved_off, out_moved)) {
            for (int i = 0; i < N; i++) free_vcell(&vcells[i]);
            dynarray_free(&moved);
            goto err_early;
        }
        dynarray_free(&moved);
    } else {
        if (!skip_surfaces && !surf_acc_unify_coords(surf, N)) goto err;
        /* Assemble per-cell vcells, transferring each accumulator's buffer directly
         * (no copy / no further allocation that could fail here). */
        for (int i = 0; i < N; i++) {
            vcells[i] = (s_vcell){0};
            vcells[i].seed_id  = i;
            vcells[i].N_pieces = (int)pcs[i].N;
            vcells[i].volume   = vol[i];
            if (pcs[i].N > 0) {
                vcells[i].pieces = (s_convh *)pcs[i].items;     /* transfer ownership */
            } else {
                dynarray_free(&pcs[i]);
                vcells[i].pieces = NULL;
            }

            if (cell_gets_surface(skip_surfaces, want, i)) {   /* a pinched cell splits into >1 connected component */
                s_vcell_surface *sm = NULL; int sn = 0;
                int rs = build_cell_surface(&surf[i], domain->regions, i, &sm, &sn);
                if (rs < 0) {   /* the rest of vcells[] is still zeroed: free what was set */
                    for (int q = 0; q <= i; q++) free_vcell(&vcells[q]);
                    for (int q = i + 1; q < N; q++) {
                        for (unsigned k = 0; k < pcs[q].N; k++) {
                            s_convh pp; dynarray_get_value(&pcs[q], k, &pp); free_convhull(&pp);
                        }
                        dynarray_free(&pcs[q]);
                    }
                    for (int q = i; q < N; q++) surf_acc_free(&surf[q]);
                    goto err_early;
                }
                if (rs == 1) {
                    vcells[i].surface   = sm;
                    vcells[i].N_surface = sn;
                }
            }
            surf_acc_free(&surf[i]);
        }
    }
    dynarray_free(&queue);
    CLIP_CELLBUF_FREE(cb);
    free(owner); free(tie); free(resolved); free(cellkind);
    free(pcs); free(surf); free(piece_tri_off); free(vol); free(stamp);
    free(receive); free(todo); free(clipped); free(near_off); free(near);
    if (seen_ok) hash_free(&seen);
    dynarray_free(&tq);
    return 1;

err:
    dynarray_free(&moved);
    for (int i = 0; i < N; i++) {
        for (unsigned q = 0; q < pcs[i].N; q++) {
            s_convh pp; dynarray_get_value(&pcs[i], q, &pp); free_convhull(&pp);
        }
        dynarray_free(&pcs[i]);
        if (surf) surf_acc_free(&surf[i]);
        if (piece_tri_off) dynarray_free(&piece_tri_off[i]);
    }
err_early:
    dynarray_free(&queue);
    CLIP_CELLBUF_FREE(cb);
    free(owner); free(tie); free(resolved); free(cellkind);
    free(pcs); free(surf); free(piece_tri_off); free(vol); free(stamp);
    free(receive); free(todo); free(clipped); free(near_off); free(near);
    if (seen_ok) hash_free(&seen);
    dynarray_free(&tq);
    return 0;
}
