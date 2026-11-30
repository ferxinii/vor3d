/* Convex route of vdiagram_from_seeds: the domain is the convex hull (no CDT).
 * One exact piece per cell from the hull planes. */
#include "clip.h"
#include "hlibs/dynarray.h"
#include "trimesh.h"
#include "lp.h"                    /* lp3_vcell_maybe_hits_* (geometry) */
#include "predicates_lp.h"         /* raw lp2_* / lp3_* predicates */
#include "predicates_lp_power.h"   /* raw power_lp2_* / power_lp3_* predicates */
#include "predicates_basic.h"      /* orient3d */
#include "hlibs/linalg.h"          /* solve_3x3_ppivot */
#include "piece_comb.h"            /* exact piece face lattice from incidence */

#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

/* ============================ CONVEX ROUTE ================================
 * One exact convex piece per cell, built from the face lattice (piece_comb.h) of
 * its labelled vertices: no hull computation, no tolerance. The domain is its
 * convex hull (no CDT); its triangles are merged into plane classes (cvx_dom_build).
 * ------------------------------------------------------------------------- */

/* Edge-adjacency of the hull faces: out_fadj[3*f .. 3*f+2] = the faces sharing
 * an edge with face f, in no particular edge order (-1 if fewer: never, for a
 * closed convex hull). Two fan tets are
 * adjacent (share an internal face {center, edge}) iff their hull faces share that
 * edge, so this doubles as the fan-tet adjacency the boundary flood walks.
 * Built once per hull by sorting the 3*Nf directed edges and pairing opposites.
 * If out_edges is non-NULL it also receives the unique undirected hull edges as
 * {va, vb, f1, f2} quads (count in *out_ne) -- the N-face clip's edge-walk
 * input. Returns 1 OK (outputs malloc'd, caller frees), 0 allocation error. */
static int build_face_adjacency(const s_convh *ch, int **out_fadj,
                                int **out_edges, int *out_ne)
{
    int Nf = ch->Nf;
    int (*E)[3] = malloc(sizeof(int[3]) * (size_t)(3 * Nf > 0 ? 3 * Nf : 1)); /* {a,b,face} */
    int *fadj   = malloc(sizeof(int) * (size_t)(3 * Nf > 0 ? 3 * Nf : 1));
    int *cnt    = calloc((size_t)(Nf > 0 ? Nf : 1), sizeof(int));
    int *edges  = out_edges ? malloc(sizeof(int) * 4 * (size_t)(3 * Nf > 0 ? 3 * Nf : 1) / 2)
                            : NULL;
    int ne = 0;
    if (!E || !fadj || !cnt || (out_edges && !edges))
        { free(E); free(fadj); free(cnt); free(edges); return 0; }
    for (int f = 0; f < Nf; f++) {
        int k = 3 * f;
        fadj[k] = fadj[k+1] = fadj[k+2] = -1;
        for (int e = 0; e < 3; e++) {
            int u = ch->faces[3*f+e], v = ch->faces[3*f+(e+1)%3];
            if (u > v) { int t = u; u = v; v = t; }
            E[3*f+e][0] = u; E[3*f+e][1] = v; E[3*f+e][2] = f;
        }
    }
    qsort(E, (size_t)(3 * Nf), sizeof(int[3]), cmp_edge_ab);   /* by (a,b) */
    for (int i = 0; i + 1 < 3 * Nf; ) {
        if (E[i][0] == E[i+1][0] && E[i][1] == E[i+1][1]) {
            int f1 = E[i][2], f2 = E[i+1][2];
            if (cnt[f1] < 3) fadj[3*f1 + cnt[f1]++] = f2;
            if (cnt[f2] < 3) fadj[3*f2 + cnt[f2]++] = f1;
            if (edges) {
                edges[4*ne+0] = E[i][0]; edges[4*ne+1] = E[i][1];
                edges[4*ne+2] = f1;      edges[4*ne+3] = f2;
                ne++;
            }
            i += 2;
        } else i++;
    }
    free(E); free(cnt);
    *out_fadj = fadj;
    if (out_edges) { *out_edges = edges; *out_ne = ne; }
    return 1;
}

/* ---- N-face clip ---------------------------------------------------------
 * The vertices of cell ^ hull are produced directly, each with its exact incidence
 * (s_vlabel: bisector partners + domain plane classes, see piece_comb.h):
 *   type 1: hull vertices, to every cell containing them (global exact owner descent)
 *   type 2: hull edge ^ bisector crossings               (global 1D Voronoi edge-walk)
 *   type 3: Voronoi edge ^ face-triangle crossings       (per cell, per hit face)
 *   type 4: Voronoi vertices (duals) inside the hull     (clearance prescreen + exact
 *                                                         ray-exit test)
 * Incidence rule (what makes the lattice exact): a cell's label lists EVERY DT
 * neighbour bisector and EVERY domain class through the point. Types 1-2 collect
 * the point's tie cluster (completed by a DT walk at degenerate seeds) and keep,
 * per receiving cell, its DT neighbours; types 3-4 test the cell's own
 * neighbours. Points of rank < 3 among the real planes get key tag -1 (dropped). */

struct cvx_prec { int cell; s_point p; s_vlabel lb; };   /* pooled boundary vertex record */
struct cvx_frec { int cell; int face; };    /* patch-flood seed record */

/* CSR-bucket records (any struct whose FIRST member is the int cell) by cell.
 * out_off: N+1 offsets; out_idx: record indices grouped per cell. 1 OK, 0 err. */
static int csr_bucket_recs(int N, const void *recs, int nrec, size_t stride,
                           int **out_off, int **out_idx)
{
    int *off = calloc((size_t)N + 1, sizeof(int));
    int *idx = malloc(sizeof(int) * (size_t)(nrec > 0 ? nrec : 1));
    int *cur = malloc(sizeof(int) * (size_t)(N > 0 ? N : 1));
    if (!off || !idx || !cur) { free(off); free(idx); free(cur); return 0; }
    for (int r = 0; r < nrec; r++) {
        int c = *(const int *)((const char *)recs + (size_t)r * stride);
        if (c >= 0 && c < N) off[c + 1]++;
    }
    for (int c = 0; c < N; c++) off[c + 1] += off[c];
    memcpy(cur, off, sizeof(int) * (size_t)N);
    for (int r = 0; r < nrec; r++) {
        int c = *(const int *)((const char *)recs + (size_t)r * stride);
        if (c >= 0 && c < N) idx[cur[c]++] = r;
    }
    free(cur);
    *out_off = off; *out_idx = idx;
    return 1;
}

/* CSR of faces incident to each hull point (3*Nf entries). 1 OK, 0 err. */
static int build_vertex_faces(const s_convh *ch, int **out_off, int **out_lst)
{
    int nv = ch->points.N, Nf = ch->Nf;
    int *off = calloc((size_t)nv + 1, sizeof(int));
    int *lst = malloc(sizeof(int) * (size_t)(3 * Nf > 0 ? 3 * Nf : 1));
    int *cur = malloc(sizeof(int) * (size_t)(nv > 0 ? nv : 1));
    if (!off || !lst || !cur) { free(off); free(lst); free(cur); return 0; }
    for (int f = 0; f < 3 * Nf; f++) off[ch->faces[f] + 1]++;
    for (int v = 0; v < nv; v++) off[v + 1] += off[v];
    memcpy(cur, off, sizeof(int) * (size_t)nv);
    for (int f = 0; f < Nf; f++)
        for (int k = 0; k < 3; k++)
            lst[cur[ch->faces[3*f+k]]++] = f;
    free(cur);
    *out_off = off; *out_lst = lst;
    return 1;
}

/* Domain plane classes (s_pc_dom) + per-face class + float class normals. */
struct cvx_dom {
    s_pc_dom pd;
    int *cls; int ncls;            /* cls[f]: class of hull face f */
    int *tri, *vc_off, *vc, *pair;
    int8_t *tsgn;
    uint8_t *ediff;                /* 3 per face: the face across edge k (faces[3f+k],
                                      faces[3f+(k+1)%3]) has another class */
    double *nrm;                   /* 3 per class: float normal of tri (coincidence prescreen) */
};

static void cvx_dom_free(struct cvx_dom *D)
{
    free(D->cls); free(D->tri); free(D->vc_off); free(D->vc); free(D->pair);
    free(D->tsgn); free(D->nrm); free(D->ediff);
    memset(D, 0, sizeof(*D));
}

static int cvx_pair_cmp(const void *A, const void *B)
{
    const int *a = A, *b = B;
    if (a[0] != b[0]) return a[0] < b[0] ? -1 : 1;
    return (a[1] > b[1]) - (a[1] < b[1]);
}

static int cvx_third(const s_convh *hull, int f, int va, int vb)
{
    for (int q = 0; q < 3; q++) {
        int x = hull->faces[3*f + q];
        if (x != va && x != vb) return x;
    }
    return -1;
}

/* Does face g contain both va and vb? */
static int cvx_has_edge(const s_convh *hull, int g, int va, int vb)
{
    const int *G = hull->faces + 3 * g;
    return (G[0] == va || G[1] == va || G[2] == va) && (G[0] == vb || G[1] == vb || G[2] == vb);
}

/* Classes: hull triangles merged by exact coplanarity across shared edges (a facet
 * of a convex polytope is one edge-connected set of triangles). W must be strictly
 * inside the hull. Returns 1 OK, 0 allocation error, -1 degenerate domain. */
static int cvx_dom_build(const s_convh *hull, s_point W, const int *fadj,
                         const int *hull_edges, int n_hull_edges,
                         const int *vf_off, const int *vf_lst, struct cvx_dom *D)
{
    memset(D, 0, sizeof(*D));
    int Nf = hull->Nf, nv = hull->points.N;
    const s_point *P = hull->points.p;
    int *par = malloc(sizeof(int) * (size_t)(Nf ? Nf : 1));
    D->cls    = malloc(sizeof(int) * (size_t)(Nf ? Nf : 1));
    D->tri    = malloc(sizeof(int) * 3 * (size_t)(Nf ? Nf : 1));
    D->tsgn   = malloc((size_t)(Nf ? Nf : 1));
    D->nrm    = malloc(sizeof(double) * 3 * (size_t)(Nf ? Nf : 1));
    D->vc_off = calloc((size_t)nv + 1, sizeof(int));
    D->vc     = malloc(sizeof(int) * (size_t)(3 * Nf ? 3 * Nf : 1));
    D->pair   = malloc(sizeof(int) * 6 * (size_t)(n_hull_edges ? n_hull_edges : 1));
    D->ediff  = malloc(3 * (size_t)(Nf ? Nf : 1));
    if (!par || !D->cls || !D->tri || !D->tsgn || !D->nrm || !D->vc_off || !D->vc || !D->pair || !D->ediff) {
        free(par); cvx_dom_free(D); return 0;
    }
    for (int f = 0; f < Nf; f++) par[f] = f;
    for (int f = 0; f < Nf; f++) {
        const int *F = hull->faces + 3 * f;
        s_point A = P[F[0]], B = P[F[1]], C = P[F[2]];
        for (int k = 0; k < 3; k++) {
            int g = fadj[3*f + k], x = -1;
            if (g <= f) continue;
            for (int q = 0; q < 3; q++) {
                int y = hull->faces[3*g + q];
                if (y != F[0] && y != F[1] && y != F[2]) x = y;
            }
            if (x < 0) continue;
            s_point X = P[x];
            if (orient3d(A.x,A.y,A.z, B.x,B.y,B.z, C.x,C.y,C.z, X.x,X.y,X.z) != 0) continue;
            int a = f, b = g;
            while (par[a] != a) a = par[a] = par[par[a]];
            while (par[b] != b) b = par[b] = par[par[b]];
            if (a != b) par[a > b ? a : b] = a < b ? a : b;
        }
    }
    int n = 0;
    for (int f = 0; f < Nf; f++) {
        int r = f;
        while (par[r] != r) r = par[r];
        if (r != f) { D->cls[f] = D->cls[r]; continue; }    /* r < f: already numbered */
        D->cls[f] = n;
        const int *F = hull->faces + 3 * f;
        s_point A = P[F[0]], Q = P[F[1]], R = P[F[2]];
        for (int q = 0; q < 3; q++) D->tri[3*n + q] = F[q];
        D->tsgn[n] = (int8_t)orient3d_dd(Q.x,Q.y,Q.z, A.x,A.y,A.z, R.x,R.y,R.z, A.x,A.y,A.z,
                                         W.x,W.y,W.z, A.x,A.y,A.z);
        s_point nn = cross_prod(subtract_points(Q, A), subtract_points(R, A));
        D->nrm[3*n] = nn.x; D->nrm[3*n+1] = nn.y; D->nrm[3*n+2] = nn.z;
        if (!D->tsgn[n]) { free(par); cvx_dom_free(D); return -1; }
        n++;
    }
    free(par);
    D->ncls = n;
    for (int f = 0; f < Nf; f++)
        for (int k = 0; k < 3; k++) {
            int va = hull->faces[3*f + k], vb = hull->faces[3*f + (k+1)%3], d = 0;
            for (int q = 0; q < 3; q++) {
                int g = fadj[3*f + q];
                if (g >= 0 && cvx_has_edge(hull, g, va, vb)) d = D->cls[g] != D->cls[f];
            }
            D->ediff[3*f + k] = (uint8_t)d;
        }
    for (int v = 0, k = 0; v < nv; v++) {                    /* sorted classes per vertex */
        int lo = k;
        for (int q = vf_off[v]; q < vf_off[v+1]; q++) {
            int c = D->cls[vf_lst[q]], j = k;
            int dup = 0;
            for (int i = lo; i < k && !dup; i++) dup = (D->vc[i] == c);
            if (dup) continue;
            while (j > lo && D->vc[j-1] > c) { D->vc[j] = D->vc[j-1]; j--; }
            D->vc[j] = c; k++;
        }
        D->vc_off[v+1] = k;
    }
    int np = 0;
    for (int e = 0; e < n_hull_edges; e++) {
        int va = hull_edges[4*e], vb = hull_edges[4*e+1], f1 = hull_edges[4*e+2], f2 = hull_edges[4*e+3];
        int c1 = D->cls[f1], c2 = D->cls[f2];
        if (c1 == c2) continue;
        if (c1 > c2) { int t = c1; c1 = c2; c2 = t; t = f1; f1 = f2; f2 = t; }
        int *E = D->pair + 6 * np++;
        E[0] = c1; E[1] = c2; E[2] = va; E[3] = vb;
        E[4] = cvx_third(hull, f1, va, vb); E[5] = cvx_third(hull, f2, va, vb);
    }
    qsort(D->pair, (size_t)np, 6 * sizeof(int), cvx_pair_cmp);
    int m = 0;
    for (int i = 0; i < np; i++)
        if (!m || cvx_pair_cmp(D->pair + 6*(m-1), D->pair + 6*i))
            memmove(D->pair + 6 * m++, D->pair + 6 * i, 6 * sizeof(int));
    D->pd = (s_pc_dom){ P, D->tri, D->tsgn, W, D->vc_off, D->vc, D->pair, m };
    return 1;
}

/* Is t a DT neighbour of q (neighbour lists are sorted)? */
static int cvx_is_nbr(const s_cell_adjacency *adj, int q, int t)
{
    int lo = adj->offset[q], hi = adj->offset[q+1] - 1;
    while (lo <= hi) {
        int mid = (lo + hi) >> 1, x = adj->neighbor[mid];
        if (x == t) return 1;
        if (x < t) lo = mid + 1; else hi = mid - 1;
    }
    return 0;
}

/* Label of a candidate of cell s: partners bis[0..nb) (s skipped; with adj only
 * DT neighbours of s are kept) and the domain incidence: hull vertex v (>= 0; its
 * classes) or the classes cls[0..nc) (duplicates ok; > 2 distinct overflows: such
 * a point is a hull vertex and must be passed as v). Key by cvx_label_finish. */
static void cvx_label_set(s_vlabel *L, int s, const int *bis, int nb,
                          const s_cell_adjacency *adj,
                          const struct cvx_dom *D, int v, const int *cls, int nc)
{
    *L = vlabel_make3((s_vkey){ -1, -1, -1, -1, -1, -1, -1 }, 0, -1, -1, -1);
    for (int k = 0; k < nb; k++)
        if (bis[k] != s && (!adj || cvx_is_nbr(adj, s, bis[k]))) vlabel_add_bis(L, bis[k]);
    if (v >= 0) {
        if (D->vc_off[v+1] - D->vc_off[v] >= 3) { L->cdt[0] = -2 - v; return; }
        cls = D->vc + D->vc_off[v]; nc = D->vc_off[v+1] - D->vc_off[v];
    }
    int a = -1, b = -1;
    for (int k = 0; k < nc; k++) {
        int c = cls[k];
        if (c == a || c == b) continue;
        if (a < 0) a = c; else if (b < 0) b = c; else vlabel_add_ovf(L, 1);
    }
    if (b >= 0 && b < a) { int t = a; a = b; b = t; }
    L->cdt[0] = a; L->cdt[1] = b;
}

/* Partner of the bisector coincident with class c in this cell, -1 none. */
static int cvx_dco_partner(const int *dco, int ndco, int c)
{
    for (int k = 0; k < ndco; k++) if (dco[2*k] == c) return dco[2*k+1];
    return -1;
}

/* Exact: do the label's real planes for cell s (bisectors {s,t}, domain classes; a
 * class coincident with bisector t (dco) counts as t) have rank 3? Domain classes
 * through one point: >= 3 meet at a polytope vertex (rank 3); 2 share a hull edge E,
 * so a bisector adds rank iff E.(t-s) != 0; 1 adds rank with two partners iff
 * det(n, t1-s, t2-s) != 0. */
static int cvx_rank3(const s_vlabel *L, int s, const s_points *seeds,
                     const struct cvx_dom *D, const int *dco, int ndco)
{
    int E[SV_NBIS + 16], ne = 0;
    for (int k = 0; k < SV_NBIS; k++) if (L->bis[k] >= 0) E[ne++] = L->bis[k];
    int two[2] = { L->cdt[0], L->cdt[1] }, nd = 0, Dc[2] = { -1, -1 };
    const int *cl = two; int ncl = (two[0] >= 0) + (two[1] >= 0);
    if (two[0] <= -2) { int v = -2 - two[0]; cl = D->vc + D->vc_off[v]; ncl = D->vc_off[v+1] - D->vc_off[v]; }
    for (int k = 0; k < ncl; k++) {
        int t = cvx_dco_partner(dco, ndco, cl[k]);
        if (t < 0) { if (nd < 2) Dc[nd] = cl[k]; if (++nd >= 3) return 1; continue; }
        int seen = 0;
        for (int i = 0; i < ne && !seen; i++) seen = (E[i] == t);
        if (!seen && ne < SV_NBIS + 16) E[ne++] = t;
    }
    s_point sp = seeds->p[s];
    if (nd == 2) {
        const int *e = pc_dom_pair(&D->pd, Dc[0], Dc[1]);
        if (!e) return 1;                    /* not on one hull edge: cannot happen */
        s_point A = D->pd.P[e[2]], B = D->pd.P[e[3]];
        for (int i = 0; i < ne; i++) {
            s_point t = seeds->p[E[i]];
            if (lp2_D_T1_S(A.x,A.y,A.z, B.x,B.y,B.z, sp.x,sp.y,sp.z, t.x,t.y,t.z)) return 1;
        }
        return 0;
    }
    if (nd == 1) {
        const int *T = D->tri + 3 * Dc[0];
        s_point A = D->pd.P[T[0]], Q = D->pd.P[T[1]], R = D->pd.P[T[2]];
        for (int i = 0; i < ne; i++) for (int j = i + 1; j < ne; j++) {
            s_point t1 = seeds->p[E[i]], t2 = seeds->p[E[j]];
            if (lp3_D_TSS(A.x,A.y,A.z, Q.x,Q.y,Q.z, R.x,R.y,R.z, sp.x,sp.y,sp.z,
                          t1.x,t1.y,t1.z, t2.x,t2.y,t2.z)) return 1;
        }
        return 0;
    }
    for (int i = 0; i < ne; i++) for (int j = i + 1; j < ne; j++) for (int k = j + 1; k < ne; k++) {
        s_point a = seeds->p[E[i]], b = seeds->p[E[j]], c = seeds->p[E[k]];
        if (orient3d_dd(a.x,a.y,a.z, sp.x,sp.y,sp.z, b.x,b.y,b.z, sp.x,sp.y,sp.z,
                        c.x,c.y,c.z, sp.x,sp.y,sp.z)) return 1;
    }
    return 0;
}

/* Key from the incidence alone (cluster E = {s} + partners, sorted):
 * affinely independent 4 in E -> VV(smallest such 4); else hull vertex v -> DV(v);
 * two classes -> DE(classes, E[0..1]); one class -> DF(class, E[0..2]). With
 * check_rank, a label of real-plane rank < 3 gets key.tag -1 instead. */
static void cvx_label_finish(s_vlabel *L, int s, const s_points *seeds,
                             const struct cvx_dom *D, int check_rank)
{
    if (check_rank && !cvx_rank3(L, s, seeds, D, NULL, 0)) { L->key.tag = -1; return; }
    int32_t E[SV_NBIS + 1]; int ne = 0;
    E[ne++] = s;
    for (int k = 0; k < SV_NBIS; k++) if (L->bis[k] >= 0) E[ne++] = L->bis[k];
    for (int i = 1; i < ne; i++) {
        int32_t x = E[i]; int j = i - 1;
        while (j >= 0 && E[j] > x) { E[j+1] = E[j]; j--; }
        E[j+1] = x;
    }
    for (int i = ne; i < 3; i++) E[i] = -1;
    int32_t k4[4];
    const int32_t *C = L->cdt;
    if (ne >= 4 && seed_indep4(E, ne, seeds, k4)) L->key = vkey_VV(k4[0], k4[1], k4[2], k4[3]);
    else if (C[0] <= -2) L->key = (s_vkey){ VK_DV, -2 - C[0], -1, -1, -1, -1, -1 };
    else if (C[1] >= 0)  L->key = (s_vkey){ VK_DE, C[0], C[1], E[0], E[1], -1, -1 };
    else if (C[0] >= 0)  L->key = (s_vkey){ VK_DF, C[0], E[0], E[1], E[2], -1, -1 };
    else L->key.tag = -1;                    /* no vertex (rank < 3) */
}

/* Tie cluster T[0..n) (T[0] = the cell whose tie test `tied` is relative to):
 * with walk, close it over DT edges (members' neighbours that are tied), else only
 * T[0]'s neighbours. Returns the count, or -1 beyond cap. */
typedef int (*cvx_tied_fn)(int t, const void *ctx);
static int cvx_cluster(int *T, int n, int cap, int walk, int N,
                       const s_cell_adjacency *adj, cvx_tied_fn tied, const void *ctx)
{
    for (int h = 0; h < (walk ? n : 1); h++) {
        int m = T[h];
        for (int k = adj->offset[m]; k < adj->offset[m+1]; k++) {
            int u = adj->neighbor[k], seen = 0;
            if (u < 0 || u >= N) continue;
            for (int i = 0; i < n && !seen; i++) seen = (T[i] == u);
            if (seen || !tied(u, ctx)) continue;
            if (n == cap) return -1;
            T[n++] = u;
        }
    }
    return n;
}

struct cvx_vtie { const s_points *seeds; const double *w; s_point V; int m; };
static int cvx_vertex_tied(int t, const void *ctx)
{
    const struct cvx_vtie *X = ctx;
    s_point V = X->V, sm = X->seeds->p[X->m], st = X->seeds->p[t];
    return (X->w ? power_lp2_feasible_T0_T1_S(V.x,V.y,V.z, sm.x,sm.y,sm.z, st.x,st.y,st.z,
                                              X->w[X->m], X->w[t])
                 : lp2_feasible_T0_T1_S(V.x,V.y,V.z, sm.x,sm.y,sm.z, st.x,st.y,st.z)) == 0;
}

/* Signs of bisector m->t at the ends of edge AB (> 0: t strictly closer). */
static void cvx_edge_signs(const s_points *seeds, const double *w, s_point A, s_point B,
                           int m, int t, int *sA, int *sB)
{
    s_point sm = seeds->p[m], st = seeds->p[t];
    if (w) {
        *sA = -power_lp2_feasible_T0_T1_S(A.x,A.y,A.z, sm.x,sm.y,sm.z, st.x,st.y,st.z, w[m], w[t]);
        *sB = -power_lp2_feasible_T0_T1_S(B.x,B.y,B.z, sm.x,sm.y,sm.z, st.x,st.y,st.z, w[m], w[t]);
    } else {
        *sA = -lp2_feasible_T0_T1_S(A.x,A.y,A.z, sm.x,sm.y,sm.z, st.x,st.y,st.z);
        *sB = -lp2_feasible_T0_T1_S(B.x,B.y,B.z, sm.x,sm.y,sm.z, st.x,st.y,st.z);
    }
}

/* t tied with m at the crossing X of bisector m->hi on edge AB (X interior):
 * the edge lies in bisector m->t, or m->t crosses it at the same parameter. */
struct cvx_etie { const s_points *seeds; const double *w; s_point A, B; int m, hi; };
static int cvx_edge_tied(int t, const void *ctx)
{
    const struct cvx_etie *X = ctx;
    if (t == X->hi) return 1;
    int sA, sB;
    cvx_edge_signs(X->seeds, X->w, X->A, X->B, X->m, t, &sA, &sB);
    if (sA == 0 && sB == 0) return 1;
    if (!((sA > 0 && sB < 0) || (sA < 0 && sB > 0))) return 0;
    const double *w = X->w;
    return cmp_crossings(X->A, X->B, X->seeds->p[X->m], X->seeds->p[t], X->seeds->p[X->hi],
                         w ? w[X->m] : 0.0, w ? w[t] : 0.0, w ? w[X->hi] : 0.0) == 0;
}

/* Emit a type-1/2 vertex to cell c: pool point + label + patch seeds for faces
 * fa/fb (fb may be -1). 1 OK, 0 allocation error. */
static int cvx_emit(int c, s_point P, const s_vlabel *lb, int fa, int fb,
                    s_dynarray *precs, s_dynarray *frecs)
{
    struct cvx_prec pr = { c, P, *lb };
    if (!dynarray_push(precs, &pr)) return 0;
    struct cvx_frec fr = { c, fa };
    if (fa >= 0 && !dynarray_push(frecs, &fr)) return 0;
    fr.face = fb;
    if (fb >= 0 && !dynarray_push(frecs, &fr)) return 0;
    return 1;
}

#define CVX_CLUSTER_MAX 64

/* March hull edge A->B (faces f1,f2) through the seeds' Voronoi diagram: the
 * restriction to the segment is a 1D Voronoi partition. If the owner of A only
 * touches the edge at A (tie), the walk first moves to the tied cell the edge
 * enters. Each crossing (the binding bisector at the current cell's interval high
 * end, never at A or B: those are type-1 points) goes to its whole tie cluster:
 * exact co-crossers and cells whose bisector contains the edge. Same exact 1D-LP
 * predicates as clip category (d). Returns 1 OK, 0 allocation error, -1 walk
 * anomaly (bug). */
static int cvx_edge_walk(const s_points *seeds, const double *seed_weights,
                         const s_cell_adjacency *adj, const uint8_t *degen,
                         const struct cvx_dom *D,
                         int N, s_point A, s_point B, int owner_a, int f1, int f2,
                         s_dynarray *precs, s_dynarray *frecs)
{
    int ec[2] = { D->cls[f1], D->cls[f2] };
    int m = owner_a, at_A = 1;
    for (int steps = 0; steps <= 2 * N + 8; steps++) {
        int NB = adj->offset[m+1] - adj->offset[m];
        const int *nbr = NB ? adj->neighbor + adj->offset[m] : NULL;
        s_point sm = seeds->p[m];
        double wm = seed_weights ? seed_weights[m] : 0.0;
        int hi_k = -1, move = -1;
        for (int k = 0; k < NB && move < 0; k++) {
            s_point t = seeds->p[nbr[k]];
            double wt = seed_weights ? seed_weights[nbr[k]] : 0.0;
            int sA, sB;
            cvx_edge_signs(seeds, seed_weights, A, B, m, nbr[k], &sA, &sB);
            if (sA <= 0 && sB <= 0) continue;            /* edge on m's side (or in the bisector) */
            if (at_A && sA == 0) { move = nbr[k]; continue; }   /* tie at A, edge enters nbr */
            if (sA >= 0 && sB >= 0) return -1;           /* m does not meet the edge interior */
            int slope = lp3_slope_TTS(A.x,A.y,A.z, B.x,B.y,B.z, sm.x,sm.y,sm.z, t.x,t.y,t.z);
            if (slope < 0) {                             /* leaving crossing (HI bound) */
                if (hi_k < 0 || cmp_crossings(A,B,sm, t, seeds->p[nbr[hi_k]],
                        wm, wt, seed_weights ? seed_weights[nbr[hi_k]] : 0.0) < 0) hi_k = k;
            }
        }
        if (move >= 0) { m = move; continue; }
        if (hi_k < 0) return 1;                          /* interval reaches B: done */
        int hi = nbr[hi_k];
        s_point t = seeds->p[hi];
        double wt_hi = seed_weights ? seed_weights[hi] : 0.0;
        double gA = power_diff(A, sm, t, wm, wt_hi), gB = power_diff(B, sm, t, wm, wt_hi);
        double lam = gA / (gA - gB);
        s_point X = { .x = A.x + lam*(B.x-A.x), .y = A.y + lam*(B.y-A.y),
                      .z = A.z + lam*(B.z-A.z) };
        int T[CVX_CLUSTER_MAX];
        T[0] = m; T[1] = hi;
        struct cvx_etie ctx = { seeds, seed_weights, A, B, m, hi };
        int nT = cvx_cluster(T, 2, CVX_CLUSTER_MAX, degen[m], N, adj, cvx_edge_tied, &ctx);
        int tovf = nT < 0;
        if (tovf) nT = 2;
        for (int q = 0; q < nT; q++) {
            s_vlabel lb;
            cvx_label_set(&lb, T[q], T, nT, nT > 2 ? adj : NULL, D, -1, ec, 2);
            if (tovf) vlabel_add_ovf(&lb, 1);
            cvx_label_finish(&lb, T[q], seeds, D, 1);
            if (!cvx_emit(T[q], X, &lb, f1, f2, precs, frecs)) return 0;
        }
        m = hi; at_A = 0;
    }
    return -1;                                           /* cycle guard tripped */
}

/* Type 3: crossings of the cell's dual Voronoi edges with face fi's plane,
 * confined to the face triangle by the exact in-plane TRI constraints
 * (lp_feasible_S_S_T*) and to the open Voronoi edge segment by its <=2 caps
 * (lp3_feasible_TSS_S). A crossing at a Voronoi vertex is a type-4 point; one on a
 * hull edge between two classes, or at a hull vertex with several classes, is a
 * type-2 / type-1 point: those are left to their producers (complete incidence
 * there). Appends the float solves + labels. Returns 1 OK, 0 allocation error. */
static int cvx_face_crossings(const s_convh *ch, int fi, int seed_id,
                              const s_points *seeds, const double *seed_weights,
                              const int *ve, int n_edge,
                              const struct cvx_dom *D, const int *nbr, int NB, int degen_s,
                              s_dynarray *pts, s_dynarray *labs)
{
    const int *F = ch->faces + 3 * fi;
    s_point Aq = ch->points.p[F[0]], Qq = ch->points.p[F[1]], Rq = ch->points.p[F[2]];
    int cf = D->cls[fi];
    /* in-plane constraint k (T0 = edge A-C, T1 = A-B, T2 = B-C): adjacent face class
     * differs -> crossing on it is a type-2 point; vertex T0^T1 = A, T1^T2 = B, T0^T2 = C */
    const uint8_t *ed = D->ediff + 3 * fi;
    int ecl[3] = { ed[2], ed[0], ed[1] };
    s_point s = seeds->p[seed_id];
    double s_w = seed_weights ? seed_weights[seed_id] : 0.0;
    s_point nf = cross_prod(subtract_points(Qq,Aq), subtract_points(Rq,Aq));
    double df = dot_prod(nf, subtract_points(Aq, s));   /* solved for X - s */
    for (int ei = 0; ei < n_edge; ei++) {
        int j1 = ve[4*ei+0], j2 = ve[4*ei+1];
        int cap[2] = { ve[4*ei+2], ve[4*ei+3] };
        s_point t1 = seeds->p[j1], t2 = seeds->p[j2];
        double wt1 = seed_weights ? seed_weights[j1] : 0.0;
        double wt2 = seed_weights ? seed_weights[j2] : 0.0;
        if (lp3_D_TSS(Aq.x,Aq.y,Aq.z, Qq.x,Qq.y,Qq.z, Rq.x,Rq.y,Rq.z,
                      s.x,s.y,s.z, t1.x,t1.y,t1.z, t2.x,t2.y,t2.z) == 0)
            continue;                                    /* Voronoi edge parallel to face */
        int keep = 1;
        for (int c2 = 0; c2 < 2 && keep; c2++) {         /* on the open edge segment */
            if (cap[c2] < 0) continue;
            s_point u = seeds->p[cap[c2]];
            double wu = seed_weights ? seed_weights[cap[c2]] : 0.0;
            int fe = seed_weights
                ? power_lp3_feasible_TSS_S(Aq.x,Aq.y,Aq.z, Qq.x,Qq.y,Qq.z, Rq.x,Rq.y,Rq.z,
                                          s.x,s.y,s.z, t1.x,t1.y,t1.z, t2.x,t2.y,t2.z,
                                          u.x,u.y,u.z, s_w,wt1,wt2,wu)
                : lp3_feasible_TSS_S(Aq.x,Aq.y,Aq.z, Qq.x,Qq.y,Qq.z, Rq.x,Rq.y,Rq.z,
                                    s.x,s.y,s.z, t1.x,t1.y,t1.z, t2.x,t2.y,t2.z,
                                    u.x,u.y,u.z);
            if (fe <= 0) keep = 0;                       /* outside, or at the Voronoi vertex */
        }
        if (!keep) continue;
        int r[3];
        if (seed_weights) {
            r[0] = power_lp2_feasible_S_S_T0(Aq.x,Aq.y,Aq.z, Qq.x,Qq.y,Qq.z, Rq.x,Rq.y,Rq.z,
                                             s.x,s.y,s.z, t1.x,t1.y,t1.z, t2.x,t2.y,t2.z, s_w,wt1,wt2);
            if (r[0] < 0) continue;
            r[1] = power_lp2_feasible_S_S_T1(Aq.x,Aq.y,Aq.z, Qq.x,Qq.y,Qq.z, Rq.x,Rq.y,Rq.z,
                                             s.x,s.y,s.z, t1.x,t1.y,t1.z, t2.x,t2.y,t2.z, s_w,wt1,wt2);
            if (r[1] < 0) continue;
            r[2] = power_lp2_feasible_S_S_T2(Aq.x,Aq.y,Aq.z, Qq.x,Qq.y,Qq.z, Rq.x,Rq.y,Rq.z,
                                             s.x,s.y,s.z, t1.x,t1.y,t1.z, t2.x,t2.y,t2.z, s_w,wt1,wt2);
            if (r[2] < 0) continue;
        } else {
            r[0] = lp2_feasible_S_S_T0(Aq.x,Aq.y,Aq.z, Qq.x,Qq.y,Qq.z, Rq.x,Rq.y,Rq.z,
                                       s.x,s.y,s.z, t1.x,t1.y,t1.z, t2.x,t2.y,t2.z);
            if (r[0] < 0) continue;
            r[1] = lp2_feasible_S_S_T1(Aq.x,Aq.y,Aq.z, Qq.x,Qq.y,Qq.z, Rq.x,Rq.y,Rq.z,
                                       s.x,s.y,s.z, t1.x,t1.y,t1.z, t2.x,t2.y,t2.z);
            if (r[1] < 0) continue;
            r[2] = lp2_feasible_S_S_T2(Aq.x,Aq.y,Aq.z, Qq.x,Qq.y,Qq.z, Rq.x,Rq.y,Rq.z,
                                       s.x,s.y,s.z, t1.x,t1.y,t1.z, t2.x,t2.y,t2.z);
            if (r[2] < 0) continue;
        }
        int nz = (r[0] == 0) + (r[1] == 0) + (r[2] == 0);
        if (nz == 1 && ((r[0] == 0 && ecl[0]) || (r[1] == 0 && ecl[1]) || (r[2] == 0 && ecl[2])))
            continue;                                    /* on a hull edge between classes */
        if (nz >= 2) {                                   /* at a triangle vertex */
            int v = r[1] ? F[2] : r[0] ? F[1] : F[0];    /* T0T2 = C, T1T2 = B, T0T1 = A */
            if (D->vc_off[v+1] - D->vc_off[v] > 1) continue;
        }
        s_point n1 = subtract_points(t1, s);
        double d1 = 0.5*dot_prod(n1,n1) + 0.5*(s_w - wt1);
        s_point n2 = subtract_points(t2, s);
        double d2 = 0.5*dot_prod(n2,n2) + 0.5*(s_w - wt2);
        double M[3][3] = {{n1.x,n1.y,n1.z},{n2.x,n2.y,n2.z},{nf.x,nf.y,nf.z}};
        double rhs[3] = { d1, d2, df }, x[3];
        if (solve_3x3_ppivot(M, rhs, x) != 3) continue;
        s_point Pt = { .x = s.x + x[0], .y = s.y + x[1], .z = s.z + x[2] };
        int32_t Bc[SV_NBIS]; int nb = 0, ndrop = 0;
        if (degen_s) nb = canonical_edge_cluster(seed_id, j1, j2, seeds, seed_weights,
                                                 nbr, NB, Bc, &ndrop);
        else { Bc[nb++] = j1; Bc[nb++] = j2; }
        int bi[SV_NBIS];
        for (int q = 0; q < nb; q++) bi[q] = Bc[q];
        s_vlabel lb;
        cvx_label_set(&lb, seed_id, bi, nb, NULL, D, -1, &cf, 1);
        if (ndrop) vlabel_add_ovf(&lb, ndrop);
        cvx_label_finish(&lb, seed_id, seeds, D, 0);     /* D_TSS != 0: rank 3 */
        if (!dynarray_push(pts, &Pt) || !dynarray_push(labs, &lb)) return 0;
    }
    return 1;
}

/* Per-diagram float geometry cache for the surface locators: outward-oriented
 * face normals fno[3f..] and plane offsets fgo[f] (X inside face f iff
 * dot(fno_f, X) <= fgo_f), plus the squared circumscribed (R2max, over hull
 * points) and inscribed (r2ins, min center-plane distance) radii around the
 * interior center. Pure prescreen data -- no exact decision consumes it. */
struct cvx_geom {
    double *fno;    /* 3*Nf outward normals (unnormalized) */
    double *fgo;    /* Nf plane offsets */
    double  R2max, r2ins;
    s_point center;
};

static int cvx_geom_build(const s_convh *ch, s_point center, struct cvx_geom *g)
{
    int Nf = ch->Nf;
    g->center = center;
    g->fno = malloc(sizeof(double) * 3 * (size_t)(Nf > 0 ? Nf : 1));
    g->fgo = malloc(sizeof(double) * (size_t)(Nf > 0 ? Nf : 1));
    if (!g->fno || !g->fgo) { free(g->fno); free(g->fgo); return 0; }
    double r2ins = 1e300;
    for (int f = 0; f < Nf; f++) {
        s_point nrm = ch->fnormals[f];
        s_point fp  = ch->points.p[ch->faces[3*f]];
        double so  = dot_prod(nrm, subtract_points(fp, center));
        double sgn = (so >= 0) ? 1.0 : -1.0;
        g->fno[3*f+0] = sgn * nrm.x;
        g->fno[3*f+1] = sgn * nrm.y;
        g->fno[3*f+2] = sgn * nrm.z;
        g->fgo[f] = g->fno[3*f]*fp.x + g->fno[3*f+1]*fp.y + g->fno[3*f+2]*fp.z;
        double n2 = norm_squared(nrm);
        if (n2 > 0) { double d2 = (sgn*so)*(sgn*so)/n2; if (d2 < r2ins) r2ins = d2; }
    }
    double R2max = 0.0;
    for (int v = 0; v < ch->points.N; v++) {
        double d2 = norm_squared(subtract_points(ch->points.p[v], center));
        if (d2 > R2max) R2max = d2;
    }
    g->R2max = R2max; g->r2ins = r2ins;
    return 1;
}

static void cvx_geom_free(struct cvx_geom *g) { free(g->fno); free(g->fgo); }

/* Type 4 straggler test: is the Voronoi vertex dual to {s,t1,t2,t3} inside the hull?
 * Convexity: a point is inside the hull iff it is inside the plane of the face where
 * the ray center->point exits (the last plane the ray crosses). The float
 * circumcentre cc only LOCATES candidate exit faces (all faces within a
 * relative band of the minimal crossing t, plus the minimal face's edge
 * neighbours); each candidate is then decided by the implicit exact
 * lp3_feasible_SSS_T -- an inside point is inside EVERY plane, so testing a
 * superset that contains the true exit face is exact in both directions.
 * w4: the 4 weights (NULL unweighted). Returns 1 inside (or on), 0 outside. */
static int cvx_dual_in_hull(const s_convh *ch, const int *fadj,
                            const struct cvx_geom *G, s_point center,
                            s_point cc, s_point s, s_point t1, s_point t2, s_point t3,
                            const double *w4)
{
    s_point d = subtract_points(cc, center);
    /* Sphere prescreens: the hull lies between its inscribed and circumscribed
     * spheres around the interior center, so these verdicts are certain (with
     * a float safety margin); they kill the many far aux-cap duals cheaply. */
    double d2 = norm_squared(d);
    if (d2 > G->R2max * (1.0 + 1e-9)) return 0;
    if (d2 < G->r2ins * (1.0 - 1e-9)) return 1;
    const double *no = G->fno, *go = G->fgo;
    double best_t = 1e300; int best = -1;
    for (int f = 0; f < ch->Nf; f++) {
        double nd = no[3*f]*d.x + no[3*f+1]*d.y + no[3*f+2]*d.z;
        if (nd <= 0) continue;
        double so = go[f] - (no[3*f]*center.x + no[3*f+1]*center.y + no[3*f+2]*center.z);
        double t = so / nd;
        if (t > 0 && t < best_t) { best_t = t; best = f; }
    }
    if (best < 0) return 1;                     /* cc == center: strictly inside */
    if (best_t > 1.0 + 1e-6) return 1;          /* exit well beyond cc */
    if (best_t < 1.0 - 1e-6) return 0;          /* cc well beyond the exit face */

    /* Borderline: exact-test cc against every candidate exit face. */
    for (int f = 0; f < ch->Nf; f++) {
        int cand = (f == best) ||
                   (fadj[3*best] == f || fadj[3*best+1] == f || fadj[3*best+2] == f);
        if (!cand) {
            double nd = no[3*f]*d.x + no[3*f+1]*d.y + no[3*f+2]*d.z;
            if (nd <= 0) continue;
            double so = go[f] - (no[3*f]*center.x + no[3*f+1]*center.y + no[3*f+2]*center.z);
            double t = so / nd;
            cand = (t > 0 && fabs(t - best_t) <= 1e-6 * (1.0 + fabs(best_t)));
        }
        if (!cand) continue;
        s_point A, Q, R;
        { s_point fc3[3]; convh_get_face(ch, f, fc3); A = fc3[0]; Q = fc3[1]; R = fc3[2]; }
        int sigma = orient3d(A.x,A.y,A.z, Q.x,Q.y,Q.z, R.x,R.y,R.z,
                             center.x, center.y, center.z);
        int r = w4 ? power_lp3_feasible_SSS_T(s.x,s.y,s.z, t1.x,t1.y,t1.z, t2.x,t2.y,t2.z,
                                              t3.x,t3.y,t3.z, A.x,A.y,A.z, Q.x,Q.y,Q.z,
                                              R.x,R.y,R.z, w4[0], w4[1], w4[2], w4[3])
                   : lp3_feasible_SSS_T(s.x,s.y,s.z, t1.x,t1.y,t1.z, t2.x,t2.y,t2.z,
                                        t3.x,t3.y,t3.z, A.x,A.y,A.z, Q.x,Q.y,Q.z,
                                        R.x,R.y,R.z);
        if (sigma * r < 0) return 0;
    }
    return 1;
}

/* Seed patch faces where the line p + t*u (t in [t0,t1]) crosses the hull
 * surface. Float locator over the cached oriented planes; convexity gives the
 * inside interval [max entering t, min exiting t]. Seeds EVERY face tying with
 * an interval end within a float band (a triangulated flat facet stores
 * coplanar triangles with IDENTICAL crossing t; the crossing may lie in a tied
 * sibling's triangle) -- tracked single-pass in small tie lists, with a full
 * rescan only on overflow. Seeding is a completeness heuristic only: the
 * type-3 enumeration on every seeded face is exact, and the flood spreads from
 * each seed across its footprint component. Pushes unseen faces onto fqueue
 * (stamp-deduped); *ok is cleared on allocation failure. */
#define NSL_MAX 8
static void cvx_seed_line(const s_convh *ch, const struct cvx_geom *G,
                          s_point p, s_point u,
                          double t0, double t1, int fstamp, int *face_stamp,
                          s_dynarray *fqueue, int *ok)
{
    int Nf = ch->Nf;
    double te = -1e300, tx = 1e300;
    struct { double t; int f; } le[NSL_MAX], lx[NSL_MAX];
    int ne = 0, nx = 0, ovf_e = 0, ovf_x = 0;
    const double *no = G->fno, *go = G->fgo;
    double px = p.x, py = p.y, pz = p.z, ux = u.x, uy = u.y, uz = u.z;
    for (int f = 0; f < Nf; f++) {
        double nd = no[3*f]*ux + no[3*f+1]*uy + no[3*f+2]*uz;
        double g0 = go[f] - (no[3*f]*px + no[3*f+1]*py + no[3*f+2]*pz);
        if (nd == 0.0) {
            if (g0 < 0) return;                              /* line outside this face */
            continue;
        }
        double t = g0 / nd;
        if (nd > 0) {                                        /* exiting: track min + ties */
            double band = 1e-9 * (1.0 + fabs(t < tx ? t : tx));
            if (t < tx) {
                tx = t;
                int m = 0;
                for (int q = 0; q < nx; q++) if (lx[q].t <= tx + band) lx[m++] = lx[q];
                nx = m;
            }
            if (t <= tx + band) {
                if (nx < NSL_MAX) { lx[nx].t = t; lx[nx].f = f; nx++; }
                else ovf_x = 1;
            }
        } else {                                             /* entering: track max + ties */
            double band = 1e-9 * (1.0 + fabs(t > te ? t : te));
            if (t > te) {
                te = t;
                int m = 0;
                for (int q = 0; q < ne; q++) if (le[q].t >= te - band) le[m++] = le[q];
                ne = m;
            }
            if (t >= te - band) {
                if (ne < NSL_MAX) { le[ne].t = t; le[ne].f = f; ne++; }
                else ovf_e = 1;
            }
        }
    }
    double lo = te > t0 ? te : t0, hi = tx < t1 ? tx : t1;
    if (lo > hi) return;                                     /* misses the hull in range */
    int want_e = ne > 0 && te > t0 && te < t1;
    int want_x = nx > 0 && tx > t0 && tx < t1;
    if (want_x)
        for (int q = 0; q < nx; q++)
            if (fabs(lx[q].t - tx) <= 1e-9 * (1.0 + fabs(tx)) &&
                face_stamp[lx[q].f] != fstamp) {
                face_stamp[lx[q].f] = fstamp;
                if (!dynarray_push(fqueue, &lx[q].f)) { *ok = 0; return; }
            }
    if (want_e)
        for (int q = 0; q < ne; q++)
            if (fabs(le[q].t - te) <= 1e-9 * (1.0 + fabs(te)) &&
                face_stamp[le[q].f] != fstamp) {
                face_stamp[le[q].f] = fstamp;
                if (!dynarray_push(fqueue, &le[q].f)) { *ok = 0; return; }
            }
    if ((want_x && ovf_x) || (want_e && ovf_e)) {            /* rare: > NSL_MAX ties */
        for (int f = 0; f < Nf; f++) {
            double nd = no[3*f]*ux + no[3*f+1]*uy + no[3*f+2]*uz;
            double g0 = go[f] - (no[3*f]*px + no[3*f+1]*py + no[3*f+2]*pz);
            if (nd == 0.0) continue;
            double t = g0 / nd;
            int hit = 0;
            if (nd > 0 && want_x) hit = fabs(t - tx) <= 1e-9 * (1.0 + fabs(tx));
            if (nd < 0 && want_e) hit = fabs(t - te) <= 1e-9 * (1.0 + fabs(te));
            if (hit && face_stamp[f] != fstamp) {
                face_stamp[f] = fstamp;
                if (!dynarray_push(fqueue, &f)) { *ok = 0; return; }
            }
        }
    }
}

/* Store an OK lattice as cell i's single piece + surface (nbr from the facet
 * planes: bisector partner, -1 = domain). 1 OK, 0 allocation error. */
static int cvx_store_lattice(s_vcell *vc, int i, const s_pcomb *pc, const s_point *pts)
{
    s_convh h;
    if (!pcomb_to_convh(pc, pts, &h)) return 0;
    *vc = (s_vcell){0};
    vc->seed_id = i;
    if (!(vc->pieces = malloc(sizeof(s_convh)))) { free_convhull(&h); return 0; }
    vc->pieces[0] = h; vc->N_pieces = 1;
    vc->volume = pc->volume > 0.0 ? pc->volume : 0.0;
    s_trimesh m = trimesh_from_arrays(h.points.p, h.points.N, h.faces, h.Nf);
    if (!trimesh_is_valid(&m)) return 1;
    int *nbr = malloc(sizeof(int) * (size_t)(m.Nf ? m.Nf : 1));
    vc->surface = malloc(sizeof(s_vcell_surface));
    if (!nbr || !vc->surface) { free(nbr); free(vc->surface); vc->surface = NULL; free_trimesh(&m); return 0; }
    int t = 0;
    for (int f = 0; f < pc->nf; f++)
        for (int k = pc->foff[f+1] - pc->foff[f] - 2; k > 0; k--)   /* domain class in a bisector: -1 */
            nbr[t++] = pc->fplane[f] >= 0 && pc->fcoinc[f] < 0 ? pc->fplane[f] : -1;
    vc->surface[0] = (s_vcell_surface){ .mesh = m, .nbr = nbr };
    vc->N_surface = 1;
    return 1;
}

/* Lattice of cell i from its labelled candidates: OK -> stored, FLAT / none ->
 * empty cell. Returns 1, or 0 (allocation error, or failed lattice: printed). */
static int cvx_cell_lattice(s_vcell *vc, int i, const s_point *pts, const s_vlabel *labs, int n,
                            const s_pc_geom *G)
{
    *vc = (s_vcell){ .seed_id = i };
    if (n == 0) return 1;
    s_pcomb pc;
    int st = pcomb_build(pts, labs, n, G, &pc);
    int ok = st == PC_OK ? cvx_store_lattice(vc, i, &pc, pts) : st == PC_FLAT;
    if (!ok && st != PC_NOMEM)
        fprintf(stderr, "vdiagram_from_seeds: exact cell %d (convex domain) failed (%s); no diagram "
                "returned\n", i, st == PC_INCOMPLETE ? "incomplete vertex incidence" : pc.why ? pc.why : "?");
    pcomb_free(&pc);
    return ok;
}

/* Bisectors of cell s coincident with a domain class, among the classes and
 * partners its labels use: {class, partner} pairs into dco (cap pairs). Float
 * parallelism prescreen, exact test: the class triangle lies in the bisector. */
static int cvx_coincidences(int s, const s_vlabel *L, int n, const s_points *seeds,
                            const double *w, const struct cvx_dom *D,
                            int *cstamp, int stamp, int *dco, int cap)
{
    int cl[256], ncl = 0, pt[256], npt = 0, nd = 0;
    for (int i = 0; i < n; i++) {
        const int *c = L[i].cdt; int nc = (c[0] >= 0) + (c[1] >= 0);
        if (c[0] <= -2) { int v = -2 - c[0]; c = D->vc + D->vc_off[v]; nc = D->vc_off[v+1] - D->vc_off[v]; }
        for (int k = 0; k < nc; k++)
            if (cstamp[c[k]] != stamp && ncl < 256) { cstamp[c[k]] = stamp; cl[ncl++] = c[k]; }
        for (int k = 0; k < SV_NBIS; k++) {
            int t = L[i].bis[k], seen = 0;
            if (t < 0) continue;
            for (int q = 0; q < npt && !seen; q++) seen = (pt[q] == t);
            if (!seen && npt < 256) pt[npt++] = t;
        }
    }
    s_point sp = seeds->p[s];
    for (int a = 0; a < ncl; a++) {
        const double *nn = D->nrm + 3 * cl[a];
        double n2 = nn[0]*nn[0] + nn[1]*nn[1] + nn[2]*nn[2];
        for (int b = 0; b < npt; b++) {
            s_point d = subtract_points(seeds->p[pt[b]], sp);
            double cx = nn[1]*d.z - nn[2]*d.y, cy = nn[2]*d.x - nn[0]*d.z, cz = nn[0]*d.y - nn[1]*d.x;
            if (cx*cx + cy*cy + cz*cz > 1e-20 * n2 * norm_squared(d)) continue;
            s_point st = seeds->p[pt[b]];
            int on = 1;
            for (int q = 0; q < 3 && on; q++) {
                s_point V = D->pd.P[D->tri[3*cl[a] + q]];
                on = (w ? power_lp2_feasible_T0_T1_S(V.x,V.y,V.z, sp.x,sp.y,sp.z, st.x,st.y,st.z, w[s], w[pt[b]])
                        : lp2_feasible_T0_T1_S(V.x,V.y,V.z, sp.x,sp.y,sp.z, st.x,st.y,st.z)) == 0;
            }
            if (on && nd < cap) { dco[2*nd] = cl[a]; dco[2*nd+1] = pt[b]; nd++; }
        }
    }
    return nd;
}

/* Hull vertex at the boundary dual cc lying on >= 3 classes cls[0..nc): the float-
 * nearest hull vertex, checked to carry every class. -1 if none. */
static int cvx_find_vertex(const s_convh *hull, const struct cvx_dom *D, s_point cc,
                           const int *cls, int nc)
{
    int best = -1; double bd = 1e300;
    for (int v = 0; v < hull->points.N; v++) {
        double d2 = norm_squared(subtract_points(hull->points.p[v], cc));
        if (d2 < bd) { bd = d2; best = v; }
    }
    if (best < 0) return -1;
    for (int k = 0; k < nc; k++) {
        int found = 0;
        for (int q = D->vc_off[best]; q < D->vc_off[best+1] && !found; q++) found = (D->vc[q] == cls[k]);
        if (!found) return -1;
    }
    return best;
}

/* Fill vcells[0..N-1] for the convex domain hull: one exact piece per cell (piece_comb.h
 * lattice of its labelled vertices). INTERIOR cells (bounded, every dual within
 * the seed's clearance to the hull planes) use their duals; BOUNDARY cells pool
 * types 1-4 (above): types 1-2 from the global passes, type 4 from the duals,
 * type 3 over the cell's hit-face patch, flooded from its type-1/2 evidence faces
 * and from the faces its Voronoi edges cross. Returns 1 on success, 0 on failure
 * (allocation, degenerate domain, or a failed lattice: printed). */
int clip_convex_domain(const s_convh *hull, s_point center, const s_points *real_seeds,
                       s_scplx *seed_dt, const s_cell_adjacency *adj,
                       s_vcell *vcells)
{
    int N = real_seeds->N;
    int Nf = hull->Nf;
    int rc = 0;
    const double *seed_weights = seed_dt->weights;   /* NULL = unweighted */

    /* Unbounded Voronoi cells: a seed sharing a DT tet with any far auxiliary
     * point (id >= N). Their cells are bounded only by the hull -> boundary. */
    char *unbounded = calloc((size_t)(N > 0 ? N : 1), 1);
    s_dynarray pts   = dynarray_initialize(sizeof(s_point), 64);   /* cell candidates */
    s_dynarray labs  = dynarray_initialize(sizeof(s_vlabel), 64);  /* labels aligned with pts */
    s_dynarray cpts  = dynarray_initialize(sizeof(s_point), 64);   /* lattice input (vertices) */
    s_dynarray clabs = dynarray_initialize(sizeof(s_vlabel), 64);
    struct cvx_dom D = {0};
    uint8_t *degen = NULL;
    int *cstamp = NULL;
    /* hull combinatorics + N-face record streams */
    int *fadj = NULL, *hull_edges = NULL, *vf_off = NULL, *vf_lst = NULL;
    int  n_hull_edges = 0;
    int *owner = NULL; char *tie = NULL;
    int *p_off = NULL, *p_idx = NULL, *f_off = NULL, *f_idx = NULL;
    int *face_stamp = calloc((size_t)(Nf > 0 ? Nf : 1), sizeof(int));   /* per-face visit stamp */
    int  fstamp = 0;
    s_dynarray fqueue = dynarray_initialize(sizeof(int), 64);
    s_dynarray precs  = dynarray_initialize(sizeof(struct cvx_prec), 128);
    s_dynarray frecs  = dynarray_initialize(sizeof(struct cvx_frec), 128);
    struct cvx_geom geom = {0};
    if (!unbounded || !pts.items || !labs.items || !cpts.items || !clabs.items || !face_stamp ||
        !fqueue.items || !precs.items || !frecs.items ||
        !build_face_adjacency(hull, &fadj, &hull_edges, &n_hull_edges) ||
        !build_vertex_faces(hull, &vf_off, &vf_lst) ||
        !cvx_geom_build(hull, center, &geom) ||
        !(degen = seed_degenerate_flags(seed_dt, real_seeds, seed_weights, N)))
        goto err;
    {
        int r = cvx_dom_build(hull, center, fadj, hull_edges, n_hull_edges, vf_off, vf_lst, &D);
        if (r == -1) fprintf(stderr, "clip_convex_domain: degenerate domain (interior point on a face plane)\n");
        if (r != 1) goto err;
    }
    if (!(cstamp = calloc((size_t)(D.ncls ? D.ncls : 1), sizeof(int)))) goto err;
    s_pc_geom Gint = { NULL, {0}, real_seeds, { -1, -1, -1, -1 }, NULL, NULL, 0 };
    s_pc_geom Gbnd = { NULL, {0}, real_seeds, { -1, -1, -1, -1 }, &D.pd, NULL, 0 };

    for (s_ncell *t = seed_dt->head; t; t = t->next) {
        int has_aux = 0;
        for (int k = 0; k < 4; k++) if (t->vertex_id[k] >= N) { has_aux = 1; break; }
        if (!has_aux) continue;
        for (int k = 0; k < 4; k++) { int v = t->vertex_id[k]; if (v >= 0 && v < N) unbounded[v] = 1; }
    }

    /* ---- global passes: hull vertices (type 1) + hull-edge walk (type 2) ---- */
    if (!compute_vertex_owners(&hull->points, real_seeds, seed_dt, adj, N, &owner, &tie))
        goto err;
    for (int v = 0; v < hull->points.N; v++) {
        int m = owner[v];
        if (m < 0 || m >= N) continue;
        s_point V = hull->points.p[v];
        int T[CVX_CLUSTER_MAX], nT = 1, tovf = 0;
        T[0] = m;
        if (tie[v]) {                                    /* every cell containing V */
            struct cvx_vtie ctx = { real_seeds, seed_weights, V, m };
            nT = cvx_cluster(T, 1, CVX_CLUSTER_MAX, degen[m], N, adj, cvx_vertex_tied, &ctx);
            if (nT < 0) { nT = 1; tovf = 1; }
        }
        int rank_known = D.vc_off[v+1] - D.vc_off[v] >= 3;
        for (int qt = 0; qt < nT; qt++) {
            struct cvx_prec pr; pr.cell = T[qt]; pr.p = V;
            cvx_label_set(&pr.lb, T[qt], T, nT, nT > 2 ? adj : NULL, &D, v, NULL, 0);
            if (tovf) vlabel_add_ovf(&pr.lb, 1);
            cvx_label_finish(&pr.lb, T[qt], real_seeds, &D, !rank_known);
            if (!dynarray_push(&precs, &pr)) goto err;
            for (int q = vf_off[v]; q < vf_off[v+1]; q++) {
                struct cvx_frec fr = { T[qt], vf_lst[q] };
                if (!dynarray_push(&frecs, &fr)) goto err;
            }
        }
    }
    for (int e = 0; e < n_hull_edges; e++) {
        int va = hull_edges[4*e+0], vb = hull_edges[4*e+1];
        int r = cvx_edge_walk(real_seeds, seed_weights, adj, degen, &D, N,
                              hull->points.p[va], hull->points.p[vb],
                              owner[va], hull_edges[4*e+2], hull_edges[4*e+3], &precs, &frecs);
        if (r == 0) goto err;
        if (r == -1) {
            fprintf(stderr, "clip_convex_domain: edge-walk anomaly on hull edge %d\n", e);
            goto err;
        }
    }
    if (!csr_bucket_recs(N, precs.items, (int)precs.N, sizeof(struct cvx_prec), &p_off, &p_idx) ||
        !csr_bucket_recs(N, frecs.items, (int)frecs.N, sizeof(struct cvx_frec), &f_off, &f_idx))
        goto err;

    for (int i = 0; i < N; i++) {
        int n_vtx  = adj->vtx_off[i+1]  - adj->vtx_off[i];
        int n_edge = adj->edge_off[i+1] - adj->edge_off[i];
        const int *vv = n_vtx  ? adj->vtx  + 3 * adj->vtx_off[i]  : NULL;
        const int *ve = n_edge ? adj->edge + 4 * adj->edge_off[i] : NULL;
        int NB = adj->offset[i+1] - adj->offset[i];
        const int *nbr = NB ? adj->neighbor + adj->offset[i] : NULL;
        s_point s = real_seeds->p[i];
        double s_w = seed_weights ? seed_weights[i] : 0.0;

        /* ---- classify INTERIOR / BOUNDARY ----
         * A bounded (non-hull) cell is INTERIOR iff its whole convex Voronoi
         * cell lies inside the hull. Cheap sufficient test: every dual circumradius
         * (seed->dual distance) is below the seed's clearance to the nearest
         * hull face plane. The clearance is a lower bound on the true boundary
         * distance, so a boundary cell is never classified interior. clear2 is
         * also the boundary branch's dual prescreen. */
        double clear2 = 1e300;   /* squared clearance to nearest hull face plane */
        for (int fi = 0; fi < Nf; fi++) {
            s_point nrm = hull->fnormals[fi];
            s_point fp  = hull->points.p[hull->faces[3*fi]];
            double g = dot_prod(nrm, subtract_points(fp, s));
            double n2 = norm_squared(nrm);
            if (n2 <= 0) continue;
            double d2 = (g > 0) ? (g * g / n2) : 0.0;
            if (d2 < clear2) clear2 = d2;
        }
        int boundary = unbounded[i];
        pts.N = 0; labs.N = 0;
        for (int vi = 0; vi < n_vtx; vi++) {
            int j1 = vv[3*vi], j2 = vv[3*vi+1], j3 = vv[3*vi+2];
            s_point tetc[4] = { s, real_seeds->p[j1], real_seeds->p[j2], real_seeds->p[j3] };
            s_point cc;
            double tetc_w[4]; const double *tetc_w_ptr = NULL;
            if (seed_weights) {
                tetc_w[0] = s_w; tetc_w[1] = seed_weights[j1];
                tetc_w[2] = seed_weights[j2]; tetc_w[3] = seed_weights[j3];
                tetc_w_ptr = tetc_w;
            }
            if (!circumcentre_tetrahedron_w(tetc, tetc_w_ptr, &cc)) { boundary = 1; continue; }
            double r2 = norm_squared(subtract_points(cc, s));
            int border = r2 >= clear2 * (1.0 - 1e-9);
            if (border) boundary = 1;
            /* type 4: duals inside the hull (exact ray-exit test in the border band) */
            if (border && !cvx_dual_in_hull(hull, fadj, &geom, center, cc, s,
                                            tetc[1], tetc[2], tetc[3], tetc_w_ptr))
                continue;
            int dc[64], ndc = 0;                         /* domain classes exactly through cc */
            if (border) for (int c = 0; c < D.ncls; c++) {
                const int *Tc = D.tri + 3 * c;
                s_point T0 = hull->points.p[Tc[0]], T1 = hull->points.p[Tc[1]], T2 = hull->points.p[Tc[2]];
                const double *nn = D.nrm + 3 * c;
                s_point d = subtract_points(cc, T0);
                double g = nn[0]*d.x + nn[1]*d.y + nn[2]*d.z;
                double sc = sqrt(nn[0]*nn[0] + nn[1]*nn[1] + nn[2]*nn[2]) * (sqrt(norm_squared(d)) + 1e-300);
                if (fabs(g) > 1e-8 * sc) continue;
                int on = seed_weights
                    ? power_lp3_feasible_SSS_T(s.x,s.y,s.z, tetc[1].x,tetc[1].y,tetc[1].z,
                                               tetc[2].x,tetc[2].y,tetc[2].z, tetc[3].x,tetc[3].y,tetc[3].z,
                                               T0.x,T0.y,T0.z, T1.x,T1.y,T1.z, T2.x,T2.y,T2.z,
                                               s_w, tetc_w[1], tetc_w[2], tetc_w[3])
                    : lp3_feasible_SSS_T(s.x,s.y,s.z, tetc[1].x,tetc[1].y,tetc[1].z,
                                         tetc[2].x,tetc[2].y,tetc[2].z, tetc[3].x,tetc[3].y,tetc[3].z,
                                         T0.x,T0.y,T0.z, T1.x,T1.y,T1.z, T2.x,T2.y,T2.z);
                if (on == 0 && ndc < 64) dc[ndc++] = c;
            }
            int dv = ndc >= 3 ? cvx_find_vertex(hull, &D, cc, dc, ndc) : -1;
            s_vlabel lb;
            cvx_label_set(&lb, i, (int[]){ j1, j2, j3 }, 3, NULL, &D, dv, dc, ndc);
            if (degen[i]) vlabel_add_sphere_cluster(&lb, i, j1, j2, j3, real_seeds, seed_weights, nbr, NB);
            cvx_label_finish(&lb, i, real_seeds, &D, 0);  /* >= 4 independent seeds */
            if (!dynarray_push(&pts, &cc) || !dynarray_push(&labs, &lb)) goto err;
        }

        if (!boundary) {                                 /* INTERIOR: lattice of the duals */
            Gint.s = s;
            if (!cvx_cell_lattice(&vcells[i], i, (const s_point *)pts.items,
                                  (const s_vlabel *)labs.items, (int)pts.N, &Gint)) goto err;
            continue;
        }

        /* ---- BOUNDARY: types 1+2 records, then type 3 over the hit-face patch.
         * Patch seeds come from BOTH the cell's surface records (owned hull vertices /
         * hull-edge crossings) and the faces where its Voronoi edges cross the hull
         * surface -- the footprint of a big cell can have SEVERAL disconnected
         * components (e.g. poking through opposite faces of a thin domain), and
         * every component's polygon corners lie on Voronoi-edge crossings. */
        for (int q = p_off[i]; q < p_off[i+1]; q++) {
            const struct cvx_prec *pr = (const struct cvx_prec *)precs.items + p_idx[q];
            if (!dynarray_push(&pts, &pr->p) || !dynarray_push(&labs, &pr->lb)) goto err;
        }
        fstamp++;
        fqueue.N = 0;
        for (int q = f_off[i]; q < f_off[i+1]; q++) {
            int f0 = ((const struct cvx_frec *)frecs.items + f_idx[q])->face;
            if (f0 >= 0 && face_stamp[f0] != fstamp) {
                face_stamp[f0] = fstamp;
                if (!dynarray_push(&fqueue, &f0)) goto err;
            }
        }
        int seed_ok = 1;
        double clear2m = clear2 * (1.0 - 1e-9);
        double rins2m = geom.r2ins * (1.0 - 1e-9);
        for (int ei = 0; ei < n_edge && seed_ok; ei++) {
            int j1 = ve[4*ei+0], j2 = ve[4*ei+1];
            int c1 = ve[4*ei+2], c2 = ve[4*ei+3];
            s_point t1 = real_seeds->p[j1], t2 = real_seeds->p[j2];
            double wt1 = seed_weights ? seed_weights[j1] : 0.0;
            double wt2 = seed_weights ? seed_weights[j2] : 0.0;
            if (c1 >= 0 && c2 >= 0) {
                s_point cc1, cc2;
                s_point e1[4] = { s, t1, t2, real_seeds->p[c1] };
                s_point e2[4] = { s, t1, t2, real_seeds->p[c2] };
                double e1_w[4], e2_w[4];
                const double *e1_wp = NULL, *e2_wp = NULL;
                if (seed_weights) {
                    e1_w[0] = e2_w[0] = s_w; e1_w[1] = e2_w[1] = wt1; e1_w[2] = e2_w[2] = wt2;
                    e1_w[3] = seed_weights[c1]; e2_w[3] = seed_weights[c2];
                    e1_wp = e1_w; e2_wp = e2_w;
                }
                if (!circumcentre_tetrahedron_w(e1, e1_wp, &cc1) ||
                    !circumcentre_tetrahedron_w(e2, e2_wp, &cc2)) continue;
                if (norm_squared(subtract_points(cc1, s)) < clear2m &&
                    norm_squared(subtract_points(cc2, s)) < clear2m)
                    continue;                        /* whole edge inside the hull */
                /* same, both ends in the ball around center inscribed in the hull */
                if (norm_squared(subtract_points(cc1, center)) < rins2m &&
                    norm_squared(subtract_points(cc2, center)) < rins2m)
                    continue;
                cvx_seed_line(hull, &geom, cc1, subtract_points(cc2, cc1), 0.0, 1.0,
                              fstamp, face_stamp, &fqueue, &seed_ok);
            } else if (c1 >= 0 || c2 >= 0) {         /* half-infinite edge */
                int a = c1 >= 0 ? c1 : c2;
                s_point cc1;
                s_point e1[4] = { s, t1, t2, real_seeds->p[a] };
                double e1_w[4]; const double *e1_wp = NULL;
                if (seed_weights) {
                    e1_w[0] = s_w; e1_w[1] = wt1; e1_w[2] = wt2; e1_w[3] = seed_weights[a];
                    e1_wp = e1_w;
                }
                if (!circumcentre_tetrahedron_w(e1, e1_wp, &cc1)) continue;
                s_point u = cross_prod(subtract_points(t1, s), subtract_points(t2, s));
                if (dot_prod(u, subtract_points(real_seeds->p[a], s)) > 0)
                    u = (s_point){ .x = -u.x, .y = -u.y, .z = -u.z };
                cvx_seed_line(hull, &geom, cc1, u, 0.0, 1e30,
                              fstamp, face_stamp, &fqueue, &seed_ok);
            } else {                                 /* full line (tiny N) */
                s_point u = cross_prod(subtract_points(t1, s), subtract_points(t2, s));
                s_point n1 = subtract_points(t1, s), n2 = subtract_points(t2, s);
                double M[3][3] = {{n1.x,n1.y,n1.z},{n2.x,n2.y,n2.z},{u.x,u.y,u.z}};
                double rhs[3] = { 0.5*dot_prod(n1,n1) + 0.5*(s_w - wt1),   /* for X - s */
                                  0.5*dot_prod(n2,n2) + 0.5*(s_w - wt2), 0.0 }, x[3];
                if (solve_3x3_ppivot(M, rhs, x) != 3) continue;
                s_point p0 = { .x = s.x + x[0], .y = s.y + x[1], .z = s.z + x[2] };
                cvx_seed_line(hull, &geom, p0, u, -1e30, 1e30,
                              fstamp, face_stamp, &fqueue, &seed_ok);
            }
        }
        if (!seed_ok) goto err;
        unsigned n_seed_faces = fqueue.N;   /* seeds expand unconditionally */
        /* type 3: flood the hit-face patch from all seeds. Seed faces expand to
         * their neighbours even when the filter rejects them (a float-located seed
         * can land one face off the footprint); flooded faces expand only when
         * they may truly hit the cell. */
        for (unsigned qh = 0; qh < fqueue.N; qh++) {
            int fi; dynarray_get_value(&fqueue, qh, &fi);
            s_point fc[3]; convh_get_face(hull, fi, fc);
            int may = lp3_vcell_maybe_hits_tri(fc, s, real_seeds, seed_weights, s_w, nbr, NB);
            if (may && !cvx_face_crossings(hull, fi, i, real_seeds, seed_weights, ve, n_edge,
                                           &D, nbr, NB, degen[i], &pts, &labs)) goto err;
            if (!may && qh >= n_seed_faces) continue;
            for (int k = 0; k < 3; k++) {
                int g = fadj[3*fi + k];
                if (g >= 0 && face_stamp[g] != fstamp) {
                    face_stamp[g] = fstamp;
                    if (!dynarray_push(&fqueue, &g)) goto err;
                }
            }
        }

        /* lattice input: the vertices (key tag >= 0), with this cell's
         * bisector == domain class coincidences (rank re-checked) */
        cpts.N = clabs.N = 0;
        const s_vlabel *L = (const s_vlabel *)labs.items;
        for (unsigned q = 0; q < pts.N; q++)
            if (L[q].key.tag >= 0 &&
                (!dynarray_push(&cpts, (const s_point *)pts.items + q) ||
                 !dynarray_push(&clabs, &L[q]))) goto err;
        int dco[2 * 16];
        int ndco = cvx_coincidences(i, (const s_vlabel *)clabs.items, (int)clabs.N, real_seeds,
                                    seed_weights, &D, cstamp, i + 1, dco, 16);
        if (ndco) {
            s_point *cp = (s_point *)cpts.items; s_vlabel *cl = (s_vlabel *)clabs.items;
            unsigned m = 0;
            for (unsigned q = 0; q < clabs.N; q++)
                if (cvx_rank3(&cl[q], i, real_seeds, &D, dco, ndco)) { cp[m] = cp[q]; cl[m] = cl[q]; m++; }
            cpts.N = clabs.N = m;
        }
        Gbnd.s = s; Gbnd.dco = dco; Gbnd.ndco = ndco;
        if (!cvx_cell_lattice(&vcells[i], i, (const s_point *)cpts.items,
                              (const s_vlabel *)clabs.items, (int)cpts.N, &Gbnd)) goto err;
    }
    rc = 1;
err:
    cvx_geom_free(&geom);
    cvx_dom_free(&D);
    free(degen); free(cstamp);
    dynarray_free(&labs); dynarray_free(&cpts); dynarray_free(&clabs);
    free(unbounded); free(fadj); free(face_stamp);
    free(hull_edges); free(vf_off); free(vf_lst);
    free(owner); free(tie);
    free(p_off); free(p_idx); free(f_off); free(f_idx);
    dynarray_free(&pts); dynarray_free(&fqueue);
    dynarray_free(&precs); dynarray_free(&frecs);
    return rc;
}
