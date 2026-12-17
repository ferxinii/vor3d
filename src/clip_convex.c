/* Convex route of vdiagram_from_seeds: the domain is the convex hull (no CDT).
 * One exact piece per cell from the hull planes. */
#include "clip.h"
#include "hlibs/dynarray.h"
#include "trimesh.h"
#include "lp.h"                    /* lp3_point_*, lp3_vcell_maybe_hits_* (geometry) */
#include "predicates_lp.h"         /* raw lp2_* / lp3_* predicates */
#include "predicates_lp_power.h"   /* raw power_lp2_* / power_lp3_* predicates */
#include "predicates_basic.h"      /* orient3d */
#include "piece_comb.h"            /* exact piece face lattice from incidence */
#include "facet_tri.h"             /* exact facet triangulation */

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
 *   type 4: Voronoi vertices (duals) inside the hull     (certified clearance, then
 *                                                         exact per face plane)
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

/* Domain plane classes (s_pc_dom) + per-face class. */
struct cvx_dom {
    s_pc_dom pd;
    int *cls; int ncls;            /* cls[f]: class of hull face f */
    int *tri, *vc_off, *vc, *pair;
    int8_t *tsgn;
    uint8_t *ediff;                /* 3 per face: the face across edge k (faces[3f+k],
                                      faces[3f+(k+1)%3]) has another class */
    int *rep;                      /* rep[c]: the hull face whose vertices are tri[3c..] */
    int *esub, nesub;              /* every hull edge between two classes: {c1 < c2, va, vb},
                                      sorted by (c1, c2) */
};

static void cvx_dom_free(struct cvx_dom *D)
{
    free(D->cls); free(D->tri); free(D->vc_off); free(D->vc); free(D->pair);
    free(D->tsgn); free(D->rep); free(D->esub); free(D->ediff);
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
    D->rep    = malloc(sizeof(int) * (size_t)(Nf ? Nf : 1));
    D->esub   = malloc(sizeof(int) * 4 * (size_t)(n_hull_edges ? n_hull_edges : 1));
    D->vc_off = calloc((size_t)nv + 1, sizeof(int));
    D->vc     = malloc(sizeof(int) * (size_t)(Nf ? 3 * Nf : 1));
    D->pair   = malloc(sizeof(int) * 6 * (size_t)(n_hull_edges ? n_hull_edges : 1));
    D->ediff  = malloc(3 * (size_t)(Nf ? Nf : 1));
    if (!par || !D->cls || !D->tri || !D->tsgn || !D->rep || !D->esub || !D->vc_off || !D->vc || !D->pair || !D->ediff) {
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
        D->rep[n] = f;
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
        int *E = D->pair + 6 * np, *S = D->esub + 4 * np++;
        E[0] = c1; E[1] = c2; E[2] = va; E[3] = vb;
        E[4] = cvx_third(hull, f1, va, vb); E[5] = cvx_third(hull, f2, va, vb);
        S[0] = c1; S[1] = c2; S[2] = va; S[3] = vb;
    }
    qsort(D->esub, (size_t)np, 4 * sizeof(int), cvx_pair_cmp);
    D->nesub = np;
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
 * two classes -> DE(classes, first pair of E whose bisector meets the hull edge
 * in one point); one class -> DF(class, E[0..2]). With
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
    else if (C[1] >= 0) {
        int32_t a = E[0], b = E[1];
        const int *e = pc_dom_pair(&D->pd, C[0], C[1]);
        if (e) {
            s_point A = D->pd.P[e[2]], B = D->pd.P[e[3]]; int done = 0;
            for (int i = 0; i < ne && !done; i++) for (int j = i + 1; j < ne && !done; j++) {
                s_point p = seeds->p[E[i]], q = seeds->p[E[j]];
                if (lp2_D_T1_S(A.x,A.y,A.z, B.x,B.y,B.z, p.x,p.y,p.z, q.x,q.y,q.z)) { a = E[i]; b = E[j]; done = 1; }
            }
        }
        L->key = (s_vkey){ VK_DE, C[0], C[1], a, b, -1, -1 };
    }
    /* Any triple pins the facet point: a kept tied triple is never collinear
     * (the middle seed's power cell would be flat, so redundant). */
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
        s_point X;
        if (!lp3_point_bisector_line(sm, t, wm, wt_hi, A, B, &X)) return -1;   /* straddle: exists */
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
 * there). Appends the points + labels. Returns 1 OK, 0 error. */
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
        s_point Pt;
        if (!lp3_point_2bisectors_plane(s, t1, t2, s_w, wt1, wt2, Aq, Qq, Rq, &Pt)) {
            fprintf(stderr, "vdiagram_from_seeds: Voronoi edge %d %d %d and hull face %d: "
                    "no crossing point\n", seed_id, j1, j2, fi);
            return 0;
        }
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

/* Certified float face planes. Face f = (A, Q, R) from its exact vertices:
 * n = fl((Q-A) x (R-A)) oriented inward, h(p) = n.p - go. With the exact normal n*
 * and h*(X) = n*.(X - A) (inside the hull iff h* >= 0 on every face):
 *   |n - n*|_1 <= en,  |fl(h(p)) - h*(X)| <= eh  for |p - X|_inf <= ep  (cvx_h).
 * sigma = orient3d(A, Q, R, interior centre): 0 iff n* = 0 (a collinear face,
 * no constraint). u = 2^-53; the bounds assume no overflow or underflow. */
#define CVX_U 0x1p-53
struct cvx_cplane { double n[3], go, gA, en, n1, Ainf, n2up; int8_t sigma; };

static struct cvx_cplane *cvx_cplanes_build(const s_convh *ch, s_point center)
{
    int Nf = ch->Nf;
    struct cvx_cplane *P = malloc(sizeof(*P) * (size_t)(Nf > 0 ? Nf : 1));
    if (!P) return NULL;
    for (int f = 0; f < Nf; f++) {
        s_point fc[3]; convh_get_face(ch, f, fc);
        s_point A = fc[0], Q = fc[1], R = fc[2];
        double d1[3] = { Q.x - A.x, Q.y - A.y, Q.z - A.z };
        double d2[3] = { R.x - A.x, R.y - A.y, R.z - A.z };
        double n[3] = { d1[1]*d2[2] - d1[2]*d2[1], d1[2]*d2[0] - d1[0]*d2[2], d1[0]*d2[1] - d1[1]*d2[0] };
        /* gamma_4 per component, 5u with the float vs exact magnitudes */
        double e = 5 * CVX_U * ((fabs(d1[1]*d2[2]) + fabs(d1[2]*d2[1])) +
                                (fabs(d1[2]*d2[0]) + fabs(d1[0]*d2[2])) +
                                (fabs(d1[0]*d2[1]) + fabs(d1[1]*d2[0])));
        /* orient3d(A, Q, R, c) = -n*.(c - A): inward normal = -sign(orient3d) n */
        int o = orient3d(A.x,A.y,A.z, Q.x,Q.y,Q.z, R.x,R.y,R.z, center.x,center.y,center.z);
        double sg = o > 0 ? -1.0 : 1.0;
        struct cvx_cplane *p = &P[f];
        for (int k = 0; k < 3; k++) p->n[k] = sg * n[k];
        p->go = p->n[0]*A.x + p->n[1]*A.y + p->n[2]*A.z;
        p->gA = fabs(p->n[0]*A.x) + fabs(p->n[1]*A.y) + fabs(p->n[2]*A.z);
        p->en = e * (1 + 16 * CVX_U);
        p->n1 = fabs(n[0]) + fabs(n[1]) + fabs(n[2]);
        p->Ainf = fmax(fabs(A.x), fmax(fabs(A.y), fabs(A.z)));
        p->n2up = sqrt(n[0]*n[0] + n[1]*n[1] + n[2]*n[2]) * (1 + 4 * CVX_U) + p->en;
        p->sigma = (int8_t)o;
    }
    return P;
}

static inline double cvx_inf(s_point p) { return fmax(fabs(p.x), fmax(fabs(p.y), fabs(p.z))); }

/* h of plane P at the float point p (pinf = |p|_inf) standing for X, |p - X|_inf <= ep;
 * *eh bounds |h - h*(X)| and the rounding of h +- eh (two 3-term dots, one difference). */
static inline double cvx_h(const struct cvx_cplane *P, s_point p, double pinf, double ep, double *eh)
{
    double a = P->n[0]*p.x + P->n[1]*p.y + P->n[2]*p.z;
    double M = fabs(P->n[0]*p.x) + fabs(P->n[1]*p.y) + fabs(P->n[2]*p.z) + P->gA;
    double h = a - P->go;
    *eh = (6 * CVX_U * M + P->en * (pinf + P->Ainf) + (P->n1 + P->en) * ep) * (1 + 16 * CVX_U)
          + 2 * CVX_U * fabs(h);
    return h;
}

/* Bound of |cc - X|_inf for the dual cc of seed s returned by lp3_point_* (error
 * <= LP3_POINT_TOL |X - s|_inf, then cc = s + q/2 rounded). */
static inline double cvx_ep(s_point cc, s_point s)
{
    double d = fmax(fabs(cc.x - s.x), fmax(fabs(cc.y - s.y), fabs(cc.z - s.z)));
    return 1.02 * LP3_POINT_TOL * d * (1 + 4 * CVX_U) + 3 * CVX_U * cvx_inf(cc);
}

/* Upper bound of |X - x|_2 for the true point X of the float cc (|cc - X|_inf <= ep). */
static inline double cvx_dist_up(s_point cc, s_point x, double ep)
{
    return sqrt(norm_squared(subtract_points(cc, x))) * (1 + 8 * CVX_U) + 1.7320508075688773 * ep * (1 + 4 * CVX_U);
}

/* Certified lower bound of the distance from the exact point x to every face plane,
 * 0 if x may be outside or on one. Then the ball of that radius around x lies in
 * the hull and meets no face plane. */
static double cvx_clear(const s_convh *ch, const struct cvx_cplane *P, s_point x)
{
    double xinf = cvx_inf(x), m = INFINITY;
    for (int f = 0; f < ch->Nf; f++) {
        if (!P[f].sigma) continue;
        double eh, h = cvx_h(&P[f], x, xinf, 0.0, &eh);
        double lo = h - eh;
        if (lo <= 0) return 0;
        double d = lo / P[f].n2up * (1 - 4 * CVX_U);
        if (d < m) m = d;
    }
    return m;
}

/* Is the exact point x in the closed hull? Float verdict when certain, else orient3d. */
static int cvx_in_hull(const s_convh *ch, const struct cvx_cplane *P, s_point x)
{
    double xinf = cvx_inf(x);
    for (int f = 0; f < ch->Nf; f++) {
        if (!P[f].sigma) continue;
        double eh, h = cvx_h(&P[f], x, xinf, 0.0, &eh);
        if (h - eh > 0) continue;
        if (h + eh < 0) return 0;
        s_point fc[3]; convh_get_face(ch, f, fc);
        int o = orient3d(fc[0].x,fc[0].y,fc[0].z, fc[1].x,fc[1].y,fc[1].z, fc[2].x,fc[2].y,fc[2].z, x.x,x.y,x.z);
        if (o * P[f].sigma < 0) return 0;
    }
    return 1;
}

/* Type 4 straggler test: is the Voronoi vertex X dual to {s,t1,t2,t3} (float cc,
 * |cc - X|_inf <= ep) in the closed hull, i.e. inside every face plane? Certain
 * float verdicts (balls around the centre: rins inscribed, Rup circumscribed;
 * per-face bounds), else the exact lp3_feasible_SSS_T on that face.
 * w4: the 4 weights (NULL unweighted). Returns 1 inside (or on), 0 outside. */
static int cvx_dual_in_hull(const s_convh *ch, const struct cvx_cplane *P,
                            s_point center, double rins, double Rup,
                            s_point cc, double ep, s_point s, s_point t1, s_point t2, s_point t3,
                            const double *w4)
{
    if (cvx_dist_up(cc, center, ep) < rins) return 1;
    double dlo = sqrt(norm_squared(subtract_points(cc, center))) * (1 - 8 * CVX_U)
                 - 1.7320508075688773 * ep * (1 + 4 * CVX_U);
    if (dlo > Rup) return 0;
    double ccinf = cvx_inf(cc);
    for (int f = 0; f < ch->Nf; f++) {
        if (!P[f].sigma) continue;
        double eh, h = cvx_h(&P[f], cc, ccinf, ep, &eh);
        if (h - eh > 0) continue;
        if (h + eh < 0) return 0;
        s_point fc[3]; convh_get_face(ch, f, fc);
        s_point A = fc[0], Q = fc[1], R = fc[2];
        int r = w4 ? power_lp3_feasible_SSS_T(s.x,s.y,s.z, t1.x,t1.y,t1.z, t2.x,t2.y,t2.z,
                                              t3.x,t3.y,t3.z, A.x,A.y,A.z, Q.x,Q.y,Q.z,
                                              R.x,R.y,R.z, w4[0], w4[1], w4[2], w4[3])
                   : lp3_feasible_SSS_T(s.x,s.y,s.z, t1.x,t1.y,t1.z, t2.x,t2.y,t2.z,
                                        t3.x,t3.y,t3.z, A.x,A.y,A.z, Q.x,Q.y,Q.z,
                                        R.x,R.y,R.z);
        if (P[f].sigma * r < 0) return 0;
    }
    return 1;
}

/* {t in [0, 1] : v(t) >= 0} for v linear with v(0) = v0, v(1) = v1, as a superset
 * (the root widened by 8u relative, outward). 0 = empty. */
static inline int cvx_nonneg(double v0, double v1, double *lo, double *hi)
{
    if (v0 >= 0 && v1 >= 0) { *lo = 0; *hi = 1; return 1; }
    if (v0 < 0 && v1 < 0) return 0;
    double r = v0 / (v0 - v1), w = 8 * CVX_U;          /* opposite signs: no cancellation */
    if (v0 >= 0) { *lo = 0; *hi = fmin(1.0, r * (1 + w)); }
    else         { *lo = r * (1 - w); *hi = 1; }
    return 1;
}

/* Seed every face whose plane the true Voronoi edge X(t) = X1 + t (X2 - X1), t in
 * [0, 1], can meet at a point that may be in the hull. h* is affine along the edge,
 * so lo(t) <= h*_f(X(t)) <= hi(t) with lo, hi linear from the bounds at the duals
 * p, q (errors ep, eq). S = {t : every hi_f >= 0} contains the inside part, and a
 * crossing in face g's triangle has lo_g <= 0 <= hi_g there: seed f iff
 * {lo_f <= 0 <= hi_f} meets S. fz: scratch of {f, zlo, zhi}. 1 OK, 0 alloc error. */
static int cvx_seed_edge(const s_convh *ch, const struct cvx_cplane *P,
                         s_point p, double ep, s_point q, double eq,
                         int fstamp, int *face_stamp, s_dynarray *fqueue, s_dynarray *fz)
{
    double pinf = cvx_inf(p), qinf = cvx_inf(q);
    double sl = 0, sh = 1;
    fz->N = 0;
    for (int f = 0; f < ch->Nf; f++) {
        const struct cvx_cplane *F = &P[f];
        double ea, a = cvx_h(F, p, pinf, ep, &ea);
        double eb, b = cvx_h(F, q, qinf, eq, &eb);
        double hlo, hhi;
        if (!cvx_nonneg(a + ea, b + eb, &hlo, &hhi)) return 1;   /* certainly outside f */
        if (hlo > sl) sl = hlo;
        if (hhi < sh) sh = hhi;
        if (sl > sh) return 1;
        double llo, lhi;                                         /* where lo <= 0 */
        if (!cvx_nonneg(-(a - ea), -(b - eb), &llo, &lhi)) continue;
        double zlo = fmax(llo, hlo), zhi = fmin(lhi, hhi);
        if (zlo > zhi) continue;
        double rec[3] = { (double)f, zlo, zhi };
        if (!dynarray_push(fz, rec)) return 0;
    }
    for (unsigned k = 0; k < fz->N; k++) {
        const double *rec = (const double *)fz->items + 3 * k;
        if (rec[1] > sh || rec[2] < sl) continue;
        int f = (int)rec[0];
        if (face_stamp[f] != fstamp) {
            face_stamp[f] = fstamp;
            if (!dynarray_push(fqueue, &f)) return 0;
        }
    }
    return 1;
}

/* Lattice of a stored cell, kept until every cell is built (its vertices, with
 * keys, are in the cell's s_surf_acc): outward facet cycles of local vertex ids
 * and the cell across each facet (bisector partner, -1 = domain). */
struct cvx_lat {
    int  nf;
    int *foff, *fv, *fnbr;
};

static void cvx_lat_free(struct cvx_lat *L)
{
    free(L->foff); free(L->fv); free(L->fnbr);
    memset(L, 0, sizeof(*L));
}

/* Store an OK lattice of cell i: its volume, its vertices (acc) and facets (L);
 * piece and surface come later (cvx_finish_cell). 1 OK, 0 allocation error. */
static int cvx_store_lattice(s_vcell *vc, int i, const s_pcomb *pc, const s_point *pts,
                             const s_vlabel *labs, s_surf_acc *acc, struct cvx_lat *L)
{
    *vc = (s_vcell){0};
    vc->seed_id = i;
    vc->volume = pc->volume > 0.0 ? pc->volume : 0.0;
    int nfv = pc->foff[pc->nf];
    L->nf   = pc->nf;
    L->foff = malloc(sizeof(int) * (size_t)(pc->nf + 1));
    L->fv   = malloc(sizeof(int) * (size_t)(nfv ? nfv : 1));
    L->fnbr = malloc(sizeof(int) * (size_t)(pc->nf ? pc->nf : 1));
    if (!L->foff || !L->fv || !L->fnbr || !surf_acc_init(acc)) { cvx_lat_free(L); return 0; }
    memcpy(L->foff, pc->foff, sizeof(int) * (size_t)(pc->nf + 1));
    memcpy(L->fv, pc->fv, sizeof(int) * (size_t)nfv);
    for (int f = 0; f < pc->nf; f++)                  /* domain class in a bisector: -1 */
        L->fnbr[f] = pc->fplane[f] >= 0 && pc->fcoinc[f] < 0 ? pc->fplane[f] : -1;
    for (int v = 0; v < pc->nv; v++) {
        s_surf_vtx sv = { labs[pc->vrep[v]].key, pts[pc->vrep[v]], 0 };
        if (!dynarray_push(&acc->vtx, &sv)) { cvx_lat_free(L); surf_acc_free(acc); return 0; }
    }
    return 1;
}

typedef struct { s_vkey key; int v; } s_cvx_kv;

static int cvx_kv_cmp(const void *A, const void *B)
{
    return sv_vkey_cmp(((const s_cvx_kv *)A)->key, ((const s_cvx_kv *)B)->key);
}

/* Piece and surface of cell i from its stored lattice, after the coordinates are
 * unified: vertices in key order and each facet triangulated exactly
 * (facet_tri.c), so the two cells of a bisector facet get the same triangles.
 * The surface is checked closed even when it is not kept (it is the piece's).
 * 1 OK, 0 failure (printed unless out of memory). */
static int cvx_finish_cell(s_vcell *vc, int i, const s_surf_acc *acc, const struct cvx_lat *L,
                           bool keep_surface)
{
    int nv = (int)acc->vtx.N;
    if (nv == 0) return 1;
    const s_surf_vtx *sv = (const s_surf_vtx *)acc->vtx.items;
    int nt = L->foff[L->nf] - 2 * L->nf;
    s_cvx_kv *kv = malloc(sizeof(s_cvx_kv) * (size_t)nv);
    int *rk  = malloc(sizeof(int) * (size_t)nv);
    int *lv  = malloc(sizeof(int) * (size_t)L->foff[L->nf]);
    int *nbr = malloc(sizeof(int) * (size_t)(nt > 0 ? nt : 1));
    s_convh h = { .points = { .N = nv, .p = malloc(sizeof(s_point) * (size_t)nv) }, .Nf = nt,
                  .faces = malloc(sizeof(int) * 3 * (size_t)(nt > 0 ? nt : 1)),
                  .fnormals = malloc(sizeof(s_point) * (size_t)(nt > 0 ? nt : 1)) };
    s_trimesh m = { 0 };
    int ok = 0;
    if (!kv || !rk || !lv || !nbr || !h.points.p || !h.faces || !h.fnormals) goto out;
    for (int v = 0; v < nv; v++) kv[v] = (s_cvx_kv){ sv[v].key, v };
    qsort(kv, (size_t)nv, sizeof(s_cvx_kv), cvx_kv_cmp);
    for (int r = 0; r < nv; r++) { rk[kv[r].v] = r; h.points.p[r] = sv[kv[r].v].p; }
    for (int f = 0, t = 0; f < L->nf; f++) {
        int o = L->foff[f], k = L->foff[f+1] - o;
        for (int q = 0; q < k; q++) lv[q] = rk[L->fv[o+q]];
        int st = facet_triangulate(h.points.p, nv, 1, (int[2]){ 0, k }, lv, h.faces + 3 * t, NULL);
        if (st == FT_NOMEM) goto out;
        if (st != FT_OK) {
            if (L->fnbr[f] >= 0)
                fprintf(stderr, "vdiagram_from_seeds: surface of cell %d: facet on bisector %d %d: %s; "
                        "no diagram returned\n", i, i < L->fnbr[f] ? i : L->fnbr[f],
                        i < L->fnbr[f] ? L->fnbr[f] : i, facet_tri_status_name(st));
            else
                fprintf(stderr, "vdiagram_from_seeds: surface of cell %d: facet on the domain boundary: %s; "
                        "no diagram returned\n", i, facet_tri_status_name(st));
            goto out;
        }
        for (int q = 0; q < k - 2; q++, t++) {
            const int *F = h.faces + 3 * t;
            s_point A = h.points.p[F[0]], B = h.points.p[F[1]], C = h.points.p[F[2]];
            h.fnormals[t] = cross_prod(subtract_points(B, A), subtract_points(C, A));
            nbr[t] = L->fnbr[f];
        }
    }
    m = trimesh_from_arrays(h.points.p, nv, h.faces, nt);
    if (!trimesh_is_valid(&m)) {        /* never return output known to be wrong */
        fprintf(stderr, "vdiagram_from_seeds: surface of cell %d (convex domain) is not closed (or out "
                "of memory); no diagram returned\n", i);
        goto out;
    }
    if (!(vc->pieces = malloc(sizeof(s_convh))) ||
        (keep_surface && !(vc->surface = malloc(sizeof(s_vcell_surface))))) {
        free(vc->pieces); vc->pieces = NULL;
        goto out;
    }
    vc->pieces[0] = h; vc->N_pieces = 1;
    h = (s_convh){0};
    if (keep_surface) {
        vc->surface[0] = (s_vcell_surface){ .mesh = m, .nbr = nbr };
        vc->N_surface = 1;
        m = (s_trimesh){0}; nbr = NULL;
    }
    ok = 1;
out:
    free(kv); free(rk); free(lv); free(nbr);
    free_convhull(&h); free_trimesh(&m);
    return ok;
}

/* An unweighted seed in the closed convex domain owns a neighbourhood of itself:
 * its cell is never empty. Returns 1 (and prints) if cell i is empty against that. */
static int cvx_empty_wrong(int i, const s_convh *hull, const struct cvx_cplane *P,
                           s_point s, int weighted)
{
    if (weighted || !cvx_in_hull(hull, P, s)) return 0;
    fprintf(stderr, "vdiagram_from_seeds: exact cell %d (convex domain) is empty but its seed is "
            "in the domain; no diagram returned\n", i);
    return 1;
}

/* Lattice of cell i from its labelled candidates: OK -> stored, FLAT / none ->
 * empty cell (checked by cvx_empty_wrong). Returns 1, or 0 (allocation error, or
 * failed lattice: printed). */
static int cvx_cell_lattice(s_vcell *vc, int i, const s_point *pts, const s_vlabel *labs, int n,
                            const s_pc_geom *G, const s_convh *hull, const struct cvx_cplane *P,
                            int weighted, s_surf_acc *acc, struct cvx_lat *L)
{
    *vc = (s_vcell){ .seed_id = i };
    if (n == 0) return !cvx_empty_wrong(i, hull, P, G->s, weighted);
    s_pcomb pc;
    int st = pcomb_build(pts, labs, n, G, &pc);
    int ok = st == PC_OK ? cvx_store_lattice(vc, i, &pc, pts, labs, acc, L) : st == PC_FLAT;
    if (st == PC_FLAT && cvx_empty_wrong(i, hull, P, G->s, weighted)) { pcomb_free(&pc); return 0; }
    if (!ok && st != PC_NOMEM)
        fprintf(stderr, "vdiagram_from_seeds: exact cell %d (convex domain) failed (%s); no diagram "
                "returned\n", i, st == PC_INCOMPLETE ? "incomplete vertex incidence" : pc.why ? pc.why : "?");
    pcomb_free(&pc);
    return ok;
}

/* Bisectors of cell s coincident with a domain class, among the classes and
 * partners its labels use: {class, partner} pairs into dco (cap pairs). Exact
 * test: the class triangle lies in the bisector. */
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
        for (int b = 0; b < npt; b++) {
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

/* Hull vertex lying on the >= 3 classes cls[0..nc) (sorted), -1 if none. Three
 * facets of a convex polytope meet at most in one polytope vertex, an endpoint of
 * the hull edges shared by cls[0] and any class adjacent to it. */
static int cvx_find_vertex(const struct cvx_dom *D, const int *cls, int nc)
{
    for (int j = 1; j < nc; j++) {
        int key[2] = { cls[0], cls[j] }, lo = 0, hi = D->nesub;
        while (lo < hi) {                                /* first entry >= key */
            int mid = (lo + hi) >> 1;
            if (cvx_pair_cmp(D->esub + 4 * mid, key) < 0) lo = mid + 1; else hi = mid;
        }
        for (; lo < D->nesub && !cvx_pair_cmp(D->esub + 4 * lo, key); lo++)
            for (int e = 2; e < 4; e++) {
                int v = D->esub[4*lo + e], k = 0;
                for (int q = D->vc_off[v]; q < D->vc_off[v+1] && k < nc; q++)
                    if (D->vc[q] == cls[k]) k++;
                if (k == nc) return v;
            }
    }
    return -1;
}

/* Fill vcells[0..N-1] for the convex domain hull: one exact piece per cell (piece_comb.h
 * lattice of its labelled vertices). INTERIOR cells (bounded, every dual within
 * the seed's clearance to the hull planes) use their duals; BOUNDARY cells pool
 * types 1-4 (above): types 1-2 from the global passes, type 4 from the duals,
 * type 3 over the cell's hit-face patch, flooded from its type-1/2 evidence faces
 * and from the faces its Voronoi edges cross. Returns 1 on success, 0 on failure
 * (allocation, degenerate domain, or a failed lattice: printed). */
int clip_convex_domain(const s_convh *hull, s_point center, const s_points *real_seeds,
                       s_scplx *seed_dt, const s_cell_adjacency *adj, bool skip_surfaces,
                       const bool *want, s_vcell *vcells)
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
    struct cvx_cplane *cpl = NULL;                 /* certified face planes */
    s_dynarray fz = dynarray_initialize(sizeof(double[3]), 64);   /* seeding scratch */
    s_surf_acc *acc = calloc((size_t)(N > 0 ? N : 1), sizeof(s_surf_acc));        /* lattice vertices */
    struct cvx_lat *lat = calloc((size_t)(N > 0 ? N : 1), sizeof(struct cvx_lat)); /* lattice facets */
    if (!acc || !lat || !unbounded || !pts.items || !labs.items || !cpts.items || !clabs.items || !face_stamp ||
        !fqueue.items || !precs.items || !frecs.items || !fz.items ||
        !build_face_adjacency(hull, &fadj, &hull_edges, &n_hull_edges) ||
        !build_vertex_faces(hull, &vf_off, &vf_lst) ||
        !(cpl = cvx_cplanes_build(hull, center)) ||
        !(degen = seed_degenerate_flags(seed_dt, N)))
        goto err;
    {
        int r = cvx_dom_build(hull, center, fadj, hull_edges, n_hull_edges, vf_off, vf_lst, &D);
        if (r == -1) fprintf(stderr, "clip_convex_domain: degenerate domain (interior point on a face plane)\n");
        if (r != 1) goto err;
    }
    if (!(cstamp = calloc((size_t)(D.ncls ? D.ncls : 1), sizeof(int)))) goto err;
    /* balls around the centre: inscribed (rins) and circumscribed (Rup), certified */
    double rins = cvx_clear(hull, cpl, center), Rup = 0.0;
    for (int v = 0; v < hull->points.N; v++) {
        double d2 = norm_squared(subtract_points(hull->points.p[v], center));
        if (d2 > Rup) Rup = d2;
    }
    Rup = sqrt(Rup) * (1 + 8 * CVX_U);
    s_pc_geom Gint = { .seeds = real_seeds, .coinc = { -1, -1, -1, -1 } };
    s_pc_geom Gbnd = { .seeds = real_seeds, .coinc = { -1, -1, -1, -1 }, .dom = &D.pd };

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
         * A bounded cell is INTERIOR iff its convex Voronoi cell (the hull of its
         * duals) lies inside the hull. Sufficient test: every true dual lies in the
         * ball of radius clr (certified clearance of s to every face plane) around
         * s, which lies in the hull and meets no face plane; such a dual needs no
         * domain test. clr also skips seed edges below. */
        double clr = cvx_clear(hull, cpl, s);
        int boundary = unbounded[i];
        pts.N = 0; labs.N = 0;
        for (int vi = 0; vi < n_vtx; vi++) {
            int j1 = vv[3*vi], j2 = vv[3*vi+1], j3 = vv[3*vi+2];
            s_point tetc[4] = { s, real_seeds->p[j1], real_seeds->p[j2], real_seeds->p[j3] };
            s_point cc;
            double tetc_w[4] = {0}; const double *tetc_w_ptr = NULL;
            if (seed_weights) {
                tetc_w[0] = s_w; tetc_w[1] = seed_weights[j1];
                tetc_w[2] = seed_weights[j2]; tetc_w[3] = seed_weights[j3];
                tetc_w_ptr = tetc_w;
            }
            if (!lp3_point_3bisectors(s, tetc[1], tetc[2], tetc[3], s_w, tetc_w[1], tetc_w[2], tetc_w[3],
                                      &cc)) { boundary = 1; continue; }
            double ep = cvx_ep(cc, s);
            int border = !(cvx_dist_up(cc, s, ep) < clr);
            if (border) boundary = 1;
            /* type 4: duals inside the hull */
            if (border && !cvx_dual_in_hull(hull, cpl, center, rins, Rup, cc, ep, s,
                                            tetc[1], tetc[2], tetc[3], tetc_w_ptr))
                continue;
            int dc[64], ndc = 0;                         /* domain classes exactly through cc */
            double ccinf = cvx_inf(cc);
            if (border) for (int c = 0; c < D.ncls; c++) {
                const int *Tc = D.tri + 3 * c;
                s_point T0 = hull->points.p[Tc[0]], T1 = hull->points.p[Tc[1]], T2 = hull->points.p[Tc[2]];
                double eh, h = cvx_h(&cpl[D.rep[c]], cc, ccinf, ep, &eh);
                if (fabs(h) > eh) continue;              /* certainly off the class plane */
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
            int dv = ndc >= 3 ? cvx_find_vertex(&D, dc, ndc) : -1;
            s_vlabel lb;
            cvx_label_set(&lb, i, (int[]){ j1, j2, j3 }, 3, NULL, &D, dv, dc, ndc);
            if (degen[i]) vlabel_add_sphere_cluster(&lb, i, j1, j2, j3, real_seeds, seed_weights, nbr, NB);
            cvx_label_finish(&lb, i, real_seeds, &D, 0);  /* >= 4 independent seeds */
            if (!dynarray_push(&pts, &cc) || !dynarray_push(&labs, &lb)) goto err;
        }

        if (!boundary) {                                 /* INTERIOR: lattice of the duals */
            Gint.s = s;
            if (!cvx_cell_lattice(&vcells[i], i, (const s_point *)pts.items,
                                  (const s_vlabel *)labs.items, (int)pts.N, &Gint,
                                  hull, cpl, seed_weights != NULL, &acc[i], &lat[i])) goto err;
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
        for (int ei = 0; ei < n_edge; ei++) {
            int j1 = ve[4*ei+0], j2 = ve[4*ei+1];
            int c1 = ve[4*ei+2], c2 = ve[4*ei+3];
            if (c1 < 0 || c2 < 0) {      /* ray or line (none with the aux seeds): every face */
                for (int f = 0; f < Nf; f++)
                    if (face_stamp[f] != fstamp) {
                        face_stamp[f] = fstamp;
                        if (!dynarray_push(&fqueue, &f)) goto err;
                    }
                continue;
            }
            s_point t1 = real_seeds->p[j1], t2 = real_seeds->p[j2], cc1, cc2;
            double wt1 = seed_weights ? seed_weights[j1] : 0.0;
            double wt2 = seed_weights ? seed_weights[j2] : 0.0;
            double wc1 = seed_weights ? seed_weights[c1] : 0.0;
            double wc2 = seed_weights ? seed_weights[c2] : 0.0;
            if (!lp3_point_3bisectors(s, t1, t2, real_seeds->p[c1], s_w, wt1, wt2, wc1, &cc1) ||
                !lp3_point_3bisectors(s, t1, t2, real_seeds->p[c2], s_w, wt1, wt2, wc2, &cc2)) continue;
            double e1 = cvx_ep(cc1, s), e2 = cvx_ep(cc2, s);
            /* both ends in a ball inside the hull that meets no face plane: no crossing */
            if (cvx_dist_up(cc1, s, e1) < clr && cvx_dist_up(cc2, s, e2) < clr) continue;
            if (cvx_dist_up(cc1, center, e1) < rins && cvx_dist_up(cc2, center, e2) < rins) continue;
            if (!cvx_seed_edge(hull, cpl, cc1, e1, cc2, e2, fstamp, face_stamp, &fqueue, &fz)) goto err;
        }
        unsigned n_seed_faces = fqueue.N;   /* seeds expand unconditionally */
        /* type 3: flood the hit-face patch from all seeds. Seed faces expand to
         * their neighbours even when the filter rejects them (a seed face's plane,
         * not always its triangle, meets the edge); flooded faces expand only when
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
                              (const s_vlabel *)clabs.items, (int)cpts.N, &Gbnd,
                              hull, cpl, seed_weights != NULL, &acc[i], &lat[i])) goto err;
    }

    /* pieces + surfaces: one double per vertex key in the whole diagram first */
    if (!surf_acc_unify_coords(acc, N)) goto err;
    for (int i = 0; i < N; i++) {
        if (!cvx_finish_cell(&vcells[i], i, &acc[i], &lat[i], cell_gets_surface(skip_surfaces, want, i))) goto err;
        surf_acc_free(&acc[i]); cvx_lat_free(&lat[i]);
    }
    rc = 1;
err:
    if (acc) for (int i = 0; i < N; i++) surf_acc_free(&acc[i]);
    if (lat) for (int i = 0; i < N; i++) cvx_lat_free(&lat[i]);
    free(acc); free(lat);
    free(cpl); dynarray_free(&fz);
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
