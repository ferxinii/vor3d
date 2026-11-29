/* Exact face lattice of one clip piece (Voronoi cell s ^ CDT tet) from the exact
 * incidence of its candidate vertices (s_vlabel fmask + bis), no hull and no
 * tolerance. Theory (any convex polytope, degenerate or not; I(v) = planes tight
 * at v, complete by construction, see inc_ctx in ncvx.c):
 *   - every candidate is a vertex; u == v iff I(u) == I(v);
 *   - u != v span an edge iff I(u) & I(v) holds two different plane classes;
 *   - plane c is a facet iff its vertices share no second class;
 *   - facet vertices form a cycle (degree 2) through the facet edges;
 *   - outward orientation: propagated over the edges plus ONE exact sign per
 *     piece: edge u->v of facet c (c' = other class on the edge, a = class of u
 *     not on v) runs CCW seen from outside iff det(N_a, N_c, N_c') < 0, N the
 *     outward normals (tet face: -grad lambda_f; bisector {s,t}: t - s).
 * Plane class codes: bisector partner t (>= 0), tet face f as -1-f (a face lying
 * in a bisector carries that bisector's code). Convex route: domain plane class c
 * as -1-c (s_pc_dom; a class lying in a bisector carries that bisector's code).
 * Float coordinates are only used for the fan volume. Private to ncvx.c (needs
 * s_vlabel from surf_vkey.h). */
#ifndef VOR3D_PIECE_COMB_H
#define VOR3D_PIECE_COMB_H

#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include "points.h"
#include "convh.h"
#include "lp.h"
#include "predicates_lp.h"
#include "predicates_basic.h"
#include "surf_vkey.h"

typedef enum {
    PC_OK = 0,
    PC_FLAT,         /* all vertices share one plane class (zero volume) */
    PC_INCOMPLETE,   /* a label overflowed SV_NBIS: incidence not trustworthy */
    PC_KEYMISMATCH,  /* key equality disagrees with incidence equality */
    PC_BAD,          /* lattice inconsistent with the theory (bug) */
    PC_NOMEM
} e_pc_status;

/* Convex route: the domain's plane classes (maximal coplanar sets of hull triangles).
 * A label's domain incidence is s_vlabel.cdt: up to 2 sorted class ids, or
 * cdt[0] = -2-v for hull vertex v (its classes are vc[vc_off[v]..vc_off[v+1])). */
typedef struct pc_dom {
    const s_point *P;              /* hull points */
    const int *tri;                /* 3 hull point ids per class (one of its triangles) */
    const int8_t *tsgn;            /* per class: orient3d_dd(Q,A, R,A, W,A) of tri, != 0 */
    s_point W;                     /* a point strictly inside the domain */
    const int *vc_off, *vc;        /* per hull vertex: its sorted classes */
    const int *pair; int npair;    /* adjacent classes: {c1 < c2, A, B, C1, C2} per entry,
                                      sorted; AB a hull edge between them, C1 / C2 the third
                                      vertices of its triangles in c1 / c2 */
} s_pc_dom;

/* Geometry the normal-determinant sign needs. */
typedef struct {
    const s_point *tet;            /* 4 tet vertices */
    s_point s;                     /* cell seed */
    const s_points *seeds;
    int coinc[4];                  /* bisector partner containing tet face f, -1 none */
    const s_pc_dom *dom;           /* convex route (classes from s_vlabel.cdt); NULL: tet faces */
    const int *dco; int ndco;      /* convex route: {class, partner} pairs, class == bisector */
} s_pc_geom;

typedef struct {
    int status;
    const char *why;               /* PC_BAD / PC_KEYMISMATCH reason */
    int nv, nf, ntri;              /* vertices, facets, fan triangles */
    int *vrep;                     /* nv: candidate index representing each vertex */
    int *fplane;                   /* nf: plane class code of each facet */
    int *fcoinc;                   /* nf: bisector facet also lying in tet face 0..3 (coinc)
                                      or in a domain class (4, convex route); else -1 */
    int *foff;                     /* nf+1: facet cycle offsets into fv */
    int *fv;                       /* outward (CCW) cycles, local vertex ids, min key first */
    double volume;                 /* fan volume from the representatives' coordinates */
} s_pcomb;

/* The piece as an s_convh: the lattice vertices (representative coordinates) and
 * the outward facet fans; fnormals are the per-triangle cross products (as
 * volume_convhull expects). Returns 1 OK, 0 allocation error (*out zeroed). */
static inline int pcomb_to_convh(const s_pcomb *P, const s_point *pts, s_convh *out)
{
    memset(out, 0, sizeof(*out));
    out->points.p = (s_point *)malloc(sizeof(s_point) * (size_t)(P->nv ? P->nv : 1));
    out->faces    = (int *)malloc(sizeof(int) * 3 * (size_t)(P->ntri ? P->ntri : 1));
    out->fnormals = (s_point *)malloc(sizeof(s_point) * (size_t)(P->ntri ? P->ntri : 1));
    if (!out->points.p || !out->faces || !out->fnormals) {
        free(out->points.p); free(out->faces); free(out->fnormals);
        memset(out, 0, sizeof(*out));
        return 0;
    }
    out->points.N = P->nv;
    for (int v = 0; v < P->nv; v++) out->points.p[v] = pts[P->vrep[v]];
    int t = 0;
    for (int f = 0; f < P->nf; f++) {
        int o = P->foff[f], k = P->foff[f+1] - o;
        for (int i = 1; i + 1 < k; i++, t++) {
            int a = P->fv[o], b = P->fv[o+i], c = P->fv[o+i+1];
            out->faces[3*t] = a; out->faces[3*t+1] = b; out->faces[3*t+2] = c;
            s_point A = out->points.p[a], B = out->points.p[b], C = out->points.p[c];
            out->fnormals[t] = cross_prod(subtract_points(B, A), subtract_points(C, A));
        }
    }
    out->Nf = t;
    return 1;
}

static inline void pcomb_free(s_pcomb *P)
{
    free(P->vrep); free(P->fplane); free(P->fcoinc); free(P->foff); free(P->fv);
    memset(P, 0, sizeof(*P));
}

/* Adjacent-class entry for domain classes c1 != c2 (NULL if not adjacent). */
static inline const int *pc_dom_pair(const s_pc_dom *D, int c1, int c2)
{
    if (c1 > c2) { int t = c1; c1 = c2; c2 = t; }
    int lo = 0, hi = D->npair - 1;
    while (lo <= hi) {
        int mid = (lo + hi) >> 1;
        const int *e = D->pair + 6 * mid;
        if (e[0] == c1 && e[1] == c2) return e;
        if (e[0] < c1 || (e[0] == c1 && e[1] < c2)) lo = mid + 1; else hi = mid - 1;
    }
    return NULL;
}

/* Domain normals N_c1, N_c2 of adjacent classes share the hull edge E = B - A:
 * N_ck = sk E x (Ck - A) (sk makes it outward), so N_c1 x N_c2 = s1 s2
 * det(E, C1-A, C2-A) E. Returns that scalar's sign and the edge in *A, *B, or 2
 * if the classes are not adjacent. */
static inline int pc_dom_cross(const s_pc_dom *D, int c1, int c2, s_point *A, s_point *B)
{
    const int *e = pc_dom_pair(D, c1, c2);
    if (!e) return 2;
    s_point a = D->P[e[2]], b = D->P[e[3]], C1 = D->P[e[4]], C2 = D->P[e[5]], W = D->W;
    if (c1 > c2) { s_point t = C1; C1 = C2; C2 = t; }
    int s1 = -orient3d_dd(b.x,b.y,b.z, a.x,a.y,a.z, C1.x,C1.y,C1.z, a.x,a.y,a.z, W.x,W.y,W.z, a.x,a.y,a.z);
    int s2 = -orient3d_dd(b.x,b.y,b.z, a.x,a.y,a.z, C2.x,C2.y,C2.z, a.x,a.y,a.z, W.x,W.y,W.z, a.x,a.y,a.z);
    int d  =  orient3d_dd(b.x,b.y,b.z, a.x,a.y,a.z, C1.x,C1.y,C1.z, a.x,a.y,a.z, C2.x,C2.y,C2.z, a.x,a.y,a.z);
    *A = a; *B = b;
    return s1 * s2 * d;
}

/* Sign of det(N_a, N_b, N_c) for plane class codes a, b, c (exact); 2 = not
 * evaluable (convex route: two domain normals without a shared hull edge). */
static inline int pc_ndet(const s_pc_geom *G, int a, int b, int c)
{
    int code[3] = { a, b, c }, sgn = 1;
    for (int i = 0; i < 3; i++)                       /* faces first, track parity */
        for (int j = 0; j < 2 - i; j++)
            if (code[j] >= 0 && code[j+1] < 0) {
                int t = code[j]; code[j] = code[j+1]; code[j+1] = t; sgn = -sgn;
            }
    int nT = (code[0] < 0) + (code[1] < 0) + (code[2] < 0);
    const s_point *P = G->tet; s_point s = G->s;
    if (nT == 0) {                                    /* det(t1-s, t2-s, t3-s) */
        s_point t1 = G->seeds->p[code[0]], t2 = G->seeds->p[code[1]], t3 = G->seeds->p[code[2]];
        return sgn * orient3d_dd(t1.x,t1.y,t1.z, s.x,s.y,s.z, t2.x,t2.y,t2.z, s.x,s.y,s.z,
                                 t3.x,t3.y,t3.z, s.x,s.y,s.z);
    }
    if (G->dom) {
        const s_pc_dom *D = G->dom;
        if (nT == 1) {   /* N_c = -tsgn n, n = (Q-A)x(R-A): det = -tsgn D_TSS */
            const int *T = D->tri + 3 * (-1 - code[0]);
            s_point A = D->P[T[0]], Q = D->P[T[1]], R = D->P[T[2]];
            s_point t1 = G->seeds->p[code[1]], t2 = G->seeds->p[code[2]];
            int d = lp3_D_TSS(A.x,A.y,A.z, Q.x,Q.y,Q.z, R.x,R.y,R.z, s.x,s.y,s.z,
                              t1.x,t1.y,t1.z, t2.x,t2.y,t2.z);
            return -sgn * D->tsgn[-1 - code[0]] * d;
        }
        if (nT == 2) {   /* (N_c1 x N_c2).(t-s) */
            s_point A, B, t = G->seeds->p[code[2]];
            int x = pc_dom_cross(D, -1 - code[0], -1 - code[1], &A, &B);
            if (x == 2) return 2;
            return sgn * x * lp2_D_T1_S(A.x,A.y,A.z, B.x,B.y,B.z, s.x,s.y,s.z, t.x,t.y,t.z);
        }
        static const int pr[3][3] = { { 0, 1, 2 }, { 1, 2, 0 }, { 0, 2, 1 } };  /* last: odd */
        for (int q = 0; q < 3; q++) {                 /* (N_i x N_j).N_k, i,j adjacent */
            int ci = -1 - code[pr[q][0]], cj = -1 - code[pr[q][1]], ck = -1 - code[pr[q][2]];
            s_point A, B;
            int x = pc_dom_cross(D, ci, cj, &A, &B);
            if (x == 2) continue;
            const int *T = D->tri + 3 * ck;
            s_point Ak = D->P[T[0]], Qk = D->P[T[1]], Rk = D->P[T[2]];
            int en = orient3d_dd(Qk.x,Qk.y,Qk.z, Ak.x,Ak.y,Ak.z, Rk.x,Rk.y,Rk.z, Ak.x,Ak.y,Ak.z,
                                 B.x,B.y,B.z, A.x,A.y,A.z);       /* n_k . E */
            return (q == 2 ? -sgn : sgn) * x * -D->tsgn[ck] * en;
        }
        return 2;
    }
    if (nT == 1) {   /* N_i ~ -n sign(n.(P_i-A)), n = (Q-A)x(R-A): -D_TSS * orient */
        int i = -1 - code[0], fv[3]; lp3_face_idx(i, fv);
        s_point A = P[fv[0]], Q = P[fv[1]], R = P[fv[2]], W = P[i];
        s_point t1 = G->seeds->p[code[1]], t2 = G->seeds->p[code[2]];
        int d = lp3_D_TSS(A.x,A.y,A.z, Q.x,Q.y,Q.z, R.x,R.y,R.z, s.x,s.y,s.z,
                          t1.x,t1.y,t1.z, t2.x,t2.y,t2.z);
        int o = orient3d_dd(Q.x,Q.y,Q.z, A.x,A.y,A.z, R.x,R.y,R.z, A.x,A.y,A.z,
                            W.x,W.y,W.z, A.x,A.y,A.z);
        return -sgn * d * o;
    }
    if (nT == 2) {   /* (P_b-P_a).(t-s) / det(P_i-P_a, P_j-P_a, P_b-P_a), {a,b} = edge */
        int i = -1 - code[0], j = -1 - code[1], e[2]; lp3_shared_edge(i, j, e);
        s_point Pa = P[e[0]], Pb = P[e[1]], Pi = P[i], Pj = P[j], t = G->seeds->p[code[2]];
        int d = lp2_D_T1_S(Pa.x,Pa.y,Pa.z, Pb.x,Pb.y,Pb.z, s.x,s.y,s.z, t.x,t.y,t.z);
        int o = orient3d_dd(Pi.x,Pi.y,Pi.z, Pa.x,Pa.y,Pa.z, Pj.x,Pj.y,Pj.z, Pa.x,Pa.y,Pa.z,
                            Pb.x,Pb.y,Pb.z, Pa.x,Pa.y,Pa.z);
        return sgn * d * o;
    }
    {                /* -1 / det(P_i-P_m, P_j-P_m, P_k-P_m) */
        int i = -1 - code[0], j = -1 - code[1], k = -1 - code[2], m = 6 - i - j - k;
        s_point Pi = P[i], Pj = P[j], Pk = P[k], Pm = P[m];
        return -sgn * orient3d_dd(Pi.x,Pi.y,Pi.z, Pm.x,Pm.y,Pm.z, Pj.x,Pj.y,Pj.z, Pm.x,Pm.y,Pm.z,
                                  Pk.x,Pk.y,Pk.z, Pm.x,Pm.y,Pm.z);
    }
}

/* Plane class code of local tet face f. */
static inline int pc_face_code(const s_pc_geom *G, int f)
{
    return G->coinc[f] >= 0 ? G->coinc[f] : -1 - f;
}

static int pc_cmp_int(const void *A, const void *B)
{
    int a = *(const int *)A, b = *(const int *)B;
    return (a > b) - (a < b);
}

/* Upper bound on the class count of a label (pc_classes). */
static inline int pc_nclass_bound(const s_vlabel *L, const s_pc_geom *G)
{
    int n = 4 + SV_NBIS;
    if (G->dom) {
        if (L->cdt[0] <= -2) { int v = -2 - L->cdt[0]; n += G->dom->vc_off[v+1] - G->dom->vc_off[v]; }
        else n += 2;
    }
    return n;
}

/* Code of domain class c in this cell: the partner of a coincident bisector, or -1-c. */
static inline int pc_dom_code(const s_pc_geom *G, int c)
{
    for (int k = 0; k < G->ndco; k++) if (G->dco[2*k] == c) return G->dco[2*k+1];
    return -1 - c;
}

/* Sorted class list of a label into out[] (<= pc_nclass_bound), returns the count. */
static inline int pc_classes(const s_vlabel *L, const s_pc_geom *G, int *out)
{
    int n = 0;
    for (int f = 0; f < 4; f++) if (L->fmask & (1u << f)) out[n++] = pc_face_code(G, f);
    if (G->dom) {
        if (L->cdt[0] <= -2) {
            int v = -2 - L->cdt[0];
            for (int q = G->dom->vc_off[v]; q < G->dom->vc_off[v+1]; q++)
                out[n++] = pc_dom_code(G, G->dom->vc[q]);
        } else for (int k = 0; k < 2; k++) if (L->cdt[k] >= 0) out[n++] = pc_dom_code(G, L->cdt[k]);
    }
    for (int k = 0; k < SV_NBIS; k++) if (L->bis[k] >= 0) out[n++] = L->bis[k];
    qsort(out, (size_t)n, sizeof(int), pc_cmp_int);
    int m = 0;
    for (int i = 0; i < n; i++) if (!m || out[m-1] != out[i]) out[m++] = out[i];
    return m;
}

typedef struct { int n; int *c; int cand; } s_pc_inc;

static int pc_inc_cmp(const void *A, const void *B)
{
    const s_pc_inc *a = A, *b = B;
    if (a->n != b->n) return a->n < b->n ? -1 : 1;
    for (int i = 0; i < a->n; i++) if (a->c[i] != b->c[i]) return a->c[i] < b->c[i] ? -1 : 1;
    return (a->cand > b->cand) - (a->cand < b->cand);
}

static inline int pc_popc(const uint64_t *x, int nw)
{
    int c = 0;
    for (int w = 0; w < nw; w++) c += __builtin_popcountll(x[w]);
    return c;
}

/* Build the lattice of the piece whose candidates are pts[0..n) / labels[0..n).
 * Returns P->status. */
static int pcomb_build(const s_point *pts, const s_vlabel *labels, int n,
                       const s_pc_geom *G, s_pcomb *P)
{
    memset(P, 0, sizeof(*P));
    s_pc_inc *inc = NULL; int *pl = NULL, *gstart = NULL, *mem = NULL, *deg = NULL, *cpool = NULL;
    int *flip = NULL, *eown = NULL, *queue = NULL;
    uint64_t *bits = NULL; char *adj = NULL;
#define PC_FAIL(ST, WHY) do { P->status = (ST); P->why = (WHY); goto out; } while (0)
    for (int i = 0; i < n; i++) if (labels[i].ovf) PC_FAIL(PC_INCOMPLETE, "ovf");
    size_t ntot = 0;
    for (int i = 0; i < n; i++) ntot += (size_t)pc_nclass_bound(&labels[i], G);
    if (!(inc = malloc((size_t)(n ? n : 1) * sizeof(*inc))) ||
        !(cpool = malloc((ntot ? ntot : 1) * sizeof(int)))) PC_FAIL(PC_NOMEM, "nomem");
    for (int i = 0, *c = cpool; i < n; i++) {
        inc[i].c = c; inc[i].n = pc_classes(&labels[i], G, c); inc[i].cand = i; c += inc[i].n;
    }
    qsort(inc, (size_t)n, sizeof(*inc), pc_inc_cmp);

    /* vertices = incidence groups; keys must agree with the grouping */
    int nv = 0;
    if (!(gstart = malloc((size_t)(n + 1) * sizeof(int)))) PC_FAIL(PC_NOMEM, "nomem");
    for (int i = 0; i < n; i++) {
        int same = i && inc[i].n == inc[i-1].n &&
                   !memcmp(inc[i].c, inc[i-1].c, (size_t)inc[i].n * sizeof(int));
        if (!same) gstart[nv++] = i;
        else if (sv_vkey_cmp(labels[inc[i].cand].key, labels[inc[i-1].cand].key))
            PC_FAIL(PC_KEYMISMATCH, "same incidence, different keys");
    }
    gstart[nv] = n;
    for (int a = 0; a < nv; a++) for (int b = a + 1; b < nv; b++)
        if (!sv_vkey_cmp(labels[inc[gstart[a]].cand].key, labels[inc[gstart[b]].cand].key))
            PC_FAIL(PC_KEYMISMATCH, "same key, different incidence");
    P->nv = nv;
    if (!(P->vrep = malloc((size_t)(nv ? nv : 1) * sizeof(int)))) PC_FAIL(PC_NOMEM, "nomem");
    for (int v = 0; v < nv; v++) P->vrep[v] = inc[gstart[v]].cand;

    /* local planes + incidence bitsets */
    int np = 0;
    if (!(pl = malloc((ntot + 1) * sizeof(int)))) PC_FAIL(PC_NOMEM, "nomem");
    for (int v = 0; v < nv; v++) { const s_pc_inc *I = &inc[gstart[v]]; for (int k = 0; k < I->n; k++) pl[np++] = I->c[k]; }
    qsort(pl, (size_t)np, sizeof(int), pc_cmp_int);
    { int m = 0; for (int i = 0; i < np; i++) if (!m || pl[m-1] != pl[i]) pl[m++] = pl[i]; np = m; }
    int nw = (np + 63) >> 6; if (!nw) nw = 1;
    if (!(bits = calloc((size_t)(nv + 2) * (size_t)nw, sizeof(uint64_t)))) PC_FAIL(PC_NOMEM, "nomem");
    uint64_t *acc = bits + (size_t)nv * nw, *tmp = acc + nw;
    for (int v = 0; v < nv; v++) {
        const s_pc_inc *I = &inc[gstart[v]];
        for (int k = 0; k < I->n; k++) {
            int p = (int)((const int *)bsearch(&I->c[k], pl, (size_t)np, sizeof(int), pc_cmp_int) - pl);
            bits[(size_t)v*nw + (p >> 6)] |= 1ull << (p & 63);
        }
    }
#define PC_B(v) (bits + (size_t)(v) * nw)
    for (int w = 0; w < nw; w++) acc[w] = ~0ull;
    for (int v = 0; v < nv; v++) for (int w = 0; w < nw; w++) acc[w] &= PC_B(v)[w];
    if (nv == 0 || pc_popc(acc, nw) > 0) PC_FAIL(PC_FLAT, "flat");
    if (nv < 4) PC_FAIL(PC_BAD, "< 4 vertices but not flat");

    /* edges */
    if (!(adj = calloc((size_t)nv * nv, 1))) PC_FAIL(PC_NOMEM, "nomem");
    int ne = 0;
    for (int u = 0; u < nv; u++) for (int v = u + 1; v < nv; v++) {
        for (int w = 0; w < nw; w++) tmp[w] = PC_B(u)[w] & PC_B(v)[w];
        if (pc_popc(tmp, nw) >= 2) { adj[u*nv+v] = adj[v*nv+u] = 1; ne++; }
    }

    /* facets + cycles */
    if (!(mem = malloc((size_t)nv * sizeof(int))) || !(deg = malloc((size_t)nv * sizeof(int))) ||
        !(P->fplane = malloc((size_t)np * sizeof(int))) || !(P->foff = malloc((size_t)(np + 1) * sizeof(int))) ||
        !(P->fv = malloc((size_t)(2 * ne + 1) * sizeof(int))))
        PC_FAIL(PC_NOMEM, "nomem");
    int nf = 0, nfv = 0;
    for (int p = 0; p < np; p++) {
        int k = 0;
        for (int w = 0; w < nw; w++) acc[w] = ~0ull;
        for (int v = 0; v < nv; v++) if (PC_B(v)[p >> 6] >> (p & 63) & 1) {
            mem[k++] = v;
            for (int w = 0; w < nw; w++) acc[w] &= PC_B(v)[w];
        }
        int pc = pc_popc(acc, nw);
        if (k >= 3 && pc >= 2) PC_FAIL(PC_BAD, ">= 3 collinear vertices");
        if (k < 3) { if (pc < 2) PC_FAIL(PC_BAD, "plane on <= 2 vertices not an edge"); continue; }
        int start = mem[0];
        for (int i = 0; i < k; i++) {
            deg[i] = 0;
            for (int j = 0; j < k; j++) deg[i] += adj[mem[i]*nv + mem[j]];
            if (deg[i] != 2) PC_FAIL(PC_BAD, "facet vertex degree != 2");
            if (sv_vkey_cmp(labels[P->vrep[mem[i]]].key, labels[P->vrep[start]].key) < 0) start = mem[i];
        }
        if (nfv + k > 2 * ne) PC_FAIL(PC_BAD, "facet cycles exceed 2E");
        P->fplane[nf] = pl[p]; P->foff[nf] = nfv;
        int prev = -1, cur = start;
        for (int step = 0; step < k; step++) {
            P->fv[nfv++] = cur;
            int nxt = -1;
            for (int j = 0; j < k && nxt < 0; j++)
                if (mem[j] != prev && adj[cur*nv + mem[j]]) nxt = mem[j];
            if (nxt < 0 || (nxt == start && step != k - 1)) PC_FAIL(PC_BAD, "facet not one cycle");
            prev = cur; cur = nxt;
        }
        if (cur != start) PC_FAIL(PC_BAD, "facet cycle not closed");
        nf++;
    }
    P->foff[nf] = nfv; P->nf = nf;
    if (!(P->fcoinc = malloc((size_t)(nf ? nf : 1) * sizeof(int)))) PC_FAIL(PC_NOMEM, "nomem");
    for (int f = 0; f < nf; f++) {
        int c = P->fplane[f], fc = -1;
        if (c >= 0 && G->dom) { for (int k = 0; k < G->ndco; k++) if (G->dco[2*k+1] == c) fc = 4; }
        else if (c >= 0) { for (int k = 0; k < 4; k++) if (G->coinc[k] == c) fc = k; }
        P->fcoinc[f] = fc;
    }
    if (nfv != 2 * ne) PC_FAIL(PC_BAD, "edge not in exactly 2 facets");
    if (nv - ne + nf != 2) PC_FAIL(PC_BAD, "Euler characteristic != 2");

    /* orientation propagation. Per undirected edge (u < v): the two facets holding it,
     * eown[2*(u*nv+v)+i], with bit 0 of the entry = stored direction (1: u->v). */
    if (!(eown = malloc((size_t)2 * nv * nv * sizeof(int))) || !(flip = malloc((size_t)nf * sizeof(int))) ||
        !(queue = malloc((size_t)nf * sizeof(int))))
        PC_FAIL(PC_NOMEM, "nomem");
    for (int i = 0; i < 2 * nv * nv; i++) eown[i] = -1;
    for (int f = 0; f < nf; f++) {
        int o = P->foff[f], k = P->foff[f+1] - o;
        for (int i = 0; i < k; i++) {
            int u = P->fv[o+i], v = P->fv[o+(i+1)%k], fwd = u < v;
            int *E = eown + 2 * (fwd ? u*nv+v : v*nv+u);
            if (E[0] < 0) E[0] = 2*f + fwd;
            else if (E[1] < 0) E[1] = 2*f + fwd;
            else PC_FAIL(PC_BAD, "edge in > 2 facets");
        }
    }
    for (int f = 0; f < nf; f++) flip[f] = -1;
    flip[0] = 0; queue[0] = 0;
    for (int qh = 0, qt = 1; qh < qt; qh++) {
        int f = queue[qh], o = P->foff[f], k = P->foff[f+1] - o;
        for (int i = 0; i < k; i++) {
            int u = P->fv[o+i], v = P->fv[o+(i+1)%k];
            const int *E = eown + 2 * (u < v ? u*nv+v : v*nv+u);
            if (E[1] < 0) PC_FAIL(PC_BAD, "edge in 1 facet");
            int me = (E[0] >> 1) == f ? 0 : 1, g = E[1-me] >> 1;
            int need = flip[f] ^ ((E[0] & 1) == (E[1] & 1));   /* same stored dir: opposite flips */
            if (flip[g] < 0) { flip[g] = need; queue[qt++] = g; }
            else if (flip[g] != need) PC_FAIL(PC_BAD, "non-orientable");
        }
    }
    for (int f = 0; f < nf; f++) if (flip[f] < 0) PC_FAIL(PC_BAD, "facet graph disconnected");

    /* the exact sign: edge u->v (oriented) of facet f; det(N_a, N_c, N_c') < 0 iff outward */
    int global = -1;
    for (int f = 0; f < nf && global < 0; f++) {
        int o = P->foff[f], k = P->foff[f+1] - o;
        for (int i = 0; i < k && global < 0; i++) {
            int u = P->fv[o+i], v = P->fv[o+(i+1)%k];
            if (flip[f]) { int t = u; u = v; v = t; }
            int c = P->fplane[f], c2 = 0x7fffffff, na = 0;
            for (int p = 0; p < np; p++) {
                int iu = PC_B(u)[p >> 6] >> (p & 63) & 1, iv = PC_B(v)[p >> 6] >> (p & 63) & 1;
                if (iu && iv && pl[p] != c && c2 == 0x7fffffff) c2 = pl[p];
                na += iu && !iv;
            }
            if (c2 == 0x7fffffff || !na) PC_FAIL(PC_BAD, "edge without c'/a");
            for (int p = 0; p < np && global < 0; p++) {   /* any a works; first evaluable */
                if (!(PC_B(u)[p >> 6] >> (p & 63) & 1) || (PC_B(v)[p >> 6] >> (p & 63) & 1)) continue;
                int d = pc_ndet(G, pl[p], c, c2);
                if (d == 2) continue;
                if (!d) PC_FAIL(PC_BAD, "zero normal determinant");
                global = d < 0 ? 0 : 1;            /* 1: whole orientation must flip */
            }
        }
    }
    if (global < 0) PC_FAIL(PC_BAD, "no evaluable orientation sign");
    for (int f = 0; f < nf; f++) {                 /* apply: reverse, keep min key first */
        if (!(flip[f] ^ global)) continue;
        int o = P->foff[f], k = P->foff[f+1] - o;
        for (int i = 1, j = k - 1; i < j; i++, j--) { int t = P->fv[o+i]; P->fv[o+i] = P->fv[o+j]; P->fv[o+j] = t; }
    }

    /* fan volume */
    double vol = 0.0;
    s_point r = pts[P->vrep[0]];
    for (int f = 0; f < nf; f++) {
        int o = P->foff[f], k = P->foff[f+1] - o;
        s_point p0 = subtract_points(pts[P->vrep[P->fv[o]]], r);
        for (int i = 1; i + 1 < k; i++) {
            s_point p1 = subtract_points(pts[P->vrep[P->fv[o+i]]], r);
            s_point p2 = subtract_points(pts[P->vrep[P->fv[o+i+1]]], r);
            vol += dot_prod(p0, cross_prod(p1, p2));
        }
        P->ntri += k - 2;
    }
    P->volume = vol / 6.0;
    P->status = PC_OK;
out:
#undef PC_B
#undef PC_FAIL
    free(inc); free(cpool); free(pl); free(gstart); free(mem); free(deg); free(flip);
    free(eown); free(queue); free(bits); free(adj);
    return P->status;
}

#endif
