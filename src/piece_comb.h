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
 * in a bisector carries that bisector's code). Float coordinates are only used
 * for the fan volume. Private to ncvx.c (needs s_vlabel from surf_vkey.h). */
#ifndef VOR3D_PIECE_COMB_H
#define VOR3D_PIECE_COMB_H

#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include "points.h"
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

/* Geometry the normal-determinant sign needs. */
typedef struct {
    const s_point *tet;            /* 4 tet vertices */
    s_point s;                     /* cell seed */
    const s_points *seeds;
    int coinc[4];                  /* bisector partner containing tet face f, -1 none */
} s_pc_geom;

typedef struct {
    int status;
    const char *why;               /* PC_BAD / PC_KEYMISMATCH reason */
    int nv, nf, ntri;              /* vertices, facets, fan triangles */
    int *vrep;                     /* nv: candidate index representing each vertex */
    int *fplane;                   /* nf: plane class code of each facet */
    int *foff;                     /* nf+1: facet cycle offsets into fv */
    int *fv;                       /* outward (CCW) cycles, local vertex ids, min key first */
    double volume;                 /* fan volume from the representatives' coordinates */
} s_pcomb;

static inline void pcomb_free(s_pcomb *P)
{
    free(P->vrep); free(P->fplane); free(P->foff); free(P->fv);
    memset(P, 0, sizeof(*P));
}

/* Sign of det(N_a, N_b, N_c) for plane class codes a, b, c (exact). */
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

/* Float outward normal of a class (debug cross-check of pc_ndet only). */
static inline s_point pc_fnormal(const s_pc_geom *G, int c)
{
    if (c >= 0) return subtract_points(G->seeds->p[c], G->s);
    int f = -1 - c, fv[3]; lp3_face_idx(f, fv);
    s_point A = G->tet[fv[0]];
    s_point n = cross_prod(subtract_points(G->tet[fv[1]], A), subtract_points(G->tet[fv[2]], A));
    if (dot_prod(n, subtract_points(G->tet[f], A)) > 0) n = scale_point(n, -1.0);
    return n;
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

/* Sorted class list of a label into out[] (<= 4 + SV_NBIS), returns the count. */
static inline int pc_classes(const s_vlabel *L, const s_pc_geom *G, int *out)
{
    int n = 0;
    for (int f = 0; f < 4; f++) if (L->fmask & (1u << f)) out[n++] = pc_face_code(G, f);
    for (int k = 0; k < SV_NBIS; k++) if (L->bis[k] >= 0) out[n++] = L->bis[k];
    qsort(out, (size_t)n, sizeof(int), pc_cmp_int);
    int m = 0;
    for (int i = 0; i < n; i++) if (!m || out[m-1] != out[i]) out[m++] = out[i];
    return m;
}

#define PC_MAXC (4 + SV_NBIS)
typedef struct { int n; int c[PC_MAXC]; int cand; } s_pc_inc;

static int pc_inc_cmp(const void *A, const void *B)
{
    const s_pc_inc *a = A, *b = B;
    if (a->n != b->n) return a->n < b->n ? -1 : 1;
    for (int i = 0; i < a->n; i++) if (a->c[i] != b->c[i]) return a->c[i] < b->c[i] ? -1 : 1;
    return (a->cand > b->cand) - (a->cand < b->cand);
}

/* 1 iff the candidates span no full-dimensional piece: there are none, or all
 * share a plane class (the PC_FLAT rule of pcomb_build, without the lattice). */
static inline int pcomb_is_flat(const s_vlabel *labels, int n, const s_pc_geom *G)
{
    if (n == 0) return 1;
    int acc[PC_MAXC], na = pc_classes(&labels[0], G, acc);
    for (int i = 1; i < n && na; i++) {
        int c[PC_MAXC], nc = pc_classes(&labels[i], G, c), m = 0;
        for (int x = 0; x < na; x++)
            for (int y = 0; y < nc; y++) if (acc[x] == c[y]) { acc[m++] = acc[x]; break; }
        na = m;
    }
    return na > 0;
}

static inline int pc_popc(const uint64_t *x, int nw)
{
    int c = 0;
    for (int w = 0; w < nw; w++) c += __builtin_popcountll(x[w]);
    return c;
}

/* Build the lattice of the piece whose candidates are pts[0..n) / labels[0..n).
 * ndet_bad (nullable) counts pc_ndet signs contradicting a clearly non-zero float
 * determinant (debug check of the sign formulas). Returns P->status. */
static int pcomb_build(const s_point *pts, const s_vlabel *labels, int n,
                       const s_pc_geom *G, s_pcomb *P, long *ndet_bad)
{
    memset(P, 0, sizeof(*P));
    s_pc_inc *inc = NULL; int *pl = NULL, *gstart = NULL, *mem = NULL, *deg = NULL;
    int *flip = NULL, *eown = NULL, *queue = NULL;
    uint64_t *bits = NULL; char *adj = NULL;
#define PC_FAIL(ST, WHY) do { P->status = (ST); P->why = (WHY); goto out; } while (0)
    for (int i = 0; i < n; i++) if (labels[i].ovf) PC_FAIL(PC_INCOMPLETE, "ovf");
    if (!(inc = malloc((size_t)(n ? n : 1) * sizeof(*inc)))) PC_FAIL(PC_NOMEM, "nomem");
    for (int i = 0; i < n; i++) { inc[i].n = pc_classes(&labels[i], G, inc[i].c); inc[i].cand = i; }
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
    if (!(pl = malloc((size_t)(n * PC_MAXC + 1) * sizeof(int)))) PC_FAIL(PC_NOMEM, "nomem");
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

    /* the exact sign: edge u->v (oriented) of facet f; det(N_a, N_c, N_c') < 0 iff outward.
     * ndet_bad != NULL: check EVERY facet edge (all must agree) + float cross-check. */
    int global = -1;
    for (int f = 0; f < nf && (global < 0 || ndet_bad); f++) {
        int o = P->foff[f], k = P->foff[f+1] - o;
        for (int i = 0; i < k && (global < 0 || ndet_bad); i++) {
            int u = P->fv[o+i], v = P->fv[o+(i+1)%k];
            if (flip[f]) { int t = u; u = v; v = t; }
            int c = P->fplane[f], c2 = 0x7fffffff, a = 0x7fffffff;
            for (int p = 0; p < np; p++) {
                int iu = PC_B(u)[p >> 6] >> (p & 63) & 1, iv = PC_B(v)[p >> 6] >> (p & 63) & 1;
                if (iu && iv && pl[p] != c && c2 == 0x7fffffff) c2 = pl[p];
                if (iu && !iv && a == 0x7fffffff) a = pl[p];
            }
            if (c2 == 0x7fffffff || a == 0x7fffffff) PC_FAIL(PC_BAD, "edge without c'/a");
            int d = pc_ndet(G, a, c, c2);
            if (!d) PC_FAIL(PC_BAD, "zero normal determinant");
            int want = d < 0 ? 0 : 1;              /* 1: whole orientation must flip */
            if (global < 0) global = want;
            else if (global != want) PC_FAIL(PC_BAD, "orientation signs disagree");
            if (ndet_bad) {
                s_point na = pc_fnormal(G, a), nc = pc_fnormal(G, c), nc2 = pc_fnormal(G, c2);
                double det = dot_prod(na, cross_prod(nc, nc2));
                double sc = sqrt(norm_squared(na) * norm_squared(nc) * norm_squared(nc2));
                if (fabs(det) > 1e-6 * sc && (det > 0 ? 1 : -1) != d) (*ndet_bad)++;
            }
        }
    }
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
    free(inc); free(pl); free(gstart); free(mem); free(deg); free(flip);
    free(eown); free(queue); free(bits); free(adj);
    return P->status;
}

#endif
