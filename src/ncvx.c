/* WARNING: This was built with claude code */
#include "vor3d.h"
#include "dt.h"
#include "scplx.h"
#include "hlibs/dynarray.h"
#include "trimesh.h"
#include "lp.h"                    /* lp3_feasible, lp3_vcell_maybe_hits_* (geometry) */
#include "predicates_lp.h"         /* raw lp2_* / lp3_* predicates */
#include "predicates_lp_power.h"   /* raw power_lp2_* / power_lp3_* predicates */
#include "predicates_basic.h"      /* orient3d */
#include "hlibs/linalg.h"      /* solve_3x3_ppivot */
#include "surf_vkey.h"   /* combinatorial vertex keys + per-cell surface assembly */
#include "piece_comb.h"  /* exact piece face lattice from incidence */

#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>
#include <float.h>




/* ---------------------------------------------------------------------- */

/* Cell adjacency (Delaunay dual), reserved for Step 3's canonical bisector cells:
 * cell i and cell j are adjacent iff {i,j} is a Delaunay edge in the seed DT,
 * i.e. they share a Voronoi face F_ij. CSR layout: cell i's neighbors are
 * neighbor[offset[i] .. offset[i+1]-1]. Real seeds occupy DT vertex ids
 * 0..N-1; auxiliary points (id >= N) are dropped since they are not real
 * Voronoi cells. */
struct ncvx_cell_adjacency {
    int N;
    int *offset;    /* size N+1 */
    int *neighbor;  /* size offset[N] */
    /* Voronoi duals per cell, precomputed together with the adjacency so each
     * seed's incident-cell star is walked once (not again per cell in the clip).
     * CSR: cell i's data is vtx[3*vtx_off[i] ..], edge[4*edge_off[i] ..]. */
    int *vtx_off;   /* size N+1 */
    int *vtx;       /* 3 * vtx_off[N] ints: Voronoi-vertex seed triples */
    int *edge_off;  /* size N+1 */
    int *edge;      /* 4 * edge_off[N] ints: {a, b, apex1, apex2} per Voronoi edge */
};

static int cmp_int_asc(const void *a, const void *b)
{ int x = *(const int *)a, y = *(const int *)b; return (x > y) - (x < y); }

static int cmp_edge_ab(const void *a, const void *b)
{
    const int *x = a, *y = b;
    if (x[0] != y[0]) return (x[0] > y[0]) - (x[0] < y[0]);
    return (x[1] > y[1]) - (x[1] < y[1]);
}

/* Build cell adjacency + Voronoi duals in a SINGLE sweep over the seed-DT tets,
 * scattering each tet's contribution to its four vertices -- replacing the former
 * per-seed incident-star walk (which visited every tet ~4x with mark/scratch
 * churn and an O(deg^2) per-seed edge dedup). Two passes (count, then fill) build
 * duplicate-laden per-seed scatter ranges; neighbours are then sorted+uniqued and
 * edges grouped by (a,b) with their <=2 apex caps merged. Same CSR contents as
 * before, up to ordering (which the clip does not depend on). */
static int build_cell_adjacency(s_scplx *dt, int N, struct ncvx_cell_adjacency *adj)
{
    memset(adj, 0, sizeof(*adj));
    int ok = 0;
    int *nc = NULL, *vc = NULL, *ec = NULL;           /* per-seed start offsets, N+1 */
    int *ncur = NULL, *vcur = NULL, *ecur = NULL;     /* fill cursors, N */
    int *nbr_s = NULL, *edge_s = NULL, *vtx_s = NULL; /* duplicate-laden scatter arrays */
    s_dynarray fnbr = {0}, fedge = {0};

    nc = calloc((size_t)(N + 1), sizeof(int));
    vc = calloc((size_t)(N + 1), sizeof(int));
    ec = calloc((size_t)(N + 1), sizeof(int));
    adj->offset   = malloc(sizeof(int) * (size_t)(N + 1));
    adj->vtx_off  = malloc(sizeof(int) * (size_t)(N + 1));
    adj->edge_off = malloc(sizeof(int) * (size_t)(N + 1));
    if (!nc || !vc || !ec || !adj->offset || !adj->vtx_off || !adj->edge_off) goto done;

    /* Pass 1: per-seed counts (nc/ec are upper bounds incl. duplicates; vc exact). */
    for (s_ncell *t = dt->head; t; t = t->next) {
        for (int vi = 0; vi < 4; vi++) {
            int v = t->vertex_id[vi];
            if (v < 0 || v >= N) continue;
            int o[3], no = 0, nreal = 0;
            for (int k = 0; k < 4; k++)
                if (k != vi) { o[no] = t->vertex_id[k]; if (o[no] < N) nreal++; no++; }
            if (nreal == 3) vc[v]++;
            nc[v] += nreal;
            if (o[0] < N && o[1] < N) ec[v]++;
            if (o[0] < N && o[2] < N) ec[v]++;
            if (o[1] < N && o[2] < N) ec[v]++;
        }
    }
    { int nt = 0, vt = 0, et = 0;
      for (int i = 0; i < N; i++) {
          int a = nc[i]; nc[i] = nt; nt += a;
          int b = vc[i]; vc[i] = vt; vt += b;
          int c = ec[i]; ec[i] = et; et += c;
      }
      nc[N] = nt; vc[N] = vt; ec[N] = et;
      nbr_s  = nt ? malloc(sizeof(int) * (size_t)nt)     : NULL;
      vtx_s  = vt ? malloc(sizeof(int) * (size_t)vt * 3) : NULL;
      edge_s = et ? malloc(sizeof(int) * (size_t)et * 3) : NULL;   /* {a,b,apex} records */
      if ((nt && !nbr_s) || (vt && !vtx_s) || (et && !edge_s)) goto done;
    }

    ncur = malloc(sizeof(int) * (size_t)(N > 0 ? N : 1));
    vcur = malloc(sizeof(int) * (size_t)(N > 0 ? N : 1));
    ecur = malloc(sizeof(int) * (size_t)(N > 0 ? N : 1));
    if (!ncur || !vcur || !ecur) goto done;
    for (int i = 0; i < N; i++) { ncur[i] = nc[i]; vcur[i] = vc[i]; ecur[i] = ec[i]; }

    /* Pass 2: scatter. */
    for (s_ncell *t = dt->head; t; t = t->next) {
        for (int vi = 0; vi < 4; vi++) {
            int v = t->vertex_id[vi];
            if (v < 0 || v >= N) continue;
            int o[3], no = 0;
            for (int k = 0; k < 4; k++) if (k != vi) o[no++] = t->vertex_id[k];
            int r0 = o[0] < N, r1 = o[1] < N, r2 = o[2] < N;
            if (r0 && r1 && r2) { int *d = vtx_s + 3 * vcur[v]++; d[0]=o[0]; d[1]=o[1]; d[2]=o[2]; }
            if (r0) nbr_s[ncur[v]++] = o[0];
            if (r1) nbr_s[ncur[v]++] = o[1];
            if (r2) nbr_s[ncur[v]++] = o[2];
            if (r0 && r1) { int a=o[0], b=o[1]; if (a>b){int t2=a;a=b;b=t2;} int *e=edge_s+3*ecur[v]++; e[0]=a;e[1]=b;e[2]=o[2]; }
            if (r0 && r2) { int a=o[0], b=o[2]; if (a>b){int t2=a;a=b;b=t2;} int *e=edge_s+3*ecur[v]++; e[0]=a;e[1]=b;e[2]=o[1]; }
            if (r1 && r2) { int a=o[1], b=o[2]; if (a>b){int t2=a;a=b;b=t2;} int *e=edge_s+3*ecur[v]++; e[0]=a;e[1]=b;e[2]=o[0]; }
        }
    }

    /* vtx needs no dedup: transfer the scatter array directly. */
    memcpy(adj->vtx_off, vc, sizeof(int) * (size_t)(N + 1));
    adj->vtx = vtx_s; vtx_s = NULL;

    /* neighbours: sort+unique per seed. edges: group by (a,b), merge <=2 apexes. */
    fnbr  = dynarray_initialize(sizeof(int),    (size_t)(nc[N] ? nc[N] : 1));
    fedge = dynarray_initialize(sizeof(int[4]), (size_t)(ec[N] ? ec[N] : 1));
    if (!fnbr.items || !fedge.items) goto done;
    for (int v = 0; v < N; v++) {
        adj->offset[v]   = (int)fnbr.N;
        adj->edge_off[v] = (int)fedge.N;

        int lo = nc[v], hi = nc[v + 1];
        if (hi > lo) {
            qsort(nbr_s + lo, (size_t)(hi - lo), sizeof(int), cmp_int_asc);
            int have = 0, prev = 0;
            for (int k = lo; k < hi; k++)
                if (!have || nbr_s[k] != prev) {
                    if (!dynarray_push(&fnbr, &nbr_s[k])) goto done;
                    prev = nbr_s[k]; have = 1;
                }
        }

        int elo = ec[v], ehi = ec[v + 1];
        if (ehi > elo) {
            qsort(edge_s + 3 * elo, (size_t)(ehi - elo), 3 * sizeof(int), cmp_edge_ab);
            int k = elo;
            while (k < ehi) {
                int a = edge_s[3*k], b = edge_s[3*k+1], ap1 = -1, ap2 = -1, kk = k;
                while (kk < ehi && edge_s[3*kk] == a && edge_s[3*kk+1] == b) {
                    int ap = edge_s[3*kk+2];
                    if (ap1 == -1) ap1 = ap;
                    else if (ap != ap1 && ap2 == -1) ap2 = ap;
                    kk++;
                }
                int rec[4] = { a, b, ap1, ap2 };
                if (!dynarray_push(&fedge, rec)) goto done;
                k = kk;
            }
        }
    }
    adj->offset[N]   = (int)fnbr.N;
    adj->edge_off[N] = (int)fedge.N;
    adj->N = N;

    adj->neighbor = fnbr.N  ? malloc(sizeof(int)    * fnbr.N)  : NULL;
    adj->edge     = fedge.N ? malloc(sizeof(int[4]) * fedge.N) : NULL;
    if ((fnbr.N && !adj->neighbor) || (fedge.N && !adj->edge)) goto done;
    if (fnbr.N)  memcpy(adj->neighbor, fnbr.items,  sizeof(int)    * fnbr.N);
    if (fedge.N) memcpy(adj->edge,     fedge.items, sizeof(int[4]) * fedge.N);
    ok = 1;

done:
    free(nc); free(vc); free(ec);
    free(ncur); free(vcur); free(ecur);
    free(nbr_s); free(edge_s); free(vtx_s);
    dynarray_free(&fnbr); dynarray_free(&fedge);
    if (!ok) {
        free(adj->offset); free(adj->neighbor);
        free(adj->vtx_off); free(adj->vtx);
        free(adj->edge_off); free(adj->edge);
        memset(adj, 0, sizeof(*adj));
    }
    return ok;
}

static void free_cell_adjacency(struct ncvx_cell_adjacency *adj)
{
    free(adj->offset);
    free(adj->neighbor);
    free(adj->vtx_off);
    free(adj->vtx);
    free(adj->edge_off);
    free(adj->edge);
    memset(adj, 0, sizeof(*adj));
}

/* Debug/verification only: a proper Delaunay dual is symmetric -- j in
 * neighbors(i) implies i in neighbors(j). Returns 1 if consistent, 0 if not
 * (indicates a bug in build_cell_adjacency, not a data issue). */
static int cell_adjacency_is_symmetric(const struct ncvx_cell_adjacency *adj)
{
    for (int i = 0; i < adj->N; i++) {
        for (int k = adj->offset[i]; k < adj->offset[i + 1]; k++) {
            int j = adj->neighbor[k];
            int found = 0;
            for (int k2 = adj->offset[j]; k2 < adj->offset[j + 1] && !found; k2++)
                if (adj->neighbor[k2] == i) found = 1;
            if (!found) return 0;
        }
    }
    return 1;
}


/* Nearest real seed (== Voronoi-cell owner) to point p. A seed-DT walk gives a
 * starting candidate (for p outside the seed hull it halts at the nearest hull
 * tet); a greedy descent over the Voronoi adjacency then reaches the true
 * nearest seed. Returns an id in [0,N). The owner of p's cell always contains p,
 * so seeding the flood from it guarantees overlap. */
static double nseed_d2(s_point p, s_point q, double w)
{ double dx=p.x-q.x, dy=p.y-q.y, dz=p.z-q.z; return dx*dx+dy*dy+dz*dz - w; }

/* seed_weights: NULL = unweighted (nseed_d2's w term is then always 0, plain
 * Euclidean descent). Weighted, the descent is over POWER distance -- greedy
 * adjacency descent still converges to the true nearest seed because adj is
 * the regular triangulation's own dual graph (same monotone-descent property
 * Delaunay/Voronoi has for Euclidean distance, carried over to power
 * distance on a regular triangulation). This matters here: unlike
 * compute_vertex_owners (which only uses this as a float STARTING guess,
 * then re-derives the true owner via an exact weighted descent),
 * clip_domain's callers use this result directly to seed a flood-fill with
 * no further correction -- an unweighted-only descent could pick a seed
 * whose weighted cell never reaches p at all, silently dropping that tet's
 * volume from every cell. */
static int nearest_seed(s_scplx *seed_dt, const s_points *rs, const double *seed_weights,
                        const struct ncvx_cell_adjacency *adj, int N, s_point p)
{
    int cur = -1; double cd = 0.0;
    s_ncell *loc = in_ncell_walk(seed_dt, p);
    if (loc)
        for (int k = 0; k < 4; k++) {
            int id = loc->vertex_id[k];
            if (id < 0 || id >= N) continue;
            double w = seed_weights ? seed_weights[id] : 0.0;
            double d = nseed_d2(p, rs->p[id], w);
            if (cur < 0 || d < cd) { cur = id; cd = d; }
        }
    if (cur < 0) {                     /* walk gave nothing -> brute nearest */
        for (int i = 0; i < N; i++) {
            double w = seed_weights ? seed_weights[i] : 0.0;
            double d = nseed_d2(p, rs->p[i], w);
            if (cur < 0 || d < cd) { cur = i; cd = d; }
        }
        return cur;
    }
    for (;;) {                         /* greedy descent to the true nearest */
        int best = cur; double bd = cd;
        for (int k = adj->offset[cur]; k < adj->offset[cur + 1]; k++) {
            int j = adj->neighbor[k];
            if (j < 0 || j >= N) continue;
            double w = seed_weights ? seed_weights[j] : 0.0;
            double d = nseed_d2(p, rs->p[j], w);
            if (d < bd) { best = j; bd = d; }
        }
        if (best == cur) break;
        cur = best; cd = bd;
    }
    return cur;
}

/* 2a: exact owner cell of every CDT vertex, precomputed once (indexed by dense
 * cdt point id). owner[v] = the seed whose Voronoi cell contains cdt point v
 * (== the nearest seed; by the Voronoi-cell theorem, "closer to s than every
 * neighbour of s" == "closer to s than every seed"). tie[v] = 1 iff v is
 * equidistant to owner and some neighbour (lies on a Voronoi face) -- category
 * (b) must then keep v for every incident cell, so it falls back to the exact
 * per-bisector loop. A float greedy descent (nearest_seed) seeds an EXACT
 * monotone descent over the Voronoi adjacency using lp2_feasible_T0_T1_S (the
 * very predicate category (b) uses), so owner[]/tie[] reproduce (b) bit-for-bit. */
static int compute_vertex_owners(const s_points *qpts, const s_points *rs,
                                 s_scplx *seed_dt, const struct ncvx_cell_adjacency *adj,
                                 int N, int **out_owner, char **out_tie)
{
    int P = qpts->N;
    int  *owner = malloc(sizeof(int)  * (size_t)P);
    char *tie   = calloc((size_t)P, 1);
    if (!owner || !tie) { free(owner); free(tie); return 0; }

    const double *seed_weights = seed_dt->weights;   /* NULL = unweighted */

    for (int v = 0; v < P; v++) {
        s_point V = qpts->p[v];
        int m = nearest_seed(seed_dt, rs, seed_weights, adj, N, V);   /* float nearest as start */
        if (m < 0) m = 0;
        for (;;) {                                          /* exact monotone descent */
            int moved = -1;
            s_point sm = rs->p[m];
            double wm = seed_weights ? seed_weights[m] : 0.0;
            for (int k = adj->offset[m]; k < adj->offset[m+1]; k++) {
                int j = adj->neighbor[k];
                if (j < 0 || j >= N) continue;
                s_point sj = rs->p[j];
                int fe = seed_weights
                    ? power_lp2_feasible_T0_T1_S(V.x,V.y,V.z, sm.x,sm.y,sm.z, sj.x,sj.y,sj.z,
                                                 wm, seed_weights[j])
                    : lp2_feasible_T0_T1_S(V.x,V.y,V.z, sm.x,sm.y,sm.z, sj.x,sj.y,sj.z);
                if (fe < 0) {
                    moved = j; break;                       /* V strictly closer to j */
                }
            }
            if (moved < 0) break;
            m = moved;
        }
        char t = 0;                                         /* tie test at final owner */
        s_point sm = rs->p[m];
        double wm = seed_weights ? seed_weights[m] : 0.0;
        for (int k = adj->offset[m]; k < adj->offset[m+1]; k++) {
            int j = adj->neighbor[k];
            if (j < 0 || j >= N) continue;
            s_point sj = rs->p[j];
            int fe = seed_weights
                ? power_lp2_feasible_T0_T1_S(V.x,V.y,V.z, sm.x,sm.y,sm.z, sj.x,sj.y,sj.z,
                                             wm, seed_weights[j])
                : lp2_feasible_T0_T1_S(V.x,V.y,V.z, sm.x,sm.y,sm.z, sj.x,sj.y,sj.z);
            if (fe == 0) { t = 1; break; }
        }
        owner[v] = m; tie[v] = t;
    }
    *out_owner = owner; *out_tie = tie;
    return 1;
}

/* |X-s|^2 - |X-t|^2 - ws + wt (weighted bisector value of s->t at X, in
 * double; a plain, non-exact position solve for an already-classified
 * crossing, not part of the exact predicate chain -- ws=wt=0 for the
 * unweighted case reproduces the old formula exactly, so callers always
 * pass real (zero-when-unweighted) weights rather than branching here). */
static double lp_bisval(s_point X, s_point s, s_point t, double ws, double wt)
{
    s_point xs = subtract_points(X, s), xt = subtract_points(X, t);
    return dot_prod(xs, xs) - dot_prod(xt, xt) - ws + wt;
}

/* Exact sign(lam_j - lam_k) for two bisectors s->tj, s->tk that cross tet edge
 * AB, where lam_m = g_mA/(g_mA - g_mB) is the crossing parameter (g_mX the
 * bisector value at X). From lp3_predicates.tex:
 *   sign(lam_j - lam_k) = -sign(det) * slope_j * slope_k
 * with det = lp3_det_TTS, slope = lp3_slope_TTS. Used by the (d) 1D-LP.
 * ws,wtj,wtk: real (zero-when-unweighted) weights -- det always dispatches
 * to the weighted power_lp3_det_TTS (identical to lp3_det_TTS at all-zero
 * weights, Phase 2). slope (lp3_slope_TTS) is weight-invariant (a_S
 * untouched: the same additive weight shift cancels identically between the
 * edge's two endpoints), so it stays unweighted, unchanged. */
static int lp_cmp_lambda(s_point A, s_point B, s_point s, s_point tj, s_point tk,
                         double ws, double wtj, double wtk)
{
    int det = power_lp3_det_TTS(A.x,A.y,A.z, B.x,B.y,B.z, s.x,s.y,s.z,
                                tj.x,tj.y,tj.z, tk.x,tk.y,tk.z, ws,wtj,wtk);
    int sj  = lp3_slope_TTS(A.x,A.y,A.z, B.x,B.y,B.z, s.x,s.y,s.z, tj.x,tj.y,tj.z);
    int sk  = lp3_slope_TTS(A.x,A.y,A.z, B.x,B.y,B.z, s.x,s.y,s.z, tk.x,tk.y,tk.z);
    return -det * sj * sk;
}

/* ---------------------------------------------------------------------- */
/* Surface extraction helpers (see SURFACE_EXTRACTION_PLAN.md)             */
/* ---------------------------------------------------------------------- */

/* Exact incidence of a candidate vertex of (cell s) ^ tet: s_vlabel.fmask (the tet
 * faces it lies on) + s_vlabel.bis (EVERY neighbour bisector of s it lies on).
 * Each category fills both completely from its exact evidence; inc_key then derives
 * the key from the incidence alone (minimal CDT simplex x minimal Voronoi feature),
 * so every construction of one point in every tet/piece of the cell gets one key. */
/* Per-cell memo of completed clusters: within a cell, the local reference set (k4 or
 * c3) fixes the sphere/circle, so the walk runs once per cluster per cell. */
struct inc_memo {
    int seed;                     /* cell the entries belong to (-1: empty) */
    s_dynarray e;                 /* int32[9]: rank, local ref[4], global ref[4] */
};

struct inc_ctx {
    int s;
    const s_points *seeds; const double *w;
    const int *nbr; int NB;
    const int *tet_vids;          /* NULL: no tet (interior whole-cell hull) */
    int coinc[4];                 /* partner whose bisector contains tet face f, -1 none */
    long *ovf;                    /* per-call count of labels that overflowed bis[] */
    const struct ncvx_cell_adjacency *adj;   /* cluster walk (inc_cluster_walk) */
    const uint8_t *degen;         /* [seed] in a >= 5-cospherical Delaunay cell (NULL: none) */
    struct inc_memo *memo;
};

/* Close the incidence under tet face f == bisector {s, coinc[f]}.  Weighted
 * bisector == bisector coincidences (collinear seeds, matching weights) are not
 * detected (unsupported). */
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

/* Partners of the Voronoi vertex dual to DT tet {s,j1,j2,j3}: j1,j2,j3 plus every
 * neighbour of s on the same (ortho)sphere (exact), i.e. all bisectors through it. */
static void vv_cluster_add(s_vlabel *lb, int s, int j1, int j2, int j3,
                           const s_points *seeds, const double *seed_weights,
                           const int *nbr, int NB)
{
    s_point sph[4] = { seeds->p[s], seeds->p[j1], seeds->p[j2], seeds->p[j3] };
    double sph_w[4];
    if (seed_weights) {
        sph_w[0] = seed_weights[s];  sph_w[1] = seed_weights[j1];
        sph_w[2] = seed_weights[j2]; sph_w[3] = seed_weights[j3];
    }
    vlabel_add_bis(lb, j1); vlabel_add_bis(lb, j2); vlabel_add_bis(lb, j3);
    for (int k = 0; k < NB; k++) {
        int u = nbr[k];
        if (u == j1 || u == j2 || u == j3) continue;
        int on_sphere = seed_weights
            ? test_orthosphere(4, sph, sph_w, seeds->p[u], seed_weights[u]) == 0
            : test_insphere(sph, seeds->p[u]) == 0;
        if (on_sphere) vlabel_add_bis(lb, u);
    }
}

/* Lexicographically smallest affinely independent 4-subset of E[0..ne) (sorted
 * ascending), exact orient3d. Returns 0 if E is coplanar. */
static int inc_indep4(const int32_t *E, int ne, const s_points *seeds, int32_t k4[4])
{
    for (int a = 0; a < ne; a++)
    for (int b = a+1; b < ne; b++)
    for (int c = b+1; c < ne; c++)
    for (int d = c+1; d < ne; d++) {
        s_point pa = seeds->p[E[a]], pb = seeds->p[E[b]], pc = seeds->p[E[c]], pd = seeds->p[E[d]];
        if (orient3d(pa.x,pa.y,pa.z, pb.x,pb.y,pb.z, pc.x,pc.y,pc.z, pd.x,pd.y,pd.z) != 0) {
            k4[0] = E[a]; k4[1] = E[b]; k4[2] = E[c]; k4[3] = E[d];
            return 1;
        }
    }
    return 0;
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
    const struct ncvx_cell_adjacency *adj = X->adj;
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
    if (M->seed != X->s) { M->seed = X->s; M->e.N = 0; }
    for (size_t i = 0; i < M->e.N; i++) {
        const int32_t *m = (const int32_t *)M->e.items + 9 * i;
        if (m[0] == rank && !memcmp(m + 1, ref, 4 * sizeof(int32_t))) {
            memcpy(ref, m + 5, 4 * sizeof(int32_t));
            return 1;
        }
    }
    int32_t m[9] = { rank, ref[0], ref[1], ref[2], ref[3] };
    int32_t C[INC_CLUSTER_MAX];
    memcpy(C, E, (size_t)ne * sizeof(int32_t));
    int n = inc_cluster_walk(C, ne, rank, ref, X);
    if (n < 0) {
        fprintf(stderr, "ncvx: seed %d: degenerate cluster > %d seeds\n", X->s, INC_CLUSTER_MAX);
        return 0;
    }
    for (int i = 1; i < n; i++) {                         /* sort ascending */
        int32_t x = C[i]; int j = i - 1;
        while (j >= 0 && C[j] > x) { C[j+1] = C[j]; j--; }
        C[j+1] = x;
    }
    if (rank == 3) inc_indep4(C, n, X->seeds, ref);
    else { ref[0] = C[0]; ref[1] = C[1]; ref[2] = C[2]; ref[3] = -1; }
    memcpy(m + 5, ref, 4 * sizeof(int32_t));
    dynarray_push(&M->e, m);                              /* on failure: no memo, still correct */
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
        int vv = inc_indep4(E, ne, X->seeds, k4);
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
 * 10 per clip_domain call get a detail line, all are counted for the summary. */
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

/* Canonical cocircular cluster of the Voronoi edge dual to DT triangle
 * {cell_seed, j1, j2}: the neighbour seeds lying on that triangle's circumcircle
 * (found EXACTLY with test_points_concyclic).  A cocircular seed subset is split by
 * the simplicial DT into several triangles whose dual Voronoi edges are all
 * COLLINEAR (same perpendicular axis of the shared circle), so their crossings
 * of a common face/edge coincide exactly but would otherwise carry different EF
 * (or EE) seed-triples.  Naming the crossing by the cluster's two smallest
 * members -- identical for every triangle of the cluster, since every triangle
 * has the same circumcircle -- makes those crossings weld under one key with no
 * coordinate tolerance.  Fills out[] with the cluster neighbours (excluding
 * cell_seed) sorted ascending, returns the count (>=2).  The caller keys on
 * {cell_seed, out[0], out[1]} and takes out[0..count) as bisector partners.
 * When there is no concyclic partner the cluster is just {j1,j2}, so the key is
 * bit-for-bit the plain EF/EE key -- non-degenerate cells are untouched. */
static int canonical_edge_cluster(int cell_seed, int j1, int j2,
                                  const s_points *seeds, const double *seed_weights,
                                  const int *nbr, int NB,
                                  int32_t out[SV_NBIS], int *ndrop)
{
    s_point a = seeds->p[cell_seed], b = seeds->p[j1], c = seeds->p[j2];
    int n = 0;
    out[n++] = j1; out[n++] = j2;
    for (int k = 0; k < NB; k++) {
        int u = nbr[k];
        if (u == j1 || u == j2) continue;
        int concyclic = seed_weights
            ? test_points_coorthocircular(a, seed_weights[cell_seed], b, seed_weights[j1],
                                     c, seed_weights[j2], seeds->p[u], seed_weights[u])
            : test_points_concyclic(a, b, c, seeds->p[u]);
        if (!concyclic) continue;
        if (n < SV_NBIS) out[n++] = u;
        else (*ndrop)++;                    /* reported by the caller's inc_finish */
    }
    for (int i = 1; i < n; i++) {                         /* sort ascending */
        int32_t x = out[i]; int j = i - 1;
        while (j >= 0 && out[j] > x) { out[j+1] = out[j]; j--; }
        out[j+1] = x;
    }
    return n;
}

/* Per-cell scratch of the non-convex clip, created once per clip_domain call
 * and emptied by each cell (avoids 4 mallocs per cell/tet). */
struct ncvx_cellbuf {
    s_dynarray pts;    /* s_point: candidate vertices */
    s_dynarray cand;   /* s_vlabel: labels aligned with pts */
    s_dynarray vsg;    /* int8: tet-vertex x bisector signs */
    long ovf;          /* labels whose partner list overflowed SV_NBIS (inc_finish) */
    const struct ncvx_cell_adjacency *adj;
    uint8_t *degen;    /* [N] (owned): seed_degenerate_flags */
    struct inc_memo memo;
};
#define NCVX_CELLBUF_INIT { { .item_size = sizeof(s_point) }, { .item_size = sizeof(s_vlabel) }, \
                            { .item_size = 1 }, 0, NULL, NULL, \
                            { -1, { .item_size = 9 * sizeof(int32_t) } } }
#define NCVX_CELLBUF_FREE(cb) do { dynarray_free(&(cb).pts); dynarray_free(&(cb).cand);  \
        dynarray_free(&(cb).vsg); free((cb).degen); (cb).degen = NULL; \
        dynarray_free(&(cb).memo.e); } while (0)

/* degen[v] = 1 iff real seed v is a vertex of a Delaunay cell with >= 5 cospherical
 * (weighted: orthospherical) vertices, i.e. of two face-adjacent DT tets whose
 * opposite vertex lies exactly on the other's sphere. Every member of such a
 * cluster is marked, and so is every member of a >= 4 cocircular set (that circle
 * lies on a >= 5-point sphere). Unmarked seeds have complete clusters in their own
 * neighbour list, so inc_key never walks for them. NULL on allocation failure. */
static uint8_t *seed_degenerate_flags(const s_scplx *dt, const s_points *seeds,
                                      const double *w, int N)
{
    uint8_t *degen = calloc((size_t)(N > 0 ? N : 1), 1);
    if (!degen) return NULL;
    for (const s_ncell *t = dt->head; t; t = t->next) {
        const int *v = t->vertex_id;
        if (v[0] < 0 || v[0] >= N || v[1] < 0 || v[1] >= N ||
            v[2] < 0 || v[2] >= N || v[3] < 0 || v[3] >= N) continue;
        for (int f = 0; f < 4; f++) {
            const s_ncell *o = t->opposite[f];
            if (!o || (uintptr_t)o < (uintptr_t)t) continue;     /* each pair once */
            int q = -1;
            for (int k = 0; k < 4; k++) {
                int x = o->vertex_id[k];
                if (x != v[0] && x != v[1] && x != v[2] && x != v[3]) { q = x; break; }
            }
            if (q < 0 || q >= N) continue;
            s_point sph[4] = { seeds->p[v[0]], seeds->p[v[1]], seeds->p[v[2]], seeds->p[v[3]] };
            int on;
            if (w) {
                double ws[4] = { w[v[0]], w[v[1]], w[v[2]], w[v[3]] };
                on = test_orthosphere(4, sph, ws, seeds->p[q], w[q]) == 0;
            } else on = test_insphere(sph, seeds->p[q]) == 0;
            if (on) { degen[v[0]] = degen[v[1]] = degen[v[2]] = degen[v[3]] = degen[q] = 1; }
        }
    }
    return degen;
}

/* Emit the outward facet fans of an exact piece lattice (pts/L = the candidates
 * it was built from) into the cell accumulator `acc` (items: s_surf_tri), each
 * triangle tagged with its supporting plane: bisector {seed_id, t} or the GLOBAL
 * CDT face of local tet face f (tet_vids; NULL for an interior whole cell, whose
 * facets are all bisectors). Interior faces cancel in build_cell_surface.
 * Returns 1 OK, 0 allocation error. */
static int pcomb_emit(const s_pcomb *C, const s_point *pts, const s_vlabel *L,
                      int seed_id, const int *tet_vids, s_dynarray *acc)
{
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
            int v[3] = { C->fv[o], C->fv[o+i], C->fv[o+i+1] };
            s_surf_tri tri;
            tri.plane = plane;
            tri.nbr   = c >= 0 ? c : -1;
            for (int q = 0; q < 3; q++) {
                int r = C->vrep[v[q]];
                tri.v[q].key = L[r].key; tri.v[q].p = pts[r];
            }
            if (!dynarray_push(acc, &tri)) return 0;
        }
    }
    return 1;
}

/* A piece whose exact lattice could not be built: surfaces would be wrong, so
 * the whole vor3d_diagram call fails (never return output known to be wrong). */
static void pcomb_fail_msg(const s_pcomb *C, int seed_id, const int *tet_vids)
{
    const char *why = C->status == PC_INCOMPLETE ? "a vertex has more than SV_NBIS bisector partners"
                    : C->why ? C->why : "?";
    if (tet_vids)
        fprintf(stderr, "vor3d_diagram: exact surface of cell %d in tet %d %d %d %d failed (%s); "
                "no diagram returned\n", seed_id, tet_vids[0], tet_vids[1], tet_vids[2], tet_vids[3], why);
    else
        fprintf(stderr, "vor3d_diagram: exact surface of interior cell %d failed (%s); "
                "no diagram returned\n", seed_id, why);
}

/* Tier-B exact clip of the Voronoi cell of seed `seed_id` against one tetrahedron.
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
static int clip_vcell_clip_tet_lp(int seed_id, const s_points *seeds,
                                  const double *seed_weights,
                                  const struct ncvx_cell_adjacency *adj,
                                  const int *vor_vtx, int n_vtx,   /* n_vtx * {t1,t2,t3}     */
                                  const int *vor_edge, int n_edge, /* n_edge * {a,b,ap1,ap2} */
                                  const s_point tet[4], const int tet_vids[4],
                                  const int *owner, const char *tie,
                                  int *resolved_vtx, int tet_id,
                                  s_pcomb *pc_out, struct ncvx_cellbuf *cb)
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

    /* ---- (b) tet vertices inside the cell (2a: owner[] memo) ---- */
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
            /* strict straddle -> crossing in (0,1); slope>0 (g decreasing) => LO bound.
             * slope (lp3_slope_TTS) is weight-invariant, stays unweighted. */
            int slope = lp3_slope_TTS(A.x,A.y,A.z, B.x,B.y,B.z, s.x,s.y,s.z, t.x,t.y,t.z);
            if (slope > 0) {
                int cmp = lo_k < 0 ? 1 : lp_cmp_lambda(A,B,s, t, seeds->p[nbr[lo_k]],
                        s_w, wt, seed_weights ? seed_weights[nbr[lo_k]] : 0.0);
                if (cmp > 0) { lo_k = k; n_lo_tie = 0; lo_drop = 0; }
                else if (cmp == 0) { if (n_lo_tie < SV_NBIS) lo_tie[n_lo_tie++] = k; else lo_drop++; }
            } else if (slope < 0) {
                int cmp = hi_k < 0 ? -1 : lp_cmp_lambda(A,B,s, t, seeds->p[nbr[hi_k]],
                        s_w, wt, seed_weights ? seed_weights[nbr[hi_k]] : 0.0);
                if (cmp < 0) { hi_k = k; n_hi_tie = 0; hi_drop = 0; }
                else if (cmp == 0) { if (n_hi_tie < SV_NBIS) hi_tie[n_hi_tie++] = k; else hi_drop++; }
            }
        }
        if (empty) continue;
        int lohi = lo_k >= 0 && hi_k >= 0 ?
            lp_cmp_lambda(A,B,s, seeds->p[nbr[lo_k]], seeds->p[nbr[hi_k]], s_w,
                seed_weights ? seed_weights[nbr[lo_k]] : 0.0,
                seed_weights ? seed_weights[nbr[hi_k]] : 0.0) : -1;
        if (lohi > 0) continue;                          /* empty interval */
        for (int side = 0; side < 2; side++) {
            int kk = side ? hi_k : lo_k;
            if (kk < 0) continue;                        /* this end is a tet vertex (category b) */
            if (lohi == 0 && side) continue;             /* point interval: emitted once */
            s_point t = seeds->p[nbr[kk]];
            double wt = seed_weights ? seed_weights[nbr[kk]] : 0.0;
            double gA = lp_bisval(A, s, t, s_w, wt), gB = lp_bisval(B, s, t, s_w, wt);
            double lam = gA / (gA - gB);
            s_point Pt = { .x = A.x + lam*(B.x-A.x), .y = A.y + lam*(B.y-A.y), .z = A.z + lam*(B.z-A.z) };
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
     * (inside 4 faces + all other bisectors) is retained. */
    for (int vi = 0; vi < n_vtx; vi++) {
        int j1 = vor_vtx[3*vi+0], j2 = vor_vtx[3*vi+1], j3 = vor_vtx[3*vi+2];
        s_cid3 a = { LP3_SEED, j1 }, b = { LP3_SEED, j2 }, c = { LP3_SEED, j3 };
        /* A DT-dual circumcentre is a Voronoi vertex, so by the empty-sphere
         * property it is inside every bisector -- only the 4 tet faces need
         * testing (no O(N) bisector filter).
         * 2b: a Voronoi vertex is strictly inside exactly one tet. resolved_vtx[vi]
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
                int fe = lp3_feasible(tet, sigma_f, s, seeds, seed_weights, s_w, a, b, c, FC[f]);
                if (fe < 0) keep = 0;
                else if (fe == 0) { strict = 0; on_f |= (uint8_t)(1 << f); }
            }
            if (keep && strict) resolved_vtx[vi] = tet_id;
        }
        if (keep) {
            s_point tetc[4] = { s, seeds->p[j1], seeds->p[j2], seeds->p[j3] };
            s_point Pt;
            double tetc_w[4];
            const double *tetc_w_ptr = NULL;
            if (seed_weights) {
                tetc_w[0] = s_w; tetc_w[1] = seed_weights[j1];
                tetc_w[2] = seed_weights[j2]; tetc_w[3] = seed_weights[j3];
                tetc_w_ptr = tetc_w;
            }
            if (circumcentre_tetrahedron_w(tetc, tetc_w_ptr, &Pt)) {
                s_vlabel lb = vlabel_make3(vkey_VV(seed_id, j1, j2, j3), on_f, -1, -1, -1);
                vv_cluster_add(&lb, seed_id, j1, j2, j3, seeds, seed_weights, nbr, NB);
                inc_finish(&lb, &X, "(a) Voronoi vertex");
                PUSH_CAND(Pt, lb);
            }
        }
    }

    /* ---- (c) Voronoi edge ^ tet face ----
     * Candidates are the DT-dual Voronoi edges of this cell (one per all-real
     * incident DT triangle), not all C(N,2) neighbour pairs. Feasibility filter
     * (inside other 3 faces + all other bisectors -> confirms the crossing lies on
     * the real edge segment) is retained. */
    for (int ei = 0; ei < n_edge; ei++) {
        int j1 = vor_edge[4*ei+0], j2 = vor_edge[4*ei+1];
        int cap[2] = { vor_edge[4*ei+2], vor_edge[4*ei+3] };
        s_point t1 = seeds->p[j1], t2 = seeds->p[j2];
        double wt1 = seed_weights ? seed_weights[j1] : 0.0;
        double wt2 = seed_weights ? seed_weights[j2] : 0.0;
        s_point n1 = subtract_points(t1, s);
        double d1 = 0.5*(dot_prod(t1,t1) - dot_prod(s,s)) + 0.5*(s_w - wt1);
        s_point n2 = subtract_points(t2, s);
        double d2 = 0.5*(dot_prod(t2,t2) - dot_prod(s,s)) + 0.5*(s_w - wt2);
        for (int f = 0; f < 4; f++) {
            s_cid3 a = FC[f], b = { LP3_SEED, j1 }, c = { LP3_SEED, j2 };
            int keep = 1;
            int zf[3], nzf = 0;      /* other faces the crossing lies exactly ON */
            for (int g = 0; g < 4 && keep; g++) {
                if (g == f) continue;
                int fe = lp3_feasible(tet, sigma_f, s, seeds, seed_weights, s_w, a, b, c, FC[g]);
                if (fe < 0) keep = 0;
                else if (fe == 0) zf[nzf++] = g;
            }
            /* On the real Voronoi edge iff on s's side of its (<=2) capping
             * bisectors (the adjacent DT tets' apexes) -- duality replaces the
             * O(N) all-bisector filter with O(1). */
            int zcap = -1;           /* cap the crossing coincides with exactly */
            for (int ci2 = 0; ci2 < 2 && keep; ci2++) {
                if (cap[ci2] < 0) continue;
                s_cid3 q = { LP3_SEED, cap[ci2] };
                int fe = lp3_feasible(tet, sigma_f, s, seeds, seed_weights, s_w, a, b, c, q);
                if (fe < 0) keep = 0;
                else if (fe == 0) zcap = cap[ci2];
            }
            if (keep) {
                int fv[3]; lp3_face_idx(f, fv);
                s_point A = tet[fv[0]], Q = tet[fv[1]], R = tet[fv[2]];
                /* Exact degeneracy screen: lp3_D_TSS == sign det[n_T; t1-s; t2-s],
                 * which is 0 iff the Voronoi edge (perpendicular to triangle
                 * {s,t1,t2}) is parallel to the tet face -- then the crossing does
                 * not exist and the float solve would return garbage the feasibility
                 * test still accepts. This robust (indirect) sign is consistent
                 * across the three cells sharing the edge, so it can't leave one
                 * cell's piece overlapping another's. */
                if (lp3_D_TSS(A.x,A.y,A.z, Q.x,Q.y,Q.z, R.x,R.y,R.z,
                              s.x,s.y,s.z, t1.x,t1.y,t1.z, t2.x,t2.y,t2.z) == 0)
                    continue;
                s_point nf = cross_prod(subtract_points(Q,A), subtract_points(R,A));
                double df = dot_prod(nf, A);
                double M[3][3] = {{n1.x,n1.y,n1.z},{n2.x,n2.y,n2.z},{nf.x,nf.y,nf.z}};
                double rhs[3] = { d1, d2, df }, x[3];
                /* Relative pivot test: numerical backstop. solve_3x3_ppivot
                 * returns the failing column (<3) with x unwritten on a bad pivot,
                 * so success is == 3 (all three pivots usable), not merely non-zero. */
                if (solve_3x3_ppivot(M, rhs, x) == 3) {
                    s_point Pt = { .x = x[0], .y = x[1], .z = x[2] };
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
                        vv_cluster_add(&lb, seed_id, j1, j2, zcap, seeds, seed_weights, nbr, NB);
                    } else if (nzf >= 2) {
                        int vloc = 6 - f - zf[0] - zf[1];
                        for (int k = 0; k < NB; k++)
                            if (vs[4*k+vloc] == 0) vlabel_add_bis(&lb, nbr[k]);
                    } else {
                        int32_t cl[SV_NBIS];
                        int ndrop = 0;
                        int ncl = canonical_edge_cluster(seed_id, j1, j2, seeds, seed_weights, nbr, NB,
                                                         cl, &ndrop);
                        for (int i = 0; i < ncl; i++) vlabel_add_bis(&lb, cl[i]);
                        vlabel_add_ovf(&lb, ndrop);
                    }
                    inc_finish(&lb, &X, "(c) face crossing");
                    PUSH_CAND(Pt, lb);
                }
            }
        }
    }
#undef PUSH_CAND

    {
        s_pc_geom G = { tet, s, seeds, { X.coinc[0], X.coinc[1], X.coinc[2], X.coinc[3] }, NULL, {0} };
        if (pcomb_build((const s_point *)pts->items, (const s_vlabel *)cand->items, (int)pts->N,
                        &G, pc_out) == PC_NOMEM) goto err;
        return 1;
    }
err:
    return -1;
}

/* Part II: emit an INTERIOR cell as its whole convex Voronoi cell -- the lattice
 * of its dual circumcentres (Voronoi vertices). Valid because an interior cell
 * lies entirely inside the domain, so it is not carved by any tet. pc_out: exact
 * face lattice, as in clip_vcell_clip_tet_lp. Returns 1 (pc_out filled), -1
 * (allocation error). */
static int emit_interior_cell(int seed_id, const s_points *seeds,
                              const double *seed_weights,
                              const int *nbr, int NB,
                              const int *vor_vtx, int n_vtx,
                              s_pcomb *pc_out, struct ncvx_cellbuf *cb)
{
    memset(pc_out, 0, sizeof(*pc_out)); pc_out->status = PC_NOMEM;
    s_dynarray *pts  = &cb->pts;  pts->N  = 0;
    s_dynarray *cand = &cb->cand; cand->N = 0;
    s_point s = seeds->p[seed_id];
    double s_w = seed_weights ? seed_weights[seed_id] : 0.0;
    struct inc_ctx X = { seed_id, seeds, seed_weights, nbr, NB, NULL, { -1, -1, -1, -1 },
                         &cb->ovf, cb->adj, cb->degen, &cb->memo };
    for (int vi = 0; vi < n_vtx; vi++) {
        int j1 = vor_vtx[3*vi+0], j2 = vor_vtx[3*vi+1], j3 = vor_vtx[3*vi+2];
        s_point tetc[4] = { s, seeds->p[j1], seeds->p[j2], seeds->p[j3] };
        s_point Pt;
        double tetc_w[4];
        const double *tetc_w_ptr = NULL;
        if (seed_weights) {
            tetc_w[0] = s_w; tetc_w[1] = seed_weights[j1];
            tetc_w[2] = seed_weights[j2]; tetc_w[3] = seed_weights[j3];
            tetc_w_ptr = tetc_w;
        }
        int ok = circumcentre_tetrahedron_w(tetc, tetc_w_ptr, &Pt);
        if (ok) {
            /* interior cell: all faces are Voronoi walls, so every vertex is a
             * VV point on the bisectors of its (possibly cospherical) cluster. */
            s_vlabel lb = vlabel_make3(vkey_VV(seed_id, j1, j2, j3), 0, -1, -1, -1);
            vv_cluster_add(&lb, seed_id, j1, j2, j3, seeds, seed_weights, nbr, NB);
            inc_finish(&lb, &X, "Voronoi vertex");
            if (!dynarray_push(pts, &Pt) || !dynarray_push(cand, &lb)) return -1;
        }
    }
    s_pc_geom G = { NULL, s, seeds, { -1, -1, -1, -1 }, NULL, {0} };   /* no tet: bisectors only */
    if (pcomb_build((const s_point *)pts->items, (const s_vlabel *)cand->items, (int)pts->N,
                    &G, pc_out) == PC_NOMEM) return -1;
    return 1;
}

/* ============================ CONVEX ROUTE ================================
 * IMPROVE_CONVEX.md Idea C. Builds the convex Voronoi diagram with the same
 * exact LP-feasibility clip the non-convex route uses (no mirror points).
 * The convex bounding polytope bp is fan-tetrahedralized from an interior
 * center (domain->convh_vertex_avg, strictly interior to a convex hull): one
 * tet {center, f0, f1, f2} per bp triangular face.
 * These tets partition bp exactly, so the per-tet clip machinery applies
 * verbatim. The 3 internal faces of each fan tet produce only vertices that
 * lie inside bp; pooling every fan tet's clip vertices for one cell and hulling
 * ONCE discards them, yielding the single convex piece cell ^ bp (N_pieces==1).
 * ------------------------------------------------------------------------- */

/* Append the exact vertices of (Voronoi cell of seed_id) ^ tet into `pts`.
 * Lean, label-free twin of clip_vcell_clip_tet_lp: the same four vertex
 * categories with the same exact keep/drop predicates, but no per-tet hull and
 * no vlabel (the caller pools across fan tets and hulls once). Category (b) uses
 * the exact per-bisector LP (no owner[] memo -- fan-tet vertices are bp hull
 * points / the center, not seeds, so they carry no precomputed owner). tet_id
 * must be nonzero and unique per fan tet (resolved_vtx memo, category a).
 * Returns 1 OK, 0 allocation error. */
static int clip_cell_tet_accumulate(int seed_id, const s_points *seeds,
                                    const double *seed_weights,
                                    const struct ncvx_cell_adjacency *adj,
                                    const int *vor_vtx, int n_vtx,
                                    const int *vor_edge, int n_edge,
                                    const s_point tet[4],
                                    int *resolved_vtx, int tet_id, s_dynarray *pts)
{
    s_point s = seeds->p[seed_id];
    double s_w = seed_weights ? seed_weights[seed_id] : 0.0;
    int NB = adj->offset[seed_id + 1] - adj->offset[seed_id];
    const int *nbr = NB ? adj->neighbor + adj->offset[seed_id] : NULL;

    int sigma_f[4];
    lp3_tet_face_orient(tet, sigma_f);

    s_cid3 FC[4];
    for (int f = 0; f < 4; f++) { FC[f].type = LP3_TET; FC[f].idx = f; }

    /* ---- (b) tet vertices inside the cell (exact per-bisector LP) ---- */
    for (int j = 0; j < 4; j++) {
        int keep = 1;
        s_cid3 tri[3]; int n = 0;
        for (int f = 0; f < 4; f++) if (f != j) tri[n++] = FC[f];  /* 3 faces meeting at j */
        for (int k = 0; k < NB && keep; k++) {
            s_cid3 q = { LP3_SEED, nbr[k] };
            if (lp3_feasible(tet, sigma_f, s, seeds, seed_weights, s_w, tri[0], tri[1], tri[2], q) < 0) keep = 0;
        }
        if (keep && !dynarray_push(pts, &tet[j])) return 0;
    }

    /* ---- (d) tet edge ^ bisector: 1D LP on each of the 6 edges ---- */
    for (int f = 0; f < 4; f++) for (int g = f + 1; g < 4; g++) {
        int e[2]; lp3_shared_edge(f, g, e);
        s_point A = tet[e[0]], B = tet[e[1]];
        int lo_k = -1, hi_k = -1, empty = 0;
        for (int k = 0; k < NB && !empty; k++) {
            s_point t = seeds->p[nbr[k]];
            double wt = seed_weights ? seed_weights[nbr[k]] : 0.0;
            int sA, sB;
            if (seed_weights) {
                sA = -power_lp2_feasible_T0_T1_S(A.x,A.y,A.z, s.x,s.y,s.z, t.x,t.y,t.z, s_w, wt);
                sB = -power_lp2_feasible_T0_T1_S(B.x,B.y,B.z, s.x,s.y,s.z, t.x,t.y,t.z, s_w, wt);
            } else {
                sA = -lp2_feasible_T0_T1_S(A.x,A.y,A.z, s.x,s.y,s.z, t.x,t.y,t.z);
                sB = -lp2_feasible_T0_T1_S(B.x,B.y,B.z, s.x,s.y,s.z, t.x,t.y,t.z);
            }
            if (sA <= 0 && sB <= 0) continue;
            if (sA >= 0 && sB >= 0) { empty = 1; continue; }
            int slope = lp3_slope_TTS(A.x,A.y,A.z, B.x,B.y,B.z, s.x,s.y,s.z, t.x,t.y,t.z);
            if (slope > 0) {
                if (lo_k < 0 || lp_cmp_lambda(A,B,s, t, seeds->p[nbr[lo_k]],
                        s_w, wt, seed_weights ? seed_weights[nbr[lo_k]] : 0.0) > 0) lo_k = k;
            } else if (slope < 0) {
                if (hi_k < 0 || lp_cmp_lambda(A,B,s, t, seeds->p[nbr[hi_k]],
                        s_w, wt, seed_weights ? seed_weights[nbr[hi_k]] : 0.0) < 0) hi_k = k;
            }
        }
        if (empty) continue;
        if (lo_k >= 0 && hi_k >= 0 &&
            lp_cmp_lambda(A,B,s, seeds->p[nbr[lo_k]], seeds->p[nbr[hi_k]], s_w,
                seed_weights ? seed_weights[nbr[lo_k]] : 0.0,
                seed_weights ? seed_weights[nbr[hi_k]] : 0.0) > 0) continue;
        for (int side = 0; side < 2; side++) {
            int kk = side ? hi_k : lo_k;
            if (kk < 0) continue;
            s_point t = seeds->p[nbr[kk]];
            double wt = seed_weights ? seed_weights[nbr[kk]] : 0.0;
            double gA = lp_bisval(A, s, t, s_w, wt), gB = lp_bisval(B, s, t, s_w, wt);
            double lam = gA / (gA - gB);
            s_point Pt = { .x = A.x + lam*(B.x-A.x), .y = A.y + lam*(B.y-A.y), .z = A.z + lam*(B.z-A.z) };
            if (!dynarray_push(pts, &Pt)) return 0;
        }
    }

    /* ---- (a) Voronoi vertices (circumcentres) inside the tet ---- */
    for (int vi = 0; vi < n_vtx; vi++) {
        int j1 = vor_vtx[3*vi+0], j2 = vor_vtx[3*vi+1], j3 = vor_vtx[3*vi+2];
        s_cid3 a = { LP3_SEED, j1 }, b = { LP3_SEED, j2 }, c = { LP3_SEED, j3 };
        int R = resolved_vtx[vi];
        if (R && R != tet_id) continue;                 /* strictly inside another fan tet */
        int keep = 1;
        if (R != tet_id) {
            int strict = 1;
            for (int f = 0; f < 4 && keep; f++) {
                int fe = lp3_feasible(tet, sigma_f, s, seeds, seed_weights, s_w, a, b, c, FC[f]);
                if (fe < 0) keep = 0;
                else if (fe == 0) strict = 0;
            }
            if (keep && strict) resolved_vtx[vi] = tet_id;
        }
        if (keep) {
            s_point tetc[4] = { s, seeds->p[j1], seeds->p[j2], seeds->p[j3] };
            s_point Pt;
            double tetc_w[4];
            const double *tetc_w_ptr = NULL;
            if (seed_weights) {
                tetc_w[0] = s_w; tetc_w[1] = seed_weights[j1];
                tetc_w[2] = seed_weights[j2]; tetc_w[3] = seed_weights[j3];
                tetc_w_ptr = tetc_w;
            }
            if (circumcentre_tetrahedron_w(tetc, tetc_w_ptr, &Pt))
                if (!dynarray_push(pts, &Pt)) return 0;
        }
    }

    /* ---- (c) Voronoi edge ^ tet face ---- */
    for (int ei = 0; ei < n_edge; ei++) {
        int j1 = vor_edge[4*ei+0], j2 = vor_edge[4*ei+1];
        int cap[2] = { vor_edge[4*ei+2], vor_edge[4*ei+3] };
        s_point t1 = seeds->p[j1], t2 = seeds->p[j2];
        double wt1 = seed_weights ? seed_weights[j1] : 0.0;
        double wt2 = seed_weights ? seed_weights[j2] : 0.0;
        s_point n1 = subtract_points(t1, s);
        double d1 = 0.5*(dot_prod(t1,t1) - dot_prod(s,s)) + 0.5*(s_w - wt1);
        s_point n2 = subtract_points(t2, s);
        double d2 = 0.5*(dot_prod(t2,t2) - dot_prod(s,s)) + 0.5*(s_w - wt2);
        for (int f = 0; f < 4; f++) {
            s_cid3 a = FC[f], b = { LP3_SEED, j1 }, c = { LP3_SEED, j2 };
            int keep = 1;
            for (int g = 0; g < 4 && keep; g++) {
                if (g == f) continue;
                if (lp3_feasible(tet, sigma_f, s, seeds, seed_weights, s_w, a, b, c, FC[g]) < 0) keep = 0;
            }
            for (int ci2 = 0; ci2 < 2 && keep; ci2++) {
                if (cap[ci2] < 0) continue;
                s_cid3 q = { LP3_SEED, cap[ci2] };
                if (lp3_feasible(tet, sigma_f, s, seeds, seed_weights, s_w, a, b, c, q) < 0) keep = 0;
            }
            if (!keep) continue;
            int fv[3]; lp3_face_idx(f, fv);
            s_point A = tet[fv[0]], Q = tet[fv[1]], R = tet[fv[2]];
            if (lp3_D_TSS(A.x,A.y,A.z, Q.x,Q.y,Q.z, R.x,R.y,R.z,
                          s.x,s.y,s.z, t1.x,t1.y,t1.z, t2.x,t2.y,t2.z) == 0)
                continue;
            s_point nf = cross_prod(subtract_points(Q,A), subtract_points(R,A));
            double df = dot_prod(nf, A);
            double M[3][3] = {{n1.x,n1.y,n1.z},{n2.x,n2.y,n2.z},{nf.x,nf.y,nf.z}};
            double rhs[3] = { d1, d2, df }, x[3];
            if (solve_3x3_ppivot(M, rhs, x) == 3) {
                s_point Pt = { .x = x[0], .y = x[1], .z = x[2] };
                if (!dynarray_push(pts, &Pt)) return 0;
            }
        }
    }
    return 1;
}

/* Edge-adjacency of the bp hull faces: out_fadj[3*f + k] = the face sharing the
 * k-th edge of face f (vertices faces[3f+k], faces[3f+(k+1)%3]), or -1 if that
 * edge is on a border (never, for a closed convex hull). Two fan tets are
 * adjacent (share an internal face {center, edge}) iff their bp faces share that
 * edge, so this doubles as the fan-tet adjacency the boundary flood walks.
 * Built once per bp by sorting the 3*Nf directed edges and pairing opposites.
 * If out_edges is non-NULL it also receives the unique undirected bp edges as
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

/* Fan tet (pyramid center->face) containing the strictly-interior point p: the
 * face where the ray from center through p exits bp (min positive t among faces
 * the ray leaves through). O(Nf) cheap dot products; exact enough as a flood
 * seed (an edge/vertex-grazing ray just picks one incident face, and the flood
 * covers its neighbours). Returns the face index, or -1 if none (degenerate). */
static int fan_tet_of_point(const s_convh *ch, s_point center, s_point p)
{
    s_point d = subtract_points(p, center);
    double best_t = 1e300; int best = -1;
    for (int f = 0; f < ch->Nf; f++) {
        s_point nrm = ch->fnormals[f];
        s_point fp  = ch->points.p[ch->faces[3*f]];
        /* Orient the (unnormalized, possibly inward) face normal outward using the
         * strictly-interior center: outward => dot(n, fp-center) > 0. */
        double so  = dot_prod(nrm, subtract_points(fp, center));
        double sgn = (so >= 0) ? 1.0 : -1.0;
        double nd  = sgn * dot_prod(nrm, d);            /* outward_n . d */
        if (nd <= 0) continue;                          /* ray not leaving through face f */
        double t = (sgn * so) / nd;                     /* (outward_n . (fp-center)) / (outward_n . d) */
        if (t > 0 && t < best_t) { best_t = t; best = f; }
    }
    return best;
}

/* ---- N-face clip helpers (boundary cells without the fan detour) ---------
 * The boundary vertices of cell ^ bp are built directly ON the bp surface:
 *   type 1: bp vertices owned by the cell           (global exact owner descent)
 *   type 2: bp edge ^ bisector crossings            (global 1D Voronoi edge-walk)
 *   type 3: Voronoi edge ^ face-triangle crossings  (per cell, per hit face)
 *   type 4: Voronoi vertices (duals) inside bp      (clearance prescreen + exact
 *                                                    ray-exit test)
 * Types 1-3 are confined to the surface by construction, so no candidate can
 * land outside bp -- this replaces the fan partition's containment guarantee
 * and never tests a candidate against a non-local face. */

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

/* Domain plane classes: bp triangles merged by exact coplanarity across shared
 * edges (a facet of a convex polytope is one edge-connected set of triangles).
 * cls[f] = class of face f, tri[3c..3c+2] = a representative triangle of class c.
 * 1 OK, 0 allocation error. */
static int cvx_plane_classes(const s_convh *bp, const int *fadj,
                             int **out_cls, s_point **out_tri, int *out_n)
{
    int Nf = bp->Nf;
    int *par = malloc(sizeof(int) * (size_t)(Nf ? Nf : 1));
    int *cls = malloc(sizeof(int) * (size_t)(Nf ? Nf : 1));
    s_point *tri = malloc(sizeof(s_point) * 3 * (size_t)(Nf ? Nf : 1));
    if (!par || !cls || !tri) { free(par); free(cls); free(tri); return 0; }
    for (int f = 0; f < Nf; f++) par[f] = f;
    for (int f = 0; f < Nf; f++) {
        const int *F = bp->faces + 3 * f;
        s_point A = bp->points.p[F[0]], B = bp->points.p[F[1]], C = bp->points.p[F[2]];
        for (int k = 0; k < 3; k++) {
            int g = fadj[3*f + k];
            if (g <= f) continue;
            const int *Gv = bp->faces + 3 * g;
            int x = -1;
            for (int q = 0; q < 3; q++)
                if (Gv[q] != F[0] && Gv[q] != F[1] && Gv[q] != F[2]) x = Gv[q];
            if (x < 0) continue;
            s_point X = bp->points.p[x];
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
        if (r == f) {
            cls[f] = n;
            for (int q = 0; q < 3; q++) tri[3*n + q] = bp->points.p[bp->faces[3*f + q]];
            n++;
        } else cls[f] = cls[r];                /* r < f: already numbered */
    }
    free(par);
    *out_cls = cls; *out_tri = tri; *out_n = n;
    return 1;
}

/* Label of a convex-route candidate: bisector partners bis[0..nb) (the cell's own
 * seed is skipped) and domain classes cls[0..nc) (any order, duplicates ok; kept
 * sorted in L->cdt, ovf beyond 3). The key is set by cvx_label_key. */
static void cvx_label_set(s_vlabel *L, int s, const int *bis, int nb, const int *cls, int nc)
{
    *L = vlabel_make3((s_vkey){ -1, -1, -1, -1, -1, -1, -1 }, 0, -1, -1, -1);
    for (int k = 0; k < nb; k++) if (bis[k] != s) vlabel_add_bis(L, bis[k]);
    int D[8], nd = 0;
    for (int k = 0; k < nc; k++) {
        int c = cls[k], dup = 0;
        for (int q = 0; q < nd && !dup; q++) dup = (D[q] == c);
        if (dup) continue;
        if (nd == 8) { vlabel_add_ovf(L, 1); continue; }
        int q = nd++;
        while (q > 0 && D[q-1] > c) { D[q] = D[q-1]; q--; }
        D[q] = c;
    }
    if (nd > 3) vlabel_add_ovf(L, 1);
    for (int k = 0; k < 3; k++) L->cdt[k] = k < nd ? D[k] : -1;
}

/* Key from the incidence alone (cell independent): cluster E = {s} + partners,
 * D = classes. |E| >= 4 -> VV(smallest independent 4 of E); |D| >= 3 ->
 * DV(D[0..2]); |D| == 2, |E| >= 2 -> DE(D, E[0..1]); |D| == 1, |E| >= 3 ->
 * DF(D, E[0..2]). Anything else has real-plane rank < 3 (no vertex): key.tag
 * stays -1, returns 0. */
static int cvx_label_key(s_vlabel *L, int s, const s_points *seeds)
{
    int32_t E[SV_NBIS + 1]; int ne = 0;
    E[ne++] = s;
    for (int k = 0; k < SV_NBIS; k++) if (L->bis[k] >= 0) E[ne++] = L->bis[k];
    for (int i = 1; i < ne; i++) {
        int32_t x = E[i]; int j = i - 1;
        while (j >= 0 && E[j] > x) { E[j+1] = E[j]; j--; }
        E[j+1] = x;
    }
    int nd = (L->cdt[0] >= 0) + (L->cdt[1] >= 0) + (L->cdt[2] >= 0);
    const int32_t *D = L->cdt;
    if (ne >= 4) {
        int32_t k4[4] = { E[0], E[1], E[2], E[3] };
        if (ne > 4 && !inc_indep4(E, ne, seeds, k4)) { k4[0] = E[0]; k4[1] = E[1]; k4[2] = E[2]; k4[3] = E[3]; }
        L->key = vkey_VV(k4[0], k4[1], k4[2], k4[3]);
    } else if (nd >= 3) L->key = (s_vkey){ VK_DV, D[0], D[1], D[2], -1, -1, -1 };
    else if (nd == 2 && ne >= 2) L->key = (s_vkey){ VK_DE, D[0], D[1], E[0], E[1], -1, -1 };
    else if (nd == 1 && ne >= 3) L->key = (s_vkey){ VK_DF, D[0], E[0], E[1], E[2], -1, -1 };
    else { L->key.tag = -1; return 0; }
    return 1;
}

/* Emit a type-1/2 vertex to cell c: pool point + label + patch seeds for faces
 * fa/fb (fb may be -1). 1 OK, 0 allocation error. */
static int nface_emit(int c, s_point P, const s_vlabel *lb, int fa, int fb,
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

/* March bp edge A->B (shared by faces f1,f2) through the seeds' Voronoi
 * diagram. The restriction to the segment is a 1D Voronoi partition; each
 * crossing (the binding bisector at the current cell's interval high end) is a
 * vertex of BOTH incident cells' cell^bp and is emitted to each -- and to any
 * exactly-cocrossing tie partner, so degenerate multi-cell crossing points are
 * never lost. Same exact 1D-LP predicates as clip category (d). Returns 1 OK,
 * 0 allocation error, -1 walk anomaly (degenerate start/cycle; caller falls
 * back to the fan clip for the whole diagram). */
static int convex_edge_walk(const s_points *seeds, const double *seed_weights,
                            const struct ncvx_cell_adjacency *adj,
                            int N, s_point A, s_point B, int owner_a, int f1, int f2,
                            const int *cls, s_dynarray *precs, s_dynarray *frecs)
{
    int ec[2] = { cls[f1], cls[f2] };
    int m = owner_a;
    for (int steps = 0; steps <= N + 8; steps++) {
        int NB = adj->offset[m+1] - adj->offset[m];
        const int *nbr = NB ? adj->neighbor + adj->offset[m] : NULL;
        s_point sm = seeds->p[m];
        double wm = seed_weights ? seed_weights[m] : 0.0;
        int hi_k = -1;
        for (int k = 0; k < NB; k++) {
            s_point t = seeds->p[nbr[k]];
            double wt = seed_weights ? seed_weights[nbr[k]] : 0.0;
            int sA, sB;
            if (seed_weights) {
                sA = -power_lp2_feasible_T0_T1_S(A.x,A.y,A.z, sm.x,sm.y,sm.z, t.x,t.y,t.z, wm, wt);
                sB = -power_lp2_feasible_T0_T1_S(B.x,B.y,B.z, sm.x,sm.y,sm.z, t.x,t.y,t.z, wm, wt);
            } else {
                sA = -lp2_feasible_T0_T1_S(A.x,A.y,A.z, sm.x,sm.y,sm.z, t.x,t.y,t.z);
                sB = -lp2_feasible_T0_T1_S(B.x,B.y,B.z, sm.x,sm.y,sm.z, t.x,t.y,t.z);
            }
            if (sA <= 0 && sB <= 0) continue;            /* edge inside this bisector */
            if (sA >= 0 && sB >= 0) return -1;           /* m does not meet the edge interior */
            int slope = lp3_slope_TTS(A.x,A.y,A.z, B.x,B.y,B.z, sm.x,sm.y,sm.z, t.x,t.y,t.z);
            if (slope < 0) {                             /* leaving crossing (HI bound) */
                if (hi_k < 0 || lp_cmp_lambda(A,B,sm, t, seeds->p[nbr[hi_k]],
                        wm, wt, seed_weights ? seed_weights[nbr[hi_k]] : 0.0) < 0) hi_k = k;
            }
        }
        if (hi_k < 0) return 1;                          /* interval reaches B: done */
        s_point t = seeds->p[nbr[hi_k]];
        double wt_hi = seed_weights ? seed_weights[nbr[hi_k]] : 0.0;
        double gA = lp_bisval(A, sm, t, wm, wt_hi), gB = lp_bisval(B, sm, t, wm, wt_hi);
        double lam = gA / (gA - gB);
        s_point X = { .x = A.x + lam*(B.x-A.x), .y = A.y + lam*(B.y-A.y),
                      .z = A.z + lam*(B.z-A.z) };
        int T[32], nT = 0, tovf = 0;                     /* crossing cluster */
        T[nT++] = m; T[nT++] = nbr[hi_k];
        for (int k = 0; k < NB; k++) {                   /* exact co-crossing tie partners */
            if (k == hi_k) continue;
            s_point tk = seeds->p[nbr[k]];
            double wtk = seed_weights ? seed_weights[nbr[k]] : 0.0;
            int sA, sB;
            if (seed_weights) {
                sA = -power_lp2_feasible_T0_T1_S(A.x,A.y,A.z, sm.x,sm.y,sm.z, tk.x,tk.y,tk.z, wm, wtk);
                sB = -power_lp2_feasible_T0_T1_S(B.x,B.y,B.z, sm.x,sm.y,sm.z, tk.x,tk.y,tk.z, wm, wtk);
            } else {
                sA = -lp2_feasible_T0_T1_S(A.x,A.y,A.z, sm.x,sm.y,sm.z, tk.x,tk.y,tk.z);
                sB = -lp2_feasible_T0_T1_S(B.x,B.y,B.z, sm.x,sm.y,sm.z, tk.x,tk.y,tk.z);
            }
            if (!((sA > 0 && sB < 0) || (sA < 0 && sB > 0))) continue;
            if (lp3_slope_TTS(A.x,A.y,A.z, B.x,B.y,B.z, sm.x,sm.y,sm.z, tk.x,tk.y,tk.z) >= 0)
                continue;
            if (lp_cmp_lambda(A,B,sm, tk, t, wm, wtk, wt_hi) == 0) {
                if (nT < 32) T[nT++] = nbr[k]; else tovf = 1;
            }
        }
        for (int q = 0; q < nT; q++) {
            s_vlabel lb;
            cvx_label_set(&lb, T[q], T, nT, ec, 2);
            if (tovf) vlabel_add_ovf(&lb, 1);
            cvx_label_key(&lb, T[q], seeds);
            if (!nface_emit(T[q], X, &lb, f1, f2, precs, frecs)) return 0;
        }
        m = nbr[hi_k];
    }
    return -1;                                           /* cycle guard tripped */
}

/* Type 3: crossings of the cell's dual Voronoi edges with face fi's plane,
 * confined to the face triangle by the exact in-plane TRI constraints (Tier-A
 * lp_feasible_S_S_T*) and to the true Voronoi edge segment by its <=2 caps
 * (lp3_feasible_TSS_S). Every accepted crossing lies ON face fi, hence in bp:
 * no test against any other bp face is needed. Appends the float solves to
 * pts. Returns 1 OK, 0 allocation error. */
static int nface_face_crossings(const s_convh *ch, int fi, int seed_id,
                                const s_points *seeds, const double *seed_weights,
                                const int *ve, int n_edge, s_dynarray *pts,
                                const int *cls, const int *nbr, int NB, int degen_s,
                                s_dynarray *labs)
{
    s_point fc[3]; convh_get_face(ch, fi, fc);
    s_point Aq = fc[0], Qq = fc[1], Rq = fc[2];
    s_point s = seeds->p[seed_id];
    double s_w = seed_weights ? seed_weights[seed_id] : 0.0;
    s_point nf = cross_prod(subtract_points(Qq,Aq), subtract_points(Rq,Aq));
    double df = dot_prod(nf, Aq);
    for (int ei = 0; ei < n_edge; ei++) {
        int j1 = ve[4*ei+0], j2 = ve[4*ei+1];
        int cap[2] = { ve[4*ei+2], ve[4*ei+3] };
        s_point t1 = seeds->p[j1], t2 = seeds->p[j2];
        double wt1 = seed_weights ? seed_weights[j1] : 0.0;
        double wt2 = seed_weights ? seed_weights[j2] : 0.0;
        if (lp3_D_TSS(Aq.x,Aq.y,Aq.z, Qq.x,Qq.y,Qq.z, Rq.x,Rq.y,Rq.z,
                      s.x,s.y,s.z, t1.x,t1.y,t1.z, t2.x,t2.y,t2.z) == 0)
            continue;                                    /* Voronoi edge parallel to face */
        int keep = 1, onv[2] = { -1, -1 };
        for (int c2 = 0; c2 < 2 && keep; c2++) {         /* on the real edge segment */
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
            if (fe < 0) keep = 0;
            if (fe == 0) onv[c2] = cap[c2];              /* crossing at the Voronoi vertex */
        }
        if (!keep) continue;
        if (seed_weights) {
            if (power_lp2_feasible_S_S_T0(Aq.x,Aq.y,Aq.z, Qq.x,Qq.y,Qq.z, Rq.x,Rq.y,Rq.z,
                                          s.x,s.y,s.z, t1.x,t1.y,t1.z, t2.x,t2.y,t2.z,
                                          s_w,wt1,wt2) < 0) continue;
            if (power_lp2_feasible_S_S_T1(Aq.x,Aq.y,Aq.z, Qq.x,Qq.y,Qq.z, Rq.x,Rq.y,Rq.z,
                                          s.x,s.y,s.z, t1.x,t1.y,t1.z, t2.x,t2.y,t2.z,
                                          s_w,wt1,wt2) < 0) continue;
            if (power_lp2_feasible_S_S_T2(Aq.x,Aq.y,Aq.z, Qq.x,Qq.y,Qq.z, Rq.x,Rq.y,Rq.z,
                                          s.x,s.y,s.z, t1.x,t1.y,t1.z, t2.x,t2.y,t2.z,
                                          s_w,wt1,wt2) < 0) continue;
        } else {
            if (lp2_feasible_S_S_T0(Aq.x,Aq.y,Aq.z, Qq.x,Qq.y,Qq.z, Rq.x,Rq.y,Rq.z,
                                   s.x,s.y,s.z, t1.x,t1.y,t1.z, t2.x,t2.y,t2.z) < 0) continue;
            if (lp2_feasible_S_S_T1(Aq.x,Aq.y,Aq.z, Qq.x,Qq.y,Qq.z, Rq.x,Rq.y,Rq.z,
                                   s.x,s.y,s.z, t1.x,t1.y,t1.z, t2.x,t2.y,t2.z) < 0) continue;
            if (lp2_feasible_S_S_T2(Aq.x,Aq.y,Aq.z, Qq.x,Qq.y,Qq.z, Rq.x,Rq.y,Rq.z,
                                   s.x,s.y,s.z, t1.x,t1.y,t1.z, t2.x,t2.y,t2.z) < 0) continue;
        }
        s_point n1 = subtract_points(t1, s);
        double d1 = 0.5*(dot_prod(t1,t1) - dot_prod(s,s)) + 0.5*(s_w - wt1);
        s_point n2 = subtract_points(t2, s);
        double d2 = 0.5*(dot_prod(t2,t2) - dot_prod(s,s)) + 0.5*(s_w - wt2);
        double M[3][3] = {{n1.x,n1.y,n1.z},{n2.x,n2.y,n2.z},{nf.x,nf.y,nf.z}};
        double rhs[3] = { d1, d2, df }, x[3];
        if (solve_3x3_ppivot(M, rhs, x) == 3) {
            s_point Pt = { .x = x[0], .y = x[1], .z = x[2] };
            int32_t B[SV_NBIS]; int nb = 0, ndrop = 0;
            if (degen_s) nb = canonical_edge_cluster(seed_id, j1, j2, seeds, seed_weights,
                                                     nbr, NB, B, &ndrop);
            else { B[nb++] = j1; B[nb++] = j2; }
            int bi[SV_NBIS + 2];
            for (int q = 0; q < nb; q++) bi[q] = B[q];
            if (onv[0] >= 0) bi[nb++] = onv[0];
            if (onv[1] >= 0) bi[nb++] = onv[1];
            s_vlabel lb;
            cvx_label_set(&lb, seed_id, bi, nb, &cls[fi], 1);
            if (ndrop) vlabel_add_ovf(&lb, ndrop);
            cvx_label_key(&lb, seed_id, seeds);
            if (!dynarray_push(pts, &Pt) || !dynarray_push(labs, &lb)) return 0;
        }
    }
    return 1;
}

/* Per-diagram float geometry cache for the surface locators: outward-oriented
 * face normals fno[3f..] and plane offsets fgo[f] (X inside face f iff
 * dot(fno_f, X) <= fgo_f), plus the squared circumscribed (R2max, over hull
 * points) and inscribed (r2ins, min center-plane distance) radii around the
 * interior center. Pure prescreen data -- no exact decision consumes it. */
struct nface_geom {
    double *fno;    /* 3*Nf outward normals (unnormalized) */
    double *fgo;    /* Nf plane offsets */
    double  R2max, r2ins;
    s_point center;
};

static int nface_geom_build(const s_convh *ch, s_point center, struct nface_geom *g)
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

static void nface_geom_free(struct nface_geom *g) { free(g->fno); free(g->fgo); }

/* Type 4 straggler test: is the Voronoi vertex dual to {s,t1,t2,t3} inside bp?
 * Convexity: a point is inside bp iff it is inside the plane of the face where
 * the ray center->point exits (the last plane the ray crosses). The float
 * circumcentre cc only LOCATES candidate exit faces (all faces within a
 * relative band of the minimal crossing t, plus the minimal face's edge
 * neighbours); each candidate is then decided by the implicit exact
 * lp3_feasible_SSS_T -- an inside point is inside EVERY plane, so testing a
 * superset that contains the true exit face is exact in both directions.
 * Returns 1 inside (or on), 0 outside. */
static int nface_dual_in_bp(const s_convh *ch, const int *fadj,
                            const struct nface_geom *G, s_point center,
                            s_point cc, s_point s, s_point t1, s_point t2, s_point t3)
{
    s_point d = subtract_points(cc, center);
    /* Sphere prescreens: bp lies between its inscribed and circumscribed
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
        int r = lp3_feasible_SSS_T(s.x,s.y,s.z, t1.x,t1.y,t1.z, t2.x,t2.y,t2.z,
                                   t3.x,t3.y,t3.z, A.x,A.y,A.z, Q.x,Q.y,Q.z,
                                   R.x,R.y,R.z);
        if (sigma * r < 0) return 0;
    }
    return 1;
}

/* Seed patch faces where the line p + t*u (t in [t0,t1]) crosses the bp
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
static void nface_seed_line(const s_convh *ch, const struct nface_geom *G,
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
    if (lo > hi) return;                                     /* misses bp in range */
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

/* Fan-clip fallback: pool the boundary vertices of cell i via the fan-tet
 * flood (locate the seed's fan tet, BFS through overlapping tets) with an
 * exhaustive Nf scan as safety net. Complete for any cell; used when the
 * N-face path has no surface evidence for the cell, its hull fails, or the
 * edge-walk hit a degeneracy. Returns 1 OK, 0 error. */
static int fan_clip_pool(const s_convh *bp, const s_points *real_seeds,
                         const double *seed_weights,
                         const struct ncvx_cell_adjacency *adj, int i,
                         const int *vv, int n_vtx, const int *ve, int n_edge,
                         const int *nbr, int NB, s_point center,
                         const int *fadj, int *face_stamp, int *fstamp,
                         s_dynarray *fqueue, int *resolved, s_dynarray *pts)
{
    int Nf = bp->Nf;
    s_point s = real_seeds->p[i];
    double s_w = seed_weights ? seed_weights[i] : 0.0;
    if (n_vtx > 0) memset(resolved, 0, sizeof(int) * (size_t)n_vtx);
    pts->N = 0;
    int start = fan_tet_of_point(bp, center, s);
    if (start >= 0) {
        (*fstamp)++;
        fqueue->N = 0;
        face_stamp[start] = *fstamp;
        if (!dynarray_push(fqueue, &start)) return 0;
        for (unsigned qh = 0; qh < fqueue->N; qh++) {
            int fi; dynarray_get_value(fqueue, qh, &fi);
            s_point fc[3]; convh_get_face(bp, fi, fc);
            s_point tet[4] = { center, fc[0], fc[1], fc[2] };
            if (!lp3_vcell_maybe_hits_tet(tet, s, real_seeds, seed_weights, s_w, nbr, NB)) continue;  /* frontier */
            if (!clip_cell_tet_accumulate(i, real_seeds, seed_weights, adj, vv, n_vtx, ve, n_edge,
                                          tet, resolved, fi + 1, pts))
                return 0;
            for (int k = 0; k < 3; k++) {
                int g = fadj[3*fi + k];
                if (g >= 0 && face_stamp[g] != *fstamp) {
                    face_stamp[g] = *fstamp;
                    if (!dynarray_push(fqueue, &g)) return 0;
                }
            }
        }
    }
    /* Safety net: location failed or the flood seed missed the overlap set. */
    if (pts->N == 0) {
        if (n_vtx > 0) memset(resolved, 0, sizeof(int) * (size_t)n_vtx);
        for (int fi = 0; fi < Nf; fi++) {
            s_point fc[3]; convh_get_face(bp, fi, fc);
            s_point tet[4] = { center, fc[0], fc[1], fc[2] };
            if (!lp3_vcell_maybe_hits_tet(tet, s, real_seeds, seed_weights, s_w, nbr, NB)) continue;
            if (!clip_cell_tet_accumulate(i, real_seeds, seed_weights, adj, vv, n_vtx, ve, n_edge,
                                          tet, resolved, fi + 1, pts))
                return 0;
        }
    }
    return 1;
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
        for (int k = pc->foff[f+1] - pc->foff[f] - 2; k > 0; k--) nbr[t++] = pc->fplane[f] >= 0 ? pc->fplane[f] : -1;
    vc->surface[0] = (s_vcell_surface){ .mesh = m, .nbr = nbr };
    vc->N_surface = 1;
    return 1;
}

/* Fill vcells[0..N-1] for the convex bp. Per cell: classify
 * INTERIOR (bounded, every dual circumcentre within the seed's exact clearance
 * to the bp planes) vs BOUNDARY. Interior cells hull their circumcentres
 * directly. Boundary cells take the N-face clip: pool the surface-built
 * type-1/2 vertices (global owner descent + edge-walk), the type-3 face
 * crossings over the cell's hit-face patch (flooded from its type-1/2
 * evidence), and the inside-bp duals -- then hull once. Cells without surface
 * evidence (footprint interior to a single face), cells whose N-face hull
 * fails, and all cells after an edge-walk anomaly fall back to the fan clip
 * (fan_clip_pool). Returns 1 on
 * success, 0 on failure. */
static int clip_convex_hull(const s_convh *bp, s_point center, const s_points *real_seeds,
                            s_scplx *seed_dt, const struct ncvx_cell_adjacency *adj,
                            s_vcell *vcells)
{
    int N = real_seeds->N;
    int Nf = bp->Nf;
    int rc = 0;
    const double *seed_weights = seed_dt->weights;   /* NULL = unweighted */

    /* Hull seeds (unbounded Voronoi cells): a seed sharing a DT tet with any far
     * auxiliary point (id >= N). Their cells are bounded only by bp -> boundary. */
    char *hull_seed = calloc((size_t)(N > 0 ? N : 1), 1);
    /* per-cell resolved-vtx memo (fan category a); sized to the max dual count */
    int max_nvtx = 0;
    for (int i = 0; i < N; i++) {
        int nv = adj->vtx_off[i+1] - adj->vtx_off[i];
        if (nv > max_nvtx) max_nvtx = nv;
    }
    int *resolved = calloc((size_t)(max_nvtx > 0 ? max_nvtx : 1), sizeof(int));
    s_dynarray ccbuf = dynarray_initialize(sizeof(s_point), 64);   /* interior dual cache */
    s_dynarray pts   = dynarray_initialize(sizeof(s_point), 64);   /* boundary vertex pool */
    s_dynarray labs  = dynarray_initialize(sizeof(s_vlabel), 64);  /* labels aligned with pts / ccbuf */
    s_dynarray cpts  = dynarray_initialize(sizeof(s_point), 64);   /* lattice input (labelled vertices) */
    s_dynarray clabs = dynarray_initialize(sizeof(s_vlabel), 64);
    int *cls = NULL, ncls = 0; s_point *cls_tri = NULL; uint8_t *degen = NULL;
    long st_ok = 0, st_fail[8] = {0}, st_nolab = 0;
    /* bp combinatorics + N-face record streams */
    int *fadj = NULL, *bp_edges = NULL, *vf_off = NULL, *vf_lst = NULL;
    int  n_bp_edges = 0;
    int *owner = NULL; char *tie = NULL;
    int *p_off = NULL, *p_idx = NULL, *f_off = NULL, *f_idx = NULL;
    int *face_stamp = calloc((size_t)(Nf > 0 ? Nf : 1), sizeof(int));   /* per-face visit stamp */
    int  fstamp = 0;
    s_dynarray fqueue = dynarray_initialize(sizeof(int), 64);
    s_dynarray precs  = dynarray_initialize(sizeof(struct cvx_prec), 128);
    s_dynarray frecs  = dynarray_initialize(sizeof(struct cvx_frec), 128);
    struct nface_geom geom = {0};
    if (!hull_seed || !resolved || !ccbuf.items || !pts.items || !face_stamp ||
        !fqueue.items || !precs.items || !frecs.items ||
        !build_face_adjacency(bp, &fadj, &bp_edges, &n_bp_edges) ||
        !build_vertex_faces(bp, &vf_off, &vf_lst) ||
        !nface_geom_build(bp, center, &geom) ||
        !labs.items || !cpts.items || !clabs.items ||
        !cvx_plane_classes(bp, fadj, &cls, &cls_tri, &ncls) ||
        !(degen = seed_degenerate_flags(seed_dt, real_seeds, seed_weights, N)))
        goto err;
    s_pc_geom Gint = { NULL, {0}, real_seeds, { -1, -1, -1, -1 }, NULL, {0} };
    s_pc_geom Gbnd = { NULL, {0}, real_seeds, { -1, -1, -1, -1 }, cls_tri, center };

    for (s_ncell *t = seed_dt->head; t; t = t->next) {
        int has_aux = 0;
        for (int k = 0; k < 4; k++) if (t->vertex_id[k] >= N) { has_aux = 1; break; }
        if (!has_aux) continue;
        for (int k = 0; k < 4; k++) { int v = t->vertex_id[k]; if (v >= 0 && v < N) hull_seed[v] = 1; }
    }

    /* ---- N-face global passes: bp-vertex owners (type 1) + edge-walk (type 2).
     * force_fan drops the whole diagram to the fan path on any walk anomaly. */
    int force_fan = 0;
    if (!force_fan) {
        if (!compute_vertex_owners(&bp->points, real_seeds, seed_dt, adj, N,
                                   &owner, &tie))
            goto err;
        int nv = bp->points.N;
        for (int v = 0; v < nv && !force_fan; v++) {
            int m = owner[v];
            if (m < 0 || m >= N) continue;
            s_point V = bp->points.p[v];
            /* pool V + seed every incident face; a hull point unused by any face
             * (interior of the point cloud) has no faces and only pools -- its
             * point lies inside bp, harmless for the hull. Cells: m + exact ties. */
            int T[32], nT = 0, vc[64], nvc = 0, tovf = 0;
            T[nT++] = m;
            for (int q = vf_off[v]; q < vf_off[v+1]; q++) if (nvc < 64) vc[nvc++] = cls[vf_lst[q]]; else tovf = 1;
            if (tie[v]) {                       /* every exactly-tied cell too */
                s_point sm = real_seeds->p[m];
                double wm = seed_weights ? seed_weights[m] : 0.0;
                for (int k = adj->offset[m]; k < adj->offset[m+1]; k++) {
                    int j = adj->neighbor[k];
                    if (j < 0 || j >= N) continue;
                    s_point sj = real_seeds->p[j];
                    int fe = seed_weights
                        ? power_lp2_feasible_T0_T1_S(V.x,V.y,V.z, sm.x,sm.y,sm.z,
                                                     sj.x,sj.y,sj.z, wm, seed_weights[j])
                        : lp2_feasible_T0_T1_S(V.x,V.y,V.z, sm.x,sm.y,sm.z, sj.x,sj.y,sj.z);
                    if (fe != 0) continue;
                    if (nT < 32) T[nT++] = j; else tovf = 1;
                }
            }
            for (int qt = 0; qt < nT; qt++) {
                struct cvx_prec pr; pr.cell = T[qt]; pr.p = V;
                cvx_label_set(&pr.lb, T[qt], T, nT, vc, nvc);
                if (tovf) vlabel_add_ovf(&pr.lb, 1);
                cvx_label_key(&pr.lb, T[qt], real_seeds);
                if (!dynarray_push(&precs, &pr)) goto err;
                for (int q = vf_off[v]; q < vf_off[v+1]; q++) {
                    struct cvx_frec fr = { T[qt], vf_lst[q] };
                    if (!dynarray_push(&frecs, &fr)) goto err;
                }
            }
        }
        for (int e = 0; e < n_bp_edges && !force_fan; e++) {
            int va = bp_edges[4*e+0], vb = bp_edges[4*e+1];
            int ef1 = bp_edges[4*e+2], ef2 = bp_edges[4*e+3];
            int r = convex_edge_walk(real_seeds, seed_weights, adj, N,
                                     bp->points.p[va], bp->points.p[vb],
                                     owner[va], ef1, ef2, cls, &precs, &frecs);
            if (r == 0) goto err;
            if (r == -1) {
                fprintf(stderr, "clip_convex_hull: edge-walk anomaly on bp edge %d "
                        "(degenerate tie); using fan clip for this diagram\n", e);
                force_fan = 1;
            }
        }
        if (!force_fan) {
            if (!csr_bucket_recs(N, precs.items, (int)precs.N,
                                 sizeof(struct cvx_prec), &p_off, &p_idx) ||
                !csr_bucket_recs(N, frecs.items, (int)frecs.N,
                                 sizeof(struct cvx_frec), &f_off, &f_idx))
                goto err;
        }
    }

    for (int i = 0; i < N; i++) {
        int n_vtx  = adj->vtx_off[i+1]  - adj->vtx_off[i];
        int n_edge = adj->edge_off[i+1] - adj->edge_off[i];
        const int *vv = n_vtx  ? adj->vtx  + 3 * adj->vtx_off[i]  : NULL;
        const int *ve = n_edge ? adj->edge + 4 * adj->edge_off[i] : NULL;
        int NB = adj->offset[i+1] - adj->offset[i];
        const int *nbr = NB ? adj->neighbor + adj->offset[i] : NULL;
        s_point s = real_seeds->p[i];
        double s_w = seed_weights ? seed_weights[i] : 0.0;

        /* ---- classify + (if interior) collect duals for a direct hull ----
         * A bounded (non-hull) cell is INTERIOR iff its whole convex Voronoi
         * cell lies inside bp. Cheap sufficient test: every dual circumradius
         * (seed->dual distance) is below the seed's clearance to the nearest
         * bp face plane -- then every vertex is inside every half-space, so the
         * cell is inside bp. The clearance is a lower bound on the true boundary
         * distance (exact for a convex polytope's supporting planes), so it
         * never misclassifies a boundary cell as interior; a cleared cell that
         * is actually interior only takes the (correct) clip path -- safe.
         * clear2 is also the boundary branch's dual prescreen, so it is
         * computed for every cell. */
        double clear2 = 1e300;   /* squared clearance to nearest bp face plane */
        for (int fi = 0; fi < Nf; fi++) {
            s_point nrm = bp->fnormals[fi];
            s_point fp  = bp->points.p[bp->faces[3*fi]];
            double g = dot_prod(nrm, subtract_points(fp, s));
            double n2 = norm_squared(nrm);
            if (n2 <= 0) continue;
            double d2 = (g > 0) ? (g * g / n2) : 0.0;
            if (d2 < clear2) clear2 = d2;
        }
        int boundary = hull_seed[i];
        ccbuf.N = 0; labs.N = 0;
        if (!boundary) {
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
                if (!circumcentre_tetrahedron_w(tetc, tetc_w_ptr, &cc)) { boundary = 1; break; }
                if (norm_squared(subtract_points(cc, s)) >= clear2) { boundary = 1; break; }
                s_vlabel lb;
                cvx_label_set(&lb, i, (int[]){ j1, j2, j3 }, 3, NULL, 0);
                if (degen[i]) vv_cluster_add(&lb, i, j1, j2, j3, real_seeds, seed_weights, nbr, NB);
                cvx_label_key(&lb, i, real_seeds);
                if (!dynarray_push(&ccbuf, &cc) || !dynarray_push(&labs, &lb)) goto err;
            }
        }

        s_convh hull; double hv;
        if (!boundary) {                                 /* INTERIOR: lattice of the duals */
            s_pcomb pc;
            Gint.s = s;
            int st = pcomb_build((const s_point *)ccbuf.items, (const s_vlabel *)labs.items,
                                 (int)ccbuf.N, &Gint, &pc);
            if (st == PC_OK) {
                int ok = cvx_store_lattice(&vcells[i], i, &pc, (const s_point *)ccbuf.items);
                pcomb_free(&pc);
                if (!ok) goto err;
                st_ok++;
                continue;
            }
            pcomb_free(&pc);
            if (st == PC_NOMEM) goto err;
            st_fail[st]++;
        }
        if (!boundary) {                                 /* INTERIOR fallback: hull the cached duals */
            s_points P = { (int)ccbuf.N, (s_point *)ccbuf.items };
            int r = convhull_from_points(&P, &hull);
            if (r == -1) goto err;
            if (r == 1) hv = volume_convhull(&hull);
            else boundary = 1;                           /* degenerate -> fall through to clip */
        }

        if (boundary) {                                  /* BOUNDARY: pool + hull once */
            /* N-face path: pool types 1-4 and hull once. Patch seeds come from
             * BOTH the cell's surface records (owned bp vertices / bp-edge
             * crossings) and the faces where its Voronoi edges cross the bp
             * surface -- the footprint of a big cell can have SEVERAL
             * disconnected components (e.g. poking through opposite faces of a
             * thin domain), and every component's polygon corners lie on
             * Voronoi-edge crossings, so the edge seeds reach components the
             * evidence faces cannot. */
            int pooled = 0;
            if (!force_fan) {
                pts.N = 0; labs.N = 0;
                /* type 4: duals inside bp (clearance prescreen; exact ray-exit
                 * test only for the borderline band) */
                for (int vi = 0; vi < n_vtx; vi++) {
                    int j1 = vv[3*vi], j2 = vv[3*vi+1], j3 = vv[3*vi+2];
                    s_point tetc[4] = { s, real_seeds->p[j1],
                                        real_seeds->p[j2],
                                        real_seeds->p[j3] };
                    s_point cc;
                    double tetc_w[4]; const double *tetc_w_ptr = NULL;
                    if (seed_weights) {
                        tetc_w[0] = s_w; tetc_w[1] = seed_weights[j1];
                        tetc_w[2] = seed_weights[j2]; tetc_w[3] = seed_weights[j3];
                        tetc_w_ptr = tetc_w;
                    }
                    if (!circumcentre_tetrahedron_w(tetc, tetc_w_ptr, &cc)) continue;
                    double r2 = norm_squared(subtract_points(cc, s));
                    int border = r2 >= clear2 * (1.0 - 1e-9);
                    if (border && !nface_dual_in_bp(bp, fadj, &geom, center, cc, s,
                                                    tetc[1], tetc[2], tetc[3]))
                        continue;
                    int dc[8], ndc = 0;                  /* domain classes exactly through cc */
                    if (border) for (int c = 0; c < ncls; c++) {
                        const s_point *Tc = cls_tri + 3 * c;
                        s_point nn = cross_prod(subtract_points(Tc[1], Tc[0]), subtract_points(Tc[2], Tc[0]));
                        double g = dot_prod(nn, subtract_points(cc, Tc[0]));
                        double sc = sqrt(norm_squared(nn)) * (sqrt(norm_squared(subtract_points(cc, Tc[0]))) + 1e-300);
                        if (fabs(g) > 1e-8 * sc) continue;
                        if (lp3_feasible_SSS_T(s.x,s.y,s.z, tetc[1].x,tetc[1].y,tetc[1].z,
                                               tetc[2].x,tetc[2].y,tetc[2].z, tetc[3].x,tetc[3].y,tetc[3].z,
                                               Tc[0].x,Tc[0].y,Tc[0].z, Tc[1].x,Tc[1].y,Tc[1].z,
                                               Tc[2].x,Tc[2].y,Tc[2].z) == 0 && ndc < 8)
                            dc[ndc++] = c;
                    }
                    s_vlabel lb;
                    cvx_label_set(&lb, i, (int[]){ j1, j2, j3 }, 3, dc, ndc);
                    if (degen[i]) vv_cluster_add(&lb, i, j1, j2, j3, real_seeds, seed_weights, nbr, NB);
                    cvx_label_key(&lb, i, real_seeds);
                    if (!dynarray_push(&pts, &cc) || !dynarray_push(&labs, &lb)) goto err;
                }
                /* types 1+2: bucketed surface records */
                for (int q = p_off[i]; q < p_off[i+1]; q++) {
                    const struct cvx_prec *pr =
                        (const struct cvx_prec *)precs.items + p_idx[q];
                    if (!dynarray_push(&pts, &pr->p) || !dynarray_push(&labs, &pr->lb)) goto err;
                }
                /* patch seeds: evidence faces + Voronoi-edge ^ surface faces */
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
                            continue;                        /* whole edge inside bp */
                        nface_seed_line(bp, &geom, cc1,
                                        subtract_points(cc2, cc1), 0.0, 1.0,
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
                        s_point u = cross_prod(subtract_points(t1, s),
                                               subtract_points(t2, s));
                        if (dot_prod(u, subtract_points(real_seeds->p[a], s)) > 0)
                            u = (s_point){ .x = -u.x, .y = -u.y, .z = -u.z };
                        nface_seed_line(bp, &geom, cc1, u, 0.0, 1e30,
                                        fstamp, face_stamp, &fqueue, &seed_ok);
                    } else {                                 /* full line (tiny N) */
                        s_point u = cross_prod(subtract_points(t1, s),
                                               subtract_points(t2, s));
                        s_point n1 = subtract_points(t1, s), n2 = subtract_points(t2, s);
                        double M[3][3] = {{n1.x,n1.y,n1.z},{n2.x,n2.y,n2.z},{u.x,u.y,u.z}};
                        double rhs[3] = { 0.5*(dot_prod(t1,t1) - dot_prod(s,s)) + 0.5*(s_w - wt1),
                                          0.5*(dot_prod(t2,t2) - dot_prod(s,s)) + 0.5*(s_w - wt2),
                                          dot_prod(u, s) }, x[3];
                        if (solve_3x3_ppivot(M, rhs, x) != 3) continue;
                        s_point p0 = { .x = x[0], .y = x[1], .z = x[2] };
                        nface_seed_line(bp, &geom, p0, u, -1e30, 1e30,
                                        fstamp, face_stamp, &fqueue, &seed_ok);
                    }
                }
                if (!seed_ok) goto err;
                unsigned n_seed_faces = fqueue.N;   /* seeds expand unconditionally */
                /* type 3: flood the hit-face patch from all seeds. Seed faces
                 * expand to their neighbours even when the filter rejects them
                 * (a float-located seed can land one face off the footprint);
                 * flooded faces expand only when they may truly hit the cell. */
                for (unsigned qh = 0; qh < fqueue.N; qh++) {
                    int fi; dynarray_get_value(&fqueue, qh, &fi);
                    s_point fc[3]; convh_get_face(bp, fi, fc);
                    int may = lp3_vcell_maybe_hits_tri(fc, s, real_seeds, seed_weights, s_w, nbr, NB);
                    if (may && !nface_face_crossings(bp, fi, i, real_seeds, seed_weights,
                                                     ve, n_edge, &pts, cls, nbr, NB, degen[i],
                                                     &labs)) goto err;
                    if (!may && qh >= n_seed_faces) continue;
                    for (int k = 0; k < 3; k++) {
                        int g = fadj[3*fi + k];
                        if (g >= 0 && face_stamp[g] != fstamp) {
                            face_stamp[g] = fstamp;
                            if (!dynarray_push(&fqueue, &g)) goto err;
                        }
                    }
                }
                pooled = (pts.N >= 4);
            }
            if (pooled) {                                /* exact lattice of the labelled pool */
                cpts.N = clabs.N = 0;
                const s_vlabel *L = (const s_vlabel *)labs.items;
                for (unsigned q = 0; q < pts.N; q++)
                    if (L[q].key.tag >= 0 &&
                        (!dynarray_push(&cpts, (const s_point *)pts.items + q) ||
                         !dynarray_push(&clabs, &L[q]))) goto err;
                s_pcomb pc;
                Gbnd.s = s;
                int st = pcomb_build((const s_point *)cpts.items, (const s_vlabel *)clabs.items,
                                     (int)cpts.N, &Gbnd, &pc);
                if (st == PC_OK) {
                    int ok = cvx_store_lattice(&vcells[i], i, &pc, (const s_point *)cpts.items);
                    pcomb_free(&pc);
                    if (!ok) goto err;
                    st_ok++;
                    continue;
                }
                if (getenv("VOR3D_CVX_STATS") && st_fail[st] < 3)
                    fprintf(stderr, "cvx lattice cell %d: status %d (%s), %d labelled of %d\n",
                            i, st, pc.why ? pc.why : "?", (int)cpts.N, (int)pts.N);
                pcomb_free(&pc);
                if (st == PC_NOMEM) goto err;
                st_fail[st]++;
            } else st_nolab++;
            int r = 0;
            if (pooled) {
                s_points P = { (int)pts.N, (s_point *)pts.items };
                r = convhull_from_points(&P, &hull);
                if (r == -1) goto err;
            }
            if (r != 1) {          /* no evidence, or degenerate N-face pool: fan */
                if (!fan_clip_pool(bp, real_seeds, seed_weights, adj, i, vv, n_vtx, ve, n_edge,
                                   nbr, NB, center, fadj, face_stamp, &fstamp,
                                   &fqueue, resolved, &pts)) goto err;
                if (pts.N == 0) {
                    /* Weighted-only edge case: seed i is not power-redundant (it
                     * appears in the regular triangulation, so its cell is
                     * non-empty SOMEWHERE in unbounded space) but a much more
                     * heavily-weighted neighbour can still dominate it at every
                     * point of the (finite) domain -- including its own site.
                     * fan_clip_pool's exhaustive safety net tried every bp face
                     * and found no candidate tet at all, which is conclusive:
                     * the fan tets partition bp with no gaps, so a genuinely
                     * non-empty domain-cell would have to overlap at least one
                     * of them. This is a legitimate zero-volume cell, not a
                     * failure (see ch_intersect's own convhull_NAN/rc=0
                     * "empty intersection" convention). */
                    hull = convhull_NAN;
                    hv = 0.0;
                } else {
                    s_points P = { (int)pts.N, (s_point *)pts.items };
                    r = convhull_from_points(&P, &hull);
                    if (r != 1) {
                        fprintf(stderr, "clip_convex_hull: boundary cell %d failed to hull "
                                "(%d pooled vertices, rc=%d)\n", i, (int)pts.N, r);
                        goto err;
                    }
                    hv = volume_convhull(&hull);
                }
            } else {
                hv = volume_convhull(&hull);
            }
        }

        vcells[i] = (s_vcell){0};
        vcells[i].seed_id  = i;
        if (!convhull_is_valid(&hull)) continue;   /* empty cell: N_pieces 0, volume 0 */
        vcells[i].pieces   = malloc(sizeof(s_convh));
        if (!vcells[i].pieces) { free_convhull(&hull); goto err; }
        vcells[i].pieces[0] = hull;
        vcells[i].N_pieces  = 1;
        vcells[i].volume    = hv;
    }

    rc = 1;
    if (getenv("VOR3D_CVX_STATS"))
        fprintf(stderr, "cvx lattice: %d classes, ok %ld, flat %ld incomplete %ld keymismatch %ld bad %ld, "
                "fan/no-evidence %ld\n", ncls, st_ok, st_fail[PC_FLAT], st_fail[PC_INCOMPLETE],
                st_fail[PC_KEYMISMATCH], st_fail[PC_BAD], st_nolab);
err:
    nface_geom_free(&geom);
    free(cls); free(cls_tri); free(degen);
    dynarray_free(&labs); dynarray_free(&cpts); dynarray_free(&clabs);
    free(hull_seed); free(resolved); free(fadj); free(face_stamp);
    free(bp_edges); free(vf_off); free(vf_lst);
    free(owner); free(tie);
    free(p_off); free(p_idx); free(f_off); free(f_idx);
    dynarray_free(&ccbuf); dynarray_free(&pts); dynarray_free(&fqueue);
    dynarray_free(&precs); dynarray_free(&frecs);
    return rc;
}

/* A face f of interior tet nc is on the domain boundary iff it faces outside the
 * domain: either no tet lies across it (interior-only CDT) or the tet across it
 * is an exterior pocket (flagged CDT). Makes the clip accept either CDT form. */
static inline int face_is_domain_boundary(const s_ncell *nc, int f)
{
    return !nc->opposite[f] || !nc->opposite[f]->interior;
}

/* ====================== Orphan-merge post-pass ============================
 * See MERGING_ORPHANS.md. A non-convex domain can leave a Voronoi cell as
 * several disconnected pieces (an "orphan" across a concavity). This pass
 * reassigns every orphan to a neighbouring seed so that each seed owns exactly
 * one spatially-connected region, re-extracted as a single closed trimesh with
 * volume conserved. It reads the per-cell piece accumulators `pcs`, surface
 * accumulators `surf`, and the triangle-range map `piece_tri_off` built during
 * the clip, and OVERWRITES vcells[] with the merged pieces/volume/surface.
 * On success the convex-hull pieces in pcs[] are MOVED into vcells (the caller
 * frees the emptied pcs[] buffers with dynarray_free). On failure vcells is
 * left zeroed and the pieces stay owned by pcs[] (caller frees them). */

static int  mo_find(int *p, int x) { while (p[x] != x) { p[x] = p[p[x]]; x = p[x]; } return x; }
static void mo_union(int *p, int a, int b)
{
    a = mo_find(p, a); b = mo_find(p, b);
    if (a != b) { if (a < b) p[b] = a; else p[a] = b; }
}

typedef struct { int cell; int comp; int is_seed; double volume; } s_mo_node;
typedef struct { int u, v; double w; } s_mo_edge;
typedef struct { double w; int owner; int o; int r; } s_mo_heap;

/* (plane, slot) record: per-cell PK_FACE adjacency grouping (Step 3). */
typedef struct { s_pkey plane; int piece; } s_mo_fr;   /* piece = slot index */
/* Per-cell piece slot (see clip_domain Step 1): surface range start + hull index. */
typedef struct { int off; int hull; double vol; } s_mo_slot;
static int mo_fr_cmp(const void *A, const void *B)
{
    const s_mo_fr *a = (const s_mo_fr *)A, *b = (const s_mo_fr *)B;
    int c = memcmp(&a->plane, &b->plane, sizeof(s_pkey));
    return c ? c : (a->piece - b->piece);
}

/* Directed bisector boundary-edge record (Step 4). A shared interface between
 * two components is a canceling pair: the same undirected edge {lo,hi} on the
 * same bisector plane, emitted with OPPOSITE orientation by two different cells.
 * Matching at edge level (not just plane level) is location-specific, so two
 * disjoint patches of one bisector plane -- which occur in a non-convex domain --
 * are never cross-linked (which would merge geodesically-far regions). */
typedef struct { s_pkey plane; s_vkey lo, hi; int node, sign; double len; } s_mo_er;
static int mo_er_cmp(const void *A, const void *B)
{
    const s_mo_er *a = (const s_mo_er *)A, *b = (const s_mo_er *)B;
    int c = memcmp(&a->plane, &b->plane, sizeof(s_pkey));
    if (c) return c;
    c = memcmp(&a->lo, &b->lo, sizeof(s_vkey));
    if (c) return c;
    return memcmp(&a->hi, &b->hi, sizeof(s_vkey));
}
/* Dedup key for the final undirected node-node edges. */
static int mo_edge_cmp(const void *A, const void *B)
{
    const s_mo_edge *a = (const s_mo_edge *)A, *b = (const s_mo_edge *)B;
    if (a->u != b->u) return a->u - b->u;
    return a->v - b->v;
}

/* Max priority by (w desc, owner seed asc, orphan node asc): a<b means a is
 * LOWER priority (pops later). Deterministic tie-break for reproducibility. */
static int mo_heap_lower(s_mo_heap a, s_mo_heap b)
{
    if (a.w != b.w)         return a.w < b.w;
    if (a.owner != b.owner) return a.owner > b.owner;
    return a.o > b.o;
}
static void mo_heap_push(s_mo_heap *h, int *n, s_mo_heap e)
{
    int i = (*n)++;
    h[i] = e;
    while (i > 0) {
        int par = (i - 1) / 2;
        if (mo_heap_lower(h[par], h[i])) { s_mo_heap t = h[par]; h[par] = h[i]; h[i] = t; i = par; }
        else break;
    }
}
static s_mo_heap mo_heap_pop(s_mo_heap *h, int *n)
{
    s_mo_heap top = h[0];
    h[0] = h[--(*n)];
    int i = 0;
    for (;;) {
        int l = 2*i+1, r = 2*i+2, b = i;
        if (l < *n && mo_heap_lower(h[b], h[l])) b = l;
        if (r < *n && mo_heap_lower(h[b], h[r])) b = r;
        if (b == i) break;
        s_mo_heap t = h[b]; h[b] = h[i]; h[i] = t; i = b;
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
typedef struct { int32_t cell; s_pkey plane; } s_mo_cpkey;               /* all int32 */
static size_t mo_cp_hash(const void *k)
{
    const unsigned char *p = (const unsigned char *)k;
    size_t h = 1469598103934665603ULL;
    for (size_t i = 0; i < sizeof(s_mo_cpkey); i++) { h ^= p[i]; h *= 1099511628211ULL; }
    return h;
}
static bool mo_cp_equals(const void *a, const void *b) { return memcmp(a, b, sizeof(s_mo_cpkey)) == 0; }
typedef struct { int32_t cell; s_pkey plane; s_vkey v[3]; } s_mo_twkey;   /* all int32 */
static size_t mo_tw_hash(const void *k)
{
    const unsigned char *p = (const unsigned char *)k;
    size_t h = 1469598103934665603ULL;
    for (size_t i = 0; i < sizeof(s_mo_twkey); i++) { h ^= p[i]; h *= 1099511628211ULL; }
    return h;
}
static bool mo_tw_equals(const void *a, const void *b) { return memcmp(a, b, sizeof(s_mo_twkey)) == 0; }
static s_mo_twkey mo_tw_key(int cell, const s_surf_tri *tr)
{
    s_mo_twkey k;
    memset(&k, 0, sizeof k);
    k.cell = cell; k.plane = tr->plane;
    s_vkey v[3] = { tr->v[0].key, tr->v[1].key, tr->v[2].key };
    for (int a = 0; a < 2; a++)
        for (int b = 0; b < 2 - a; b++)
            if (sv_vkey_cmp(v[b], v[b+1]) > 0) { s_vkey t = v[b]; v[b] = v[b+1]; v[b+1] = t; }
    k.v[0] = v[0]; k.v[1] = v[1]; k.v[2] = v[2];
    return k;
}

static int merge_orphans_pass(const s_points *real_seeds,
                              int N, s_dynarray *surf, s_dynarray *pcs,
                              s_dynarray *piece_tri_off, s_vcell *vcells)
{
    int rc = 0;

    for (int i = 0; i < N; i++) { vcells[i] = (s_vcell){0}; vcells[i].seed_id = i; }

    /* ---- Step 3: per-cell piece-components (union-find over PK_FACE walls) ---- */
    s_mo_node *nodes      = NULL;                               /* freed once, in cleanup     */
    int      **piece_comp = calloc((size_t)N, sizeof(int *));   /* [i][p] -> local comp id  */
    int       *ncomp      = calloc((size_t)N, sizeof(int));     /* components per cell        */
    int       *seed_comp  = calloc((size_t)N, sizeof(int));     /* the seed-owning component  */
    int       *node_off   = calloc((size_t)N + 1, sizeof(int)); /* prefix sum of nodes        */
    if (!piece_comp || !ncomp || !seed_comp || !node_off) goto cleanup;

    for (int i = 0; i < N; i++) {
        int np = (int)piece_tri_off[i].N - 1;                  /* slots */
        if (np <= 0) { ncomp[i] = 0; seed_comp[i] = -1; continue; }
        const s_convh *pieces = (const s_convh *)pcs[i].items;
        const s_mo_slot *sl = (const s_mo_slot *)piece_tri_off[i].items;   /* np+1 */
        int *par = malloc((size_t)np * sizeof(int));
        piece_comp[i] = malloc((size_t)np * sizeof(int));
        if (!par || !piece_comp[i]) { free(par); goto cleanup; }
        for (int p = 0; p < np; p++) par[p] = p;

        /* Gather (PK_FACE plane, piece) records, sort, union pieces sharing a plane. */
        size_t nt = surf[i].N;
        s_mo_fr *fr = malloc((nt ? nt : 1) * sizeof(s_mo_fr));
        if (!fr) { free(par); goto cleanup; }
        int nfr = 0, p = 0;
        for (size_t t = 0; t < nt; t++) {
            while (p + 1 < np && (int)t >= sl[p + 1].off) p++;   /* slot owning triangle t */
            const s_surf_tri *tr = (const s_surf_tri *)dynarray_get_ptr_c(&surf[i], t);
            if (tr->plane.tag == PK_FACE) fr[nfr++] = (s_mo_fr){ tr->plane, p };
        }
        qsort(fr, (size_t)nfr, sizeof(s_mo_fr), mo_fr_cmp);
        for (int a = 0; a < nfr; ) {
            int b = a + 1;
            while (b < nfr && memcmp(&fr[b].plane, &fr[a].plane, sizeof(s_pkey)) == 0) b++;
            for (int k = a + 1; k < b; k++)          /* union all distinct pieces on this plane */
                if (fr[k].piece != fr[a].piece) mo_union(par, fr[a].piece, fr[k].piece);
            a = b;
        }
        free(fr);

        /* Compress roots to local comp ids 0..ncomp-1. */
        int *root2comp = malloc((size_t)np * sizeof(int));
        if (!root2comp) { free(par); goto cleanup; }
        for (int q = 0; q < np; q++) root2comp[q] = -1;
        int nc = 0;
        for (int q = 0; q < np; q++) {
            int r = mo_find(par, q);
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
            if (sl[q].hull < 0) continue;
            const s_convh *pq = &pieces[sl[q].hull];
            e_geom_test tp = test_point_in_convhull(pq, real_seeds->p[i], 0.0);
            if (tp == TEST_IN) { sp = q; break; }
            if (tp == TEST_BOUNDARY && sp_bdy < 0) sp_bdy = q;
            double v = volume_convhull(pq);
            if (v > big) { big = v; sp_big = q; }
        }
        if (sp < 0) sp = (sp_bdy >= 0) ? sp_bdy : sp_big;
        if (sp < 0) { fprintf(stderr, "merge_orphans: cell %d seed in no piece\n", i); sp = 0; }
        seed_comp[i] = piece_comp[i][sp];
    }
    for (int i = 0; i < N; i++) node_off[i + 1] = node_off[i] + ncomp[i];
    int Nnode = node_off[N];

    nodes = calloc((size_t)(Nnode ? Nnode : 1), sizeof(s_mo_node));
    if (!nodes) goto cleanup;
    for (int i = 0; i < N; i++) {
        int np = (int)piece_tri_off[i].N - 1;
        const s_convh *pieces = (const s_convh *)pcs[i].items;
        const s_mo_slot *sl = (const s_mo_slot *)piece_tri_off[i].items;
        for (int c = 0; c < ncomp[i]; c++) {
            int nd = node_off[i] + c;
            nodes[nd].cell = i; nodes[nd].comp = c;
            nodes[nd].is_seed = (c == seed_comp[i]);
            nodes[nd].volume = 0.0;
        }
        for (int q = 0; q < np; q++)
            if (sl[q].hull >= 0)
                nodes[node_off[i] + piece_comp[i][q]].volume += volume_convhull(&pieces[sl[q].hull]);
    }

    /* ---- Step 4: component-adjacency graph from shared bisector edges ---- */
    size_t ner_max = 0;
    for (int i = 0; i < N; i++) ner_max += 3 * surf[i].N;   /* 3 directed edges / triangle */
    s_mo_er *er = malloc((ner_max ? ner_max : 1) * sizeof(s_mo_er));
    if (!er) goto cleanup;
    int ner = 0;
    for (int i = 0; i < N; i++) {
        int np = (int)piece_tri_off[i].N - 1;
        if (np <= 0) continue;
        const s_mo_slot *sl = (const s_mo_slot *)piece_tri_off[i].items;
        size_t nt = surf[i].N;
        int p = 0;
        for (size_t t = 0; t < nt; t++) {
            while (p + 1 < np && (int)t >= sl[p + 1].off) p++;
            const s_surf_tri *tr = (const s_surf_tri *)dynarray_get_ptr_c(&surf[i], t);
            if (tr->plane.tag != PK_BIS) continue;
            int nd = node_off[i] + piece_comp[i][p];
            for (int k = 0; k < 3; k++) {
                s_vkey va = tr->v[k].key, vb = tr->v[(k + 1) % 3].key;
                int cmp = sv_vkey_cmp(va, vb);
                if (cmp == 0) continue;                    /* degenerate edge */
                s_mo_er e;
                e.plane = tr->plane;
                e.lo = cmp < 0 ? va : vb;
                e.hi = cmp < 0 ? vb : va;
                e.node = nd;
                e.sign = cmp < 0 ? 1 : -1;                 /* +1 if va<vb (edge lo->hi) */
                e.len = norm(subtract_points(tr->v[k].p, tr->v[(k + 1) % 3].p));
                er[ner++] = e;
            }
        }
    }
    qsort(er, (size_t)ner, sizeof(s_mo_er), mo_er_cmp);

    /* Within each (plane, undirected-edge) group, a +1 record and a -1 record
     * from DIFFERENT cells are the two sides of a real shared boundary edge ->
     * an interface between their components. Emit one raw edge per such pair
     * (weight += shared edge length). Internal triangulation diagonals appear as
     * a +1/-1 pair from the SAME cell and are correctly ignored. */
    s_dynarray raw = dynarray_initialize(sizeof(s_mo_edge), 64);
    if (!raw.items) { free(er); goto cleanup; }
    for (int a = 0; a < ner; ) {
        int b = a + 1;
        while (b < ner && mo_er_cmp(&er[a], &er[b]) == 0) b++;
        for (int x = a; x < b; x++) for (int y = a; y < b; y++) {
            if (er[x].sign <= 0 || er[y].sign >= 0) continue;   /* x is +1, y is -1 */
            if (nodes[er[x].node].cell == nodes[er[y].node].cell) continue;
            int u = er[x].node, v = er[y].node;
            s_mo_edge ed = { u < v ? u : v, u < v ? v : u, er[x].len };
            if (!dynarray_push(&raw, &ed)) { free(er); dynarray_free(&raw); goto cleanup; }
        }
        a = b;
    }
    free(er);

    /* Dedup raw edges by node pair, summing weights (interface perimeter). */
    qsort(raw.items, raw.N, sizeof(s_mo_edge), mo_edge_cmp);
    s_dynarray edges = dynarray_initialize(sizeof(s_mo_edge), 64);
    if (!edges.items) { dynarray_free(&raw); goto cleanup; }
    for (unsigned a = 0; a < raw.N; ) {
        s_mo_edge *e0 = (s_mo_edge *)dynarray_get_ptr(&raw, a);
        double w = 0;
        unsigned b = a;
        while (b < raw.N && mo_edge_cmp(dynarray_get_ptr(&raw, b), e0) == 0) {
            w += ((s_mo_edge *)dynarray_get_ptr(&raw, b))->w; b++;
        }
        s_mo_edge ed = { e0->u, e0->v, w };
        if (!dynarray_push(&edges, &ed)) { dynarray_free(&raw); dynarray_free(&edges); goto cleanup; }
        a = b;
    }
    dynarray_free(&raw);

    /* CSR adjacency over nodes. */
    int Nedge = (int)edges.N;
    const s_mo_edge *ea = (const s_mo_edge *)edges.items;
    int    *adj_off = calloc((size_t)Nnode + 1, sizeof(int));
    int    *adj_nbr = malloc((size_t)(2 * Nedge ? 2 * Nedge : 1) * sizeof(int));
    double *adj_w   = malloc((size_t)(2 * Nedge ? 2 * Nedge : 1) * sizeof(double));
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

    /* ---- Step 5: priority flood (watershed) ---- */
    int *label = malloc((size_t)(Nnode ? Nnode : 1) * sizeof(int));
    s_mo_heap *heap = malloc((size_t)(2 * Nedge + 1) * sizeof(s_mo_heap));
    if (!label || !heap) { free(adj_off); free(adj_nbr); free(adj_w); free(label); free(heap); goto cleanup; }
    for (int nd = 0; nd < Nnode; nd++) label[nd] = nodes[nd].is_seed ? nodes[nd].cell : -1;
    int hn = 0;
    for (int nd = 0; nd < Nnode; nd++) {
        if (label[nd] < 0) continue;
        for (int k = adj_off[nd]; k < adj_off[nd + 1]; k++)
            if (label[adj_nbr[k]] < 0)
                mo_heap_push(heap, &hn, (s_mo_heap){ adj_w[k], label[nd], adj_nbr[k], nd });
    }
    while (hn > 0) {
        s_mo_heap top = mo_heap_pop(heap, &hn);
        if (label[top.o] >= 0) continue;
        label[top.o] = top.owner;
        for (int k = adj_off[top.o]; k < adj_off[top.o + 1]; k++)
            if (label[adj_nbr[k]] < 0)
                mo_heap_push(heap, &hn, (s_mo_heap){ adj_w[k], top.owner, adj_nbr[k], top.o });
    }
    for (int nd = 0; nd < Nnode; nd++)
        if (label[nd] < 0) {
            fprintf(stderr, "merge_orphans: node %d (cell %d) unreachable; keeping own seed\n",
                    nd, nodes[nd].cell);
            label[nd] = nodes[nd].cell;
        }

    free(adj_off); free(adj_nbr); free(adj_w); free(heap);

    /* ---- Step 6: re-extract merged surfaces + reassign pieces/volume ---- */
    s_dynarray *merged = calloc((size_t)N, sizeof(s_dynarray));
    int        *own_n  = calloc((size_t)N, sizeof(int));
    double     *own_v  = calloc((size_t)N, sizeof(double));
    s_convh   **newp   = calloc((size_t)N, sizeof(s_convh *));
    s_vcell_surface **news = calloc((size_t)N, sizeof(s_vcell_surface *));
    int        *newsn  = calloc((size_t)N, sizeof(int));
    if (!merged || !own_n || !own_v || !newp || !news || !newsn) {
        free(label); free(merged); free(own_n); free(own_v); free(newp); free(news); free(newsn);
        goto cleanup;
    }
    for (int s = 0; s < N; s++) merged[s] = dynarray_initialize(sizeof(s_surf_tri), 8);

    /* Twin table: final owner of every bisector triangle, keyed by its emitting
     * cell, so each triangle's nbr can be rewritten to the owner across it. */
    size_t n_bis = 0;
    for (int i = 0; i < N; i++)
        for (size_t t = 0; t < surf[i].N; t++)
            if (((const s_surf_tri *)dynarray_get_ptr_c(&surf[i], t))->plane.tag == PK_BIS) n_bis++;
    s_hash_table tw, cp;
    int tw_ok = hash_init(&tw, sizeof(s_mo_twkey), sizeof(int), 2 * n_bis + 1, n_bis + 1,
                          mo_tw_hash, mo_tw_equals, NULL);
    int cp_ok = hash_init(&cp, sizeof(s_mo_cpkey), sizeof(int), 2 * n_bis + 1, n_bis + 1,
                          mo_cp_hash, mo_cp_equals, NULL);
    int passA_ok = tw_ok && cp_ok;
    for (int i = 0; i < N && passA_ok; i++) {
        int np = (int)piece_tri_off[i].N - 1;
        const s_mo_slot *sl = (const s_mo_slot *)piece_tri_off[i].items;
        for (int q = 0; q < np && passA_ok; q++) {
            int s = label[node_off[i] + piece_comp[i][q]];
            for (int t = sl[q].off; t < sl[q + 1].off; t++) {
                const s_surf_tri *tr = (const s_surf_tri *)dynarray_get_ptr_c(&surf[i], (size_t)t);
                if (tr->plane.tag != PK_BIS) continue;
                s_mo_twkey k = mo_tw_key(i, tr);
                int *o = (int *)hash_get_or_create(&tw, &k);
                s_mo_cpkey kc = { i, tr->plane };
                int *oc = (int *)hash_get_or_create(&cp, &kc);
                if (!o || !oc) { passA_ok = 0; break; }
                *o = s + 1;                                   /* 0 = unset */
                if (*oc == 0) *oc = s + 1;
                else if (*oc != s + 1) *oc = -1;              /* split: owners differ */
            }
        }
    }

    /* Pass A: tally owned pieces/volume and concatenate owned triangles per seed. */
    for (int i = 0; i < N && passA_ok; i++) {
        int np = (int)piece_tri_off[i].N - 1;
        const s_mo_slot *sl = (const s_mo_slot *)piece_tri_off[i].items;
        for (int q = 0; q < np && passA_ok; q++) {
            int s = label[node_off[i] + piece_comp[i][q]];
            if (sl[q].hull >= 0) {
                own_n[s]++;
                own_v[s] += sl[q].vol;
            }
            for (int t = sl[q].off; t < sl[q + 1].off; t++) {
                s_surf_tri tr = *(const s_surf_tri *)dynarray_get_ptr_c(&surf[i], (size_t)t);
                if (tr.plane.tag == PK_BIS) {
                    int j = tr.plane.a == i ? tr.plane.b : tr.plane.a;
                    s_mo_cpkey kc = { j, tr.plane };
                    const int *o = (const int *)hash_get(&cp, &kc);
                    if (!o || *o <= 0) {
                        s_mo_twkey k = mo_tw_key(j, &tr);
                        o = (const int *)hash_get(&tw, &k);
                    }
                    if (!o || *o <= 0) {
                        fprintf(stderr, "vor3d_diagram: merge_orphans: bisector triangle of cell %d "
                                        "has no twin in cell %d; no diagram returned\n", i, j);
                        passA_ok = 0; break;
                    }
                    tr.nbr = *o - 1;
                }
                if (!dynarray_push(&merged[s], &tr)) { passA_ok = 0; break; }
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
        s_vcell_surface *sm = NULL; int sn = 0;
        int r = build_cell_surface(&merged[s], s, &sm, &sn);
        if (r < 0) { passB_ok = 0; break; }
        news[s] = sm; newsn[s] = sn;   /* r==0 -> sm NULL, sn 0 (empty surface) */
    }

    for (int s = 0; s < N; s++) dynarray_free(&merged[s]);
    free(merged);

    if (passB_ok) {
        /* Finalize (infallible): move pieces into their owner's array, set vcells. */
        int *cur = calloc((size_t)N, sizeof(int));
        if (cur) {
            for (int i = 0; i < N; i++) {
                int np = (int)piece_tri_off[i].N - 1;
                s_convh *pieces = (s_convh *)pcs[i].items;
                const s_mo_slot *sl = (const s_mo_slot *)piece_tri_off[i].items;
                for (int q = 0; q < np; q++) {
                    if (sl[q].hull < 0) continue;
                    int s = label[node_off[i] + piece_comp[i][q]];
                    newp[s][cur[s]++] = pieces[sl[q].hull];   /* move (shallow): pcs no longer owns it */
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
    free(nodes);
    for (int i = 0; piece_comp && i < N; i++) free(piece_comp[i]);
    free(piece_comp); free(ncomp); free(seed_comp); free(node_off);
    return rc;
}

/* Inverse (tet-outer) clip of the whole domain. For each interior CDT tet, find
 * the Voronoi cells that carve it (seed-DT point location of the tet centroid +
 * vertices, then a flood fill over Voronoi adjacency, keeping neighbours of any
 * cell whose clip is non-empty) and clip each, scattering the pieces into
 * per-cell accumulators. Fills vcells[0..N-1]. No AABBs, no candidate lists.
 * The domain CDT may be interior-only or flagged (exterior pockets are skipped).
 * Returns 1 on success, 0 on allocation error. */
/* Keep one piece of cell i from its exact lattice pc (cb holds its candidates):
 * the public piece, its outward facet triangles in surf_i, its volume in *vol_i.
 * An exactly non-flat piece whose float volume is <= 0 (sub-ulp sliver) is kept
 * with volume 0, so pieces and surface always describe the same set. slots_i
 * (nullable, merge_orphans) records the piece's triangle range. Returns 1 kept,
 * 0 flat (nothing kept), -1 error (message printed for a failed lattice). */
static int keep_lattice_piece(const s_pcomb *pc, const struct ncvx_cellbuf *cb, int i,
                              const int *tet_vids, s_dynarray *surf_i, s_dynarray *pcs_i,
                              s_dynarray *slots_i, double *vol_i)
{
    if (pc->status == PC_NOMEM) return -1;
    if (pc->status == PC_FLAT)  return 0;
    if (pc->status != PC_OK) { pcomb_fail_msg(pc, i, tet_vids); return -1; }
    s_convh piece;
    if (!pcomb_to_convh(pc, (const s_point *)cb->pts.items, &piece)) return -1;
    double v = pc->volume > 0.0 ? pc->volume : 0.0;
    if (slots_i) {
        s_mo_slot sl = { (int)surf_i->N, (int)pcs_i->N, v };
        if (!dynarray_push(slots_i, &sl)) { free_convhull(&piece); return -1; }
    }
    if (!pcomb_emit(pc, (const s_point *)cb->pts.items, (const s_vlabel *)cb->cand.items,
                    i, tet_vids, surf_i) ||
        !dynarray_push(pcs_i, &piece)) { free_convhull(&piece); return -1; }
    *vol_i += v;
    return 1;
}

static int clip_domain(const s_vor3d_domain *domain, const s_points *real_seeds,
                       s_scplx *seed_dt, const struct ncvx_cell_adjacency *adj,
                       bool merge_orphans,
                       s_vcell *vcells)
{
    int N = real_seeds->N;
    const double *seed_weights = seed_dt->weights;        /* NULL = unweighted */
    int  *owner    = NULL;                                /* 2a: per-CDT-vertex owner cell */
    char *tie      = NULL;
    int  *resolved = NULL;                                /* 2b: per-dual containing tet id */
    char *cellkind = NULL;                                /* Part II: 0 interior, 1 boundary */
    s_dynarray *pcs   = calloc((size_t)N, sizeof(s_dynarray));
    s_dynarray *surf  = calloc((size_t)N, sizeof(s_dynarray));
    /* Step 1 (merge_orphans): per-cell s_mo_slot array. One slot per piece that
     * has a hull (pcs) and/or exact surface triangles (the two can differ at
     * sub-ulp features); slot p's triangles are [off[p], off[p+1]) in surf[i],
     * its hull is pcs[i][hull] (-1 none). A final {surf[i].N, -1} closes it. */
    s_dynarray *piece_tri_off = merge_orphans ? calloc((size_t)N, sizeof(s_dynarray)) : NULL;
    double     *vol   = calloc((size_t)N, sizeof(double));
    int        *stamp = calloc((size_t)N, sizeof(int));   /* per-cell visit stamp */
    s_dynarray  queue = dynarray_initialize(sizeof(int), 64);
    struct ncvx_cellbuf cb = NCVX_CELLBUF_INIT;
    if (!pcs || !surf || (merge_orphans && !piece_tri_off) ||
        !vol || !stamp || !queue.items) goto err_early;
    for (int i = 0; i < N; i++) {
        pcs[i]  = dynarray_initialize(sizeof(s_convh), 2);
        surf[i] = dynarray_initialize(sizeof(s_surf_tri), 8);
        if (merge_orphans) piece_tri_off[i] = dynarray_initialize(sizeof(s_mo_slot), 4);
    }

    if (!compute_vertex_owners(&domain->cdt->points, real_seeds, seed_dt, adj, N,
                               &owner, &tie))
        goto err;
    int NVD = adj->vtx_off[N];                            /* total Voronoi-vertex duals */
    if (NVD > 0 && !(resolved = calloc((size_t)NVD, sizeof(int)))) goto err;
    if (!(cellkind = calloc((size_t)N, 1))) goto err;
    cb.adj = adj;
    if (!(cb.degen = seed_degenerate_flags(seed_dt, real_seeds, seed_weights, N))) goto err;

    /* Part II classification. A cell is BOUNDARY if it is unbounded (an unbounded
     * Voronoi edge -> apex == -1) or it can reach the domain surface; otherwise
     * INTERIOR (its whole convex Voronoi cell lies inside the domain and is emitted
     * directly, skipping all per-tet clips). The reach test uses the one-sided
     * triangle filter against boundary faces, so a cell that truly touches the
     * surface is never mis-classified interior; false positives just take the
     * slow (clipped) path.
     *
     * BUG GUARD: the reach test (Phase A below) is a flood seeded from boundary
     * tets and expanded through cell adjacency -- it can fail to ever visit a
     * seed that sits outside the domain (or in an exterior CDT pocket): such a
     * seed's raw bisector cell is finite (no unbounded edge) and, if the flood
     * never reaches it, silently falls into "interior" and gets emitted whole,
     * uncapped by the domain surface at all (single huge piece bounded only by
     * neighbouring bisectors -- observed as a multi-order-of-magnitude volume
     * outlier on real, non-convex anatomy). Close that gap directly: a seed that
     * fails the exact CDT point-location containment test can never be safely
     * treated as interior, regardless of what the flood does or doesn't reach.
     *
     * Weighted (power) cells need one more condition: the seed must also lie in
     * its OWN cell. Unweighted, that always holds; with weights a heavier
     * neighbour can own the seed's location, and the cell may then lie wholly
     * outside the domain without touching its surface (never flagged by Phase
     * A, yet the seed passes the location test). A convex cell that contains a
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
            s_ncell *loc = in_ncell_walk(domain->cdt, real_seeds->p[i]);
            if (!loc || !loc->interior) cellkind[i] = 1;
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

    /* Phase A: flood each boundary tet (one with a surface face) and flag every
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

    /* Phase B: main clip. Interior cells are skipped (emitted whole below) but
     * still expanded through, so the flood stays connected. */
    for (s_ncell *nc = domain->cdt->head; nc; nc = nc->next) {
        if (!nc->interior) continue;              /* skip exterior pockets (flagged CDT) */
        tet_stamp++;
        s_point tv[4];
        extract_vertices_ncell(domain->cdt, nc, tv);

        /* Skip exactly flat tets (no interior: every piece would be flat). */
        if (orient3d(tv[0].x,tv[0].y,tv[0].z, tv[1].x,tv[1].y,tv[1].z,
                     tv[2].x,tv[2].y,tv[2].z, tv[3].x,tv[3].y,tv[3].z) == 0) continue;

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
                continue;                                 /* frontier */

            int do_expand = 0;
            if (!cellkind[i]) {                           /* INTERIOR: emitted whole later */
                do_expand = 1;
            } else {                                      /* BOUNDARY: clip against this tet */
                int n_vtx  = adj->vtx_off[i+1]  - adj->vtx_off[i];
                int n_edge = adj->edge_off[i+1] - adj->edge_off[i];
                const int *vv = n_vtx  ? adj->vtx  + 3 * adj->vtx_off[i] : NULL;
                const int *ve = n_edge ? adj->edge + 4 * adj->edge_off[i] : NULL;
                int *rv = resolved ? resolved + adj->vtx_off[i] : NULL;
                s_pcomb pc;
                int r = clip_vcell_clip_tet_lp(i, real_seeds, seed_weights, adj, vv, n_vtx, ve, n_edge,
                                               tv, nc->vertex_id, owner, tie, rv, tet_stamp, &pc, &cb);
                int k = r == 1 ? keep_lattice_piece(&pc, &cb, i, nc->vertex_id, &surf[i], &pcs[i],
                                                    merge_orphans ? &piece_tri_off[i] : NULL, &vol[i])
                               : -1;
                pcomb_free(&pc);
                if (k < 0) goto err;
                do_expand = k;
            }
            if (do_expand)
                for (int k = adj->offset[i]; k < adj->offset[i+1]; k++) {
                    int j = adj->neighbor[k];
                    if (j >= 0 && j < N && stamp[j] != tet_stamp) {
                        stamp[j] = tet_stamp;
                        if (!dynarray_push(&queue, &j)) goto err;
                    }
                }
        }
    }

    /* Interior cells: build the single whole-cell hull into their accumulator, so
     * the transfer loop below handles interior and boundary cells uniformly. */
    for (int i = 0; i < N; i++) {
        if (cellkind[i]) continue;
        int n_vtx = adj->vtx_off[i+1] - adj->vtx_off[i];
        const int *vv = n_vtx ? adj->vtx + 3 * adj->vtx_off[i] : NULL;
        s_pcomb pc;
        int nnb = adj->offset[i+1] - adj->offset[i];
        int r = emit_interior_cell(i, real_seeds, seed_weights,
                                   nnb ? adj->neighbor + adj->offset[i] : NULL, nnb,
                                   vv, n_vtx, &pc, &cb);
        int k = r == 1 ? keep_lattice_piece(&pc, &cb, i, NULL, &surf[i], &pcs[i],
                                            merge_orphans ? &piece_tri_off[i] : NULL, &vol[i])
                       : -1;
        pcomb_free(&pc);
        if (k < 0) goto err;
    }

    if (merge_orphans) {
        /* Step 1: close each cell's piece_tri_off with the final offset (= end of
         * the last piece's triangles), now that all pieces are emitted. */
        for (int i = 0; i < N; i++) {
            s_mo_slot sl = { (int)surf[i].N, -1, 0.0 };
            if (!dynarray_push(&piece_tri_off[i], &sl)) goto err;
        }
        /* Steps 3-6: reassign orphan components so each seed owns one connected
         * region. Fills vcells[] and MOVES the pieces out of pcs[] on success. */
        if (!merge_orphans_pass(real_seeds, N, surf, pcs, piece_tri_off, vcells))
            goto err;   /* pieces still owned by pcs[]; err path frees them */
        for (int i = 0; i < N; i++) {
            dynarray_free(&pcs[i]);          /* buffer only; s_convh moved into vcells */
            dynarray_free(&surf[i]);
            dynarray_free(&piece_tri_off[i]);
        }
    } else {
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

            {   /* a pinched cell splits into >1 connected component */
                s_vcell_surface *sm = NULL; int sn = 0;
                int rs = build_cell_surface(&surf[i], i, &sm, &sn);
                if (rs < 0) {   /* the rest of vcells[] is still zeroed: free what was set */
                    for (int q = 0; q <= i; q++) free_vcell(&vcells[q]);
                    for (int q = i + 1; q < N; q++) {
                        for (unsigned k = 0; k < pcs[q].N; k++) {
                            s_convh pp; dynarray_get_value(&pcs[q], k, &pp); free_convhull(&pp);
                        }
                        dynarray_free(&pcs[q]);
                    }
                    for (int q = i; q < N; q++) dynarray_free(&surf[q]);
                    goto err_early;
                }
                if (rs == 1) {
                    vcells[i].surface   = sm;
                    vcells[i].N_surface = sn;
                }
                dynarray_free(&surf[i]);
            }
        }
    }
    dynarray_free(&queue);
    NCVX_CELLBUF_FREE(cb);
    free(owner); free(tie); free(resolved); free(cellkind);
    free(pcs); free(surf); free(piece_tri_off); free(vol); free(stamp);
    return 1;

err:
    for (int i = 0; i < N; i++) {
        for (unsigned q = 0; q < pcs[i].N; q++) {
            s_convh pp; dynarray_get_value(&pcs[i], q, &pp); free_convhull(&pp);
        }
        dynarray_free(&pcs[i]);
        if (surf) dynarray_free(&surf[i]);
        if (piece_tri_off) dynarray_free(&piece_tri_off[i]);
    }
err_early:
    dynarray_free(&queue);
    NCVX_CELLBUF_FREE(cb);
    free(owner); free(tie); free(resolved); free(cellkind);
    free(pcs); free(surf); free(piece_tri_off); free(vol); free(stamp);
    return 0;
}


/* ---------------------------------------------------------------------- */

/* Seed DT shared by both kernels: the real seeds plus 8 FAR auxiliary points
 * (a box many times the domain size). They guarantee a non-degenerate 3D DT
 * even for 1-3 (or coplanar) real seeds -- without which dt_builder_end leaves
 * no real tetrahedra and the diagram is empty. Being far outside every real
 * seed's circumsphere, they never flip a real Delaunay tet, so the all-real
 * dual enumeration the clips rely on is exactly the true real Voronoi
 * structure (unlike mirrors, which sit just outside the hull and corrupt it).
 * Aux ids (>= N) are dropped by build_cell_adjacency; their far bisectors
 * never reach the domain, and the clip bounds every cell.
 * On success *out_dt has the N real seeds packed first, and out_kept_idx
 * (nullable, length seeds->N, pre-filled with the identity) is composed with
 * the DT compaction (duplicates / power-redundant seeds -> -1). */
static int build_seed_dt(const s_points *seeds, const double *weights,
                         s_point mn, s_point mx, double TOL, const s_vor3d_opts *opts,
                         int *out_kept_idx, s_scplx *out_dt, int *out_N)
{
    s_point c  = { .x = 0.5*(mn.x+mx.x), .y = 0.5*(mn.y+mx.y), .z = 0.5*(mn.z+mx.z) };
    double  hx = 0.5*(mx.x-mn.x), hy = 0.5*(mx.y-mn.y), hz = 0.5*(mx.z-mn.z);
    double  h  = hx > hy ? (hx > hz ? hx : hz) : (hy > hz ? hy : hz);
    if (h <= 0) h = 1.0;
    const double FAR = 1000.0;                 /* far enough to clear any real circumsphere */
    s_point aux[8];
    for (int k = 0; k < 8; k++)
        aux[k] = (s_point){ .x = c.x + ((k&1)?FAR:-FAR)*h,
                            .y = c.y + ((k&2)?FAR:-FAR)*h,
                            .z = c.z + ((k&4)?FAR:-FAR)*h };
    s_point big_min = { .x = c.x-(FAR+2)*h, .y = c.y-(FAR+2)*h, .z = c.z-(FAR+2)*h };
    s_point big_max = { .x = c.x+(FAR+2)*h, .y = c.y+(FAR+2)*h, .z = c.z+(FAR+2)*h };

    s_dt_builder builder = dt_builder_begin(seeds, weights, TOL, &big_min, &big_max,
                                              opts ? opts->randd01 : NULL, opts ? opts->rctx : NULL);
    if (!builder._stack) return 0;
    s_points aux_pts = { .N = 8, .p = aux };
    if (!dt_builder_extend(&builder, &aux_pts, TOL)) {
        s_scplx tmp = dt_builder_end(&builder, false, NULL, NULL, 0);
        free_complex(&tmp);
        return 0;
    }
    int Nreal = seeds->N;                       /* first seeds->N inserted points are real */
    s_scplx dt = dt_builder_end(&builder, false, &Nreal, out_kept_idx,
                                out_kept_idx ? seeds->N : 0);
    if (!dt.head || Nreal <= 0) { free_complex(&dt); return 0; }
    *out_dt = dt;
    *out_N  = Nreal;
    return 1;
}


/* Convex-kernel cells are a single convex piece: their boundary mesh is the
 * piece's own triangles. A cell whose mesh cannot be built is left with
 * surface NULL/0 (same contract as the non-convex kernel). */
static void convex_cell_surfaces(s_vcell *vcells, int N)
{
    for (int i = 0; i < N; i++) {
        if (vcells[i].N_pieces != 1 || vcells[i].N_surface) continue;
        const s_convh *h = &vcells[i].pieces[0];
        s_trimesh m = trimesh_from_arrays(h->points.p, h->points.N, h->faces, h->Nf);
        if (!trimesh_is_valid(&m)) continue;
        vcells[i].surface = malloc(sizeof(s_vcell_surface));
        if (!vcells[i].surface) { free_trimesh(&m); continue; }
        vcells[i].surface[0] = (s_vcell_surface){ .mesh = m, .nbr = NULL };
        vcells[i].N_surface  = 1;
    }
}


s_vdiagram vor3d_diagram(const s_points *seeds, const double *weights,
                         const s_vor3d_domain *domain,
                         const s_vor3d_opts *opts, int *out_kept_idx,
                         bool merge_orphans)
{
    const double TOL = opts ? opts->tol_dup : 0.0;
    const int n_in = (seeds && seeds->N > 0) ? seeds->N : 0;
    if (out_kept_idx) for (int i = 0; i < n_in; i++) out_kept_idx[i] = -1;
    if (n_in == 0 || !domain || !vor3d_domain_is_valid(domain))
        return (s_vdiagram){0};

    const bool convex = domain->is_convex;
    if (convex) merge_orphans = false;      /* convex cells are always connected */

    if (out_kept_idx) for (int i = 0; i < n_in; i++) out_kept_idx[i] = i;

    s_scplx seed_dt = {0};
    int N = 0;
    struct ncvx_cell_adjacency adj = {0};
    bool have_adj = false;
    s_vcell *vcells = NULL;

    if (!build_seed_dt(seeds, weights, domain->bbox_min, domain->bbox_max, TOL, opts, out_kept_idx,
                       &seed_dt, &N))
        goto fail;
    s_points real_seeds = { .N = N, .p = seed_dt.points.p };   /* real seeds packed first */

    if (!build_cell_adjacency(&seed_dt, N, &adj)) goto fail;
    have_adj = true;
    if (!cell_adjacency_is_symmetric(&adj))
        fprintf(stderr, "vor3d_diagram: cell adjacency is not symmetric "
                        "(bug in build_cell_adjacency)\n");

    vcells = calloc((size_t)N, sizeof(s_vcell));
    if (!vcells) goto fail;
    if (convex) {
        if (!clip_convex_hull(&domain->convh, domain->convh_vertex_avg, &real_seeds, &seed_dt, &adj, vcells)) {
            for (int i = 0; i < N; i++) free_vcell(&vcells[i]);
            goto fail;
        }
        convex_cell_surfaces(vcells, N);
    } else if (!clip_domain(domain, &real_seeds, &seed_dt, &adj,
                            merge_orphans, vcells)) {
        goto fail;
    }

    s_vdiagram out = {0};
    out.seeds = copy_points(&real_seeds);
    if (!out.seeds.p) {
        for (int i = 0; i < N; i++) free_vcell(&vcells[i]);
        goto fail;
    }
    out.vcells = vcells;
    /* Transfer the combinatorial adjacency (index-aligned with the compacted
     * seeds) into the result; the per-cell duals are freed below. */
    out.adj_offset   = adj.offset;
    out.adj_neighbor = adj.neighbor;
    adj.offset = NULL; adj.neighbor = NULL;
    free_cell_adjacency(&adj);
    free_complex(&seed_dt);

    double sum = 0.0;
    for (int i = 0; i < N; i++) sum += vcells[i].volume;
    out.domain_volume = domain->volume;
    out.vol_rel_err   = (domain->volume - sum) / domain->volume;
    out.is_convex     = convex;
    return out;

fail:
    free(vcells);
    if (have_adj) free_cell_adjacency(&adj);
    if (seed_dt.head || seed_dt.points.p) free_complex(&seed_dt);
    if (out_kept_idx) for (int i = 0; i < n_in; i++) out_kept_idx[i] = -1;
    return (s_vdiagram){0};
}
