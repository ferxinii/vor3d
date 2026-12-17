/* Seed side of the Voronoi diagram, shared by both clip routes: the seed DT with
 * far auxiliary points, cell adjacency + Voronoi duals, exact owner descent,
 * degenerate-seed flags, cospherical / cocircular cluster queries and the
 * bisector crossing helpers. */
#include "clip.h"
#include "dt.h"
#include "hlibs/dynarray.h"
#include "predicates_lp.h"         /* raw lp2_* / lp3_* predicates */
#include "predicates_lp_power.h"   /* raw power_lp2_* / power_lp3_* predicates */
#include "predicates_basic.h"      /* orient3d */

#include <stdlib.h>
#include <string.h>

static int cmp_int_asc(const void *a, const void *b)
{ int x = *(const int *)a, y = *(const int *)b; return (x > y) - (x < y); }

/* Build cell adjacency + Voronoi duals in a SINGLE sweep over the seed-DT tets,
 * scattering each tet's contribution to its four vertices -- replacing the former
 * per-seed incident-star walk (which visited every tet ~4x with mark/scratch
 * churn and an O(deg^2) per-seed edge dedup). Two passes (count, then fill) build
 * duplicate-laden per-seed scatter ranges; neighbours are then sorted+uniqued and
 * edges grouped by (a,b) with their <=2 apex caps merged. Same CSR contents as
 * before, up to ordering (which the clip does not depend on). */
int build_cell_adjacency(s_scplx *dt, int N, s_cell_adjacency *adj)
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

void free_cell_adjacency(s_cell_adjacency *adj)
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
int cell_adjacency_is_symmetric(const s_cell_adjacency *adj)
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
 * clip_cdt_domain's callers use this result directly to seed a flood-fill with
 * no further correction -- an unweighted-only descent could pick a seed
 * whose weighted cell never reaches p at all, silently dropping that tet's
 * volume from every cell. */
int nearest_seed(s_scplx *seed_dt, const s_points *rs, const double *seed_weights,
                 const s_cell_adjacency *adj, int N, s_point p)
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

/* Exact owner cell of every CDT vertex, precomputed once (indexed by dense
 * cdt point id). owner[v] = the seed whose Voronoi cell contains cdt point v
 * (== the nearest seed; by the Voronoi-cell theorem, "closer to s than every
 * neighbour of s" == "closer to s than every seed"). tie[v] = 1 iff v is
 * equidistant to owner and some neighbour (lies on a Voronoi face) -- category
 * (b) must then keep v for every incident cell, so it falls back to the exact
 * per-bisector loop. A float greedy descent (nearest_seed) seeds an EXACT
 * monotone descent over the Voronoi adjacency using lp2_feasible_T0_T1_S (the
 * very predicate category (b) uses), so owner[]/tie[] reproduce (b) bit-for-bit. */
int compute_vertex_owners(const s_points *qpts, const s_points *rs,
                          s_scplx *seed_dt, const s_cell_adjacency *adj,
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
double power_diff(s_point X, s_point s, s_point t, double ws, double wt)
{
    s_point xs = subtract_points(X, s), xt = subtract_points(X, t);
    return dot_prod(xs, xs) - dot_prod(xt, xt) - ws + wt;
}

/* Exact sign(lam_j - lam_k) for two bisectors s->tj, s->tk that cross tet edge
 * AB, where lam_m = g_mA/(g_mA - g_mB) is the crossing parameter (g_mX the
 * bisector value at X). Identity:
 *   sign(lam_j - lam_k) = -sign(det) * slope_j * slope_k
 * with det = lp3_det_TTS, slope = lp3_slope_TTS. Used by the convex route.
 * ws,wtj,wtk: real (zero-when-unweighted) weights -- det always dispatches
 * to the weighted power_lp3_det_TTS (identical to lp3_det_TTS at all-zero
 * weights). slope (lp3_slope_TTS) is weight-invariant (a_S
 * untouched: the same additive weight shift cancels identically between the
 * edge's two endpoints), so it stays unweighted, unchanged. */
int cmp_crossings(s_point A, s_point B, s_point s, s_point tj, s_point tk,
                  double ws, double wtj, double wtk)
{
    int det = power_lp3_det_TTS(A.x,A.y,A.z, B.x,B.y,B.z, s.x,s.y,s.z,
                                tj.x,tj.y,tj.z, tk.x,tk.y,tk.z, ws,wtj,wtk);
    int sj  = lp3_slope_TTS(A.x,A.y,A.z, B.x,B.y,B.z, s.x,s.y,s.z, tj.x,tj.y,tj.z);
    int sk  = lp3_slope_TTS(A.x,A.y,A.z, B.x,B.y,B.z, s.x,s.y,s.z, tk.x,tk.y,tk.z);
    return -det * sj * sk;
}

/* Partners of the Voronoi vertex dual to DT tet {s,j1,j2,j3}: j1,j2,j3 plus every
 * neighbour of s on the same (ortho)sphere (exact), i.e. all bisectors through it. */
void vlabel_add_sphere_cluster(s_vlabel *lb, int s, int j1, int j2, int j3,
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
int seed_indep4(const int32_t *E, int ne, const s_points *seeds, int32_t k4[4])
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
int canonical_edge_cluster(int cell_seed, int j1, int j2,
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

/* 1 iff tet t and the tet across its face f lie in one Delaunay cell with >= 5
 * cospherical (weighted: orthospherical) vertices, i.e. the other tet's opposite
 * vertex *q lies exactly on t's sphere. Each such pair is reported from one side
 * (the tet at the lower address). */
static int cospherical_across(const s_scplx *dt, const s_ncell *t, int f, int *q)
{
    int NP = dt->points.N;
    const s_point *P = dt->points.p;
    const double *w = dt->weights;
    const int *v = t->vertex_id;
    for (int k = 0; k < 4; k++) if (v[k] < 0 || v[k] >= NP) return 0;
    const s_ncell *o = t->opposite[f];
    if (!o || (uintptr_t)o < (uintptr_t)t) return 0;
    *q = -1;
    for (int k = 0; k < 4 && *q < 0; k++) {
        int x = o->vertex_id[k];
        if (x != v[0] && x != v[1] && x != v[2] && x != v[3]) *q = x;
    }
    if (*q < 0 || *q >= NP) return 0;
    s_point sph[4] = { P[v[0]], P[v[1]], P[v[2]], P[v[3]] };
    if (!w) return test_insphere(sph, P[*q]) == 0;
    double ws[4] = { w[v[0]], w[v[1]], w[v[2]], w[v[3]] };
    return test_orthosphere(4, sph, ws, P[*q], w[*q]) == 0;
}

/* degen[v] = 1 iff real seed v is a vertex of a Delaunay cell with >= 5 cospherical
 * (weighted: orthospherical) vertices, auxiliary points included, i.e. of two
 * face-adjacent DT tets whose opposite vertex lies exactly on the other's sphere.
 * Every real member of such a cell is marked. A >= 4 cocircular set lies in such a
 * cell at each end of its Voronoi edge: a Voronoi vertex, or, for an unbounded edge
 * (the set on the hull of the real seeds, or all seeds coplanar), a cell with
 * auxiliary points. Unmarked seeds have complete clusters in their own neighbour
 * list, so inc_key never walks for them. NULL on allocation failure. */
uint8_t *seed_degenerate_flags(const s_scplx *dt, int N)
{
    uint8_t *degen = calloc((size_t)(N > 0 ? N : 1), 1);
    if (!degen) return NULL;
    for (const s_ncell *t = dt->head; t; t = t->next)
        for (int f = 0; f < 4; f++) {
            int q;
            if (!cospherical_across(dt, t, f, &q)) continue;
            for (int k = 0; k < 4; k++) if (t->vertex_id[k] < N) degen[t->vertex_id[k]] = 1;
            if (q < N) degen[q] = 1;
        }
    return degen;
}

static int cmp_ptr_asc(const void *a, const void *b)
{
    uintptr_t x = (uintptr_t)*(const s_ncell *const *)a, y = (uintptr_t)*(const s_ncell *const *)b;
    return (x > y) - (x < y);
}

static int cmp_pair_asc(const void *a, const void *b)
{
    const int *x = a, *y = b;
    return x[0] != y[0] ? (x[0] > y[0]) - (x[0] < y[0]) : (x[1] > y[1]) - (x[1] < y[1]);
}

static int uf_find(int *p, int x) { while (p[x] != x) { p[x] = p[p[x]]; x = p[x]; } return x; }

/* Real seeds whose cells can share a point with the cell of real seed v: the cells
 * through a point are those of the vertices of one Delaunay cell, so they are v's
 * Delaunay neighbours and, for a Delaunay cell with >= 5 cospherical vertices (tets
 * joined by cospherical_across), its other real vertices. CSR:
 * near[off[v] .. off[v+1]-1], sorted, without v. 1 OK, 0 no memory. */
int seed_near_cells(const s_scplx *dt, const s_cell_adjacency *adj, int N,
                    int **out_off, int **out_near)
{
    *out_off = NULL; *out_near = NULL;
    int nt = dt->N_ncells, ok = 0, np = 0;
    const s_ncell **tets = malloc(sizeof(*tets) * (size_t)(nt ? nt : 1));
    int *par  = malloc(sizeof(int) * (size_t)(nt ? nt : 1));
    char *deg = calloc((size_t)(nt ? nt : 1), 1);
    int *pairs = NULL, *off = calloc((size_t)N + 1, sizeof(int)), *near = NULL;
    if (!tets || !par || !deg || !off) goto out;
    int n = 0;
    for (const s_ncell *t = dt->head; t && n < nt; t = t->next) tets[n++] = t;
    qsort(tets, (size_t)n, sizeof(*tets), cmp_ptr_asc);
    for (int i = 0; i < n; i++) par[i] = i;

    /* Delaunay cells: union of the tets joined across cospherical faces. */
    for (int i = 0; i < n; i++)
        for (int f = 0; f < 4; f++) {
            int q;
            if (!cospherical_across(dt, tets[i], f, &q)) continue;
            const s_ncell *o = tets[i]->opposite[f];
            const s_ncell **hit = bsearch(&o, tets, (size_t)n, sizeof(*tets), cmp_ptr_asc);
            if (!hit) continue;
            int a = uf_find(par, i), b = uf_find(par, (int)(hit - tets));
            if (a != b) par[a < b ? b : a] = a < b ? a : b;
            deg[i] = deg[hit - tets] = 1;
        }

    /* (cell, real member) pairs, sorted and unique. */
    int cap = 0;
    for (int i = 0; i < n; i++) cap += deg[i] ? 4 : 0;
    if (!(pairs = malloc(sizeof(int) * 2 * (size_t)(cap ? cap : 1)))) goto out;
    for (int i = 0; i < n; i++) {
        if (!deg[i]) continue;
        for (int k = 0; k < 4; k++) {
            int v = tets[i]->vertex_id[k];
            if (v >= 0 && v < N) { pairs[2*np] = uf_find(par, i); pairs[2*np+1] = v; np++; }
        }
    }
    qsort(pairs, (size_t)np, 2 * sizeof(int), cmp_pair_asc);
    int nu = 0;
    for (int k = 0; k < np; k++)
        if (nu == 0 || pairs[2*k] != pairs[2*(nu-1)] || pairs[2*k+1] != pairs[2*(nu-1)+1]) {
            pairs[2*nu] = pairs[2*k]; pairs[2*nu+1] = pairs[2*k+1]; nu++;
        }

    /* Count, then fill: neighbours + the other members of each cell. */
    for (int pass = 0; pass < 2; pass++) {
        int *cur = pass ? calloc((size_t)N, sizeof(int)) : NULL;
        if (pass && !cur) goto out;
        for (int v = 0; v < N; v++)
            for (int k = adj->offset[v]; k < adj->offset[v+1]; k++) {
                int j = adj->neighbor[k];
                if (j < 0 || j >= N) continue;
                if (pass) near[off[v] + cur[v]++] = j; else off[v + 1]++;
            }
        for (int a = 0; a < nu; ) {
            int b = a;
            while (b < nu && pairs[2*b] == pairs[2*a]) b++;
            for (int x = a; x < b; x++)
                for (int y = a; y < b; y++) {
                    if (x == y) continue;
                    int v = pairs[2*x+1];
                    if (pass) near[off[v] + cur[v]++] = pairs[2*y+1]; else off[v + 1]++;
                }
            a = b;
        }
        if (!pass) {
            for (int v = 0; v < N; v++) off[v + 1] += off[v];
            if (!(near = malloc(sizeof(int) * (size_t)(off[N] ? off[N] : 1)))) goto out;
        }
        free(cur);
    }

    /* Sort each list and drop repeats (compacting the CSR in place). */
    int w = 0;
    for (int v = 0; v < N; v++) {
        int lo = off[v], hi = off[v + 1];
        qsort(near + lo, (size_t)(hi - lo), sizeof(int), cmp_int_asc);
        off[v] = w;
        for (int k = lo; k < hi; k++)
            if (k == lo || near[k] != near[k - 1]) near[w++] = near[k];
    }
    off[N] = w;
    *out_off = off; *out_near = near; off = NULL; near = NULL;
    ok = 1;
out:
    free(tets); free(par); free(deg); free(pairs); free(off); free(near);
    return ok;
}

/* Seed DT shared by both clip routes: the real seeds plus 8 FAR auxiliary points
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
int build_seed_dt(const s_points *seeds, const double *weights,
                  s_point mn, s_point mx, double TOL,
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

    s_dt_builder builder = dt_builder_begin(seeds, weights, TOL, &big_min, &big_max, true);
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
