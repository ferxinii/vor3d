/* -----------------------------------------------------------------------------
 * rt_sos_degenerate.c -- SoS stress: EXACTLY degenerate inputs.
 *
 * Fixture 1: the 30 integer lattice points on the sphere x^2+y^2+z^2 = 9
 *   ((+-3,0,0) perms: 6, (+-1,+-2,+-2) perms: 24).  |p|^2 == 9 EXACTLY in
 *   doubles, so with equal weights EVERY 5-tuple of real points is exactly
 *   weighted-cospherical: every all-finite regularity test is an exact tie and
 *   the L3 weight-SoS chain (insphere_sos, src/dt.c) decides the whole
 *   interior structure.  All 30 points are hull vertices, so none may be
 *   dropped, and the RT must tile the hull exactly.
 *
 * Fixture 2: the 4x4x4 integer grid (64 points).  Rampant exact
 *   cosphericality (cube corners etc.); interior points sit exactly ON
 *   orthospheres of containing tets, which exercises the SoS-resolved
 *   redundancy test (the old "tie -> drop" heuristic silently lost them).
 *   All 64 points must be kept (weights equal => nobody is redundant), the
 *   complex must be regular, and the tet volumes must tile the hull (volume
 *   27) exactly.
 *
 * Both run at weights all-0 and all-0.5 (RT invariant under uniform shift).
 *
 * Fixture 3: weighted seeds where one power cell is exactly flat (a segment or
 *   a square and its middle point, lifted point on the lower hull). The flat
 *   seed must be dropped for every input order, and the diagrams on the lshape
 *   (non-convex route) and on its hull (convex route) must fill the domain.
 *
 * Built and run by CTest (tests/CMakeLists.txt).
 * --------------------------------------------------------------------------- */

#include "dt.h"
#include "scplx.h"
#include "gtests.h"
#include "points.h"
#include "convh.h"
#include "vor3d.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

/* Regular triangulation of pts (big tetra removed); {0} on error. */
static s_scplx build_rt(const s_points *pts, const double *w, double TOL_dup)
{
    s_dt_builder b = dt_builder_begin(pts, w, TOL_dup, NULL, NULL, NULL, NULL, true);
    if (!b._stack) return (s_scplx){0};
    return dt_builder_end(&b, false, NULL, NULL, 0);
}

static int n_fail = 0;

static void check(const char *what, int ok)
{
    printf("  %-52s %s\n", what, ok ? "PASS" : "FAIL");
    if (!ok) n_fail++;
}

static double wt_of(const s_scplx *d, int id)
{
    return d->weights ? d->weights[id] : 0.0;
}

static int regular_violations(const s_scplx *d)
{
    int violations = 0;
    for (const s_ncell *t = d->head; t; t = t->next) {
        const int *v = t->vertex_id;
        s_point cv[4]; double cw[4];
        for (int i = 0; i < 4; i++) { cv[i] = d->points.p[v[i]]; cw[i] = wt_of(d, v[i]); }
        for (int q = 0; q < d->points.N; q++) {
            if (q == v[0] || q == v[1] || q == v[2] || q == v[3]) continue;
            if (test_orthosphere(4, cv, cw, d->points.p[q], wt_of(d, q)) == 1)
                violations++;
        }
    }
    return violations;
}

static double tet_volume_sum(const s_scplx *d)
{
    double s = 0.0;
    for (const s_ncell *t = d->head; t; t = t->next) {
        s_point p[4];
        for (int i = 0; i < 4; i++) p[i] = d->points.p[t->vertex_id[i]];
        s += fabs(signed_volume_tetra(p));
    }
    return s;
}

static void run_fixture(const char *name, const s_points *pts, double wval)
{
    int N = pts->N;
    printf("[%s] N=%d, weights all %.2g\n", name, N, wval);

    double *w = malloc(sizeof(double) * N);
    for (int i = 0; i < N; i++) w[i] = wval;

    s_convh ch;
    int has_hull = convhull_from_points(pts, &ch);
    double hv = has_hull ? volume_convhull(&ch) : 0.0;
    if (has_hull) free_convhull(&ch);

    s_scplx dt = build_rt(pts, w, 1e-12);

    check("all points kept (none dropped as redundant)", dt.points.N == N);
    check("complex is regular (brute force)", regular_violations(&dt) == 0);
    if (has_hull && hv > 0.0) {
        double gap = (hv - tet_volume_sum(&dt)) / hv;
        char buf[80];
        snprintf(buf, sizeof buf, "tiles the hull (gap %.2e)", gap);
        check(buf, fabs(gap) < 1e-9);
    }

    free_complex(&dt);
    free(w);
}

/* Seed 0 is flat. Every input order; pair: seeds 1 and 2 must be adjacent. */
static void run_flat(const char *name, const s_vor3d_domain *dom, int N,
                     const s_point *p, const double *w, int pair)
{
    int total = 1, bad_dgm = 0, bad_vol = 0, bad_kept = 0, bad_adj = 0;
    for (int i = 2; i <= N; i++) total *= i;
    for (int id = 0; id < total; id++) {
        int ord[5], pos[5], kept[5];
        s_point P[5]; double W[5];
        for (int i = 0; i < N; i++) ord[i] = i;
        for (int i = N - 1, x = id; i > 0; i--) {   /* id -> permutation */
            int j = x % (i + 1), k = ord[i];
            x /= i + 1; ord[i] = ord[j]; ord[j] = k;
        }
        for (int i = 0; i < N; i++) { P[i] = p[ord[i]]; W[i] = w[ord[i]]; pos[ord[i]] = i; }

        s_points seeds = { N, P };
        s_vdiagram vd = vdiagram_from_seeds(NULL, dom, &seeds, W, kept);
        if (!vdiagram_is_valid(&vd)) { bad_dgm++; continue; }
        if (!(fabs(vdiagram_vol_rel_err(&vd)) < 1e-12)) bad_vol++;
        int ok = vd.seeds.N == N - 1 && kept[pos[0]] == -1;
        for (int i = 1; i < N; i++) ok = ok && kept[pos[i]] >= 0;
        if (!ok) bad_kept++;
        else if (pair) {
            int a = kept[pos[1]], b = kept[pos[2]], found = 0;
            for (int k = vd.adj_offset[a]; k < vd.adj_offset[a+1]; k++)
                if (vd.adj_neighbor[k] == b) found = 1;
            if (!found) bad_adj++;
        }
        free_vdiagram(&vd);
    }
    printf("[flat: %s] %d orders\n", name, total);
    check("valid diagram", bad_dgm == 0);
    check("cells fill the domain", bad_vol == 0);
    check("only the flat seed dropped", bad_kept == 0);
    if (pair) check("its two neighbours adjacent", bad_adj == 0);
}

static void run_flat_all(void)
{
    s_trimesh m = trimesh_from_obj("example/meshes/lshape.obj");
    s_vor3d_domain dom[2] = { vor3d_domain_from_trimesh(NULL, &m), vor3d_domain_from_points(&m.points) };
    if (!vor3d_domain_is_valid(&dom[0]) || !vor3d_domain_is_valid(&dom[1])) {
        check("lshape domains", 0);
        return;
    }
    const s_point z[3]  = { {{{2.25, 0.625, 0}}}, {{{2.25, 0.5, 0}}}, {{{2.25, 0.75, 0}}} };
    const s_point y[3]  = { {{{0, 3.125, 0}}}, {{{0, 3, 0}}}, {{{0, 3.25, 0}}} };
    const s_point sq[5] = { {{{1, 1.5, 0.5}}}, {{{0.5, 1, 0.5}}}, {{{1.5, 1, 0.5}}},
                            {{{0.5, 2, 0.5}}}, {{{1.5, 2, 0.5}}} };
    const double w3[3] = { 0, 0, 0.03125 }, w5[5] = { 0.5, 1, 1, 1, 1 };
    const char *route[2] = { "non-convex", "convex" };
    for (int d = 0; d < 2; d++) {
        char buf[64];
        snprintf(buf, sizeof buf, "segment 1, %s", route[d]); run_flat(buf, &dom[d], 3, z, w3, 1);
        snprintf(buf, sizeof buf, "segment 2, %s", route[d]); run_flat(buf, &dom[d], 3, y, w3, 1);
        snprintf(buf, sizeof buf, "square, %s", route[d]);    run_flat(buf, &dom[d], 5, sq, w5, 0);
        free_vor3d_domain(&dom[d]);
    }
    free_trimesh(&m);
}

int main(void)
{
    /* --- Fixture 1: 30 lattice points on the radius-3 sphere --------------- */
    s_point sph[30]; int ns = 0;
    for (int axis = 0; axis < 3; axis++)
        for (int sg = -1; sg <= 1; sg += 2) {
            s_point p = {{{0,0,0}}};
            double *c = &p.x;
            c[axis] = 3.0 * sg;
            sph[ns++] = p;
        }
    /* permutations of (1,2,2) with all sign choices */
    int perms[3][3] = { {1,2,2}, {2,1,2}, {2,2,1} };
    for (int pi = 0; pi < 3; pi++)
        for (int sx = -1; sx <= 1; sx += 2)
            for (int sy = -1; sy <= 1; sy += 2)
                for (int sz = -1; sz <= 1; sz += 2) {
                    s_point p = {{{ sx*(double)perms[pi][0],
                                    sy*(double)perms[pi][1],
                                    sz*(double)perms[pi][2] }}};
                    sph[ns++] = p;
                }
    s_points sph_pts = { ns, sph };
    run_fixture("cosphere-30", &sph_pts, 0.0);
    run_fixture("cosphere-30", &sph_pts, 0.5);

    /* --- Fixture 2: 4x4x4 integer grid ------------------------------------- */
    s_point grid[64]; int ng = 0;
    for (int x = 0; x < 4; x++)
        for (int y = 0; y < 4; y++)
            for (int z = 0; z < 4; z++)
                grid[ng++] = (s_point){{{ (double)x, (double)y, (double)z }}};
    s_points grid_pts = { ng, grid };
    run_fixture("grid-4x4x4", &grid_pts, 0.0);
    run_fixture("grid-4x4x4", &grid_pts, 0.5);

    /* --- Fixture 3: exactly flat power cells ------------------------------- */
    run_flat_all();

    printf("%s\n", n_fail == 0 ? "ALL PASS" : "FAILURES PRESENT");
    return n_fail == 0 ? 0 : 1;
}
