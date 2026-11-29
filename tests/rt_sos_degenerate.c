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
 * Built and run by CTest (tests/CMakeLists.txt).
 * --------------------------------------------------------------------------- */

#include "dt.h"
#include "scplx.h"
#include "gtests.h"
#include "points.h"
#include "convh.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

/* Regular triangulation of pts (big tetra removed); {0} on error. */
static s_scplx build_rt(const s_points *pts, const double *w, double TOL_dup)
{
    s_dt_builder b = dt_builder_begin(pts, w, TOL_dup, NULL, NULL, NULL, NULL);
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

    printf("%s\n", n_fail == 0 ? "ALL PASS" : "FAILURES PRESENT");
    return n_fail == 0 ? 0 : 1;
}
