/* rt_validate.c -- correctness of the weighted (regular) DT (dt_builder_begin + end).
 *
 * Oracles: brute-force regularity (no kept point strictly inside any tet's
 * orthosphere) and hull tiling (sum |tet volume| == volume of the convex hull
 * of the kept points). Each fixture runs in a child process, so a crash is
 * reported as a failure of that fixture.
 *
 * Fixtures:
 *   A. random points in a cube, weights 0     -> regular, nothing dropped, tiles the hull
 *   B. random points, weights all == c > 0    -> same
 *   C. random points, random small weights    -> regular
 *   D. hidden point (small ball inside big ball) -> the small one is redundant
 *   E. weighted removal cascade (redundant after a later insertion)
 *   F. N in {4,5,6,8,12,50} x 40 seeds, w = 0 and random -> regular + tiles the kept hull
 * Exit 0 iff every check passes. Built and run by CTest (tests/CMakeLists.txt). */

#include "dt.h"
#include "scplx.h"
#include "gtests.h"
#include "points.h"
#include "convh.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <unistd.h>
#include <sys/wait.h>

/* Regular triangulation of pts (big tetra removed); {0} on error. */
static s_scplx build_rt(const s_points *pts, const double *w, double TOL_dup)
{
    s_dt_builder b = dt_builder_begin(pts, w, TOL_dup, NULL, NULL, NULL, NULL, true);
    if (!b._stack) return (s_scplx){0};
    return dt_builder_end(&b, false, NULL, NULL, 0);
}

/* Deterministic PRNG. */
static unsigned long g_seed = 0x9e3779b97f4a7c15UL;
static void seed_rng(unsigned long s) { g_seed = s ? s : 1UL; }
static double frand01(void)  /* uniform in [0,1) */
{
    g_seed = g_seed * 6364136223846793005UL + 1442695040888963407UL;
    return (double)(g_seed >> 11) / (double)(1UL << 53);
}

static double wt_of(const s_scplx *s, int i)
{
    return s->weights ? s->weights[i] : 0.0;
}

/* --------------------------------------------------------------------------- */
/* (1) brute-force regularity: returns number of violated (tet, point) pairs.   */
static int is_regular_bruteforce(const s_scplx *dt, int verbose)
{
    int violations = 0, ntets = 0;
    for (const s_ncell *t = dt->head; t; t = t->next) {
        ntets++;
        const int *v = t->vertex_id;
        s_point cv[4];
        double  cw[4];
        for (int i = 0; i < 4; i++) {
            cv[i] = dt->points.p[v[i]];
            cw[i] = wt_of(dt, v[i]);
        }
        for (int q = 0; q < dt->points.N; q++) {
            if (q == v[0] || q == v[1] || q == v[2] || q == v[3]) continue;
            int in = test_orthosphere(4, cv, cw, dt->points.p[q], wt_of(dt, q));
            if (in == 1) {
                violations++;
                if (verbose && violations <= 5)
                    fprintf(stderr, "  [regularity] point %d strictly inside "
                            "orthosphere of tet {%d,%d,%d,%d}\n",
                            q, v[0], v[1], v[2], v[3]);
            }
        }
    }
    if (verbose)
        fprintf(stderr, "  (checked %d tets x %d points)\n", ntets, dt->points.N);
    return violations;
}

/* --------------------------------------------------------------------------- */
static s_points make_random_cube(int N)
{
    s_points pts = { .N = N, .p = malloc(sizeof(s_point) * N) };
    for (int i = 0; i < N; i++)
        pts.p[i] = (s_point){{{ frand01(), frand01(), frand01() }}};
    return pts;
}

/* --------------------------------------------------------------------------- */
static int g_fail = 0;
static void check(const char *name, int pass)
{
    printf("  %-46s %s\n", name, pass ? "PASS" : "FAIL");
    if (!pass) g_fail = 1;
}

/* Sum of |tet volume|; equals volume_convhull(points) iff the RT tiles the hull. */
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
/* 1 if the tets fill the convex hull of pts within relative tolerance tol. */
static int tiles_convex_hull(const s_points *pts, const s_scplx *dt, double tol)
{
    s_convh ch;
    if (!convhull_from_points(pts, &ch)) return 0;
    double hv = volume_convhull(&ch);
    double dv = tet_volume_sum(dt);
    free_convhull(&ch);
    return fabs(hv - dv) / hv < tol;
}

/* Fixtures A/B: equal weights -> no point is redundant, the RT is the DT. */
static void fixture_equal_weights(int N, unsigned long seed, double c, const char *tag)
{
    printf("[fixture %s] N=%d weight=%.3g\n", tag, N, c);
    seed_rng(seed);
    s_points pts = make_random_cube(N);

    double *w = malloc(sizeof(double) * N);
    for (int i = 0; i < N; i++) w[i] = c;

    s_scplx dw = build_rt(&pts, w, 1e-9);

    check("weighted (const) DT is regular", is_regular_bruteforce(&dw, 1) == 0);
    check("no points dropped (kept == N)",  dw.points.N == N);
    check("weighted RT tiles the convex hull", tiles_convex_hull(&pts, &dw, 1e-9));

    free_complex(&dw);
    free(w); free(pts.p);
}

/* Fixture C: random small weights -> the complex must be a valid RT. */
static void fixture_random_weighted(int N, unsigned long seed, double wmax)
{
    printf("[fixture C] N=%d weights in [0,%.3g)\n", N, wmax);
    seed_rng(seed);
    s_points pts = make_random_cube(N);
    double *w = malloc(sizeof(double) * N);
    for (int i = 0; i < N; i++) w[i] = wmax * frand01();

    s_scplx dw = build_rt(&pts, w, 1e-9);
    check("random-weighted DT is regular", is_regular_bruteforce(&dw, 1) == 0);

    free_complex(&dw);
    free(w); free(pts.p);
}

/* Fixture D: a small ball strictly inside a big one is redundant (dropped). */
static void fixture_hidden_point(void)
{
    printf("[fixture D] hidden point (small ball inside big ball)\n");
    s_point P[] = {
        {{{ 0.0, 0.0, 0.0 }}},   /* big     r=1.0   -> w=1.00 */
        {{{ 0.1, 0.0, 0.0 }}},   /* hidden  r=0.05  -> w=0.0025 (must drop) */
        {{{ 5.0, 0.0, 0.0 }}},
        {{{ 0.0, 5.0, 0.0 }}},
        {{{ 0.0, 0.0, 5.0 }}},
    };
    double r[] = { 1.0, 0.05, 1.0, 1.0, 1.0 };
    int N = (int)(sizeof(r) / sizeof(r[0]));
    s_points pts = { .N = N, .p = P };
    double *w = malloc(sizeof(double) * N);
    for (int i = 0; i < N; i++) w[i] = r[i] * r[i];

    s_scplx dw = build_rt(&pts, w, 1e-12);
    check("hidden ball dropped (kept == N-1)", dw.points.N == N - 1);
    check("resulting complex is regular",      is_regular_bruteforce(&dw, 1) == 0);

    free_complex(&dw);
    free(w);
}

/* Fixture E: adding a far ball to fixture D's set makes the small ball redundant
 * only AFTER it was inserted, so it must be removed by the flip cascade
 * (flip41 / flip32 / flip44). */
static void fixture_removal_cascade(void)
{
    printf("[fixture E] weighted removal cascade (redundant-after-insertion)\n");
    s_point P[] = {
        {{{ 0.0, 0.0, 0.0 }}}, {{{ 0.1, 0.0, 0.0 }}}, {{{ 5.0, 0.0, 0.0 }}},
        {{{ 0.0, 5.0, 0.0 }}}, {{{ 0.0, 0.0, 5.0 }}}, {{{-5.0,-5.0,-5.0 }}},
    };
    double r[] = { 1.0, 0.05, 1.0, 1.0, 1.0, 1.0 };
    int N = (int)(sizeof(r) / sizeof(r[0]));
    s_points pts = { .N = N, .p = P };
    double *w = malloc(sizeof(double) * N);
    for (int i = 0; i < N; i++) w[i] = r[i] * r[i];

    s_scplx dw = build_rt(&pts, w, 1e-12);
    check("hidden ball removed (kept == N-1)", dw.points.N == N - 1);
    check("resulting complex is regular",      is_regular_bruteforce(&dw, 0) == 0);

    free_complex(&dw);
    free(w);
}

/* Fixture F: many small random sets, where most tets touch 2-3 sentinels and
 * the multi-sentinel reductions (insphere_sentinel, src/dt.c) dominate, plus
 * N = 50 for the hull slivers. Weights 0 (RT == DT) and random in [0, 0.2).
 * Every run must be regular and tile the convex hull of its KEPT points. */
static void fixture_stress(void)
{
    static const int NS[] = { 4, 5, 6, 8, 12, 50 };
    enum { NSEED = 40 };
    printf("[fixture F] N in {4,5,6,8,12,50} x %d seeds x {w = 0, random w}\n", NSEED);
    int n_fail = 0;
    for (unsigned ni = 0; ni < sizeof NS / sizeof NS[0]; ni++)
    for (int seed = 1; seed <= NSEED; seed++)
    for (int wmode = 0; wmode < 2; wmode++) {
        int N = NS[ni];
        seed_rng((unsigned long)(seed*8191 + N*131 + wmode) * 2654435761u + 1u);
        s_points pts = make_random_cube(N);
        double *w = malloc(sizeof(double) * N);
        for (int i = 0; i < N; i++) w[i] = wmode ? 0.2 * frand01() : 0.0;

        s_scplx dt = build_rt(&pts, w, 1e-12);
        int ok = is_regular_bruteforce(&dt, 0) == 0;
        if (dt.points.N >= 4) ok = ok && tiles_convex_hull(&dt.points, &dt, 1e-9);
        if (!ok) {
            n_fail++;
            printf("  FAIL N=%d seed=%d wmode=%d (kept %d)\n", N, seed, wmode, dt.points.N);
        }
        free_complex(&dt);
        free(w); free(pts.p);
    }
    check("every run regular and tiling the kept hull", n_fail == 0);
}

static void thunk_A(void) { fixture_equal_weights(60, 12345, 0.0, "A"); }
static void thunk_B(void) { fixture_equal_weights(60, 12345, 0.3, "B"); }
static void thunk_C1(void){ fixture_random_weighted(80, 999, 0.01); }
static void thunk_C2(void){ fixture_random_weighted(80, 999, 0.05); }
static void thunk_D(void) { fixture_hidden_point(); }
static void thunk_E(void) { fixture_removal_cascade(); }
static void thunk_F(void) { fixture_stress(); }

/* Run one fixture in a child process: a crash fails that fixture only. */
static int run_forked(void (*fn)(void))
{
    fflush(NULL);
    pid_t pid = fork();
    if (pid < 0) { perror("fork"); return 2; }
    if (pid == 0) { fn(); _exit(g_fail ? 1 : 0); }
    int st = 0;
    waitpid(pid, &st, 0);
    if (WIFSIGNALED(st)) {
        printf("  ** fixture CRASHED (signal %d) **\n", WTERMSIG(st));
        return 1;
    }
    return WIFEXITED(st) ? WEXITSTATUS(st) : 2;
}

int main(void)
{
    setvbuf(stdout, NULL, _IONBF, 0);   /* unbuffered: keep order vs stderr, survive crashes */
    printf("=== rt_validate ===\n");
    void (*fixtures[])(void) = { thunk_A, thunk_B, thunk_C1, thunk_C2, thunk_D, thunk_E, thunk_F };
    int fail = 0;
    for (int i = 0; i < (int)(sizeof(fixtures) / sizeof(fixtures[0])); i++)
        if (run_forked(fixtures[i]) != 0) fail = 1;

    printf("\n=== %s ===\n", fail ? "FAILED" : "all checks passed");
    return fail;
}
