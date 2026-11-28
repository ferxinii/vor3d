/* -----------------------------------------------------------------------------
 * volsph_contrib.c -- Phase 8 tests for per-ball union-volume contributions.
 * See PLAN_REGULAR_DT.md section 6 (Phase 8).
 *
 * Includes src/volsph.c directly so the tests can reach the static helper
 * tet_volume_split_power (the A.26 identity is the primary swap-catcher and
 * must be checked in isolation).  The archive's volsph.o is NOT pulled by the
 * linker because this TU already defines every volume_* symbol.
 *
 * Tests:
 *   (1) A.26 identity: sum_i F_i == vol(tet) on random non-degenerate in-K tets.
 *   (2) sum_i contrib[i] == volume_union_spheres total, on random ball sets.
 *   (3) isolated ball -> contrib == volume_sphere; hidden ball -> contrib == 0.
 *   (4) per-ball Monte Carlo (smallest power distance attribution) ~0.3%.
 *
 * Built and run by CTest (tests/CMakeLists.txt).
 * --------------------------------------------------------------------------- */

#include "../src/volsph.c"
#include "dynarray.h"
#include <stdio.h>

#define TOL_DUP  1e-12

/* --- deterministic PRNG ----------------------------------------------------- */
static unsigned long g_seed = 0x243f6a8885a308d3UL;
static double frand01(void)
{
    g_seed = g_seed * 6364136223846793005UL + 1442695040888963407UL;
    return (double)(g_seed >> 11) / (double)(1UL << 53);
}
static double frand(double lo, double hi) { return lo + (hi - lo) * frand01(); }

static int g_fail = 0;
#define CHECK(cond, ...) do { if (!(cond)) { printf("  FAIL: "); \
    printf(__VA_ARGS__); printf("\n"); g_fail++; } } while (0)

/* Orthocenter power test: is the tet in K (orthoradius^2 <= 0)?  Solves the
 * 3x3 power-equidistant system in local coords at c[0]. */
static int tet_in_K(const s_point c[4], const double r[4])
{
    double A[3][3], b[3];
    for (int i = 0; i < 3; i++) {
        s_point e = subtract_points(c[i+1], c[0]);
        A[i][0] = 2*e.x; A[i][1] = 2*e.y; A[i][2] = 2*e.z;
        b[i] = dot_prod(e, e) - (r[i+1]*r[i+1] - r[0]*r[0]);
    }
    double x[3];
    if (solve_3x3_ppivot(A, b, x) != 3) return 0;   /* degenerate */
    double orthorad2 = x[0]*x[0] + x[1]*x[1] + x[2]*x[2] - r[0]*r[0];
    return orthorad2 <= 0.0;
}

/* ---- (1) A.26 identity ----------------------------------------------------- */
static void test_A26(void)
{
    printf("[A.26] sum_i vol_F[i] == vol(tet) on random in-K tets\n");
    int tested = 0, worst_at = -1;
    double worst = 0.0;
    for (int trial = 0; trial < 200000 && tested < 5000; trial++) {
        s_point c[4];
        for (int v = 0; v < 4; v++)
            c[v] = (s_point){{{ frand(-1,1), frand(-1,1), frand(-1,1) }}};
        double vol = fabs(signed_volume_tetra(c));
        if (vol < 0.02) continue;                 /* skip near-degenerate tets */
        double r[4];
        for (int v = 0; v < 4; v++) r[v] = frand(0.9, 1.6);
        if (!tet_in_K(c, r)) continue;

        double F[4];
        tet_volume_split_power(c, r, F);
        double s = F[0] + F[1] + F[2] + F[3];
        double rel = fabs(s - vol) / vol;
        if (rel > worst) { worst = rel; worst_at = tested; }
        tested++;
    }
    printf("  tested %d in-K tets, worst rel error %.3e (trial %d)\n",
           tested, worst, worst_at);
    CHECK(tested > 500, "too few in-K tets sampled (%d)", tested);
    CHECK(worst < 1e-9, "A.26 identity violated (worst rel %.3e)", worst);
}

/* Per-ball Monte Carlo: attribute each union hit to the ball of smallest power
 * distance (Laguerre partition).  out_vol[i] = box_vol * hits_i / N_samples. */
static void mc_contrib(const s_points *centers, const double *radii,
                       int N_samples, double *out_vol)
{
    int N = centers->N;
    double lo[3], hi[3];
    for (int k = 0; k < 3; k++) { lo[k] = 1e300; hi[k] = -1e300; }
    for (int i = 0; i < N; i++)
        for (int k = 0; k < 3; k++) {
            lo[k] = fmin(lo[k], centers->p[i].coords[k] - radii[i]);
            hi[k] = fmax(hi[k], centers->p[i].coords[k] + radii[i]);
        }
    double L[3], box_vol = 1.0;
    for (int k = 0; k < 3; k++) { L[k] = hi[k] - lo[k]; box_vol *= L[k]; }

    long *hits = calloc(N, sizeof(long));
    for (int s = 0; s < N_samples; s++) {
        double x[3];
        for (int k = 0; k < 3; k++) x[k] = lo[k] + L[k] * frand01();
        int best = -1; double best_pow = 0.0;
        for (int i = 0; i < N; i++) {
            double d2 = 0.0;
            for (int k = 0; k < 3; k++) {
                double dk = x[k] - centers->p[i].coords[k];
                d2 += dk * dk;
            }
            double pw = d2 - radii[i]*radii[i];     /* power distance */
            if (pw < 0.0 && (best < 0 || pw < best_pow)) { best = i; best_pow = pw; }
        }
        if (best >= 0) hits[best]++;
    }
    for (int i = 0; i < N; i++) out_vol[i] = box_vol * ((double)hits[i] / N_samples);
    free(hits);
}

/* ---- (2) sum_i contrib == total, and per-ball non-negativity --------------- */
static void test_sum_and_nonneg(void)
{
    printf("[sum] sum_i contrib[i] == volume_union_spheres, contrib >= 0\n");
    int Ns[] = {4, 6, 10, 20};
    double worst_sum = 0.0, worst_neg = 0.0;
    for (int ni = 0; ni < 4; ni++) {
        int N = Ns[ni];
        for (int seed = 0; seed < 30; seed++) {
            s_point *c = malloc(N * sizeof(s_point));
            double  *r = malloc(N * sizeof(double));
            for (int i = 0; i < N; i++) {
                c[i] = (s_point){{{ frand(-3,3), frand(-3,3), frand(-3,3) }}};
                r[i] = frand(0.8, 1.8);       /* overlapping balls */
            }
            s_points pts = { N, c };
            double total = volume_union_spheres(&pts, r, &(s_vor3d_opts){ .tol_dup = TOL_DUP }, NULL);
            double *contrib = malloc(N * sizeof(double));
            volume_union_spheres(&pts, r, &(s_vor3d_opts){ .tol_dup = TOL_DUP }, contrib);
            double s = 0.0, minc = 0.0;
            for (int i = 0; i < N; i++) { s += contrib[i]; if (contrib[i] < minc) minc = contrib[i]; }
            double rel = fabs(s - total) / fmax(total, 1e-10);
            if (rel > worst_sum) worst_sum = rel;
            /* allow tiny rounding negatives, scaled by a unit ball volume */
            double negrel = -minc / volume_sphere(1.0);
            if (negrel > worst_neg) worst_neg = negrel;
            free(c); free(r); free(contrib);
        }
    }
    printf("  worst |sum-total|/total = %.3e ; worst negative (unit-ball frac) = %.3e\n",
           worst_sum, worst_neg);
    CHECK(worst_sum < 1e-9, "sum != total (worst rel %.3e)", worst_sum);
    CHECK(worst_neg < 1e-6, "contribution went negative (%.3e of a unit ball)", worst_neg);
}

/* ---- (3) isolated ball == Vsphere ; hidden ball == 0 ----------------------- */
static void test_isolated_hidden(void)
{
    printf("[iso/hidden] isolated -> Vsphere ; contained -> 0\n");

    /* Four far-apart balls: each contrib == its own sphere volume. */
    {
        s_point c[4] = { {{{0,0,0}}}, {{{20,0,0}}}, {{{0,20,0}}}, {{{0,0,20}}} };
        double  r[4] = { 1.0, 1.3, 0.7, 1.1 };
        s_points pts = { 4, c };
        double contrib[4];
        volume_union_spheres(&pts, r, &(s_vor3d_opts){ .tol_dup = TOL_DUP }, contrib);
        for (int i = 0; i < 4; i++)
            CHECK(fabs(contrib[i] - volume_sphere(r[i])) < 1e-11,
                  "isolated ball %d: got %.15f want %.15f", i, contrib[i], volume_sphere(r[i]));
    }

    /* One big ball with a small ball fully inside it + two far balls.  The
     * hidden ball contributes 0; the big ball keeps its full sphere volume. */
    {
        s_point c[4] = { {{{0,0,0}}}, {{{0.1,0,0}}}, {{{30,0,0}}}, {{{0,30,0}}} };
        double  r[4] = { 3.0, 0.4, 1.0, 1.2 };
        s_points pts = { 4, c };
        double contrib[4];
        volume_union_spheres(&pts, r, &(s_vor3d_opts){ .tol_dup = TOL_DUP }, contrib);
        CHECK(fabs(contrib[1]) < 1e-11, "hidden ball contrib %.3e (want 0)", contrib[1]);
        CHECK(fabs(contrib[0] - volume_sphere(3.0)) < 1e-11,
              "container ball: got %.15f want %.15f", contrib[0], volume_sphere(3.0));
    }
}

/* ---- (4) per-ball Monte Carlo vs analytic contributions -------------------- */
static void test_montecarlo(void)
{
    printf("[MC] per-ball contribution vs smallest-power-distance sampling\n");
    const int N = 8, N_MC = 6000000;
    s_point c[8]; double r[8];
    for (int i = 0; i < N; i++) {
        c[i] = (s_point){{{ frand(-1.5,1.5), frand(-1.5,1.5), frand(-1.5,1.5) }}};
        r[i] = frand(1.0, 1.6);
    }
    s_points pts = { N, c };
    double contrib[8], mc[8];
    volume_union_spheres(&pts, r, &(s_vor3d_opts){ .tol_dup = TOL_DUP }, contrib);
    mc_contrib(&pts, r, N_MC, mc);

    double total = 0.0; for (int i = 0; i < N; i++) total += contrib[i];
    double worst = 0.0;
    for (int i = 0; i < N; i++) {
        double rel = fabs(contrib[i] - mc[i]) / fmax(contrib[i], 1e-10);
        printf("    ball %d: analytic %.5f  mc %.5f  rel %.2e\n", i, contrib[i], mc[i], rel);
        /* only assert on balls with a meaningful share (MC noise dominates tiny ones) */
        if (contrib[i] > 0.05 * total && rel > worst) worst = rel;
    }
    printf("  worst rel (balls > 5%% of total): %.2e\n", worst);
    CHECK(worst < 0.02, "per-ball MC mismatch (worst rel %.2e)", worst);
}

/* ---- (5) small-N (2,3) branches: sum == analytic union total --------------- */
static void test_small_n(void)
{
    printf("[small-N] N=2 and N=3 analytic split: sum == total, and N=3 vs MC\n");
    double worst2 = 0.0, worst3 = 0.0;
    for (int seed = 0; seed < 200; seed++) {
        /* N=2 */
        {
            s_point c[2] = { {{{ frand(-2,2), frand(-2,2), frand(-2,2) }}},
                             {{{ frand(-2,2), frand(-2,2), frand(-2,2) }}} };
            double  r[2] = { frand(0.6, 1.8), frand(0.6, 1.8) };
            s_points pts = { 2, c };
            double total = volume_union_spheres(&pts, r, &(s_vor3d_opts){ .tol_dup = TOL_DUP }, NULL);
            double ctr[2]; volume_union_spheres(&pts, r, &(s_vor3d_opts){ .tol_dup = TOL_DUP }, ctr);
            double rel = fabs(ctr[0] + ctr[1] - total) / fmax(total, 1e-10);
            if (rel > worst2) worst2 = rel;
        }
        /* N=3 */
        {
            s_point c[3] = { {{{ frand(-2,2), frand(-2,2), frand(-2,2) }}},
                             {{{ frand(-2,2), frand(-2,2), frand(-2,2) }}},
                             {{{ frand(-2,2), frand(-2,2), frand(-2,2) }}} };
            double  r[3] = { frand(0.8, 1.8), frand(0.8, 1.8), frand(0.8, 1.8) };
            s_points pts = { 3, c };
            double total = volume_union_spheres(&pts, r, &(s_vor3d_opts){ .tol_dup = TOL_DUP }, NULL);
            double ctr[3]; volume_union_spheres(&pts, r, &(s_vor3d_opts){ .tol_dup = TOL_DUP }, ctr);
            double rel = fabs(ctr[0] + ctr[1] + ctr[2] - total) / fmax(total, 1e-10);
            if (rel > worst3) worst3 = rel;
        }
    }
    printf("  worst rel: N=2 %.3e, N=3 %.3e (both analytic term-by-term)\n",
           worst2, worst3);
    CHECK(worst2 < 1e-12, "N=2 split != analytic union (%.3e)", worst2);
    CHECK(worst3 < 1e-10, "N=3 split != analytic union (%.3e)", worst3);

    /* Per-ball power-partition correctness for N=3 (overlapping triple), vs MC. */
    {
        s_point c[3] = { {{{0,0,0}}}, {{{1.1,0,0}}}, {{{0.5,1.0,0}}} };
        double  r[3] = { 1.2, 1.0, 1.1 };
        s_points pts = { 3, c };
        double ctr[3], mc[3];
        volume_union_spheres(&pts, r, &(s_vor3d_opts){ .tol_dup = TOL_DUP }, ctr);
        mc_contrib(&pts, r, 6000000, mc);
        double worst = 0.0;
        for (int i = 0; i < 3; i++) {
            double rel = fabs(ctr[i] - mc[i]) / fmax(ctr[i], 1e-10);
            printf("    N=3 ball %d: analytic %.5f  mc %.5f  rel %.2e\n", i, ctr[i], mc[i], rel);
            if (rel > worst) worst = rel;
        }
        CHECK(worst < 0.02, "N=3 per-ball MC mismatch (worst rel %.2e)", worst);
    }
}

int main(void)
{
    printf("=== Phase 8 per-ball contribution tests ===\n");
    test_A26();
    test_small_n();
    test_sum_and_nonneg();
    test_isolated_hidden();
    test_montecarlo();
    if (g_fail == 0) printf("\nALL PASS\n");
    else             printf("\n%d FAILURES\n", g_fail);
    return g_fail ? 1 : 0;
}
