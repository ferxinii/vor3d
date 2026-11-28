/* Unit tests for orient3d_dd (robust sign of det3(a-b, c-d, e-f)),
 * external/geometry/external/robust_predicates/voronoi_predicates.cpp.
 *
 * Reference: exact __int128 evaluation on integer-valued double inputs
 * (differences and the 3x3 determinant fit comfortably in 128 bits for
 * coordinates up to 2^31).  Also checks the identity
 * orient3d(a,b,c,d) == orient3d_dd(a,d, b,d, c,d) on random real doubles,
 * antisymmetry, exact-zero detection on dependent rows, and adversarial
 * near-degenerate big-coordinate cases where naive double arithmetic loses
 * all significant digits (forces the exact stage).
 *
 * Built and run by CTest (tests/CMakeLists.txt).
 */
#include <stdio.h>
#include <stdlib.h>
#include <assert.h>
#include "predicates_basic.h"   /* orient3d, orient3d_dd */

static int n_checks = 0;
static int n_fails  = 0;

#define CHECK(cond, msg) do { \
    n_checks++; \
    if (!(cond)) { n_fails++; printf("FAIL: %s (line %d)\n", msg, __LINE__); } \
} while (0)

/* Deterministic LCG so failures are reproducible */
static unsigned long long lcg_state = 88172645463325252ULL;
static unsigned long long lcg(void)
{
    lcg_state = lcg_state * 6364136223846793005ULL + 1442695040888963407ULL;
    return lcg_state;
}
static double rnd_real(void)   /* uniform-ish in [-1, 1] */
{
    return ((double)(lcg() >> 11) / 9007199254740992.0) * 2.0 - 1.0;
}
static long long rnd_int(long long range)   /* integer in [-range, range] */
{
    return (long long)(lcg() % (unsigned long long)(2*range + 1)) - range;
}

/* Exact sign of det3(a-b, c-d, e-f) for integer-valued inputs */
static int exact_sign_int(const long long a[3], const long long b[3],
                          const long long c[3], const long long d[3],
                          const long long e[3], const long long f[3])
{
    __int128 r0[3], r1[3], r2[3];
    for (int i = 0; i < 3; i++) {
        r0[i] = (__int128)a[i] - b[i];
        r1[i] = (__int128)c[i] - d[i];
        r2[i] = (__int128)e[i] - f[i];
    }
    __int128 det = r0[0]*(r1[1]*r2[2] - r1[2]*r2[1])
                 - r0[1]*(r1[0]*r2[2] - r1[2]*r2[0])
                 + r0[2]*(r1[0]*r2[1] - r1[1]*r2[0]);
    return (det > 0) - (det < 0);
}

static int dd_int(const long long a[3], const long long b[3],
                  const long long c[3], const long long d[3],
                  const long long e[3], const long long f[3])
{
    return orient3d_dd((double)a[0], (double)a[1], (double)a[2],
                       (double)b[0], (double)b[1], (double)b[2],
                       (double)c[0], (double)c[1], (double)c[2],
                       (double)d[0], (double)d[1], (double)d[2],
                       (double)e[0], (double)e[1], (double)e[2],
                       (double)f[0], (double)f[1], (double)f[2]);
}

static void fill_rnd(long long p[3], long long range)
{
    p[0] = rnd_int(range); p[1] = rnd_int(range); p[2] = rnd_int(range);
}

int main(void)
{
    /* ---- 1. Hand cases ---- */
    {
        /* rows = unit axes: det = +1 */
        CHECK(orient3d_dd(1,0,0, 0,0,0,  0,1,0, 0,0,0,  0,0,1, 0,0,0) == 1,
              "unit axes give +1");
        /* swap two rows: -1 */
        CHECK(orient3d_dd(0,1,0, 0,0,0,  1,0,0, 0,0,0,  0,0,1, 0,0,0) == -1,
              "row swap gives -1");
        /* negate one difference by swapping its endpoints: -1 */
        CHECK(orient3d_dd(0,0,0, 1,0,0,  0,1,0, 0,0,0,  0,0,1, 0,0,0) == -1,
              "endpoint swap negates");
        /* dependent rows (r2 = r0 + r1): 0 */
        CHECK(orient3d_dd(1,0,0, 0,0,0,  0,1,0, 0,0,0,  1,1,0, 0,0,0) == 0,
              "dependent rows give 0");
        /* zero row: 0 */
        CHECK(orient3d_dd(5,7,9, 5,7,9,  0,1,0, 0,0,0,  0,0,1, 0,0,0) == 0,
              "zero row gives 0");
        /* translation invariance of a pair: (a+t)-(b+t) == a-b */
        CHECK(orient3d_dd(1e9+1,1e9,1e9, 1e9,1e9,1e9,
                          0,1,0, 0,0,0,  0,0,1, 0,0,0) == 1,
              "translated pair unchanged");
    }

    /* ---- 2. Identity with orient3d on random real doubles ---- */
    for (int it = 0; it < 200000; it++) {
        double p[4][3];
        for (int i = 0; i < 4; i++)
            for (int j = 0; j < 3; j++) p[i][j] = rnd_real();
        int o3 = orient3d(p[0][0],p[0][1],p[0][2], p[1][0],p[1][1],p[1][2],
                          p[2][0],p[2][1],p[2][2], p[3][0],p[3][1],p[3][2]);
        int dd = orient3d_dd(p[0][0],p[0][1],p[0][2], p[3][0],p[3][1],p[3][2],
                             p[1][0],p[1][1],p[1][2], p[3][0],p[3][1],p[3][2],
                             p[2][0],p[2][1],p[2][2], p[3][0],p[3][1],p[3][2]);
        if (o3 != dd) {
            CHECK(0, "orient3d identity");
            printf("  at iter %d: orient3d=%d dd=%d\n", it, o3, dd);
            break;
        }
        n_checks++;
    }

    /* ---- 3. Random integer inputs vs exact __int128 reference ---- */
    {
        int bad = 0;
        for (int it = 0; it < 200000 && !bad; it++) {
            long long a[3],b[3],c[3],d[3],e[3],f[3];
            long long range = (it % 2) ? 1000 : (1LL<<30);
            fill_rnd(a,range); fill_rnd(b,range); fill_rnd(c,range);
            fill_rnd(d,range); fill_rnd(e,range); fill_rnd(f,range);
            if (dd_int(a,b,c,d,e,f) != exact_sign_int(a,b,c,d,e,f)) {
                CHECK(0, "random integer vs exact");
                printf("  at iter %d\n", it);
                bad = 1;
            }
            n_checks++;
        }
    }

    /* ---- 4. Antisymmetry on random integer inputs ---- */
    for (int it = 0; it < 20000; it++) {
        long long a[3],b[3],c[3],d[3],e[3],f[3];
        fill_rnd(a,1000); fill_rnd(b,1000); fill_rnd(c,1000);
        fill_rnd(d,1000); fill_rnd(e,1000); fill_rnd(f,1000);
        int s = dd_int(a,b,c,d,e,f);
        CHECK(dd_int(c,d,a,b,e,f) == -s, "row swap antisymmetry");
        CHECK(dd_int(b,a,c,d,e,f) == -s, "endpoint swap antisymmetry");
    }

    /* ---- 5. Adversarial near-degenerate: r2 = r0 + r1 + tiny bump, big
     * coordinates.  Naive double evaluation has terms ~2^90 cancelling to
     * ~2^30: the floating-point filter MUST fail and the exact stage MUST
     * answer.  Reference: exact __int128. ---- */
    {
        long long zero[3] = {0,0,0};
        int nz = 0;
        for (int it = 0; it < 20000; it++) {
            long long a[3], c[3], e[3];
            fill_rnd(a, 1LL<<30);
            fill_rnd(c, 1LL<<30);
            long long bump = rnd_int(1);   /* -1, 0, +1 */
            int axis = (int)(lcg() % 3);
            for (int i = 0; i < 3; i++) e[i] = a[i] + c[i];
            e[axis] += bump;
            int ref = exact_sign_int(a,zero,c,zero,e,zero);
            int got = dd_int(a,zero,c,zero,e,zero);
            if (got != ref) {
                CHECK(0, "adversarial near-degenerate");
                printf("  at iter %d: got=%d ref=%d bump=%lld axis=%d\n",
                       it, got, ref, bump, axis);
                break;
            }
            n_checks++;
            if (ref == 0) nz++;
        }
        CHECK(nz > 5000, "degenerate cases actually exercised");
    }

    /* ---- 6. Sentinel-scale mix: two rows from unit-box points, one row a
     * difference of huge sentinel-like coordinates (the Case D shape
     * det3(F1-o, F2-o, s-t)).  Integer-valued, vs exact reference. ---- */
    for (int it = 0; it < 20000; it++) {
        long long F1[3], F2[3], o[3], s[3], t[3];
        fill_rnd(F1,1000); fill_rnd(F2,1000); fill_rnd(o,1000);
        fill_rnd(s,1LL<<40); fill_rnd(t,1LL<<40);
        int ref = exact_sign_int(F1,o,F2,o,s,t);
        int got = dd_int(F1,o,F2,o,s,t);
        if (got != ref) {
            CHECK(0, "sentinel-scale mixed magnitudes");
            printf("  at iter %d: got=%d ref=%d\n", it, got, ref);
            break;
        }
        n_checks++;
    }

    printf("%d checks, %d failures\n", n_checks, n_fails);
    if (n_fails == 0) printf("ALL TESTS PASSED\n");
    return n_fails ? 1 : 0;
}
