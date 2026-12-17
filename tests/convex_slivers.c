/* Convex domains with sliver facets and seeds at rounding distance from them:
 * every diagram builds (except as below), the cell volumes sum to the hull
 * volume, and a sliver cell of about 4e-21 is not dropped. Inputs are generated (fixed LCG and
 * random rotation), each case named by family and instance:
 *   chamfer 58: cube with the edge x=y=1 chamfered by 1e-11, seeds near it
 *   cyl 35, 57, 65: prism whose rim has vertex pairs 1e-9 .. 1e-11 apart
 *   mirror 7: dyadic weighted seeds and mirror copies outside the cube, rotated:
 *     cells may get facets thinner than double precision, so the diagram may fail
 *     (loudly); if it succeeds it must pass the checks
 *   mirror 2, 5: the same, not rotated: the twins' bisectors hold the facet z=-1,
 *     every twin cell must be empty
 *   diag 1: dyadic weighted seeds and their x<->y swaps; the bisectors x=y hold
 *     two cube edges, each pair of cells must have the same volume
 * Built and run by CTest. Exit 0 = all pass. */

#include "vor3d.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

static unsigned long long rs = 1;
static double U(void)
{
    rs = rs * 6364136223846793005ULL + 1442695040888963407ULL;
    return (double)(rs >> 11) / 9007199254740992.0;
}
static double R(double a, double b) { return a + (b - a) * U(); }

static double M[3][3]; static int rotate;
static void new_rot(void)
{
    double q[4], n = 0; for (int k = 0; k < 4; k++) { q[k] = R(-1, 1); n += q[k]*q[k]; }
    n = sqrt(n); for (int k = 0; k < 4; k++) q[k] /= n;
    double a = q[0], b = q[1], c = q[2], d = q[3];
    double m[3][3] = {{a*a+b*b-c*c-d*d, 2*(b*c-a*d), 2*(b*d+a*c)},
                      {2*(b*c+a*d), a*a-b*b+c*c-d*d, 2*(c*d-a*b)},
                      {2*(b*d-a*c), 2*(c*d+a*b), a*a-b*b-c*c+d*d}};
    memcpy(M, m, sizeof M);
}
static s_point P(double x, double y, double z)
{
    if (!rotate) return (s_point){{{x, y, z}}};
    return (s_point){{{M[0][0]*x+M[0][1]*y+M[0][2]*z, M[1][0]*x+M[1][1]*y+M[1][2]*z,
                       M[2][0]*x+M[2][1]*y+M[2][2]*z}}};
}

#define MAXP 256
static s_point dp[MAXP], sp[MAXP]; static double sw[MAXP]; static int nd, ns, weighted;
static int twin[MAXP];          /* mirror: 1 for an outside copy */
static void D(double x, double y, double z) { dp[nd++] = P(x, y, z); }
static void S(double x, double y, double z) { sw[ns] = weighted ? R(0, 0.02) : 0; sp[ns++] = P(x, y, z); }

static void build(const char *fam, int i)
{
    nd = ns = 0; memset(twin, 0, sizeof twin); rs = 1000003ULL * (unsigned long long)(i + 1); U(); U();
    rotate = (i % 4) != 0; weighted = (i % 2) == 1; new_rot();
    if (!strcmp(fam, "chamfer")) {
        double w = pow(10, -(3 + i % 10));
        for (int k = 0; k < 8; k++) {
            double x = k&1 ? 1 : -1, y = k&2 ? 1 : -1, z = k&4 ? 1 : -1;
            if (x > 0 && y > 0) { D(1 - w, 1, z); D(1, 1 - w, z); } else D(x, y, z);
        }
        for (int k = 0; k < 40; k++) S(R(-1, 1), R(-1, 1), R(-1, 1));
        for (int k = 0; k < 20; k++) { double t = R(0, 3*w); S(1 - t*R(0,1), 1 - t*R(0,1), R(-1, 1)); }
    } else if (!strcmp(fam, "cyl")) {
        double e = pow(10, -(4 + i % 10)); int n = 40;
        for (int k = 0; k < n; k++) for (int h = 0; h < 2; h++) {
            double t = 2*M_PI*k/n;
            D(cos(t), sin(t), h ? 1 : -1);
            if (k % 3 == 0) D(cos(t + e), sin(t + e), h ? 1 : -1);
        }
        for (int k = 0; k < 60; ) { double x = R(-1,1), y = R(-1,1); if (x*x+y*y < 1) { S(x, y, R(-1, 1)); k++; } }
        for (int k = 0; k < 20; k++) {
            double t = 2*M_PI*(3*(k%13))/n + R(0, e), r = 1 - R(0, 1e-3);
            S(r*cos(t), r*sin(t), R(-1, 1));
        }
    } else if (!strcmp(fam, "mirror")) {
        rotate = (i % 4) == 3;
        for (int k = 0; k < 8; k++) D(k&1 ? 1 : -1, k&2 ? 1 : -1, k&4 ? 1 : -1);
        for (int k = 0; k < 30; k++) {
            double x = ldexp(floor(R(-1, 1) * 1048576), -20), y = ldexp(floor(R(-1, 1) * 1048576), -20);
            double z = ldexp(floor(R(-1, 1) * 1048576), -20);
            S(x, y, z);
            if (k % 2) { sw[ns] = sw[ns-1]; twin[ns] = 1; sp[ns++] = P(x, y, -2 - z); }
        }
    } else if (!strcmp(fam, "diag")) {
        rotate = (i % 4) == 3;
        for (int k = 0; k < 8; k++) D(k&1 ? 1 : -1, k&2 ? 1 : -1, k&4 ? 1 : -1);
        for (int k = 0; k < 15; k++) {
            double x = ldexp(floor(R(-1, 1) * 1048576), -20), y = ldexp(floor(R(-1, 1) * 1048576), -20);
            double z = ldexp(floor(R(-1, 1) * 1048576), -20);
            S(x, y, z); sw[ns] = sw[ns-1]; sp[ns++] = P(y, x, z);
        }
    }
}

/* cell: input seed whose cell must have positive volume, -1 none. may_fail: a
 * diagram that is not returned is allowed. */
static int run(const char *fam, int i, int cell, int may_fail)
{
    build(fam, i);
    s_points dpts = { nd, dp }, spts = { ns, sp };
    s_vor3d_domain dom = vor3d_domain_from_points(&dpts);
    if (!vor3d_domain_is_valid(&dom) || !dom.is_convex) {
        printf("%s %d: domain FAIL\n", fam, i);
        free_vor3d_domain(&dom);
        return 1;
    }
    int kept[MAXP];
    s_vdiagram vd = vdiagram_from_seeds(NULL, &dom, &spts, weighted ? sw : NULL, kept);
    int fail = 0;
    if (!vdiagram_is_valid(&vd) && may_fail) {
        printf("%s %d: no diagram (allowed)\n", fam, i);
        free_vor3d_domain(&dom);
        return 0;
    }
    if (!vdiagram_is_valid(&vd) || !(fabs(vdiagram_vol_rel_err(&vd)) <= 1e-6)) {
        printf("%s %d: diagram FAIL (valid %d, vol_rel_err %.3e)\n", fam, i,
               vdiagram_is_valid(&vd), vdiagram_is_valid(&vd) ? vdiagram_vol_rel_err(&vd) : 0.0);
        fail = 1;
    } else if (cell >= 0 && !(kept[cell] >= 0 && vd.vcells[kept[cell]].volume > 0)) {
        printf("%s %d: cell %d is empty\n", fam, i, cell);
        fail = 1;
    } else if (!strcmp(fam, "mirror") && !rotate) {
        for (int k = 0; k < ns && !fail; k++)
            if (twin[k] && kept[k] >= 0 && vd.vcells[kept[k]].volume != 0) {
                printf("%s %d: twin cell %d not empty\n", fam, i, k);
                fail = 1;
            }
    } else if (!strcmp(fam, "diag") && !rotate) {
        for (int k = 0; k + 1 < ns && !fail; k += 2) {
            double a = kept[k] >= 0 ? vd.vcells[kept[k]].volume : 0;
            double b = kept[k+1] >= 0 ? vd.vcells[kept[k+1]].volume : 0;
            if (!(fabs(a - b) <= 1e-12 * fmax(a, b))) {
                printf("%s %d: cells %d, %d differ (%.17g, %.17g)\n", fam, i, k, k + 1, a, b);
                fail = 1;
            }
        }
    }
    if (!fail) printf("%s %d: ok (%d seeds, vol_rel_err %.2e)\n", fam, i, ns, vdiagram_vol_rel_err(&vd));
    if (vdiagram_is_valid(&vd)) free_vdiagram(&vd);
    free_vor3d_domain(&dom);
    return fail;
}

int main(void)
{
    int fail = 0;
    fail += run("chamfer", 58, -1, 0);
    fail += run("cyl", 35, -1, 0);
    fail += run("cyl", 57, -1, 0);
    fail += run("cyl", 65, -1, 0);
    fail += run("mirror", 7, 35, 1);
    fail += run("mirror", 2, -1, 0);
    fail += run("mirror", 5, -1, 0);
    fail += run("diag", 1, -1, 0);
    printf("%s\n", fail ? "FAIL" : "all pass");
    return fail != 0;
}
