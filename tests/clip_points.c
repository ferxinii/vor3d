/* Coordinates of the clip's vertices when the planes that meet there are nearly
 * parallel (vertices the exact tests keep must neither be dropped nor misplaced).
 *   mirror  seeds and their mirror images across the plane x = y, in domains with
 *           edges in that plane, rotated: edges nearly IN a bisector; weighted too
 *   thin    3 seeds, two of them 1e-16..1e-11 apart: ill conditioned Voronoi lines
 *   lattice 6^3 rotated lattice in a cube: nearly flat Delaunay tets
 * Domains: cube (convex route) and L-shape (non-convex route).
 * Each diagram must exist and its cells must add up to the volume of the domain.
 * Skipped: domains with a tet that the rounding of Steiner points makes flat or
 * inverted (not a defect of the clip); at most half of the runs of a mode.
 *
 * Built and run by CTest (tests/CMakeLists.txt). Exit 0 = all pass. */

#include "vor3d.h"
#include "scplx.h"
#include "gtests.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#define MAX_SEEDS 256
#define VOL_TOL 1e-12

enum { MIRROR_CUBE, MIRROR_L, THIN_CUBE, MIRROR_CUBE_W, LATTICE_CUBE, N_MODES };
static const char *NAME[N_MODES] = { "mirror cube", "mirror L", "thin cube", "mirror cube weighted",
                                     "lattice cube" };

static unsigned long long rng;
static double rnd(void)
{
    rng ^= rng << 13; rng ^= rng >> 7; rng ^= rng << 17;
    return (double)(rng >> 11) * 0x1p-53;
}

static double ang[3];
static s_point rot(double x, double y, double z)
{
    double t;
    t = cos(ang[0])*x - sin(ang[0])*y; y = sin(ang[0])*x + cos(ang[0])*y; x = t;
    t = cos(ang[1])*y - sin(ang[1])*z; z = sin(ang[1])*y + cos(ang[1])*z; y = t;
    t = cos(ang[2])*z - sin(ang[2])*x; x = sin(ang[2])*z + cos(ang[2])*x; z = t;
    return (s_point){ .x = x, .y = y, .z = z };
}

static s_vor3d_domain make_cube(void)
{
    s_point B[8];
    for (int i = 0; i < 8; i++) B[i] = rot(i & 1, i >> 1 & 1, i >> 2);
    s_points bp = { 8, B };
    return vor3d_domain_from_points(&bp);
}

/* Prism of height 1 over an L: the plane x = y contains its reentrant edge. */
static s_vor3d_domain make_lshape(void)
{
    static const int XY[6][2] = { {0,0}, {2,0}, {2,1}, {1,1}, {1,2}, {0,2} };
    s_point P[12];
    int F[3*20], n = 0;
    for (int i = 0; i < 12; i++) P[i] = rot(XY[i%6][0], XY[i%6][1], i/6);
    for (int i = 1; i < 5; i++) {
        F[n++] = 0; F[n++] = i+1; F[n++] = i;
        F[n++] = 6; F[n++] = 6+i; F[n++] = 7+i;
    }
    for (int i = 0; i < 6; i++) {
        int j = (i+1) % 6;
        F[n++] = i; F[n++] = j;   F[n++] = 6+j;
        F[n++] = i; F[n++] = 6+j; F[n++] = 6+i;
    }
    s_trimesh m = trimesh_from_arrays(P, 12, F, n/3);
    s_vor3d_domain D = vor3d_domain_from_trimesh(NULL, &m);
    free_trimesh(&m);
    return D;
}

static int make_seeds(int mode, int r, s_point P[MAX_SEEDS], double W[MAX_SEEDS])
{
    int n = 0;
    if (mode == THIN_CUBE) {
        double d = pow(10, -16 + 0.5*(r % 10)), x = .3 + .1*rnd(), y = .3 + .1*rnd(), z = .4 + .1*rnd();
        P[n++] = rot(x, y, z);
        P[n++] = rot(x + .3, y + .05, z + .02);
        P[n] = P[n-1];
        P[n].x += d*(1 + rnd()); P[n].y -= d*rnd(); P[n].z += d*(2*rnd() - 1); n++;
    } else if (mode == LATTICE_CUBE) {
        for (int i = 0; i < 216; i++)
            P[n++] = rot(.1 + .16*(i%6), .1 + .16*(i/6%6), .1 + .16*(i/36));
    } else {
        double h = mode == MIRROR_L ? 2 : 1;
        for (int i = 0; i < 40; i++) {
            double x = h*rnd(), y = h*rnd(), z = rnd(), w = .01*rnd();
            if (x > 1 && y > 1) x -= 1;
            W[n] = w; P[n++] = rot(x, y, z);
            W[n] = w; P[n++] = rot(y, x, z);
        }
    }
    return n;
}

/* No interior tet is flat, and tets that share a face are on opposite sides of it. */
static int tets_consistent(const s_vor3d_domain *D)
{
    if (!D->cdt) return 1;
    const s_point *p = D->cdt->points.p;
    for (const s_ncell *c = D->cdt->head; c; c = c->next) {
        if (!c->interior) continue;
        for (int k = 0; k < 4; k++) {
            s_point f[3];
            for (int q = 0, n = 0; q < 4; q++) if (q != k) f[n++] = p[c->vertex_id[q]];
            int o = test_orientation(f, p[c->vertex_id[k]]);
            if (o == 0) return 0;
            const s_ncell *d = c->opposite[k];
            if (!d || !d->interior) continue;
            for (int q = 0; q < 4; q++)
                if (d->opposite[q] == c && test_orientation(f, p[d->vertex_id[q]]) != -o) return 0;
        }
    }
    return 1;
}

int main(void)
{
    static s_point P[MAX_SEEDS];
    static double W[MAX_SEEDS];
    static const int runs[N_MODES] = { 20, 10, 20, 10, 5 };
    int n_fail = 0;
    for (int mode = 0; mode < N_MODES; mode++) {
        int bad = 0, skip = 0;
        double worst = 0;
        for (int r = 0; r < runs[mode]; r++) {
            rng = 88172645463325252ull + 1000003ull * (unsigned)r;
            for (int k = 0; k < 20; k++) rnd();
            for (int k = 0; k < 3; k++) ang[k] = 6*rnd();
            s_points S = { make_seeds(mode, r, P, W), P };
            s_vor3d_domain D = mode == MIRROR_L ? make_lshape() : make_cube();
            s_vdiagram vd = {0};
            if (vor3d_domain_is_valid(&D) && !tets_consistent(&D)) {
                skip++;
                free_vor3d_domain(&D);
                continue;
            }
            if (vor3d_domain_is_valid(&D))
                vd = vdiagram_from_seeds(NULL, &D, &S, mode == MIRROR_CUBE_W ? W : NULL, NULL);
            if (!vdiagram_is_valid(&vd)) bad++;
            else worst = fmax(worst, fabs(vd.vol_rel_err));
            free_vdiagram(&vd);
            free_vor3d_domain(&D);
        }
        int ok = !bad && 2*skip <= runs[mode] && worst <= VOL_TOL;
        printf("%-22s %2d runs: %d failed, %d skipped, max volume error %.1e  %s\n",
               NAME[mode], runs[mode], bad, skip, worst, ok ? "ok" : "FAIL");
        n_fail += !ok;
    }
    return n_fail != 0;
}
