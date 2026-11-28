/* volume_conservation.c -- the cells of a Voronoi diagram partition the domain.
 *
 * For each convex domain (cube, polyhedral sphere, tetrahedron), build many
 * small diagrams of random interior seeds (~1.25 per unit volume, so most
 * tets of the seed DT touch the hull and the sentinels) and require a valid
 * diagram with |vol_rel_err| <= 1e-6. Deterministic: a failing iteration is
 * replayed bit-identically with the same <seed>.
 *
 * Usage: volume_conservation [seed=1] [iterations per domain=500]
 * Exit 0 iff no iteration fails. Built and run by CTest (tests/CMakeLists.txt). */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "vor3d.h"
#include "random.h"

static double rnd01(void *c) { return random_uniform_double(c); }

static s_points random_seeds_inside(const s_vor3d_domain *dom, s_random_context *rng)
{
    int N = (int)lround(1.25 * dom->volume);
    if (N < 1) N = 1;
    s_points s = { 0, malloc(sizeof(s_point) * (size_t)N) };
    while (s.N < N) {
        s_point p = random_point_uniform_3D(rnd01, rng, dom->bbox_min, dom->bbox_max);
        if (vor3d_domain_contains(dom, p, 0)) s.p[s.N++] = p;
    }
    return s;
}

static s_vor3d_domain make_domain(int shape)
{
    s_point P[2 + 14 * 20];
    int n = 0;
    if (shape == 0) {          /* cube, side 2 */
        for (int i = 0; i < 8; i++)
            P[n++] = (s_point){{{ i&1 ? 1 : -1, i&2 ? 1 : -1, i&4 ? 1 : -1 }}};
    } else if (shape == 1) {   /* sphere of radius 1.5: 15 latitudes x 20 longitudes */
        P[n++] = (s_point){{{ 0, 0, 1.5 }}};
        P[n++] = (s_point){{{ 0, 0, -1.5 }}};
        for (int i = 1; i < 15; i++) for (int j = 0; j < 20; j++) {
            double th = M_PI * i / 15, ph = 2 * M_PI * j / 20;
            P[n++] = (s_point){{{ 1.5*sin(th)*cos(ph), 1.5*sin(th)*sin(ph), 1.5*cos(th) }}};
        }
    } else {                   /* tetrahedron */
        P[n++] = (s_point){{{ -1.5, -1.5, -1.5 }}};
        P[n++] = (s_point){{{ -1.5, -1.5,  1.5 }}};
        P[n++] = (s_point){{{ -1.5,  1.5, -1.5 }}};
        P[n++] = (s_point){{{  1.5,  1.5,  1.5 }}};
    }
    return vor3d_domain_from_points(&(s_points){ n, P });
}

int main(int argc, char **argv)
{
    unsigned long long seed = argc > 1 ? strtoull(argv[1], NULL, 10) : 1;
    int iters = argc > 2 ? atoi(argv[2]) : 500;
    const char *names[] = { "cube", "sphere", "tetrahedron" };

    int fail = 0;
    for (int shape = 0; shape < 3; shape++) {
        s_vor3d_domain dom = make_domain(shape);
        if (!vor3d_domain_is_valid(&dom)) { printf("%s: domain failed\n", names[shape]); return 1; }
        s_random_context rng = random_initialize(seed);
        double worst = 0;
        for (int it = 0; it < iters; it++) {
            s_points seeds = random_seeds_inside(&dom, &rng);
            s_vdiagram vd = vor3d_diagram(&seeds, NULL, &dom,
                                          &(s_vor3d_opts){ .randd01 = rnd01, .rctx = &rng },
                                          NULL, false, false);
            free_points(&seeds);
            if (!vdiagram_is_valid(&vd) || !(fabs(vd.vol_rel_err) <= 1e-6)) {
                fail++;
                printf("%s iter %d FAILED (valid=%d vol_rel_err=%g)\n",
                       names[shape], it, vdiagram_is_valid(&vd), vd.vol_rel_err);
            } else if (fabs(vd.vol_rel_err) > worst) {
                worst = fabs(vd.vol_rel_err);
            }
            free_vdiagram(&vd);
        }
        printf("%-12s %d iterations, worst |vol_rel_err| %.1e\n", names[shape], iters, worst);
        free_vor3d_domain(&dom);
    }
    printf("%s\n", fail ? "FAILED" : "all passed");
    return fail ? 1 : 0;
}
