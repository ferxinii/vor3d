/* example_voronoi.c -- Voronoi and power diagrams clipped to a domain (vor3d.h).
 *
 *   1. Voronoi diagram of random seeds in the unit cube (convex domain).
 *   2. Power diagram: the same seeds with weights.
 *   3. Non-convex domain from an OBJ mesh, with stray-component merging.
 * Writes voronoi.png, power.png and nonconvex.png (needs gnuplot; skipped with
 * a message otherwise). */
#include <stdio.h>
#include <stdlib.h>
#include "vor3d.h"
#include "random.h"
#include "plot/vor3d_plot.h"

/* RNG callback for the library: walk order in the DT (does not change the result). */
static double rnd01(void *ctx) { return random_uniform_double(ctx); }

static void report(const char *name, const s_vdiagram *vd)
{
    double vmin = 1e300, vmax = 0;
    for (int i = 0; i < vd->seeds.N; i++) {
        double v = vd->vcells[i].volume;
        if (v < vmin) vmin = v;
        if (v > vmax) vmax = v;
    }
    printf("%-10s %3d cells, volume min %.4f max %.4f, rel. error %.1e\n",
           name, vd->seeds.N, vmin, vmax, vdiagram_vol_rel_err(vd));
}

int main(void)
{
    s_random_context rng = random_initialize(1);
    s_vor3d_opts opts = { .randd01 = rnd01, .rctx = &rng };

    /* 1. Unit cube domain (convex hull of its 8 corners), 50 random seeds. */
    s_point corners[8];
    for (int i = 0; i < 8; i++)
        corners[i] = (s_point){{{ i & 1, (i >> 1) & 1, (i >> 2) & 1 }}};
    s_vor3d_domain cube = vor3d_domain_from_points(&(s_points){ 8, corners });

    enum { N = 50 };  // TODO: Why enum here?
    s_point p[N];
    for (int i = 0; i < N; i++) p[i] = random_point_uniform_3D(rnd01, &rng, corners[0], corners[7]);
    s_points seeds = { N, p };

    s_vdiagram vd = vdiagram_from_seeds(&opts, &cube, &seeds, NULL, NULL);
    if (!vdiagram_is_valid(&vd)) { fprintf(stderr, "voronoi failed\n"); return 1; }
    report("voronoi", &vd);
    vor3d_plot_vdiagram(&vd, "voronoi.png", (r3d_view){ 60, 30, 0 }, 1000);
    free_vdiagram(&vd);

    /* 2. Power diagram: cell i is { x : |x-p_i|^2 - w_i is smallest }.
     *    A large enough weight makes a cell grow; a seed whose cell is empty
     *    everywhere is dropped (out_kept_idx[i] == -1). */
    double w[N];
    for (int i = 0; i < N; i++) w[i] = 0.02 * random_uniform_double(&rng);
    int kept[N];
    vd = vdiagram_from_seeds(&opts, &cube, &seeds, w, kept);
    if (!vdiagram_is_valid(&vd)) { fprintf(stderr, "power failed\n"); return 1; }
    report("power", &vd);
    vor3d_plot_vdiagram(&vd, "power.png", (r3d_view){ 60, 30, 0 }, 1000);
    free_vdiagram(&vd);
    free_vor3d_domain(&cube);

    /* 3. Non-convex domain from a closed OBJ mesh. Only seeds inside are kept.
     *    diagram_merge_stray_components gives each seed one connected region: without it, a
     *    cell cut by a concavity can split into disconnected pieces. */
    s_trimesh mesh = trimesh_from_obj(MESH_DIR "/torus.obj");
    if (!trimesh_is_valid(&mesh)) { fprintf(stderr, "cannot read torus.obj\n"); return 1; }
    s_vor3d_domain torus = vor3d_domain_from_trimesh(&opts, &mesh);
    free_trimesh(&mesh);
    if (!vor3d_domain_is_valid(&torus)) { fprintf(stderr, "domain failed\n"); return 1; }

    s_points inside = { 0, p };
    while (inside.N < N) {
        s_point q = random_point_uniform_3D(rnd01, &rng, torus.bbox_min, torus.bbox_max);
        if (vor3d_domain_contains(&torus, q)) p[inside.N++] = q;
    }
    opts.diagram_merge_stray_components = true;
    vd = vdiagram_from_seeds(&opts, &torus, &inside, NULL, NULL);
    if (!vdiagram_is_valid(&vd)) { fprintf(stderr, "nonconvex failed\n"); return 1; }
    report("nonconvex", &vd);
    vor3d_plot_vdiagram(&vd, "nonconvex.png", (r3d_view){ 60, 30, 0 }, 1000);
    free_vdiagram(&vd);
    free_vor3d_domain(&torus);
    return 0;
}
