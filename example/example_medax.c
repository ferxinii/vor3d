/* example_medax.c -- medial axis of a closed mesh (medax.h).
 *
 * Extracts the inner medial axis of an L-shaped prism together with its medial
 * graph, prints the deepest medial ball, and writes medax.png (needs gnuplot)
 * and medax.vtk. */
#include <stdio.h>
#include <stdlib.h>
#include "medax.h"
#include "random.h"
#include "plot/vor3d_plot.h"

/* RNG callback for the library: scatters the surface samples. */
static double rnd01(void *ctx) { return random_uniform_double(ctx); }

int main(void)
{
    s_random_context rng = random_initialize(1);
    s_trimesh mesh = trimesh_from_obj(MESH_DIR "/lshape.obj");
    if (!trimesh_is_valid(&mesh)) { fprintf(stderr, "cannot read lshape.obj\n"); return 1; }

    /* Surface sampling spacing: about 1/4 of the local half-thickness or finer.
     * theta0 = rho0 = 0 select the paper's filter defaults. */
    s_point lo, hi;
    bounding_box_points(&mesh.points, &lo, &hi);
    double r_sample = distance(lo, hi) / 20;
    s_medax ma = medax_from_trimesh(&(s_vor3d_opts){ .randd01 = rnd01, .rctx = &rng, .medax_sample_spacing = r_sample, .medax_return_graph = true },
                                    &mesh);
    if (!medax_is_valid(&ma)) { fprintf(stderr, "medax failed\n"); return 1; }

    int deep = 0;
    for (int i = 1; i < ma.verts.N; i++)
        if (ma.radius[i] > ma.radius[deep]) deep = i;
    s_point c = ma.verts.p[deep];
    printf("%d medial points, %d graph edges; deepest ball r = %.4f at (%.3f, %.3f, %.3f)\n",
           ma.verts.N, ma.graph->adj_off[ma.graph->N] / 2, ma.radius[deep], c.x, c.y, c.z);

    medax_write_vtk(&ma, "medax.vtk");
    r3d_scene S = {0};
    vor3d_plot_add_trimesh(&S, &mesh, (r3d_style){ .rgb = VOR3D_PLOT_GHOST_RGB, .ghost = true });
    vor3d_plot_add_medax(&S, &ma, r_sample / 8, 0xE15759);
    r3d_png(&S, "medax.png", (r3d_view){ 60, 30, 0 }, 1000);
    r3d_scene_free(&S);

    free_medax(&ma);
    free_trimesh(&mesh);
    return 0;
}
