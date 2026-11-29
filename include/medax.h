#ifndef VOR3D_MEDAX_H
#define VOR3D_MEDAX_H

#include <stdbool.h>
#include "trimesh.h"
#include "points.h"
#include "vor3d_opts.h"

/* Medial graph (CSR, undirected: each edge stored at both ends). Node i's
 * neighbours are adj[adj_off[i] .. adj_off[i+1]); adj_w = edge length. Every
 * edge is covered by the union of its two medial balls. */
typedef struct medial_graph {
    int      N;         /* number of nodes; == verts.N */
    int     *adj_off;   /* size N+1 */
    int     *adj;       /* size adj_off[N] (= 2 * n_edges) */
    double  *adj_w;     /* size adj_off[N], parallel to adj */
} s_medial_graph;

/* Point sample of the inner medial axis: centres and radii of medial balls. */
typedef struct medax {
    s_points        verts;
    double         *radius;   /* size verts.N */
    s_medial_graph *graph;    /* NULL unless medax_return_graph */
} s_medax;

/* Inner medial axis of a closed trimesh (Dey-Zhao). opts: medax_sample_spacing
 * (> 0 needs randd01; rule of thumb <= 1/4 of the local half-thickness),
 * medax_min_angle, medax_min_length_ratio, medax_return_graph, tol_dup.
 * No medial points is not a failure. */
s_medax medax_from_trimesh(const s_vor3d_opts *opts, const s_trimesh *mesh);

bool medax_is_valid(const s_medax *ma);
void free_medax(s_medax *ma);

/* Write as VTK polydata (points, graph lines, "radius"). 0 on success. */
int medax_write_vtk(const s_medax *ma, const char *path);

#endif
