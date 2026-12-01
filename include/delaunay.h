#ifndef VOR3D_DELAUNAY_H
#define VOR3D_DELAUNAY_H

#include <stdbool.h>
#include "points.h"
#include "trimesh.h"
#include "vor3d_opts.h"

/* Tetrahedral mesh; free with free_tetmesh. Tets are positively oriented
 * (exact orient3d). neighbors[4*t+k]: tet across the face opposite vertex k,
 * -1 on the boundary. */
typedef struct tetmesh {
    s_points  points;     /* compacted; relative input order kept */
    double   *weights;    /* aligned with points; NULL if unweighted */
    int       N_tets;
    int      *tets;       /* flat, 4 per tet, indices into points */
    int      *neighbors;  /* flat, 4 per tet, tet indices or -1 */
} s_tetmesh;

/* Delaunay triangulation, or regular triangulation if weights != NULL.
 * opts: tol_dup, randd01/rctx. out_kept_idx (nullable): index of input point i
 * in t.points, -1 if duplicate or redundant. Zeroed on failure. */
s_tetmesh delaunay_3d(const s_vor3d_opts *opts, const s_points *pts,
                      const double *weights, int *out_kept_idx);

/* Constrained tetrahedralization of the interior of a closed, outward-oriented
 * trimesh. points: the mesh points, then Steiner points, rounded to doubles:
 * faces that contain them hold up to rounding, and tets that rounding would
 * flatten or invert are repaired, which can lose Delaunay. opts: tol_dup.
 * Zeroed on failure. */
s_tetmesh tetrahedralize_trimesh(const s_vor3d_opts *opts, const s_trimesh *mesh);

bool tetmesh_is_valid(const s_tetmesh *t);
void free_tetmesh(s_tetmesh *t);

#endif
