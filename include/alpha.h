#ifndef VOR3D_ALPHA_H
#define VOR3D_ALPHA_H

#include <stdbool.h>
#include "points.h"
#include "trimesh.h"
#include "delaunay.h"   /* s_tetmesh */
#include "vor3d_opts.h"

/* Alpha complex K of a (weighted) point set; free with free_alpha_complex.
 * Every list holds ALL simplices of K of that dimension (K is closed), vertex
 * indices ascending, lists sorted lexicographically. */
typedef struct alpha_complex {
    s_points  points;    /* vertices of K, compacted; relative input order kept */
    double   *weights;   /* aligned with points; NULL if unweighted */
    int       N_tets, N_faces, N_edges;
    int      *tets;      /* flat, 4 per tet (orientation not encoded) */
    int      *faces;     /* flat, 3 per face */
    int      *edges;     /* flat, 2 per edge */
    double    alpha;
} s_alpha_complex;

/* Alpha complex at alpha, a SQUARED (power) radius; power distance |x-p|^2 - w.
 * opts: tol_dup, randd01/rctx. out_kept_idx (nullable): index of input point i
 * in ac.points, -1 if not in K. An empty K is not a failure; on failure
 * ac.alpha = NAN. */
s_alpha_complex alpha_complex_3d(const s_vor3d_opts *opts, const s_points *pts,
                                 const double *weights, double alpha, int *out_kept_idx);
bool alpha_complex_is_valid(const s_alpha_complex *ac);
void free_alpha_complex(s_alpha_complex *ac);


/* Boundary of the regularized alpha shape; free with free_alpha_shape. */
typedef struct alpha_shape {
    s_trimesh surface;        /* outward, edge-manifold */
    double    alpha;          /* alpha used (input, or auto) */
    double    volume;         /* enclosed volume == sum of in-tet volumes */
    int       N_components;   /* connected components of the in-set */
    int       N_promoted;     /* tets changed by manifold repair */
    int       N_pts_dropped;  /* input points touching no in-tet */
    s_tetmesh tets;           /* in-tets if alpha_shape_return_tets, else zeroed; points
                                 start with surface.points (same indices) */
} s_alpha_shape;

/* Surface of the union of the (weighted) Delaunay tets with squared power
 * radius <= alpha, repaired to be edge-manifold. alpha = NAN: the smallest
 * alpha that keeps every point. opts: tol_dup, randd01/rctx,
 * alpha_shape_return_tets. out_kept_idx (nullable): index of input point i in
 * as.surface.points, -1 if not a surface vertex. Shuffle lattice-like inputs
 * (insertion order matters for speed). On failure as.alpha = NAN. */
s_alpha_shape alpha_shape_3d(const s_vor3d_opts *opts, const s_points *pts,
                             const double *weights, double alpha, int *out_kept_idx);
bool alpha_shape_is_valid(const s_alpha_shape *as);
void free_alpha_shape(s_alpha_shape *as);

#endif
