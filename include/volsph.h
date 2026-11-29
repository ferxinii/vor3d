#ifndef VOR3D_VOLSPH_H
#define VOR3D_VOLSPH_H

#include "points.h"
#include "vor3d_opts.h"

/* check_intersection: handle disjoint / contained / no-triple-point cases;
 * pass false only when the balls are known to overlap properly. */
double volume_intersection_2_spheres(double rA, double rB, double dAB,
                                     bool check_intersection);
double volume_intersection_3_spheres(double rA, double rB, double rC,
                                     double dAB, double dAC, double dBC,
                                     bool check_intersection);

double volume_sphere(double r);

/* Unions of 2 / 3 balls. out_contrib (nullable, in argument order): per-ball
 * power-cell contributions, as in volume_union_spheres. */
double volume_union_2_spheres(s_point pA, double rA,
                              s_point pB, double rB,
                              bool check_intersection, double *out_contrib /* nullable */);

double volume_union_3_spheres(s_point pA, double rA,
                              s_point pB, double rB,
                              s_point pC, double rC,
                              bool check_intersection,
                              double *out_contrib /* nullable */);

/* Volume of the union of N balls (regular triangulation + alpha complex).
 * opts: tol_dup. out_contrib (nullable, indexed by input ball): volume of the
 * union inside each ball's power cell (>= 0, sums to the total). NAN on
 * allocation failure. */
double volume_union_spheres(const s_vor3d_opts *opts, const s_points *centers,
                            const double radii[centers->N], double *out_contrib /* nullable */);

#endif
