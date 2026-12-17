#ifndef VOR3D_MAIN_H
#define VOR3D_MAIN_H

#include <stdbool.h>
#include "points.h"
#include "convh.h"
#include "trimesh.h"
#include "vor3d_opts.h"


/* ---- Cells and diagram ---- */

/* One connected component of a cell's boundary. Vertices: the cell's corners
 * (plus input vertices on a straight crease of the domain), no Steiner points;
 * each planar facet triangulated exactly without new vertices. A vertex shared
 * by cells is the same double in all of them, and both cells of a facet get the
 * same triangles. */
typedef struct vcell_surface {
    s_trimesh  mesh;   /* closed, outward-oriented */
    int       *nbr;    /* per triangle: cell across it (index in vd.seeds), -1 = domain
                          boundary; symmetric (i has a triangle labelled j iff j has one
                          labelled i) */
} s_vcell_surface;

/* A cell: convex pieces that tile it, and its boundary surface(s). Convex
 * domain: 1 piece, 1 surface. Non-convex: a boundary cell has one piece per CDT
 * tet it meets (slivers included). An empty cell keeps its slot, N_pieces = 0.
 * Piece vertices are rounded: point tests against a piece's triangles can fail
 * near degenerate ones (use vdiagram_find_cell). */
typedef struct vcell {
    int              seed_id;
    double           volume;
    int              N_pieces;
    s_convh         *pieces;
    int              N_surface;
    s_vcell_surface *surface;    /* one per connected component */
} s_vcell;

typedef struct vdiagram {
    s_points  seeds;          /* kept seeds, compacted (see out_kept_idx) */
    s_vcell  *vcells;         /* index-aligned with seeds */
    int      *adj_offset;     /* cell adjacency (CSR): neighbours of cell i are     */
    int      *adj_neighbor;   /*   adj_neighbor[adj_offset[i] .. adj_offset[i+1]-1] */
    double    domain_volume;
    bool     *wanted;         /* per cell: built (opts.diagram_want_cells); NULL = every cell.
                                 An unwanted cell is empty, like a cell with no volume */
    bool      is_convex;      /* kernel that built it */
    struct vdiagram_locate *loc;   /* private: for vdiagram_find_cell; may be NULL */
} s_vdiagram;

/* Region a diagram is clipped to; is_convex selects the clip kernel. */
typedef struct vor3d_domain {
    bool       is_convex;
    s_trimesh  surface;            /* boundary mesh */
    s_convh    convh;              /* convex: the domain; non-convex: its hull */
    s_point    bbox_min, bbox_max;
    double     volume;
    struct simplical_complex *cdt; /* non-convex only (private); NULL when convex */
    s_trimesh_inside_grid grid;    /* non-convex only: classification grid of surface */
    struct domain_regions *regions;/* non-convex only (private): flat patches of surface */
} s_vor3d_domain;


/* ---- Domain (built once, reusable; zeroed on error) ---- */

/* Domain bounded by a closed, outward-oriented mesh. Convexity is tested
 * exactly; a non-convex mesh gets its interior tetrahedralized (to use the
 * hull of a near-convex mesh, build from its points). opts: tol_dup. */
s_vor3d_domain vor3d_domain_from_trimesh(const s_vor3d_opts *opts, const s_trimesh *mesh);
/* Convex domain: the convex hull of the input. */
s_vor3d_domain vor3d_domain_from_convh(const s_convh *convh);
s_vor3d_domain vor3d_domain_from_points(const s_points *points);
bool vor3d_domain_is_valid(const s_vor3d_domain *d);
void free_vor3d_domain(s_vor3d_domain *d);

/* True iff p is inside the domain or on its boundary; exact against the input
 * mesh (convex: its hull). The cells tile the tetrahedralization, whose Steiner
 * points are rounded, so within about an ulp of the boundary contains and
 * vdiagram_find_cell can disagree. */
bool vor3d_domain_contains(const s_vor3d_domain *d, s_point p);


/* ---- Diagram ---- */

/* Voronoi (weights NULL) or power diagram of exactly the given seeds, clipped
 * to the domain; seeds outside it are kept (their cells may be empty).
 * opts: tol_dup, diagram_merge_stray_components,
 * diagram_skip_cell_surfaces, diagram_want_cells.
 * out_kept_idx (nullable): slot of input seed i in vd, -1 if duplicate or
 * power-redundant. Zeroed on failure, which includes a cell facet thinner than
 * double precision (e.g. seeds within ~1e-14 of a grid or of a mirror-symmetric
 * set, in a rotated frame); non-convex domain: only while building the surface
 * of a wanted cell (diagram_skip_cell_surfaces avoids it). */
s_vdiagram vdiagram_from_seeds(const s_vor3d_opts *opts, const s_vor3d_domain *domain,
                               const s_points *seeds, const double *weights, int *out_kept_idx);

bool vdiagram_is_valid(const s_vdiagram *vd);
/* (domain_volume - sum of cell volumes) / domain_volume; NaN if some cell was not
 * wanted (its volume is not in vd). */
double vdiagram_vol_rel_err(const s_vdiagram *vd);
/* Index of the cell containing x, -1 if x is outside the domain, or
 * VDIAGRAM_CELL_UNWANTED if x is in a cell that was not wanted (vd.wanted); exact.
 * domain: the one vd was built on. On a face shared by cells: any of them. */
#define VDIAGRAM_CELL_UNWANTED (-2)
int vdiagram_find_cell(const s_vor3d_domain *domain, const s_vdiagram *vd, s_point x);
void free_vdiagram(s_vdiagram *vd);
void free_vcell(s_vcell *c);

#endif
