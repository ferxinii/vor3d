/* Internals of vdiagram_from_seeds: the seed DT and Voronoi structure both clip
 * routes share (seed_dt.c), and the two clip routes (clip_convex.c, clip_cdt.c). */
#ifndef VOR3D_CLIP_H
#define VOR3D_CLIP_H

#include <stdint.h>
#include <stdbool.h>
#include "points.h"
#include "convh.h"
#include "vor3d.h"
#include "scplx.h"
#include "surf_vkey.h"


/* Cell adjacency (Delaunay dual):
 * cell i and cell j are adjacent iff {i,j} is a Delaunay edge in the seed DT,
 * i.e. they share a Voronoi face F_ij. CSR layout: cell i's neighbors are
 * neighbor[offset[i] .. offset[i+1]-1]. Real seeds occupy DT vertex ids
 * 0..N-1; auxiliary points (id >= N) are dropped since they are not real
 * Voronoi cells. */
typedef struct cell_adjacency {
    int N;
    int *offset;    /* size N+1 */
    int *neighbor;  /* size offset[N] */
    /* Voronoi duals per cell, precomputed together with the adjacency so each
     * seed's incident-cell star is walked once (not again per cell in the clip).
     * CSR: cell i's data is vtx[3*vtx_off[i] ..], edge[4*edge_off[i] ..]. */
    int *vtx_off;   /* size N+1 */
    int *vtx;       /* 3 * vtx_off[N] ints: Voronoi-vertex seed triples */
    int *edge_off;  /* size N+1 */
    int *edge;      /* 4 * edge_off[N] ints: {a, b, apex1, apex2} per Voronoi edge */
} s_cell_adjacency;

/* A tet (CDT vertex coordinates) whose part of one cell was merged into owner. */
typedef struct moved_tet {
    s_point v[4];
    int     owner;
} s_moved_tet;

/* Private data of vdiagram_find_cell (s_vdiagram.loc). */
struct vdiagram_locate {
    double      *weights;     /* per kept seed; NULL = unweighted */
    int         *moved_off;   /* CSR by origin cell (size N+1); NULL = nothing merged */
    s_moved_tet *moved;       /* moved[moved_off[i] .. moved_off[i+1]-1] */
};

/* Facts about a non-convex domain's boundary that cell surfaces need, in CDT ids
 * (input vertex v is CDT id v + 4, larger ids are Steiner points on input edges).
 * A region is a maximal edge-connected set of exactly coplanar input faces that
 * continue each other across their shared edges (a flat patch of the boundary). */
typedef struct domain_regions {
    int      N_input;      /* input vertices: CDT ids 4 .. N_input + 3 */
    int      N_regions;
    int     *face_region;  /* per input face */
    uint8_t *corner;       /* per input vertex: 1 iff its faces lie in >= 2 regions */
    int      N_bface;
    int     *bface;        /* sorted rows {a, b, c, region}, a < b < c: boundary CDT faces */
    int      N_bedge;
    int     *bedge;        /* sorted rows {a, b, crease}, a < b: boundary CDT edges;
                              crease = 1 iff its boundary faces lie in >= 2 regions */
    int      N_steiner;
    uint8_t *steiner_crease; /* per Steiner point (CDT id N_input + 4 + k): 1 iff on a crease */
} s_domain_regions;

/* vor3d.c */
/* NULL on no memory or on a boundary face that lies in no input face (internal error). */
s_domain_regions *domain_regions_build(const s_trimesh *surface, const s_scplx *cdt,
                                       const int *steiner_edge);
void domain_regions_free(s_domain_regions *R);
/* Region of boundary CDT face {a, b, c} (any order), -1 if it is not one. */
int domain_face_region(const s_domain_regions *R, int a, int b, int c);
/* Boundary CDT edge {a, b} (any order): -1 not one, 0 inside a region, 1 crease. */
int domain_edge_kind(const s_domain_regions *R, int a, int b);
/* CDT vertex v is an input vertex whose faces lie in >= 2 regions. */
static inline bool domain_vertex_is_corner(const s_domain_regions *R, int v)
{
    return v >= 4 && v < R->N_input + 4 && R->corner[v - 4];
}
/* CDT vertex v is a Steiner point on a crease. */
static inline bool domain_vertex_on_crease(const s_domain_regions *R, int v)
{
    int k = v - R->N_input - 4;
    return k >= 0 && k < R->N_steiner && R->steiner_crease[k];
}

/* qsort comparator: int rows ordered by (x[0], x[1]). */
static inline int cmp_edge_ab(const void *a, const void *b)
{
    const int *x = a, *y = b;
    if (x[0] != y[0]) return (x[0] > y[0]) - (x[0] < y[0]);
    return (x[1] > y[1]) - (x[1] < y[1]);
}

/* seed_dt.c */
/* Seed DT: the seeds plus 8 far auxiliary points; real seeds packed first (*out_N). */
int build_seed_dt(const s_points *seeds, const double *weights,
                  s_point mn, s_point mx, double TOL,
                  int *out_kept_idx, s_scplx *out_dt, int *out_N);
int build_cell_adjacency(s_scplx *dt, int N, s_cell_adjacency *adj);   /* 1 OK, 0 no memory */
void free_cell_adjacency(s_cell_adjacency *adj);
int cell_adjacency_is_symmetric(const s_cell_adjacency *adj);
/* Nearest real seed to p (power distance if weighted): float walk + greedy descent. */
int nearest_seed(s_scplx *seed_dt, const s_points *rs, const double *seed_weights,
                 const s_cell_adjacency *adj, int N, s_point p);
/* Exact owner cell of every point of qpts, tie[v] = 1 if v lies on a bisector. */
int compute_vertex_owners(const s_points *qpts, const s_points *rs,
                          s_scplx *seed_dt, const s_cell_adjacency *adj,
                          int N, int **out_owner, char **out_tie);
/* degen[v] = 1 iff seed v is in a >= 5-cospherical Delaunay cell (auxiliary points
 * included); NULL on no memory. */
uint8_t *seed_degenerate_flags(const s_scplx *dt, int N);
/* Real seeds whose cells can share a point with cell v (Delaunay neighbours + the
 * other seeds of v's >= 5-cospherical Delaunay cells), CSR; 1 OK, 0 no memory. */
int seed_near_cells(const s_scplx *dt, const s_cell_adjacency *adj, int N,
                    int **out_off, int **out_near);
/* pow_s(X) - pow_t(X), float. */
double power_diff(s_point X, s_point s, s_point t, double ws, double wt);
/* Exact order of the crossings of bisectors s/tj and s/tk along segment AB. */
int cmp_crossings(s_point A, s_point B, s_point s, s_point tj, s_point tk,
                  double ws, double wtj, double wtk);
/* Add to lb the partners of the Voronoi vertex dual to DT tet {s,j1,j2,j3}. */
void vlabel_add_sphere_cluster(s_vlabel *lb, int s, int j1, int j2, int j3,
                               const s_points *seeds, const double *seed_weights,
                               const int *nbr, int NB);
/* Smallest affinely independent 4-subset of the sorted E; 0 if E is coplanar. */
int seed_indep4(const int32_t *E, int ne, const s_points *seeds, int32_t k4[4]);
/* Cocircular cluster of the Voronoi edge dual to DT triangle {cell_seed,j1,j2}. */
int canonical_edge_cluster(int cell_seed, int j1, int j2,
                           const s_points *seeds, const double *seed_weights,
                           const int *nbr, int NB,
                           int32_t out[SV_NBIS], int *ndrop);

/* cell_surface.c */
/* Every copy of a vertex key in acc[0..N-1] gets the key's smallest double triple
 * (order (x, y, z)), so a vertex shared by cells is bitwise the same. 1 OK, 0 no memory. */
int surf_acc_unify_coords(s_surf_acc *acc, int N);
/* Surface of one cell from the facet fans of its pieces (acc): facets rebuilt from
 * their corners and triangulated exactly, split into connected components (a pinched
 * cell yields > 1). Fills *out_meshes (malloc'd; caller frees each + the array) and
 * *out_n. Returns 1 built, 0 empty, -1 no memory or a surface that cannot be built
 * (printed; the caller fails the whole diagram). */
int build_cell_surface(const s_surf_acc *acc, const s_domain_regions *R, int cell_seed,
                       s_vcell_surface **out_meshes, int *out_n);

/* Cell i gets a surface: surfaces not skipped and the cell wanted (want by kept
 * seed, NULL = every cell). */
static inline bool cell_gets_surface(bool skip_surfaces, const bool *want, int i)
{
    return !skip_surfaces && (!want || want[i]);
}

/* Clip routes: fill vcells[0..N-1]; 1 OK, 0 failure. A cell gets a surface iff
 * cell_gets_surface(skip_surfaces, want, i); the others get N_surface = 0. */
int clip_convex_domain(const s_convh *hull, s_point center, const s_points *real_seeds,
                       s_scplx *seed_dt, const s_cell_adjacency *adj, bool skip_surfaces,
                       const bool *want, s_vcell *vcells);
/* merge_strays: *out_moved_off / *out_moved get the merged tets (both NULL if none).
 * With want, only the cells the wanted ones depend on are clipped (the others may
 * come back partial). The merged tets then list every part merged into or out of
 * a wanted cell; any other part listed has an owner that is not wanted. */
int clip_cdt_domain(const s_vor3d_domain *domain, const s_points *real_seeds,
                    s_scplx *seed_dt, const s_cell_adjacency *adj,
                    bool merge_strays, bool skip_surfaces, const bool *want,
                    s_vcell *vcells, int **out_moved_off, s_moved_tet **out_moved);

#endif
