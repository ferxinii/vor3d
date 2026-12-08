#ifndef VOR3D_DT_H
#define VOR3D_DT_H

#include <stdbool.h>
#include "scplx.h"
#include "trimesh.h"

/* Test Delaunayness of scplx */

typedef enum delaunay_test_type {
    DELAUNAY_TEST_STRICT,
    DELAUNAY_TEST_NONSTRICT
} e_delaunay_test_type;

bool are_locally_delaunay(const s_scplx *scplx, const s_ncell *ncell, int id_opposite, 
                         e_delaunay_test_type type);
bool is_delaunay_3d(const s_scplx *scplx, e_delaunay_test_type type);



/* Incremental DT builder - allows inserting extra points into an existing DT
 * without rebuilding from scratch.  Typical use:
 *   s_dt_builder b = dt_builder_begin(seeds, NULL, TOL, NULL, NULL, NULL, NULL, true);
 *   // ... inspect b.dt for neighbor info, compute extra points ...
 *   dt_builder_extend(&b, extra, TOL);
 *   s_scplx dt = dt_builder_end(&b, false, &Nreal, NULL, 0);
 * The big-tetrahedron sentinels remain at indices [0..3] until dt_builder_end. */
typedef struct {
    s_scplx dt;        /* big tetra present: sentinels [0..3], seeds [4..] */
    bool   *_ignored;  /* per-point deduplication flags; size = dt.points.N */
    void   *_stack;    /* opaque: heap-allocated flip stack */
    int     _N_original; /* number of original seeds (before any extend calls) */
    s_point _bbox_min;          /* accumulated bbox min of all real points inserted so far */
    s_point _bbox_max;          /* accumulated bbox max of all real points inserted so far */
    s_point _sentinel_center;   /* centroid of the four sentinel vertices (fixed after begin) */
    double  _sentinel_inradius; /* current inscribed-sphere radius of the big tetrahedron */
    int    *_l2g_ids;  /* owned local->global id map for exact-local builds; NULL otherwise */
} s_dt_builder;

/* Begin: build DT of seeds, keep big tetra in place.
 * Returns zero-initialised s_dt_builder (._stack == NULL) on error. */
/* bb_min_hint / bb_max_hint: optional AABB hint (e.g. bounding-polytope AABB) that
 * expands the big-tetrahedron to safely contain future extra points even when few
 * seeds are provided.  Pass NULL for both to use the seed bounding box only. */
/* shuffle: insert the seeds in a random order, always the same one (input in a
 * spatially coherent order is slow otherwise). Ids do not change; which copy of a
 * duplicate survives does. */
/* randd01/rctx: caller's RNG in [0,1) randomizing the point-location walks (start
 * + face order); stored on the returned complex, propagates through dt_builder_end.
 * NULL = fixed deterministic order. The complex must not outlive rctx. */
s_dt_builder dt_builder_begin(const s_points *seeds, const double *weights, double TOL_dup,
                               const s_point *bb_min_hint, const s_point *bb_max_hint,
                               double (*randd01)(void *), void *rctx, bool shuffle);

/* Exact-id build (CDT): all builder predicates run on an s_implicit_pred_reg
 * (registry index == scplx point index; see geometry/gtests_implicit.h), no
 * weights, no RNG.  Requires itest_init() once per process (FPU rounding mode).
 * reg == NULL: creates a fresh registry and registers every point; the caller
 *   owns it from here on (b.dt.pred_reg; destroy with itest_registry_destroy
 *   once the whole exact build -- incl. cavity DTs sharing it -- is done).
 *   l2g_real and scratch_base are ignored.  Add Steiners with dt_builder_extend_lnc.
 * reg != NULL: LOCAL cavity DT (CDT facet recovery) sharing reg without clearing
 *   or owning it.  l2g_real[i] is the registry id of seed i; the 4 local
 *   sentinels go into registry slots [scratch_base .. scratch_base+3] (reserve
 *   them past the global point count).  Vertex ids stay local (sentinels 0..3,
 *   seeds 4+i); the seam translates.
 * bb_min_hint/bb_max_hint (NULL = seed bbox) override the big-tetra box: cavity
 * fills pass an INFLATED box so the finite sentinels behave like points at
 * infinity -- near-degenerate slab cavities have sliver circumspheres of radius
 * ~L^2/h that would otherwise swallow bbox-scale sentinels, leaving the local
 * DT with no real tets at all. */
s_dt_builder dt_builder_begin_exact(const s_points *seeds, double TOL_dup,
                                    const s_point *bb_min_hint, const s_point *bb_max_hint,
                                    s_implicit_pred_reg *reg, const int *l2g_real,
                                    int scratch_base, bool shuffle);

/* Extend: insert additional points into the existing DT.
 * Returns false on error. */
bool dt_builder_extend(s_dt_builder *b, const s_points *new_points, double TOL_dup);

/* Insert one implicit Steiner s*V[v1] + (1-s)*V[v2] (cdt_point_set_lnc
 * convention) into an exact-id builder; registers the exact LNC and stores the
 * rounded double in points.p.  Returns false on error. */
bool dt_builder_extend_lnc(s_dt_builder *b, int v1, int v2, double s, double TOL_dup);

/* End: remove big tetra cells, compact points, free builder state.
 * If out_Nreal != NULL, sets *out_Nreal = count of surviving original seeds.
 * If kept_idx != NULL, it is composed in place over its first N_kept_idx
 * entries: any entry already holding a valid index into the pre-compaction
 * "seeds passed to dt_builder_begin" range is rewritten to that seed's index
 * in the compacted s_scplx.points (and hence in the resulting s_vdiagram's
 * seeds/vcells); entries already < 0 are left
 * untouched. Lets a caller-built index array (e.g. one produced by an
 * earlier filtering stage) be updated to the final mapping with no extra
 * allocation -- this reuses the remap table dt_builder_end already builds
 * for compaction. Pass kept_idx = NULL, N_kept_idx = 0 to skip. */
s_scplx dt_builder_end(s_dt_builder *b, bool keep_big_tetra, int *out_Nreal,
                       int *kept_idx, int N_kept_idx);




/* Constrained Delaunay Tetrahedralization of a closed trimesh, using only its
 * vertices plus Steiner points on missing edges (so the point set may be a
 * superset of mesh->points). keep_exterior = false returns only the interior
 * tets. keep_exterior = true returns the whole convex hull of the vertices
 * (sentinel tets removed), each tet flagged nc->interior iff inside the mesh;
 * point location then terminates for any query, giving an exact inside/outside
 * oracle. Returns an empty s_scplx ({0}) on error. */
s_scplx cdt_tetrahedralize(const s_trimesh *mesh, double TOL, bool keep_exterior);
/* Same; *out_steiner_edge (malloc'ed, NULL on failure) gets 2 ints per Steiner point
 * 4 + mesh->points.N + k: the DT ids of the input edge it lies on. collapse_steiner
 * (only without keep_exterior): remove the Steiner points that an edge collapse can
 * remove; the result is then no longer Delaunay and the removed points stay unused. */
s_scplx cdt_tetrahedralize_with_steiner_edges(const s_trimesh *mesh, double TOL, bool keep_exterior,
                                              bool collapse_steiner, int **out_steiner_edge);



#endif
