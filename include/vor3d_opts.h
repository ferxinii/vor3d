#ifndef VOR3D_OPTS_H
#define VOR3D_OPTS_H

#include <stdbool.h>

/* Per-call options. NULL and &(s_vor3d_opts){0} both mean all defaults.
 * Prefixed fields affect only that function; others ignore them.
 * Per-thread: rctx is mutated during a call. */
typedef struct vor3d_opts {
    double   tol_dup;            /* points closer than this (absolute) are duplicates; 0 = exact only.
                                    Duplicates are removed; which copy survives is unspecified
                                    (weighted: the heaviest, unspecified among equal weights) */
    double (*randd01)(void *);   /* RNG in [0,1): medax surface scatter only (no other
                                    function draws from it) */
    void    *rctx;               /* passed to randd01 */

    bool     diagram_merge_stray_components; /* vdiagram_from_seeds: merge each disconnected
                                                component of a cell into a neighbouring
                                                cell, so every cell is connected */
    bool     diagram_skip_cell_surfaces;     /* vdiagram_from_seeds: every cell gets
                                                N_surface = 0, surface = NULL */
    const bool *diagram_want_cells;          /* vdiagram_from_seeds: per input seed, NULL = all.
                                                A cell not wanted comes back empty (N_pieces 0,
                                                volume 0, no surface), recorded in vd.wanted,
                                                and only the cells the wanted ones depend on
                                                are clipped; the wanted cells, seeds and
                                                adjacency are as without it (see
                                                vdiagram_find_cell) */
    bool     alpha_shape_return_tets;        /* alpha_shape_3d: also fill as.tets */
    bool     medax_return_graph;             /* medax_from_trimesh: also build ma.graph */
    double   medax_sample_spacing;           /* surface sample spacing; <= 0: mesh vertices only
                                                (> 0 requires randd01) */
    double   medax_min_angle;                /* radians; <= 0: pi/8 */
    double   medax_min_length_ratio;         /* <= 0: 8 */
} s_vor3d_opts;

#endif
