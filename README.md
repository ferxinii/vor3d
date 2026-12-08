# vor3d

A light-weight C library for **exact bounded 3D Voronoi and power (Laguerre) diagrams**, in
convex and non-convex domains. Every combinatorial decision is an exact geometric predicate, so
the cells tile the domain without gaps or overlaps, whatever the input. Around this core it also
provides Delaunay / regular triangulations, constrained tetrahedralizations, alpha shapes,
medial axes and the volume of a union of balls.

<p align="center">
<img src="docs/img/cube.gif" alt="Voronoi diagram in a cube" width="260">
<img src="docs/img/sphere.gif" alt="Voronoi diagram in a sphere" width="260">
<img src="docs/img/torus.gif" alt="Voronoi diagram in a torus" width="260">
<br>
<img src="docs/img/cross.gif" alt="Voronoi diagram in a 3D cross" width="260">
<img src="docs/img/trefoil.gif" alt="Voronoi diagram in a trefoil knot" width="260">
<img src="docs/img/hollow_sphere.gif" alt="Voronoi diagram in a hollow half sphere" width="260">
</p>

Random seeds in six domains (70 to 110 cells each). In all of them the cell volumes add up to the
domain volume to within 1.5e-14 (relative).

## Exact

- **Exact predicates, no tolerances.** Orientation, insphere, power and constrained-Delaunay
  tests use floating-point filters with an exact fallback (Bartels, Fisikopoulos and Weiser's
  filters; Attene's indirect predicates for points created during the constrained
  tetrahedralization, with Shewchuk's adaptive insphere test where all five points are input
  points). Ties are broken by symbolic perturbation. There is no epsilon to tune;
  `tol_dup` (merge nearly-duplicate points) defaults to exact duplicates only.
  Coordinates and volumes are ordinary `double`s: a point where three planes meet (seed
  bisectors, domain faces) is solved in floating point with a proven error bound, and exactly when
  that bound exceeds 1e-11 of its distance to the seed.
- **The cells tile the domain.** `vd.vol_rel_err = 1 - (sum of cell volumes) / (domain volume)`
  stays at rounding level: at most 2.4e-14 for up to 100,000 random seeds in each of the six
  gallery domains (see [Performance](#performance)), and no cell is ever lost.
- **Degenerate input works.** Grid-aligned seeds are the classic failure case (every 5 seeds are
  cospherical, many cell faces lie exactly in the domain boundary). Below, 1696 seeds on an
  exact grid with spacing *h* = 1/8 fill a torus: each of the 536 interior cells is **exactly**
  *h*³ (largest deviation 0.0), and every cell has a closed boundary surface.

  <p align="center"><img src="docs/img/grid_torus.png" alt="Voronoi cells of grid seeds in a torus, cut in half" width="420"></p>
- **Scale-invariant.** The same scenes at scales 2⁻²⁰ to 2²⁰ give identical combinatorics and
  identical relative geometry (maximum relative deviation exactly 0) for diagrams, constrained
  tetrahedralizations, Delaunay triangulations, alpha shapes / complexes, medial axes and union
  of balls (`tests/scale_invariance.c`). Cell vertices are computed relative to their seed, so
  translating a scene far from the origin costs no more than the coordinates themselves lose.

## Light-weight

- Plain C, ~16k lines (plus ~6.5k in the `external/geometry` submodule). The only other code
  is the vendored, header-heavy C++ predicate libraries, which is why a C++ compiler is needed.
- No system dependencies beyond libc / libm / the C++ runtime. Built as a static library with
  CMake.
- Plotting is optional and header-only (`include/plot/vor3d_plot.h`): nothing is compiled unless
  you include it, and it only needs gnuplot at run time.

## Features

### Voronoi and power diagrams

Pass `weights = NULL` for a Voronoi diagram, or one weight per seed for a power (Laguerre)
diagram, where a point belongs to the seed minimizing |x - p|² - w. Seeds can have empty cells
or be dominated entirely; both are reported, not dropped silently.

<p align="center">
<img src="docs/img/power_a_voronoi.png" alt="Voronoi diagram of 40 seeds in a thin slab" width="360">
<img src="docs/img/power_b_laguerre.png" alt="Power diagram of the same seeds, circles of radius sqrt(w)" width="360">
</p>

Same 40 seeds in a thin slab: Voronoi (left) and power diagram (right; circle radius = √w).

### Convex and non-convex domains

Any closed, outward-oriented triangle mesh is a valid domain, as is the convex hull of a point
set. You do not choose a method: building the domain tests convexity exactly and the library
picks the clip kernel by itself.

- **Convex domains** take the fast path: each cell is clipped directly against the domain's
  faces, with no tetrahedralization. In the [benchmark](#performance), the convex sphere is
  1.3-1.5x faster than the cross (non-convex, 108 boundary triangles), and 2-19x faster than
  the torus, trefoil and hollow sphere (non-convex, 4k-10k boundary triangles); the gap is
  largest at 1k seeds.
- **Non-convex domains** are tetrahedralized when the domain is built, also available on its own
  as `tetrahedralize_trimesh`, and cells are clipped against those tets. The construction is an
  exact constrained Delaunay tetrahedralization after Diazzi et al. 2023, whose Steiner points (on
  mesh edges) are then rounded to `double`s. Rounding can flatten or invert a tet. As in Sec. 5.1
  of that paper, such interior tets are removed by local swaps; where swaps are not enough, Steiner
  points are moved by a few ulps. Every returned tet has positive volume.

Either way the domain is built once (`vor3d_domain_from_*`) and can be passed to any number of
`vdiagram_from_seeds` calls; the diagram never copies or modifies it, and the tetrahedralization is
not repeated.

<p align="center"><img src="docs/img/cdt_torus.png" alt="Constrained tetrahedralization of a torus, cut in half" width="420"></p>

### Orphan merging

In a non-convex domain, a seed's Voronoi cell can be cut into several pieces by a concavity: the
far pieces ("orphans") are closer to the seed in straight-line distance but not reachable inside
the domain. With `diagram_merge_stray_components` set in `s_vor3d_opts`, each orphan is handed to a neighbouring cell, so every
seed owns exactly one connected region.

<p align="center">
<img src="docs/img/orphans_a_raw.png" alt="U-shaped domain: a cell split across the gap" width="360">
<img src="docs/img/orphans_b_merged.png" alt="The same diagram after merging orphans" width="360">
</p>

### Per-cell output

Each cell (`s_vcell` in `include/vor3d.h`) comes with its volume, convex pieces that tile it,
and its closed boundary surface, where every triangle records the cell on the other side (`-1` on
the domain boundary). All of it is read from the cell's exact face lattice, so adjacency is
symmetric and consistent between neighbours. The diagram also has the cell adjacency graph.
Set `diagram_skip_cell_surfaces` in `s_vor3d_opts` if you only need volumes, pieces and adjacency
(non-convex domains: ~20-30% faster).

### Medial axis

`medax_from_trimesh` (`include/medax.h`) samples the inner medial axis of a closed mesh
(Dey and Zhao 2004), with the radius of each medial ball and, optionally, the medial graph.

<p align="center"><img src="docs/img/medial_axis.png" alt="Medial axis of an L-shaped solid, coloured by ball radius" width="420"></p>

### Alpha shapes and alpha complexes

`alpha_shape_3d` reconstructs a closed, edge-manifold surface from a (weighted) point cloud;
`alpha_complex_3d` returns the full alpha complex (Edelsbrunner and Mücke 1994), using exact power
predicates. Passing `alpha = NAN` picks the smallest alpha that keeps every point.

<p align="center">
<img src="docs/img/ashape_a_points.png" alt="6000 random points in a trefoil knot" width="360">
<img src="docs/img/ashape_b_surface.png" alt="Their alpha shape" width="360">
</p>
<p align="center"><img src="docs/img/alpha_filtration.gif" alt="Alpha complex of points in a torus as alpha grows" width="420"></p>

### Union of balls

`volume_union_spheres` (`include/volsph.h`) computes the volume of a union of balls from its
weighted alpha complex (Edelsbrunner 1995), and optionally the contribution of each ball, i.e.
the volume of the union inside the ball's power cell (Mach and Koehl 2011). The contributions add
up to the union volume.

<p align="center">
<img src="docs/img/volsph_a_union.png" alt="Union of 28 balls" width="360">
<img src="docs/img/volsph_b_exploded.png" alt="The union split into per-ball power-cell pieces, exploded" width="360">
</p>

## Performance

Voronoi diagrams of N uniformly random seeds in the six gallery domains (`tests/bench/readme_bench.c`,
run with `tests/bench/readme_bench.sh`). Seeds are drawn in the bounding box and rejected until
exactly N lie inside the domain, so every diagram has exactly N cells. Time is the CPU time of `vdiagram_from_seeds` alone (the domain is
built once beforehand), on one core of an Apple M2 Pro, default build (`-O3`, LTO, asserts on),
every cell with its pieces, surface and neighbours, no orphan merging.

<p align="center">
<img src="docs/img/perf_time.png" alt="CPU time against number of cells, log-log" width="49%">
<img src="docs/img/perf_error.png" alt="Relative volume error against number of cells, log-log" width="49%">
</p>

| CPU time (s) | 1k | 3k | 10k | 30k | 100k |
|---|---|---|---|---|---|
| cube | 0.05 | 0.12 | 0.39 | 1.36 | 5.13 |
| sphere | 0.08 | 0.20 | 0.62 | 1.80 | 6.44 |
| torus | 0.65 | 1.13 | 2.31 | 5.05 | 14.58 |
| cross | 0.10 | 0.28 | 0.90 | 2.66 | 9.67 |
| trefoil | 1.52 | 2.56 | 4.79 | 9.11 | 21.17 |
| hollow sphere | 1.28 | 1.91 | 3.56 | 7.08 | 17.91 |

| \|vol_rel_err\| | 1k | 3k | 10k | 30k | 100k |
|---|---|---|---|---|---|
| cube | 1e-16 | 7e-16 | 1e-15 | 3e-15 | 2e-14 |
| sphere | 1e-15 | 1e-15 | 4e-15 | 2e-16 | 5e-15 |
| torus | 1e-15 | 6e-16 | 1e-15 | 6e-15 | 2e-14 |
| cross | 4e-16 | 8e-16 | 1e-15 | 6e-15 | 3e-15 |
| trefoil | 5e-15 | 5e-15 | 2e-15 | 5e-15 | 7e-15 |
| hollow sphere | 2e-14 | 2e-14 | 1e-14 | 2e-14 | 9e-15 |

Convex domains (cube, sphere) and the flat-faced cross scale linearly. Non-convex domains bounded
by a fine, curved mesh (torus, trefoil, hollow sphere) already take 0.6-1.5 s at 1k seeds and grow
more slowly than N, so they are 8-19x slower than the sphere at 1k seeds and 2-3.3x at 100k.

### Comparison with geogram and CGAL

A local test on the author's Mac, not part of this repository: vor3d `dacc28e`, geogram `2a3f0f7`
(its restricted Voronoi diagram, with TetGen 1.5 for the tetrahedralization) and CGAL 6.1.1, on
one core of an Apple M2 Pro, CPU time, optimized builds. Both sides compute the same output for
N = 1000 random seeds (cell volumes, convex pieces, closed cell surfaces with neighbours, the cell
adjacency graph; geogram's side is assembled by harness code inside its timer), and the outputs
agree to 7e-15 in cell volume (relative to the mean cell volume) with no neighbour
mismatch. Reading and writing files is not timed.

| seconds, N = 1000 | cube | sphere | torus | cross | trefoil | hollow sphere |
|---|---|---|---|---|---|---|
| vor3d, diagram | 0.04 | 0.08 | 0.64 | 0.11 | 1.51 | 1.29 |
| geogram, diagram on vor3d's tets | 0.05 | 0.20 | 0.46 | 0.06 | 0.91 | 0.85 |
| vor3d, domain + diagram | 0.04 | 0.09 | 0.91 | 0.13 | 2.07 | 2.14 |
| geogram, TetGen + diagram | 0.04 | 0.19 | 0.48 | 0.06 | 0.79 | 1.03 |

- **Diagram alone** (rows 1-2): geogram clips the tetrahedralization that vor3d built, computed
  beforehand and untimed on both sides, so the clip is compared on the same tets. vor3d is 1.4-1.7x
  slower on the non-convex domains and up to 2.4x faster on the convex ones, which it clips
  against the faces instead of tets.
- **End to end** (rows 3-4): each side also builds its own domain; geogram tetrahedralizes the
  boundary with TetGen (no Steiner points on the boundary, interior Steiner points rounded to
  `double`s). vor3d is 1.9-2.6x slower on the non-convex domains. Two parts: its domain build
  (exact constrained tetrahedralization and exact inside test) is slower than TetGen, and its
  tetrahedralization has 1.2-2x more tets than TetGen's (geogram's clip is 1.3-1.6x faster on
  TetGen's tets than on vor3d's).
- **Constrained tetrahedralization alone**: vor3d takes 1.4-3.9x the time of CGAL's
  `make_conforming_constrained_Delaunay_triangulation_3` and 1.3-2.5x the time of TetGen. On one
  further test mesh (1066 vertices) TetGen crashed; vor3d and CGAL built it.

## Build

```sh
git clone --recursive https://github.com/ferxinii/vor3d.git
cd vor3d
cmake -B build
cmake --build build -j
```

Requires CMake >= 3.20 and a C and a C++ compiler (the exact predicates are C++ templates). The
default build is `-O3` with link-time optimization; asserts stay enabled on purpose.

To use it from your own CMake project:

```cmake
add_subdirectory(vor3d)
target_link_libraries(my_app PRIVATE vor3d)
```

Examples (`example/`) and tests (`tests/`, CTest, `-DVOR3D_BUILD_TESTS=ON`) build separately.

## Quick start

100 random seeds in a torus (`example/meshes/torus.obj`):

```c
#include <stdio.h>
#include <stdlib.h>
#include "vor3d.h"

int main(void)
{
    /* Domain: closed, outward-oriented triangle mesh (convex or not). */
    s_trimesh mesh = trimesh_from_obj("torus.obj");
    s_vor3d_domain dom = vor3d_domain_from_trimesh(NULL, &mesh);

    /* 100 random seeds inside the domain. */
    s_points seeds = { 0, malloc(100 * sizeof(s_point)) };
    while (seeds.N < 100) {
        s_point p = dom.bbox_min;
        for (int k = 0; k < 3; k++)
            p.coords[k] += (dom.bbox_max.coords[k] - dom.bbox_min.coords[k]) * rand() / RAND_MAX;
        if (vor3d_domain_contains(&dom, p)) seeds.p[seeds.N++] = p;
    }

    /* Voronoi diagram clipped to the domain (weights = NULL; pass w[] for a power diagram);
       merging stray components: each seed owns one connected region. */
    s_vor3d_opts opts = { .diagram_merge_stray_components = true };
    s_vdiagram vd = vdiagram_from_seeds(&opts, &dom, &seeds, NULL, NULL);
    for (int i = 0; i < vd.seeds.N; i++)
        printf("cell %d: volume %g\n", i, vd.vcells[i].volume);
    printf("domain %g, relative error %.1e\n", vd.domain_volume, vd.vol_rel_err);

    free_vdiagram(&vd); free_points(&seeds); free_vor3d_domain(&dom); free_trimesh(&mesh);
}
```

Convex domains can also be built directly from points (`vor3d_domain_from_points`, their convex
hull) or from an `s_convh` (`vor3d_domain_from_convh`).

## Plotting (optional)

```c
#include "plot/vor3d_plot.h"

vor3d_plot_vdiagram(&vd, "vd.png", (r3d_view){ 60, 30, 0 }, 800);   /* view angles, fill, pixels */
```

Needs `gnuplot` in `PATH` (and `ffmpeg` for GIFs). Scenes can be composed from cells, meshes,
tetrahedralizations, alpha complexes, medial axes and points; see the header comment of
`include/plot/vor3d_plot.h`. All figures in this README come from `example/readme_figures.c`.

## API overview

| Header | Contents |
|---|---|
| `vor3d.h` | Domains (`vor3d_domain_from_trimesh / _points / _convh`, `vor3d_domain_contains`) and diagrams (`vdiagram_from_seeds`, `s_vdiagram`, `s_vcell`, `vdiagram_find_cell`) |
| `vor3d_opts.h` | Per-call options: duplicate tolerance, optional RNG for point-location walks |
| `delaunay.h` | Delaunay / regular triangulation (`delaunay_3d`) and constrained tetrahedralization of a closed mesh (`tetrahedralize_trimesh`), as an `s_tetmesh` with tet neighbours |
| `alpha.h` | `alpha_complex_3d`, `alpha_shape_3d` (weighted or not) |
| `medax.h` | `medax_from_trimesh`: approximate inner medial axis, ball radii, medial graph |
| `volsph.h` | `volume_union_spheres` with per-ball contributions; analytic 2- and 3-ball unions and intersections |

Every result owns its memory and has a matching `free_*` function; failures return a zeroed
result that the matching `*_is_valid` function rejects.

## Known limitations

- **Delaunay up to rounding.** A non-convex domain's tetrahedralization is the constrained Delaunay
  one of the exact Steiner points. In the rounded coordinates the Delaunay property need not hold
  exactly, and it can be lost where a tet was repaired. Mesh faces that contain Steiner points are
  reproduced up to rounding. A rounding that keeps every tet valid need not exist (Diazzi et al.
  2023, Sec. 6.2); if the repair fails, the call fails with a message. It does fail where nearly
  flat parts of the surface fold by about a rounding error between neighbouring triangles: there
  the exact tetrahedralization can hold tets thinner than one rounding step. Examples are surfaces
  with computed vertices, such as the surface of a Voronoi cell, and shapes with edges within about
  1e-6 degrees of flat. The reference implementation of Diazzi et al. fails on the same inputs.
- **Some valid non-convex meshes fail.** Building the tetrahedralization can fail, mostly on very
  thin slabs and slots and on spiky shapes (too many Steiner points, or a face that cannot be
  recovered). It prints the reason to stderr and returns an empty result.
- **Single-threaded.** A diagram is built on one thread, and concurrent calls from several
  threads are not supported yet.
- **Misaligned `double` accesses in the vendored implicit predicates**
  (`external/geometry/external/implicit_predicates`, Attene's indirect predicates). Its expansion
  memory pool (`memPool.h`, `MultiPool`) prefixes every block with a 4-byte header and returns
  the address after it, so `double` arrays taken from the pool start 4 bytes off an 8-byte
  boundary. This only happens on the slow exact fallback (near-degenerate inputs whose expansions
  outgrow 32 doubles). Results are unaffected and Apple Silicon / x86-64 handle unaligned
  `double` loads and stores in hardware, but it is undefined behaviour in C/C++: UBSan reports it
  (`numerics.hpp`, `expansionObject::Sub_product`), so sanitizer runs need
  `-fno-sanitize=alignment`, and it could fault on a strict-alignment platform. Fix if ever
  needed: an 8-byte block header in `memPool.h`.

## References

- H. Ledoux. Computing the 3D Voronoi diagram robustly: an easy explanation. *ISVD 2007*.
- L. Diazzi, D. Panozzo, A. Vaxman, M. Attene. Constrained Delaunay tetrahedrization: a robust
  and practical approach. *ACM Trans. Graph.* 42(6), 2023.
- J. R. Shewchuk. Adaptive precision floating-point arithmetic and fast robust geometric
  predicates. *Discrete Comput. Geom.* 18, 1997.
- M. Attene. Indirect predicates for geometric constructions. *Computer-Aided Design* 126, 2020.
- T. Bartels, V. Fisikopoulos, M. Weiser. Fast floating-point filters for robust predicates.
  *BIT Numerical Mathematics* 63, 2023.
- H. Edelsbrunner, E. P. Mücke. Three-dimensional alpha shapes. *ACM Trans. Graph.* 13(1), 1994.
- H. Edelsbrunner. The union of balls and its dual shape. *Discrete Comput. Geom.* 13, 1995.
- P. Mach, P. Koehl. Geometric measures of large biomolecules: surface, volume, and pockets.
  *J. Comput. Chem.* 32(14), 2011.
- T. K. Dey, W. Zhao. Approximate medial axis as a Voronoi subcomplex. *Computer-Aided Design*
  36(2), 2004.

## License

MIT, see [LICENSE.txt](LICENSE.txt). Vendored code under `external/geometry/external/` keeps its
own license: the robust predicates (Bartels et al.) are under the Boost Software License 1.0,
Attene's indirect predicates are under the LGPL v3 (or later), and Shewchuk's predicates are in the
public domain.
