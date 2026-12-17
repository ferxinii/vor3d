# Regression tests, run with CTest. Enabled from the root CMakeLists.txt with
#   cmake -B build -DVOR3D_BUILD_TESTS=ON && cmake --build build
#   ctest --test-dir build -j8 --output-on-failure
# Each test is a program that exits 0 on success. They use library internals
# (src/, src/hlibs/, the predicate libraries), so they see the private headers.
# They run from the repo root: meshes are read from example/meshes.

set(GEOM ${PROJECT_SOURCE_DIR}/external/geometry)

# name | source | arguments
set(VOR3D_TESTS
    "test_orient3d_dd|tests/test_orient3d_dd.c|"
    "rt_validate|tests/rt_validate.c|"
    "rt_sos_degenerate|tests/rt_sos_degenerate.c|"
    "volume_conservation|tests/volume_conservation.c|"
    "convex_vs_ncvx|tests/convex_vs_ncvx.c|"
    "washer_annulus|tests/washer_annulus.c|"
    "clip_points|tests/clip_points.c|"
    "domain_contains|tests/domain_contains.c|tests/meshes/contains_lshape.obj"
    "domain_regions|tests/domain_regions.c|example/meshes/lshape.obj example/meshes/ushape.obj"
    "facet_tri|tests/facet_tri.c|"
    "find_cell|tests/find_cell.c|"
    "merge_strays|tests/merge_strays.c|"
    "want_cells|tests/want_cells.c|"
    "cell_surfaces|tests/cell_surfaces.c|"
    "convex_slivers|tests/convex_slivers.c|"
    "rounded_tets|tests/rounded_tets.c|tests/meshes/rounded_slot_1.obj tests/meshes/rounded_slot_2.obj tests/meshes/rounded_slot_3.obj tests/meshes/rounded_slot_4.obj tests/meshes/rounded_lshape.obj tests/meshes/rounded_ushape.obj tests/meshes/rounded_cross.obj tests/meshes/cdt_thin_slot.obj"
    "scale_invariance|tests/scale_invariance.c|"
    "volsph_contrib|tests/volsph_contrib.c|"
    "alpha_api|tests/alpha_api.c|"
    "tetmesh_api|tests/tetmesh_api.c|"
    "steiner_collapse|tests/steiner_collapse.c|example/meshes/cross.obj tests/meshes/rounded_slot_3.obj tests/meshes/cdt_slab_lshape.obj tests/meshes/cdt_starprism.obj"
    "cdt_validate|tests/cdt_validate.c|example/meshes/cross.obj example/meshes/lshape.obj example/meshes/ushape.obj example/meshes/torus_coarse.obj example/meshes/trefoil.obj tests/meshes/cdt_star_32.obj tests/meshes/cdt_star_32b.obj tests/meshes/rounded_ushape.obj tests/meshes/rounded_slot_3.obj tests/meshes/cdt_starprism.obj tests/meshes/cdt_slab_lshape.obj"
    # facets that need gift-wrapping (fail_3, fail_5, two8: hard only if it is forced)
    "cdt_giftwrap|tests/cdt_validate.c|tests/meshes/cdt_gw_min_2.obj tests/meshes/cdt_gw_min_4.obj tests/meshes/cdt_gw_min_6.obj tests/meshes/cdt_gw_min_6_20.obj tests/meshes/cdt_gw_fail_3.obj tests/meshes/cdt_gw_fail_5.obj tests/meshes/cdt_gw_two8.obj"
    # geometry's own tests (geometry has no test setup of its own)
    "geom_point_in_trimesh|external/geometry/tests/test_point_in_trimesh.c|"
    "geom_trimesh_convex|external/geometry/tests/test_trimesh_convex.c|"
    "geom_trimesh_repair|external/geometry/tests/test_trimesh_repair.c|"
    "geom_normals_det|external/geometry/tests/test_normals_det.c|"
    "geom_insphere|external/geometry/tests/test_insphere.c|"
    "geom_convhull|external/geometry/tests/test_convhull.c|"
    "geom_inside_grid|external/geometry/tests/test_inside_grid.c|example/meshes/trefoil.obj example/meshes/lshape.obj"
)

foreach(entry ${VOR3D_TESTS})
    string(REPLACE "|" ";" fields "${entry}")
    list(GET fields 0 name)
    list(GET fields 1 src)
    list(GET fields 2 args)
    separate_arguments(args)
    add_executable(${name} ${PROJECT_SOURCE_DIR}/${src})
    target_include_directories(${name} PRIVATE
        ${PROJECT_SOURCE_DIR}/src
        ${PROJECT_SOURCE_DIR}/src/hlibs
        ${GEOM}/external/robust_predicates)
    target_compile_definitions(${name} PRIVATE
        GEOMETRY_COMPILE_LP GEOMETRY_COMPILE_TESTS_IMPLICIT GEOMETRY_COMPILE_TESTS_POWER)
    target_link_libraries(${name} PRIVATE vor3d m)   # brings the predicate libraries too
    add_test(NAME ${name} COMMAND ${name} ${args}
             WORKING_DIRECTORY ${PROJECT_SOURCE_DIR})
endforeach()

# Known limitation: a Voronoi cell surface whose true CDT has tets that rounding
# inverts; it must fail loudly. Once it builds, make it a normal cdt_validate input.
add_test(NAME cdt_patch_sliver COMMAND cdt_validate tests/meshes/cdt_patch_sliver_cell.obj
         WORKING_DIRECTORY ${PROJECT_SOURCE_DIR})
set_tests_properties(cdt_patch_sliver PROPERTIES
    PASS_REGULAR_EXPRESSION "flat or inverted once the Steiner points are rounded")
