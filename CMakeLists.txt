cmake_minimum_required(VERSION 3.20)
project(vor3d LANGUAGES C CXX)

# Default build (no CMAKE_BUILD_TYPE): -O3 + link-time optimization, asserts kept
# (they are load-bearing). An explicit CMAKE_BUILD_TYPE (e.g. Debug) overrides it.
if (NOT CMAKE_BUILD_TYPE)
    add_compile_options(-O3)
    include(CheckIPOSupported)
    check_ipo_supported(RESULT _ipo_ok OUTPUT _ipo_msg LANGUAGES C)
    if (_ipo_ok)
        set(CMAKE_INTERPROCEDURAL_OPTIMIZATION ON)
    else()
        message(STATUS "LTO not supported, building without it: ${_ipo_msg}")
    endif()
endif()

if (NOT TARGET geometry)
    # Optional parts of geometry that vor3d needs:
    #  TESTS_POWER    test_orthosphere/test_orthosphere_w (dt.c, acplx.c)
    #  LP             lp2_*/lp3_* LP feasibility, lp.h (seed_dt.c, clip_*.c)
    #  TESTS_IMPLICIT itest_* exact implicit predicates (dt.c, cdt.c)
    set(GEOMETRY_COMPILE_TESTS_POWER ON CACHE BOOL "" FORCE)
    set(GEOMETRY_COMPILE_LP ON CACHE BOOL "" FORCE)
    set(GEOMETRY_COMPILE_TESTS_IMPLICIT ON CACHE BOOL "" FORCE)
    add_subdirectory(external/geometry)
endif()

add_library(vor3d STATIC
    src/vor3d.c
    src/dt.c
    src/cdt.c
    src/scplx.c
    src/acplx.c
    src/ashape.c
    src/seed_dt.c
    src/clip_convex.c
    src/clip_cdt.c
    src/cell_surface.c
    src/piece_comb.c
    src/facet_tri.c
    src/medax.c
    src/volsph.c
)

target_include_directories(vor3d
    PUBLIC
        ${CMAKE_CURRENT_SOURCE_DIR}/include
)

target_link_libraries(vor3d
    PRIVATE
        predicates_basic     # orient3d_dd (dt.c)
        predicates_lp        # lp3_* + power_lp3_* (surf_vkey.h)
        predicates_power     # power_incircle3d (dt.c)
    PUBLIC
        geometry  # Users need to know about s_point, gtests_implicit predicates
)

target_compile_options(vor3d
    PRIVATE
        -Wall -Werror -Wextra
)

# Regression tests (CTest): cmake -B build -DVOR3D_BUILD_TESTS=ON, then ctest --test-dir build
option(VOR3D_BUILD_TESTS "Build the regression tests in tests/" OFF)
if (VOR3D_BUILD_TESTS)
    enable_testing()
    add_subdirectory(tests)
endif()
