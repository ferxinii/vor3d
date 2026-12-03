#!/bin/bash
# Build (CMake default: -O3 + LTO, asserts ON) and run tests/bench/readme_bench.c, which prints the
# README performance tables and writes perf_time.png / perf_error.png.
# Usage: tests/bench/readme_bench.sh [OUT_DIR=docs/img] [N_max=100000]
set -e
cd "$(dirname "$0")/../.."

cmake -B build-bench -DCMAKE_BUILD_TYPE= > /dev/null
cmake --build build-bench -j 8 > /dev/null

G=build-bench/external/geometry/external
cc -O3 -flto=thin -o build-bench/readme_bench tests/bench/readme_bench.c \
    -Iinclude -Iexternal/geometry/include \
    -DGEOMETRY_COMPILE_LP -DGEOMETRY_COMPILE_TESTS_IMPLICIT -DGEOMETRY_COMPILE_TESTS_POWER \
    -DMESH_DIR="\"$PWD/example/meshes\"" \
    build-bench/libvor3d.a \
    build-bench/external/geometry/libgeometry.a \
    $G/implicit_predicates/libimplicit_predicates.a \
    $G/robust_predicates/libpredicates_basic.a \
    $G/robust_predicates/libpredicates_lp.a \
    $G/robust_predicates/libpredicates_power.a \
    $G/predicates_shewchuck/libpredicates_shewchuck.a \
    -lm -lc++

./build-bench/readme_bench "${1:-docs/img}" "${2:-100000}"
