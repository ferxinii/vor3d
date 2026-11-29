#!/bin/bash
# Build (optimized, asserts ON) and run the performance suite.
# Usage: tests/bench/bench.sh <label> [filter-substring]
# Results are appended to bench_results/<label>.txt and echoed.
# Uses the CMake default build (-O3 + LTO, asserts ON) plus -g for profiling.
# Asserts in this codebase are load-bearing (e.g. id_where_equal_int falls
# through to a bogus index if compiled out) -- never add -DNDEBUG here.
set -e
cd "$(dirname "$0")/../.."

LABEL="${1:?usage: tests/bench/bench.sh <label> [filter]}"
FILTER="$2"

cmake -B build-bench -DCMAKE_C_FLAGS="-g" -DCMAKE_CXX_FLAGS="-g" \
      -DCMAKE_BUILD_TYPE= > /dev/null
cmake --build build-bench -j 8 > /dev/null

G=build-bench/external/geometry/external
cc -O3 -flto=thin -g -o build-bench/bench_suite tests/bench/bench_suite.c \
    -Iinclude -Iexternal/geometry/include -Iexternal/geometry/external/robust_predicates \
    -Isrc -Isrc/hlibs \
    -DGEOMETRY_COMPILE_LP -DGEOMETRY_COMPILE_TESTS_IMPLICIT -DGEOMETRY_COMPILE_TESTS_POWER \
    build-bench/libvor3d.a \
    build-bench/external/geometry/libgeometry.a \
    $G/implicit_predicates/libimplicit_predicates.a \
    $G/robust_predicates/libpredicates_basic.a \
    $G/robust_predicates/libpredicates_lp.a \
    $G/robust_predicates/libpredicates_power.a \
    -lm -lc++

mkdir -p bench_results
OUT="bench_results/${LABEL}.txt"
{
    echo "## label=${LABEL} date=$(date '+%Y-%m-%d %H:%M:%S') commit=$(git rev-parse --short HEAD)$(git diff --quiet || echo '+dirty')"
    MEDAX_PROFILE=1 ./build-bench/bench_suite example/meshes/trefoil.obj "$FILTER" 2> "bench_results/${LABEL}.stderr.log"
    grep '^\[medax\]\[t\]' "bench_results/${LABEL}.stderr.log" | sed 's/^/  /' || true
} | tee -a "$OUT"
echo "(saved to $OUT; medax stage timers + logs in bench_results/${LABEL}.stderr.log)"
