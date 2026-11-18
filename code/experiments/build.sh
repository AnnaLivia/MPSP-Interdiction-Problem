#!/usr/bin/env bash
# Build the C++ solver and run the regression tests.
#   GUROBI_HOME=/path/to/gurobi/linux64 code/experiments/build.sh
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
: "${GUROBI_HOME:?set GUROBI_HOME to the Gurobi directory that contains include/ and lib/}"
cmake -S "$ROOT/code" -B "$ROOT/code/build" -DGUROBI_HOME="$GUROBI_HOME" -DCMAKE_BUILD_TYPE=Release
cmake --build "$ROOT/code/build" -j "${BUILD_JOBS:-6}"
ctest --test-dir "$ROOT/code/build" --output-on-failure
echo "Build OK: code/build/apsp_solve and code/build/mpsp_solve"
