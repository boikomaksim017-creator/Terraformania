#!/usr/bin/env bash
# Build every translation unit for one matching experimental geometry.
set -eu
cd "$(dirname "$0")/.."
scale=${1:-2}
if (( $# )); then shift; fi
case "$scale" in
    1|2|4|8) ;;
    *) echo "Usage: bash ci/grid.sh [1|2|4|8] [--bench|--geometry|--build-only]" >&2; exit 2 ;;
esac
out=${GRID_OUT:-build}
mkdir -p "$out"
"${CXX:-g++}" -std=c++17 -O2 -pthread -UNDEBUG -ffp-contract=off -DMARS_GRID_SCALE="$scale" \
    src/sim/*/*.cpp src/platform/resources.cpp src/tools/grid.cpp -o "$out/grid-$scale"
if [[ ${1:-} != --build-only ]]; then
    "$out/grid-$scale" "$@"
fi
