#!/bin/sh
# Usage from repo root: sh ci/compatibility.sh /path/to/v0.19.0
set -eu
old_tree=${1:?Supply the v0.19.0 source tree at 038946fb9eac}
make -f ci/Makefile build/portable/compatibility
tmp=$(mktemp -d "$PWD/build/compat.XXXXXX")
trap 'rm -rf "$tmp"' EXIT
"${CXX:-g++}" -std=c++17 -O2 -pthread -UNDEBUG -ffp-contract=off -DMARS_019 -I"$old_tree/src" \
    tests/compatibility.cpp -o "$tmp/old"
new=build/portable/compatibility
# The physics changed. Compare two v0.20 trajectories from the same
# format-15 checkpoint, with and without a format-16 save in between.
"$tmp/old" seed "$tmp/a"
"$new" "$tmp/a" "$tmp/direct"
"$new" "$tmp/a" "$tmp/resumed" "$tmp/migrated"
cmp "$tmp/direct" "$tmp/resumed"
echo "Migrated v0.19 and reloaded v0.20 continuations are byte identical"
