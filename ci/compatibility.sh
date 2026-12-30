#!/bin/sh
# Usage from repo root: sh ci/compatibility.sh /path/to/v0.19.0
set -eu
old_tree=${1:?Supply the v0.19.0 source tree at 038946fb9eac}
make -f ci/Makefile build/portable/compatibility
tmp=$(mktemp -d "$PWD/build/compat.XXXXXX")
trap 'rm -rf "$tmp"' EXIT
"${CXX:-g++}" -std=c++17 -O2 -pthread -UNDEBUG -DMARS_019 -I"$old_tree/src" \
    tests/compatibility.cpp -o "$tmp/old"
new=build/portable/compatibility
"$tmp/old" seed "$tmp/a"
"$new" seed "$tmp/b"
cmp "$tmp/a" "$tmp/b"
"$tmp/old" "$tmp/b" "$tmp/c"
"$new" "$tmp/a" "$tmp/d"
cmp "$tmp/c" "$tmp/d"
echo "Format 15 and both resumed trajectories are byte identical"
