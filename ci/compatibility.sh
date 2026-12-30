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
"$tmp/old" seed "$tmp/a"
"$new" seed "$tmp/b"
compare() {
    cmp "$1" "$2" && return 0
    python3 - "$1" "$2" <<'PYDATA'
from pathlib import Path
import struct
import sys
a, b = [Path(name).read_bytes() for name in sys.argv[1:]]
print("Sizes", len(a), len(b), "differing bytes", sum(x != y for x, y in zip(a, b)))
for i in range(104, 104 + 7200 * 144, 8):
    old, new = (struct.unpack_from("<d", data, i)[0] for data in (a, b))
    if old != new:
        print("First cell difference", divmod((i-104)//8, 18), old, new, "delta", new-old)
        break
PYDATA
    return 1
}
compare "$tmp/a" "$tmp/b"
"$tmp/old" "$tmp/b" "$tmp/c"
"$new" "$tmp/a" "$tmp/d"
compare "$tmp/c" "$tmp/d"
echo "Format 15 and both resumed trajectories are byte identical"
