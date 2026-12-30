#!/bin/sh
# Usage from repo root: sh ci/compatibility.sh /path/to/v0.20.0
set -eu
old_tree=${1:?Supply the v0.20.0 source tree at 27810e5cbae5}
out=${OUT:-build/portable}
make -f ci/Makefile OUT="$out" "$out/compatibility"
tmp=$(mktemp -d "$PWD/build/compat.XXXXXX")
trap 'rm -rf "$tmp"' EXIT
# The v0.20 writer uses its own compiled modules and planet resources.
"${CXX:-g++}" -std=c++17 -O2 -pthread -UNDEBUG -ffp-contract=off -DMARS_020 -I"$old_tree/src" \
    tests/compatibility.cpp "$old_tree"/src/sim/*/*.cpp "$old_tree"/src/storage/*.cpp \
    "$old_tree/src/platform/replace.cpp" "$old_tree/src/platform/resources.cpp" -o "$tmp/old"
(cd "$old_tree" && "$tmp/old" seed "$tmp/a")
# Compare two v0.21 trajectories from one real format-16 checkpoint,
# with and without a save and reload of the migrated state in between.
"$out/compatibility" "$tmp/a" "$tmp/direct"
"$out/compatibility" "$tmp/a" "$tmp/resumed" "$tmp/migrated"
# Only the format number and checksum may change in the v0.20 payload.
# In particular, keep the actual unfinished solar ledger verbatim.
python3 -I - "$tmp/a" "$tmp/migrated" <<'PY'
from pathlib import Path
import sys
old, new = (Path(name).read_bytes() for name in sys.argv[1:])
if old[:4] != new[:4] or old[8:-4] != new[8:len(old)-4]:
    raise SystemExit("Changed v0.20 fields during migration")
if new[len(old)-4:-4] != bytes((7200*8*2+1)*8):
    raise SystemExit("Unexpected initial wind or potential energy")
PY
cmp "$tmp/direct" "$tmp/resumed"
echo "Migrated v0.20 and reloaded v0.21 continuations are byte identical"
