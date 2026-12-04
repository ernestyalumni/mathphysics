#!/usr/bin/env bash
# Second pass: the three YM-O09 files that do not depend on the October top level.
set -u
exec > /out/port2.log 2>&1
date -u
PK=""
for p in /packages/*/.lake/build/lib/lean; do PK="$PK:$p"; done
export LEAN_PATH="/out:/out/lib$PK"
fail=0
build() {
  echo "=== $1/$2"
  ( cd "$1" && nice -n 15 lean -j 1 -o "/out/$2.olean" "$2.lean" ) || { echo "=== FAILED at $1/$2"; fail=1; }
}
for m in FinalBand FinalSeed DyadicOrder; do build /evidence/YM-O09 $m; done
date -u
if [ "$fail" = 0 ]; then echo "=== second pass finished"; else echo "=== second pass FAILED"; exit 1; fi
