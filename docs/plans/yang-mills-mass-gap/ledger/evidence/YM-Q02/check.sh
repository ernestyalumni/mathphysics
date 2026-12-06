#!/usr/bin/env bash
# check.sh PACKAGES OUT
# Compiles Walsh.lean of packet R63 and SectorSplit.lean of this folder in the offline Lean container.
# PACKAGES: the .lake/packages folder of a built copy of the proof (Mathlib objects).
# OUT: a writable folder that holds no SectorSplit object or log yet (the script refuses otherwise, so
# that an old result cannot stand in for a failed run). Walsh.lean takes about ten minutes; its object
# is reused only if OUT/Walsh.sha256 records the checksum of the present source.
# Exit status 0 only if Lean returns 0 for SectorSplit.lean, its log has no error, warning or sorry,
# and exactly nine axiom reports are printed.
set -euo pipefail
packages=$(cd "$1" && pwd); out=$(cd "$2" && pwd)
evidence=$(cd "$(dirname "$0")/.." && pwd)
if [ -e "$out/SectorSplit.olean" ] || [ -e "$out/SectorSplit.log" ]; then
  echo "refusing: $2 already holds a SectorSplit object or log; use a new folder" >&2; exit 2
fi
walsh=$(sha256sum "$evidence/YM-R63/Walsh.lean" | cut -d' ' -f1)
if [ ! -s "$out/Walsh.olean" ] || [ "$(cat "$out/Walsh.sha256" 2>/dev/null)" != "$walsh" ]; then build_walsh=1; else build_walsh=0; fi
status=0
docker run --rm --pull never --network none --read-only --cap-drop ALL --security-opt no-new-privileges \
  -e BUILD_WALSH="$build_walsh" \
  -v "$packages":/packages:ro -v "$evidence":/evidence:ro -v "$out":/out ym-lean:4.32.0 bash -c '
    PK=""; for p in /packages/*/.lake/build/lib/lean; do PK="$PK:$p"; done
    export LEAN_PATH="/out$PK"
    if [ "$BUILD_WALSH" = 1 ]; then
      cd /evidence/YM-R63 && lean -o /out/Walsh.olean Walsh.lean > /out/Walsh.log 2>&1 || exit 3
    fi
    cd /evidence/YM-Q02 && lean -o /out/SectorSplit.olean SectorSplit.lean > /out/SectorSplit.log 2>&1' || status=$?
[ "$build_walsh" = 1 ] && [ $status -ne 3 ] && echo "$walsh" > "$out/Walsh.sha256"
cat "$out/SectorSplit.log" 2>/dev/null || true
reports=$(grep -c 'depends on axioms' "$out/SectorSplit.log" 2>/dev/null || true)
if [ $status -ne 0 ] || [ ! -s "$out/SectorSplit.olean" ] || grep -q -E ": error|: warning|sorry" "$out/SectorSplit.log" || [ "$reports" != 9 ]; then
  echo "CHECK FAILED (Lean status $status, axiom reports ${reports:-0})"; exit 1
fi
echo "CHECK PASSED: 9 axiom reports"
