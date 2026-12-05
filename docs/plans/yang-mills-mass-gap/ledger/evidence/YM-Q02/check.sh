#!/usr/bin/env bash
# check.sh PACKAGES OUT
# Compiles Walsh.lean of packet R63 and SectorSplit.lean of this folder in the offline Lean container.
# PACKAGES: the .lake/packages folder of a built copy of the proof (Mathlib objects).
# OUT: an empty writable folder; it receives the compiled objects and the two logs.
set -euo pipefail
packages=$(cd "$1" && pwd); out=$(cd "$2" && pwd)
evidence=$(cd "$(dirname "$0")/.." && pwd)
docker run --rm --pull never --network none --read-only --cap-drop ALL --security-opt no-new-privileges \
  -v "$packages":/packages:ro -v "$evidence":/evidence:ro -v "$out":/out ym-lean:4.32.0 bash -c '
    PK=""; for p in /packages/*/.lake/build/lib/lean; do PK="$PK:$p"; done
    export LEAN_PATH="/out$PK"
    cd /evidence/YM-R63 && lean -o /out/Walsh.olean Walsh.lean > /out/Walsh.log 2>&1
    echo "Walsh: exit $?"
    cd /evidence/YM-Q02 && lean -o /out/SectorSplit.olean SectorSplit.lean > /out/SectorSplit.log 2>&1
    echo "SectorSplit: exit $?"'
cat "$out/SectorSplit.log"
