#!/usr/bin/env bash
# check.sh PACKAGES OUT
# Compiles Walsh.lean of packet R63 and SectorSplit.lean of this folder in the offline Lean container.
# PACKAGES: the .lake/packages folder of a built copy of the proof (Mathlib objects).
# OUT: a writable folder; it receives the compiled objects and the two logs. Walsh.lean takes about
# ten minutes and is skipped when OUT already holds its object.
# Exit status 0 only if SectorSplit.lean compiles without an error, a warning or sorry.
set -euo pipefail
packages=$(cd "$1" && pwd); out=$(cd "$2" && pwd)
evidence=$(cd "$(dirname "$0")/.." && pwd)
docker run --rm --pull never --network none --read-only --cap-drop ALL --security-opt no-new-privileges \
  -v "$packages":/packages:ro -v "$evidence":/evidence:ro -v "$out":/out ym-lean:4.32.0 bash -c '
    PK=""; for p in /packages/*/.lake/build/lib/lean; do PK="$PK:$p"; done
    export LEAN_PATH="/out$PK"
    if [ ! -s /out/Walsh.olean ]; then
      cd /evidence/YM-R63 && lean -o /out/Walsh.olean.part Walsh.lean > /out/Walsh.log 2>&1 && mv /out/Walsh.olean.part /out/Walsh.olean
    fi
    cd /evidence/YM-Q02
    status=0; lean -o /out/SectorSplit.olean.part SectorSplit.lean > /out/SectorSplit.log 2>&1 || status=$?
    [ $status -eq 0 ] && mv /out/SectorSplit.olean.part /out/SectorSplit.olean
    echo "SectorSplit: exit $status"'
cat "$out/SectorSplit.log"
if grep -q -E ": error|: warning|sorry" "$out/SectorSplit.log" || [ ! -s "$out/SectorSplit.olean" ]; then
  echo "CHECK FAILED"; exit 1
fi
echo "CHECK PASSED: $(grep -c 'depends on axioms' "$out/SectorSplit.log") axiom reports"
