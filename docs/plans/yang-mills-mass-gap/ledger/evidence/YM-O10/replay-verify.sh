#!/usr/bin/env bash
# replay-verify.sh OUT
# Independent check of a finished replay (added after the Codex review of December 4, finding 15:
# replay-inner.sh could announce completion after a failed worker pipeline or a failed rename).
# It trusts no status line of the replay. It checks, for the output folder OUT of replay.sh:
#   1. every module of OUT/order/levels.txt has a nonempty compiled object and a log without an
#      error message or a use of sorry;
#   2. each of the 60 modules of the chain and of this folder, listed below, has a nonempty compiled
#      object and a log without a warning or an error message;
#   3. the axiom reports of these 60 logs name 201 distinct declarations, each depending only on
#      propext, Classical.choice and Quot.sound.
# Exit status 0 only if all three hold.
set -uo pipefail
export LC_ALL=C
out=$(cd "$1" && pwd)
bad=0
fail() { echo "FAIL: $*"; bad=1; }

n=0; missing=0
while read -r _ m; do
  n=$((n + 1)); f="${m//.//}"
  [ -s "$out/lib/$f.olean" ] || { missing=$((missing + 1)); [ $missing -le 5 ] && echo "missing object: $m"; }
  [ -f "$out/log/$m.log" ] || { missing=$((missing + 1)); [ $missing -le 5 ] && echo "missing log: $m"; }
done < "$out/order/levels.txt"
echo "modules listed: $n; missing objects or logs: $missing"
[ "$n" -eq 9997 ] || fail "expected 9,997 modules in the closure, found $n"
[ "$missing" -eq 0 ] || fail "$missing objects or logs of the closure are missing"
errors=$(cat "$out"/log/*.log 2>/dev/null | grep -c ': error' || true)
sorries=$(cat "$out"/log/*.log 2>/dev/null | grep -c -i 'sorry' || true)
echo "error messages in the closure logs: $errors; uses of sorry: $sorries"
[ "$errors" -eq 0 ] || fail "error messages in the closure logs"
[ "$sorries" -eq 0 ] || fail "sorry in the closure logs"

chain="Portable TraceWords Scale KernelSlab TopBasis ActualSlab WilsonSlabs WilsonGluing PinnedBanks
GridShift PinnedShift MeshSource FixedWidth Compound CompoundLimit SourceBrick DriveTrace WordTour
BrickTrace FourTrace Rectangular Nested ScalarMoments FiniteMargin WilsonMargin Coherent Limit Common
NativeError ChamberGap BoundaryGap SmearedWords SmearedBand Joined AnyControl Simultaneous Rows
SelectedRows RectangleBand GraphHeat GraphTorus GraphTrace GraphCollision AxisCut AxisEnergy
AxisOriginal BoxRules WilsonRecursion WilsonDyadic WilsonSeedBand PeriodArithmetic FinalBand FinalSeed
DyadicOrder PublicBand SeedForms ExistenceBand PeriodCompanion ExistencePeriods GapForm"
c=0; : > "$out/verify-audit.txt"
for m in $chain; do
  c=$((c + 1))
  [ -s "$out/chain/$m.olean" ] || fail "missing chain object: $m"
  if [ -f "$out/chain/$m.log" ]; then
    if grep -q -E ': warning|: error|sorry' "$out/chain/$m.log"; then fail "warning, error or sorry in the log of $m"; fi
    grep -E 'depends on axioms|does not depend on any axioms' "$out/chain/$m.log" >> "$out/verify-audit.txt" || true
  else
    fail "missing chain log: $m"
  fi
done
echo "chain modules checked: $c"
[ "$c" -eq 60 ] || fail "expected 60 chain modules"
reports=$(sed "s/^'\([^']*\)'.*/\1/" "$out/verify-audit.txt" | sort -u | wc -l)
other=$(grep 'depends on axioms' "$out/verify-audit.txt" | sed 's/.*depends on axioms: //' | tr -d '[] ' | tr ',' '\n' \
        | grep -v -x -e propext -e Classical.choice -e Quot.sound -e '' | wc -l)
echo "distinct declarations reported: $reports; axiom names outside the standard three: $other"
[ "$reports" -eq 201 ] || fail "expected 201 distinct axiom reports, found $reports"
[ "$other" -eq 0 ] || fail "nonstandard axiom in a report"
if [ $bad -eq 0 ]; then echo "VERIFY PASSED"; else echo "VERIFY FAILED"; fi
exit $bad
