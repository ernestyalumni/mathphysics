#!/bin/sh
# Run inside the pinned offline image. The first argument points to the
# evidence directory and the second to a fresh output of stage.py.
set -eu
src=${1:?pass the evidence directory}
staged=${2:?pass the staged dependencies}
work=$(mktemp -d)
cd "$work"
export LEAN_NUM_THREADS=1
export LEAN_PATH="$work:${LEAN_PATH:-}"
lean --version | grep 'version 4.35.0,'
compile() {
  file="$1.lean"
  cp "$2/$file" .
  sha256sum "$file"
  if grep -nE '\b(axiom|sorry|admit|native_decide|unsafe)\b' "$file"; then
    echo "Rejected unsupported declaration or proof shortcut in $file" >&2
    exit 1
  fi
  if ! nice -n 19 lean -j1 -o "$1.olean" "$file" > report.txt 2>&1; then
    cat report.txt >&2
    exit 1
  fi
  if grep -Eq 'sorryAx|: error:|declaration uses' report.txt; then
    cat report.txt >&2
    exit 1
  fi
  if [ "$2" = "$src" ] && grep -q ': warning:' report.txt; then
    cat report.txt >&2
    exit 1
  fi
  grep -E 'depends on axioms:|does not depend on any axioms' report.txt || true
  printf 'COMPILED %s\n' "$1"
}
for part in GrowthBase Boxes Calibration Spectrum Derivative Raw Limits Matrix Native; do
  compile "$part" "$src"
done
for part in PinGauge PinNN PinQuad PinMoment PinProjected PinList PinTrace \
    PinSite PinAxis GraphHeat GraphTorus GraphTrace AxisCut AxisEnergy AxisReal AxisRotation; do
  compile "$part" "$staged"
done
compile Realization "$src"
for theorem in wilson_growth wilson_ratio wilson_margin wilson_graph_margin \
    wilson_growth_wide wilson_ratio_wide wilson_margin_wide wilson_graph_margin_wide; do
  grep -Fq "'YMR134.$theorem' depends on axioms: [propext, Classical.choice, Quot.sound]" report.txt
done
echo 'ACCEPTED Wilson declarations with standard foundations'
