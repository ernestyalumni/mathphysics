#!/usr/bin/env bash
# Replay the declarations of this folder in an offline Lean container.
#
# Usage: replay.sh <built-pinned-checkout> <packet-evidence-root> <output-folder>
#
#   <built-pinned-checkout>  the original Wilson development at 3456e5e, compiled
#   <packet-evidence-root>   ledger/evidence of the packet branch at 59a24b4 (YM-R25 ... YM-R56)
#   <output-folder>          an empty folder; receives the compiled objects and replay.log
#
# It compiles the dependency chain of R56 in the order of YM-R56/verify.py, then the period
# arithmetic and family lemma of R25, the companion that YM-R25/generate.py writes from the pinned
# Git objects, and the five files of this folder. Each file prints its own axiom report.
set -eu
[ $# = 3 ] || { echo "usage: replay.sh <built-pinned-checkout> <packet-evidence-root> <output-folder>" >&2; exit 2; }
TREE=$(cd "$1" && pwd); EVID=$(cd "$2" && pwd); OUT=$(cd "$3" && pwd)
HERE=$(cd "$(dirname "$0")" && pwd)
[ "$(git -C "$TREE" rev-parse HEAD)" = 3456e5e75cf8d4cd558955a5c7638fba2d68f464 ] || { echo "unexpected source revision" >&2; exit 2; }
[ -z "$(git -C "$TREE" status --porcelain --untracked-files=no)" ] || { echo "tracked files of the checkout are modified" >&2; exit 2; }
[ -z "$(ls -A "$OUT")" ] || { echo "output folder is not empty" >&2; exit 2; }
mkdir "$OUT/src"
python3 -B -c "import runpy,sys; sys.stdout.write(runpy.run_path(sys.argv[1])['portable_source']())" "$EVID/YM-R42/portable.py" > "$OUT/src/Portable.lean"
python3 -B "$EVID/YM-R25/generate.py" "$TREE" "$OUT/src/PeriodAudit.lean"
cat > "$OUT/src/chain.sh" <<'EOF'
set -eu
export LEAN_PATH=/out:/work/.lake/build/lib/lean
for p in /work/.lake/packages/*/.lake/build/lib/lean; do LEAN_PATH="$LEAN_PATH:$p"; done
build() { echo "=== $1/$2"; ( cd "$1" && nice -n 15 lean -j 1 -o "/out/$2.olean" "$2.lean" ); }
E=/evidence
build /out/src Portable
for m in TraceWords Scale KernelSlab TopBasis ActualSlab; do build $E/YM-R42 $m; done
for m in WilsonSlabs WilsonGluing PinnedBanks GridShift PinnedShift MeshSource; do build $E/YM-R31 $m; done
for m in FixedWidth Compound CompoundLimit; do build $E/YM-R33 $m; done
for m in SourceBrick DriveTrace WordTour BrickTrace FourTrace; do build $E/YM-R35 $m; done
build $E/YM-R37 Rectangular; build $E/YM-R38 Nested; build $E/YM-R39 ScalarMoments
build $E/YM-R43 FiniteMargin; build $E/YM-R43 WilsonMargin; build $E/YM-R45 Coherent; build $E/YM-R45 Limit
build $E/YM-R46 Common; build $E/YM-R46 NativeError; build $E/YM-R26 ChamberGap; build $E/YM-R26 BoundaryGap
build $E/YM-R30 SmearedWords; build $E/YM-R30 SmearedBand; build $E/YM-R39 Joined
build $E/YM-R44 AnyControl; build $E/YM-R44 Simultaneous
for m in Rows SelectedRows RectangleBand; do build $E/YM-R48 $m; done
for m in GraphHeat GraphTorus GraphTrace GraphCollision; do build $E/YM-R54 $m; done
for m in AxisCut AxisEnergy AxisOriginal; do build $E/YM-R55 $m; done
for m in BoxRules WilsonRecursion WilsonDyadic WilsonSeedBand; do build $E/YM-R56 $m; done
build $E/YM-R25 PeriodArithmetic; build $E/YM-R25 DyadicFamily; build /out/src PeriodAudit
for m in FinalBand FinalSeed DyadicOrder SeedOnFamily FundedBand; do build /mine $m; done
echo "=== replay finished"
EOF
docker run --rm --pull never --network none --read-only --cap-drop ALL --security-opt no-new-privileges \
  --cpus 2 --memory 12g --memory-swap 12g --tmpfs /tmp:size=64m \
  --mount "type=bind,src=$TREE,dst=/work,readonly" --mount "type=bind,src=$EVID,dst=/evidence,readonly" \
  --mount "type=bind,src=$HERE,dst=/mine,readonly" --mount "type=bind,src=$OUT,dst=/out" \
  --entrypoint bash ym-lean:4.32.0 /out/src/chain.sh > "$OUT/replay.log" 2>&1 || { tail -n 20 "$OUT/replay.log" >&2; exit 1; }
if grep -q -E "error:|warning:|sorryAx" "$OUT/replay.log"; then echo "replay log has an error, a warning or sorryAx" >&2; exit 1; fi
if grep "depends on axioms" "$OUT/replay.log" | grep -v -q -E "\[(propext|Classical\.choice|Quot\.sound)(, (propext|Classical\.choice|Quot\.sound))*\]$"; then
  echo "a declaration uses an axiom outside propext, Classical.choice, Quot.sound" >&2; exit 1
fi
for name in almanac_band_from_rectangles final_band_from_rectangles final_band_from_wilson_seed \
            DyadicPeriods.refine dyadic_order_of_shape seed_band_on_period_family funded_band_from_wilson_seed; do
  grep -q "\.$name' depends on axioms" "$OUT/replay.log" || { echo "missing axiom report for $name" >&2; exit 1; }
done
grep -E "(almanac_band|final_band|DyadicPeriods\.refine|dyadic_order_of_shape|seed_band_on_period_family|funded_band)" "$OUT/replay.log"
echo "replay passed: $(grep -c 'depends on axioms' "$OUT/replay.log") declarations, standard axioms only"
