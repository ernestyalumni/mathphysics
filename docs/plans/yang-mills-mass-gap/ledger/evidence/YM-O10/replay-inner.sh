#!/usr/bin/env bash
# Runs inside the offline Lean container; started by replay.sh.
# Stage 1: the import closure of the November existence proof, level by level (/order/levels.txt).
# Stage 2: the packet chain from the rectangle premise to the energy band, and three files of YM-O09.
# Stage 3: PublicBand, SeedForms and ExistenceBand of this folder; the generated period companion
#          (/out/src/PeriodCompanion.lean, compiled with the options of the source); ExistencePeriods, GapForm.
# A module whose compiled object exists is skipped, so an interrupted replay can be continued.
# The script stops on a failed worker pipeline or a failed rename, and announces completion only
# after replay-verify.sh has checked every expected object, log and axiom report.
set -u
exec >> /out/replay.log 2>&1
echo "=== start $(date -u)"
PK=""
for p in /packages/*/.lake/build/lib/lean; do PK="$PK:$p"; done
export LEAN_PATH="/out/lib$PK"
mkdir -p /out/lib /out/log /out/chain
cd /nov
one() {
  m=$1; f="${m//.//}"
  if [ -f "/out/lib/$f.olean" ]; then echo "have $m"; return 0; fi
  mkdir -p "/out/lib/$(dirname "$f")"
  if nice -n 15 lean -j 1 -D maxHeartbeats=0 -D maxRecDepth=4096 -o "/out/lib/$f.olean.part" "$f.lean" > "/out/log/$m.log" 2>&1 \
     && mv "/out/lib/$f.olean.part" "/out/lib/$f.olean"
  then echo "ok $m"; else rm -f "/out/lib/$f.olean.part"; echo "FAIL $m"; fi
}
export -f one
passed=0
for lev in $(awk '{print $1}' /order/levels.txt | uniq); do
  awk -v l="$lev" '$1==l{print $2}' /order/levels.txt > /out/level-mods.txt
  xargs -P "${JOBS:-6}" -I{} bash -c 'one {}' < /out/level-mods.txt > /out/level.txt
  status=$?
  if [ $status -ne 0 ] || [ "$(wc -l < /out/level.txt)" -ne "$(wc -l < /out/level-mods.txt)" ]; then
    echo "=== stage 1 FAILED at level $lev: worker pipeline status $status, $(wc -l < /out/level.txt) of $(wc -l < /out/level-mods.txt) modules reported $(date -u)"; exit 1
  fi
  if grep -q '^FAIL' /out/level.txt; then
    grep '^FAIL' /out/level.txt | awk '{print $2}' > /out/retry.txt
    echo "level $lev: retrying $(wc -l < /out/retry.txt) modules one at a time"
    : > /out/level2.txt
    while read -r m; do one "$m" >> /out/level2.txt; done < /out/retry.txt
    if grep -q '^FAIL' /out/level2.txt; then
      echo "=== stage 1 FAILED at level $lev $(date -u)"; grep '^FAIL' /out/level2.txt; exit 1
    fi
  fi
  passed=$((passed + $(wc -l < /out/level.txt)))
  echo "level $lev done at $(date -u +%m-%dT%H:%M:%S): $passed modules"
done
echo "=== stage 1 finished $(date -u): $passed modules"

export LEAN_PATH="/out/chain:/out/lib$PK"
build() {
  dir=$1; name=$2; shift 2
  echo "=== $dir/$name"
  if [ -f "/out/chain/$name.olean" ]; then echo "have $name"; return 0; fi
  ( cd "$dir" && nice -n 15 lean -j 1 "$@" -o "/out/chain/$name.olean.part" "$name.lean" > "/out/chain/$name.log" 2>&1 )
  code=$?
  cat "/out/chain/$name.log"
  if [ $code -ne 0 ]; then rm -f "/out/chain/$name.olean.part"; echo "=== FAILED at $dir/$name $(date -u)"; exit 1; fi
  mv "/out/chain/$name.olean.part" "/out/chain/$name.olean" && [ -s "/out/chain/$name.olean" ] || { echo "=== FAILED to store the object of $dir/$name $(date -u)"; exit 1; }
}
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
build $E/YM-R25 PeriodArithmetic
for m in FinalBand FinalSeed DyadicOrder; do build $E/YM-O09 $m; done
echo "=== stage 2 finished $(date -u)"
for m in PublicBand SeedForms ExistenceBand; do build $E/YM-O10 $m; done
build /out/src PeriodCompanion -D maxHeartbeats=0 -D maxRecDepth=4096
build $E/YM-O10 ExistencePeriods
build $E/YM-O10 GapForm
echo "=== stage 3 finished $(date -u)"

cat /out/chain/*.log | grep -E 'depends on axioms|does not depend on any axioms' | sort > /out/lean-audit.txt
{
  echo "modules of the existence closure compiled: $(find /out/lib -name '*.olean' | wc -l)"
  echo "error messages in their logs: $(cat /out/log/*.log | grep -c ': error')"
  echo "uses of sorry in their logs: $(cat /out/log/*.log | grep -c -i 'sorry')"
  echo "axiom reports of the chain and of this folder: $(wc -l < /out/lean-audit.txt)"
  echo "of these, reports naming an axiom other than propext, Classical.choice, Quot.sound: $(sed 's/.*depends on axioms: //' /out/lean-audit.txt | grep -v 'does not depend' | tr -d '[] ' | tr ',' '\n' | grep -v -x -e propext -e Classical.choice -e Quot.sound -e '' | wc -l)"
  echo "warning or error messages in the chain and in this folder: $(cat /out/chain/*.log | grep -c -E ': warning|: error')"
} > /out/summary.txt
cat /out/summary.txt
if bash /evidence/YM-O10/replay-verify.sh /out; then echo "=== replay finished $(date -u)"; else echo "=== replay FAILED verification $(date -u)"; exit 1; fi
