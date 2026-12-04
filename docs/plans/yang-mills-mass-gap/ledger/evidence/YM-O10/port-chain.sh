#!/usr/bin/env bash
# Runs inside the offline Lean container.
# Stage A: compile the 409-module import closure of the packets from the November source.
# Stage B: compile the packet chain R26..R56 and the three YM-O09 files that do not need
#          the October top-level existence proof (PeriodAudit, SeedOnFamily, FundedBand are skipped).
set -u
exec > /out/port.log 2>&1
date -u
PK=""
for p in /packages/*/.lake/build/lib/lean; do PK="$PK:$p"; done
export LEAN_PATH="/out/lib$PK"
mkdir -p /out/lib /out/log
cd /nov
one() {
  m=$1; f="${m//.//}"
  mkdir -p "/out/lib/$(dirname "$f")"
  if nice -n 15 lean -j 1 -D maxHeartbeats=0 -D maxRecDepth=4096 -o "/out/lib/$f.olean" "$f.lean" > "/out/log/$m.log" 2>&1
  then echo "ok $m"; else echo "FAIL $m"; fi
}
export -f one
: > /out/stageA.txt
for lev in $(awk '{print $1}' /order/levels.txt | uniq); do
  awk -v l="$lev" '$1==l{print $2}' /order/levels.txt | xargs -P 5 -I{} bash -c 'one {}' >> /out/stageA.txt
  echo "level $lev done at $(date -u +%H:%M:%S): $(grep -c '^ok' /out/stageA.txt) ok, $(grep -c '^FAIL' /out/stageA.txt) failed"
  if grep -q '^FAIL' /out/stageA.txt; then echo "=== stage A FAILED at level $lev"; grep '^FAIL' /out/stageA.txt; exit 1; fi
done
echo "=== stage A finished: $(grep -c '^ok' /out/stageA.txt) modules; warnings in logs: $(cat /out/log/*.log | grep -c 'warning:')"
date -u

export LEAN_PATH="/out:/out/lib$PK"
fail=0
build() {
  [ "$fail" = 0 ] || return 0
  echo "=== $1/$2"
  ( cd "$1" && nice -n 15 lean -j 1 -o "/out/$2.olean" "$2.lean" ) || { echo "=== stage B FAILED at $1/$2"; fail=1; }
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
build $E/YM-R25 PeriodArithmetic; build $E/YM-R25 DyadicFamily
for m in FinalBand FinalSeed DyadicOrder; do build $E/YM-O09 $m; done
date -u
if [ "$fail" = 0 ]; then echo "=== port finished"; else echo "=== port FAILED"; exit 1; fi
