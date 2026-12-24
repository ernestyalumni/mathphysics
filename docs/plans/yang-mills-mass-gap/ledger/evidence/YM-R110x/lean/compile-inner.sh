#!/usr/bin/env bash
# Runs inside the offline Lean 4.32.0 container (adapted from YM-O10/replay-inner.sh).
# /nov: directory lean of the pinned source, /patch: the changed files, /packages: compiled packages (all
# read-only); /order/levels.txt: "level module"; /out: results. A changed file replaces the original one.
# A module that has an object is skipped, so an interrupted run can be continued.
set -u
exec >> /out/compile.log 2>&1
echo "=== start $(date -u) jobs ${JOBS:-2}"
PK=""; for p in /packages/*/.lake/build/lib/lean; do PK="$PK:$p"; done
export LEAN_PATH="/out/lib$PK" LEAN_NUM_THREADS=1
mkdir -p /out/lib /out/log
one() {
  m=$1; f="${m//.//}"
  if [ -f "/out/lib/$f.olean" ]; then echo "have $m"; return 0; fi
  mkdir -p "/out/lib/$(dirname "$f")"
  root=/nov; [ -f "/patch/$f.lean" ] && root=/patch
  if ( cd $root && nice -n 19 lean -j 1 -D maxHeartbeats=0 -D maxRecDepth=4096 -o "/out/lib/$f.olean.part" "$f.lean" > "/out/log/$m.log" 2>&1 ) \
     && mv "/out/lib/$f.olean.part" "/out/lib/$f.olean"
  then echo "ok $m"; else rm -f "/out/lib/$f.olean.part"; echo "FAIL $m"; fi
}
export -f one
passed=0
for lev in $(awk '{print $1}' /order/levels.txt | uniq); do
  awk -v l="$lev" '$1==l{print $2}' /order/levels.txt > /out/level-mods.txt
  xargs -P "${JOBS:-2}" -I{} bash -c 'one {}' < /out/level-mods.txt > /out/level.txt || { echo "=== FAILED pipeline at level $lev"; exit 1; }
  if grep -q '^FAIL' /out/level.txt; then
    for m in $(grep '^FAIL' /out/level.txt | awk '{print $2}'); do one "$m"; done > /out/level2.txt
    if grep -q '^FAIL' /out/level2.txt; then echo "=== FAILED at level $lev $(date -u)"; grep '^FAIL' /out/level2.txt; exit 1; fi
  fi
  passed=$((passed + $(wc -l < /out/level.txt)))
  echo "level $lev done $(date -u +%m-%dT%H:%M:%S): $passed modules"
done
echo "logs with an error message: $(cat /out/log/*.log | grep -c ': error')"
echo "logs that mention sorry: $(cat /out/log/*.log | grep -c -i 'sorry')"
echo "=== finished $(date -u): $passed modules"
