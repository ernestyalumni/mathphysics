#!/bin/sh
# GroupSimple.lean against the pinned toolchain (Lean 4.32.0, Mathlib 81a5d25) and the unchanged source.
#   /nov the directory `lean` of the November source (read-only), /packages the compiled packages (read-only),
#   /own the directory with GroupSimple.lean (read-only). The four source files are compiled here.
set -eu
work=$(mktemp -d); mkdir -p "$work/lib/YM/Gauge"
P=""; for p in /packages/*/.lake/build/lib/lean; do P="$P:$p"; done
export LEAN_PATH="$work/lib$P" LEAN_NUM_THREADS=1
lean --version
cd /nov
for f in YM/Gauge/MatrixGroup YM/Gauge/Lie YM/Gauge/Colors YM/Gauge/Casimir; do
    nice -n 19 lean -j 1 -D maxHeartbeats=0 -D maxRecDepth=4096 -o "$work/lib/$f.olean" "$f.lean" > "$work/log" 2>&1 || { cat "$work/log"; exit 1; }
    echo "COMPILED $(sha256sum $f.lean)"
done
cd "$work"; cp /own/GroupSimple.lean .; sha256sum GroupSimple.lean
nice -n 19 lean -j 1 GroupSimple.lean > log 2>&1 || { cat log; exit 1; }
grep -vE "haveILetI|letI|haveI|proof irrelevance|^$" log
if grep -E "sorry|error:" log; then exit 1; fi
if grep "depends on axioms" log | grep -vE "\[(propext|Classical.choice|Quot.sound)(, (propext|Classical.choice|Quot.sound))*\]"; then exit 1; fi
echo "PASS GroupSimple (pinned toolchain)"
