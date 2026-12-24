#!/bin/sh
# Run inside the offline image (Lean 4.35.0 with Mathlib) with two read-only inputs:
#   $1  the directory `lean` of the November source at the pin,  $2  the directory with GroupSimple.lean
# Four source files are compiled, then GroupSimple.lean, then the axioms are listed.
# The source pins Lean 4.32.0. One proof line of Lie.lean needs another tactic under 4.35.0;
# it is replaced below and the difference is printed. No statement is changed.
set -eu
src=${1:?source tree}; own=${2:?own files}
work=$(mktemp -d); cd "$work"
export LEAN_NUM_THREADS=1 LEAN_PATH="$work:${LEAN_PATH:-}"
lean --version
mkdir -p YM/Gauge
for f in MatrixGroup Lie Colors Casimir; do
    cp "$src/YM/Gauge/$f.lean" "YM/Gauge/$f.lean"
    sha256sum "YM/Gauge/$f.lean"
    if [ "$f" = Lie ]; then
        sed -i 's/^  simp only \[map_pow, b, MonoidHom.coe_mk, OneHom.coe_mk, hu\]$/  rw [map_pow]; change G.mat u ^ n = _; rw [hu]/' YM/Gauge/Lie.lean
        diff "$src/YM/Gauge/Lie.lean" YM/Gauge/Lie.lean && { echo "no line replaced"; exit 1; } || true
    fi
    if ! nice -n 19 lean -j1 -o "YM/Gauge/$f.olean" "YM/Gauge/$f.lean" > "log-$f" 2>&1; then
        grep -A25 "error" "log-$f" | head -120; echo "FAILED $f"; exit 1
    fi
    echo "COMPILED $f"
done
cp "$own/GroupSimple.lean" GroupSimple.lean; sha256sum GroupSimple.lean
if ! nice -n 19 lean -j1 -o GroupSimple.olean GroupSimple.lean > log 2>&1; then
    grep -A25 "error" log | head -200; echo "FAILED GroupSimple"; exit 1
fi
cat log
if grep -E "sorry|error:" log; then exit 1; fi
if grep "depends on axioms" log | grep -vE "\[(propext|Classical.choice|Quot.sound)(, (propext|Classical.choice|Quot.sound))*\]"; then exit 1; fi
echo "PASS GroupSimple"
