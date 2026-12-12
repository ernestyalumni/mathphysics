#!/bin/sh
# Invoke only inside the pinned offline image.
set -eu
input=${1:?provide the read-only source directory}
work=$(mktemp -d)
cd "$work"
export LEAN_NUM_THREADS=1
cp "$input/Scalar.lean" Scalar.lean
lean --version | grep 'version 4.35.0,'
sha256sum Scalar.lean
if ! nice -n 19 timeout -k 10 180 lean -j1 -o Scalar.olean Scalar.lean > log 2>&1
then
    cat log
    exit 1
fi
cat log
test -s Scalar.olean
if grep -E 'warning:|error:|sorry|admit|panic' log
then
    exit 1
fi
for name in moment complete_square tangent cap_lt two_arc strict_trace fragile_six fragile_seven
do
    grep -Fx "'YMR143Q.$name' depends on axioms: [propext, Classical.choice, Quot.sound]" log > /dev/null
done
test "$(grep -c 'depends on axioms:' log)" = 8
echo 'PASS YMR143Q scalar inequalities'
