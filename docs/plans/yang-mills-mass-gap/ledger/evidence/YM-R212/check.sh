#!/bin/sh
# Run with the absolute path to this evidence directory as the sole argument.
set -eu
evidence=$1
work=$(mktemp -d)
cd "$work"
export LEAN_NUM_THREADS=1 LEAN_PATH="$work:${LEAN_PATH:-}"
lean --version | grep 'version 4.35.0,'
count=0
reports=0
for name in TiltLevels JointCost JointSum ThinStrip ScreenBudget
do
    cp "$evidence/$name.lean" "$name.lean"
    sha256sum "$name.lean"
    if grep -nE '(^|[^[:alnum:]_])(sorry|admit|axiom|unsafe|opaque|implemented_by|extern|debug[.]skipKernelTC|lemma|native_decide|partial|#eval|#run)([^[:alnum:]_]|$)' "$name.lean"; then
        exit 1
    fi
    if ! nice -n 19 lean -j1 -o "$name.olean" "$name.lean" >audit.log 2>&1; then
        cat audit.log
        exit 1
    fi
    if grep -Ei 'sorry|error:|admit|warning:' audit.log; then exit 1; fi
    test -s "$name.olean"
    n=$(grep -c '^#print axioms ' "$name.lean")
    test "$n" -gt 0
    test "$n" -eq "$(grep -c '^theorem ' "$name.lean")"
    test "$n" -eq "$(wc -l <audit.log)"
    if grep -vF "depends on axioms: [propext, Classical.choice, Quot.sound]" audit.log; then
        exit 1
    fi
    cat audit.log
    reports=$((reports+n))
    count=$((count+1))
    echo "CHECKED $name"
done
test "$count" -eq 5
test "$reports" -eq 44
echo "PASS $count files $reports reports"
