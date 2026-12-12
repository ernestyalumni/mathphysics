#!/bin/sh
# Run inside the pinned offline image with two read-only input trees.
# The second tree is the output of stage.py.
set -eu
evidence=${1:?provide the mounted evidence tree}
staged=${2:?provide the mounted staged sources}
work=$(mktemp -d)
cd "$work"
export LEAN_NUM_THREADS=1
export LEAN_PATH="$work:${LEAN_PATH:-}"
lean --version | grep 'version 4.35.0,'
for source in \
    Portable \
    TraceWords \
    Scale \
    KernelSlab \
    TopBasis \
    FiniteMargin \
    Coherent \
    Limit \
    Common \
    Rows \
    GrowthBase \
    Boxes \
    Calibration \
    Spectrum \
    Derivative \
    Raw \
    Limits \
    Matrix \
    Native \
    PinGauge \
    PinNN \
    PinQuad \
    PinMoment \
    PinProjected \
    PinList \
    PinTrace \
    PinSite \
    PinAxis \
    GraphHeat \
    GraphTorus \
    GraphTrace \
    AxisCut \
    AxisEnergy \
    AxisReal \
    AxisRotation \
    Realization \
    YM-R134S/Chronological \
    YM-R134S/SourceAssembly \
    YM-R134S/RowLimit \
    YM-R134S/ReturningScale \
    YM-R134S/NativeGeometry \
    YM-R134S/WilsonRows \
    YM-R134S/RawWilson \
    YM-R143/Gram \
    YM-R143/Charge \
    YM-R143/Midpoint \
    YM-R143/Average \
    YM-R143/Paths \
    YM-R143/Strip \
    YM-R143/Binding \
    YM-R143/Fold \
    YM-R143/Winding
do
    case "$source" in
        */*) input="$evidence/$source.lean" ;;
        *) input="$staged/$source.lean" ;;
    esac
    file="${source##*/}.lean"
    cp "$input" "$file"
    sha256sum "$file"
    if ! nice -n 19 lean -j1 -o "${file%.lean}.olean" "$file" >replay.log 2>&1
    then
        cat replay.log
        exit 1
    fi
    if grep -E 'sorry|error:' replay.log
    then
        exit 1
    fi
    expected=$(grep -c '^#print axioms ' "$file" || true)
    case "$source" in YM-R143/*) test "$expected" -gt 0 ;; esac
    awk -v expected="$expected" '
        /depends on axioms:/ {
            print
            names=$0
            sub(/^.*depends on axioms: \[/, "", names)
            sub(/\]$/, "", names)
            n=split(names, list, /, /)
            for (i=1; i<=n; i++)
                if (list[i]!="propext" && list[i]!="Classical.choice" && list[i]!="Quot.sound") exit 1
            count++
        }
        /does not depend on any axioms/ { print; count++ }
        END { if (count+0 != expected) exit 1 }
    ' replay.log
    echo "COMPILED $file"
done
echo "PASS YM-R143"
