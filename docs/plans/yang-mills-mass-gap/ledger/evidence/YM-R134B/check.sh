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
    YM-R134S/SliceWords \
    YM-R134S/SliceOrders \
    YM-R134S/GraphWords \
    YM-R134S/ClosedOrders \
    YM-R134S/HaarData \
    YM-R134S/ReturnHeat \
    YM-R134S/SupportHeat \
    YM-R134B/EntryBounds \
    YM-R134B/TourBounds \
    YM-R134B/SpatialInsertions \
    YM-R134B/SquareLoop \
    YM-R134B/UnitSlice \
    YM-R134B/UnitControls \
    YM-R134B/UnitHeat \
    YM-R134B/PlaquetteHeat \
    YM-R134B/MomentBounds \
    YM-R134B/CommonFilter \
    YM-R134B/BoundedCluster \
    YM-R134B/DiagonalWords \
    YM-R134B/ProbabilityPairs \
    YM-R134B/UnitCollapse \
    YM-R134B/Entropy \
    YM-R134B/FullAction \
    YM-R134B/TranslateAction \
    YM-R134B/MarkedCycle \
    YM-R134B/CutMean \
    YM-R134B/ColdLimit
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
    case "$source" in YM-R134B/*) test "$expected" -gt 0 ;; esac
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
echo "PASS YM-R134B"
