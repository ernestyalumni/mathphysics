#!/bin/sh
# Mount the evidence tree at the first argument and the pinned source stage at the second.
set -eu
evidence=${1:?evidence directory required}
stage=${2:?staged dependencies required}
work=$(mktemp -d)
cd "$work"
export LEAN_NUM_THREADS=1 LEAN_PATH="$work:${LEAN_PATH:-}"
lean --version | grep 'version 4.35.0,'
count=0
for group in \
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
    YM-R139/ColumnDecay YM-R139/ThermalError YM-R139/HaarTriple \
    YM-R139/ReturnTriple YM-R139/EveryWord YM-R139/TripleTest YM-R139/SupportBand \
    YM-R142/RowsBound YM-R142/ScaledPair YM-R142/SamplePair YM-R142/ShortHaar \
    YM-R142/ShortReturn YM-R142/SparseBand YM-R142/GrowthBand YM-R142/OrdinaryNorm \
    YM-R147/SliceMark YM-R147/ShortMoment YM-R147/FixedWord YM-R147/SliceLimit \
    YM-R147/IntegralLaw YM-R147/ReturnData YM-R147/FiniteProbe \
    EntryBounds TourBounds SpatialInsertions \
    YM-R148/Clamp YM-R148/JointMass YM-R148/TraceTail YM-R148/BoundedStep \
    YM-R148/Perturb YM-R148/SupportLong YM-R148/MeanTail YM-R148/HigherTail \
    YM-R148/HaarTails YM-R148/PhysicalUI
do
    name=${group##*/}
    case "$group" in */*) src="$evidence/$group.lean" ;; *) src="$stage/$name.lean" ;; esac
    test ! -e "$name.lean"
    cp "$src" "$name.lean"
    sha256sum "$name.lean"
    if grep -nE '^[[:space:]]*(axiom |unsafe |opaque |#eval |#run |partial def )' "$name.lean"; then exit 1; fi
    if ! nice -n 19 lean -j1 -o "$name.olean" "$name.lean" >audit.log 2>&1; then
        cat audit.log
        exit 1
    fi
    if grep -Ei 'sorry|error:|admit' audit.log; then exit 1; fi
    case "$group" in YM-R139/*|YM-R142/*|YM-R147/*|YM-R148/*) if grep 'warning:' audit.log; then exit 1; fi ;; esac
    n=$(grep -c '^#print axioms ' "$name.lean" || true)
    case "$group" in YM-R134S/*|YM-R139/*|YM-R142/*|YM-R147/*|YM-R148/*) test "$n" -gt 0 ;; esac
    awk -v n="$n" '
        /does not depend on any axioms/ {print; total++; next}
        /depends on axioms:/ {
            print; total++
            if (!sub(/^.*depends on axioms: \[/, "")) bad=1
            if (!sub(/\]$/, "")) bad=1
            size=split($0,a,", ")
            for (i=1;i<=size;i++) {
                if (a[i]!="propext" && a[i]!="Classical.choice" && a[i]!="Quot.sound") bad=1
            }
        }
        END {exit bad || total+0 != n}
    ' audit.log
    test -s "$name.olean"
    count=$((count+1))
    echo "CHECKED $name"
done
echo "PASS $count files"
