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
    PinGauge PinSU2 PinNN PinQuad PinList PinTrace PinMoment PinProjected PinSite \
    GraphHeat GraphTorus GraphTrace PinAxis AxisCut AxisEnergy AxisRotation \
    YM-R56/BoxRules YM-A07/NativeMargin YM-A07/Geometry YM-A07/MatrixMargin \
    YM-A07/MixedBox YM-A07/Pressure YM-A07/Transfer YM-A07/Regulator \
    YM-R107/TwoDirectionAt YM-R112/SeedAllWidths YM-R118/WideTori \
    YM-A08/AxisCost YM-A08/ZeroFaces YM-A08/FluxScalar YM-A08/SectorPlane \
    YM-A08/FieldBridge YM-A08/Center YM-A08/Seam YM-A08/PairedKernel \
    YM-A10/WilsonSeam YM-A10/WilsonTwist YM-A10/OrbitQuad YM-A10/OrbitLimit \
    YM-A10/WilsonSample YM-A10/WilsonPaired YM-A10/FieldVortex YM-A10/VortexCut \
    YM-A10/TransverseVortex YM-A10/WilsonAttachment YM-A10/OrbitSeparation \
    YM-A10/ElectricRemainder YM-A10/ElectricProjection YM-A10/StrictDiagonal \
    YM-A10/StrictPowers YM-A10/OddSquare YM-A10/StrictWilson YM-A10r/FiniteCheck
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
    n=$(grep -c '^#print axioms ' "$name.lean" || true)
    case "$group" in YM-A10/*|YM-A10r/*) test "$n" -gt 0 ;; esac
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
