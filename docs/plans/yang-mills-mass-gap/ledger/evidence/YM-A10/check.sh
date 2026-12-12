#!/bin/sh
# Run inside the pinned offline image with two read-only input trees.
# The second tree is the output of stage-pinned.py.
set -eu
evidence=${1:?provide the mounted evidence tree}
staged=${2:?provide the mounted staged sources}
work=$(mktemp -d)
cd "$work"
export LEAN_NUM_THREADS=1
export LEAN_PATH="$work:${LEAN_PATH:-}"
lean --version | grep 'version 4.35.0,'
for source in \
    PinGauge \
    PinSU2 \
    PinNN \
    PinQuad \
    PinList \
    PinTrace \
    PinMoment \
    PinProjected \
    PinSite \
    GraphHeat \
    GraphTorus \
    GraphTrace \
    PinAxis \
    AxisCut \
    AxisEnergy \
    AxisRotation \
    YM-R56/BoxRules \
    YM-A07/NativeMargin \
    YM-A07/Geometry \
    YM-A07/MatrixMargin \
    YM-A07/MixedBox \
    YM-A07/Pressure \
    YM-A07/Transfer \
    YM-A07/Regulator \
    YM-R107/TwoDirectionAt \
    YM-R112/SeedAllWidths \
    YM-R118/WideTori \
    YM-A08/AxisCost \
    YM-A08/ZeroFaces \
    YM-A08/FluxScalar \
    YM-A08/SectorPlane \
    YM-A08/FieldBridge \
    YM-A08/Center \
    YM-A08/Seam \
    YM-A08/PairedKernel \
    YM-A10/WilsonSeam \
    YM-A10/WilsonTwist \
    YM-A10/OrbitQuad \
    YM-A10/OrbitLimit \
    YM-A10/WilsonSample \
    YM-A10/WilsonPaired \
    YM-A10/FieldVortex \
    YM-A10/VortexCut \
    YM-A10/TransverseVortex \
    YM-A10/WilsonAttachment \
    YM-A10/OrbitSeparation \
    YM-A10/ElectricRemainder \
    YM-A10/ElectricProjection \
    YM-A10/StrictDiagonal \
    YM-A10/StrictPowers \
    YM-A10/OddSquare \
    YM-A10/StrictWilson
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
    case "$source" in YM-A10/*) test "$expected" -gt 0 ;; esac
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
echo "PASS YM-A10"
