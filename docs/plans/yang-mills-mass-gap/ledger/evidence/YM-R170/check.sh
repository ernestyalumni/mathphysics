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
    YM-R134L/GrowthBase YM-R134L/Boxes YM-R134L/Calibration YM-R134L/Spectrum \
    YM-R134L/Derivative YM-R134L/Raw YM-R134L/Limits YM-R134L/Matrix YM-R134L/Native \
    PinGauge PinNN PinQuad PinMoment PinProjected PinList PinTrace PinSite PinAxis \
    GraphHeat GraphTorus GraphTrace AxisCut AxisEnergy AxisReal AxisRotation \
    YM-R134L/Realization YM-R134Lr/RawEndpoint YM-R134Lr/OneLink YM-R134Lr/AxisProbe \
    YM-R165/ConvexAxis YM-R165/Spatial YM-R165/Density \
    YM-R168/OneAxis YM-R168/Pressure YM-R168/LimitBoxes YM-R168/NativePressure YM-R168/Uniform \
    YM-R157/Price YM-R157/Signed YM-R157/Cross YM-R157/Dyadic YM-R157/RawRate \
    YM-R170/OnlyCubes YM-R170/AllRectangles YM-R170/CubeAction YM-R170/Eventually
do
    name=${group##*/}
    case "$group" in */*) src="$evidence/$group.lean" ;; *) src="$stage/$name.lean" ;; esac
    test ! -e "$name.lean"
    cp "$src" "$name.lean"
    sha256sum "$name.lean"
    if grep -nE '^[[:space:]]*(axiom |unsafe |opaque |#eval |#run |partial def )' "$name.lean"; then exit 1; fi
    case "$group" in
        YM-R165/*|YM-R168/*|YM-R157/*|YM-R170/*)
            if grep -nE '(^|[^[:alnum:]_])(sorry|admit|axiom|unsafe|opaque|native_decide|partial|extern|implemented_by|debug|#eval|#run)([^[:alnum:]_]|$)' "$name.lean"; then exit 1; fi
            ;;
    esac
    if ! nice -n 19 lean -j1 -o "$name.olean" "$name.lean" >audit.log 2>&1; then
        cat audit.log
        exit 1
    fi
    if grep -Ei 'sorry|error:|admit' audit.log; then exit 1; fi
    case "$group" in YM-R134L/*|YM-R134Lr/*|YM-R165/*|YM-R168/*|YM-R157/*|YM-R170/*) if grep 'warning:' audit.log; then exit 1; fi ;; esac
    n=$(grep -c '^#print axioms ' "$name.lean" || true)
    case "$group" in YM-R134L/Realization|YM-R134Lr/*|YM-R165/*|YM-R168/*|YM-R157/*|YM-R170/*) test "$n" -gt 0 ;; esac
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
test "$count" -eq 46
echo "PASS $count files"
