#!/bin/sh
# Run in the offline Lean 4.35 mathlib image, with the public evidence tree
# mounted read-only. The argument is the root of ledger/evidence.
set -eu
root=${1:?provide the mounted evidence directory}
out=$(mktemp -d)
cd "$out"
export LEAN_NUM_THREADS=1
export LEAN_PATH="$out:${LEAN_PATH:-}"
lean --version
for source in \
    YM-R56/BoxRules.lean \
    YM-A07/NativeMargin.lean \
    YM-A07/Geometry.lean \
    YM-A07/MatrixMargin.lean \
    YM-A07/MixedBox.lean \
    YM-A07/Pressure.lean \
    YM-A07/Transfer.lean \
    YM-A07/Regulator.lean \
    YM-R107/TwoDirectionAt.lean \
    YM-R112/SeedAllWidths.lean \
    YM-R118/WideTori.lean \
    YM-A08/AxisCost.lean \
    YM-A08/ZeroFaces.lean \
    YM-A08/FluxScalar.lean \
    YM-A08/SectorPlane.lean \
    YM-A08/FieldBridge.lean \
    YM-A08/Center.lean \
    YM-A08/Seam.lean \
    YM-A08/PairedKernel.lean \
    YM-A08/Countermodel.lean
do
    file=${source##*/}
    cp "$root/$source" "$file"
    sha256sum "$file"
    if nice -n 15 lean -j1 -o "${file%.lean}.olean" "$file" >replay.log 2>&1
    then
        cat replay.log
    else
        cat replay.log
        exit 1
    fi
    awk '
        /depends on axioms:/ {
            names=$0
            sub(/^.*depends on axioms: \[/, "", names)
            sub(/\]$/, "", names)
            n=split(names, list, /, /)
            for (i=1; i<=n; i++)
                if (list[i]!="propext" && list[i]!="Classical.choice" && list[i]!="Quot.sound") exit 1
            printed++
        }
        /does not depend on any axioms/ { printed++ }
        END { if (!printed) exit 1 }
    ' replay.log
    echo "COMPILED $file"
done
