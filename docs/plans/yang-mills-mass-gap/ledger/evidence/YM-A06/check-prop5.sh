#!/bin/sh
set -eu
lean --version
mkdir -p /tmp/out
cd /tmp/out
export LEAN_PATH="/tmp/out${LEAN_PATH:+:$LEAN_PATH}"
for source in /src/YM-R107/TwoDirectionAt.lean /src/YM-R112/SeedAllWidths.lean /src/YM-R118/WideTori.lean /src/YM-A06/PropFive.lean /src/YM-A06/FromSeed.lean; do
  file=${source##*/}
  cp "$source" "$file"
  sha256sum "$file"
  lean -j1 -o "${file%.lean}.olean" "$file"
  echo "COMPILED $file"
done
