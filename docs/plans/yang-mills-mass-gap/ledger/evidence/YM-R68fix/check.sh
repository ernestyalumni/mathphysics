#!/usr/bin/env bash
# Usage: bash check.sh PACKAGES NOVEMBER_REPLAY
# PACKAGES is the compiled Lake package directory, NOVEMBER_REPLAY a verified November replay
# whose lib/ holds the compiled existence closure (including YM.RG.Block).
# Compiles LiftFactor.lean offline in the ym-lean:4.32.0 image and requires every printed axiom
# list to lie within propext, Classical.choice and Quot.sound. Adapted from the YM-R68b review.
set -euo pipefail
if [[ ${1:-} != --inside ]]; then
  packages=$(cd "$1" && pwd -P)
  replay=$(cd "$2" && pwd -P)
  here=$(cd "$(dirname "$0")" && pwd -P)
  test -s "$replay/lib/YM/RG/Block.olean"
  docker run --rm --pull never --network none --read-only --cap-drop ALL \
    --security-opt no-new-privileges --cpus 1 --memory 10g --memory-swap 10g \
    --tmpfs /tmp:size=64m --tmpfs /check:size=32m,mode=1777 \
    --mount "type=bind,src=$packages,dst=/packages,readonly" \
    --mount "type=bind,src=$replay/lib,dst=/libnov,readonly" \
    --mount "type=bind,src=$here,dst=/source,readonly" \
    --workdir /source --entrypoint bash ym-lean:4.32.0 /source/check.sh --inside
  exit
fi
export LEAN_PATH="/check:/libnov"
for p in /packages/*/.lake/build/lib/lean; do LEAN_PATH="$LEAN_PATH:$p"; done
lean --version
lean -j1 -DwarningAsError=true -o /check/LiftFactor.olean LiftFactor.lean | tee /check/LiftFactor.log
test -s /check/LiftFactor.olean
awk '/depends on axioms: \[/{report=$0; while (report !~ /\]$/) {if (getline <= 0) exit 1; report=report $0}; print report}' \
  /check/LiftFactor.log > /check/LiftFactor.reports
while read -r name; do
  line=$(grep -E "^'${name//./\\.}' depends on axioms: " /check/LiftFactor.reports)
  test "$(wc -l <<< "$line")" -eq 1
  [[ $line =~ \[(propext|Classical\.choice|Quot\.sound)(,\ (propext|Classical\.choice|Quot\.sound))*\]$ ]]
done < <(sed -n 's/^#print axioms //p' LiftFactor.lean)
echo "LiftFactor compiled; every printed axiom list is within propext, Classical.choice, Quot.sound."
