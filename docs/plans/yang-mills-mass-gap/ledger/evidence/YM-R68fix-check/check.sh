#!/usr/bin/env bash
# Usage: bash check.sh PACKAGES NOVEMBER_REPLAY
# PACKAGES is the compiled Lake package directory, NOVEMBER_REPLAY a verified November replay
# whose lib/ holds the compiled existence closure (including YM.RG.Block).
# Compiles the author's ../YM-R68fix/LiftFactor.lean and then Probe.lean offline in the
# ym-lean:4.32.0 image, prints the full log, and requires every printed axiom list of both files
# to lie within propext, Classical.choice and Quot.sound. Adapted from ../YM-R68fix/check.sh.
set -euo pipefail
if [[ ${1:-} != --inside ]]; then
  packages=$(cd "$1" && pwd -P)
  replay=$(cd "$2" && pwd -P)
  here=$(cd "$(dirname "$0")" && pwd -P)
  author=$(cd "$here/../YM-R68fix" && pwd -P)
  test -s "$replay/lib/YM/RG/Block.olean"
  docker run --rm --pull never --network none --read-only --cap-drop ALL \
    --security-opt no-new-privileges --cpus 1 --memory 10g --memory-swap 10g \
    --tmpfs /tmp:size=64m --tmpfs /check:size=32m,mode=1777 \
    --mount "type=bind,src=$packages,dst=/packages,readonly" \
    --mount "type=bind,src=$replay/lib,dst=/libnov,readonly" \
    --mount "type=bind,src=$author,dst=/author,readonly" \
    --mount "type=bind,src=$here,dst=/source,readonly" \
    --workdir /source --entrypoint bash ym-lean:4.32.0 /source/check.sh --inside
  exit
fi
export LEAN_PATH="/check:/libnov"
for p in /packages/*/.lake/build/lib/lean; do LEAN_PATH="$LEAN_PATH:$p"; done
lean --version
for spec in /author/LiftFactor /source/Probe; do
  module=$(basename "$spec")
  (cd "$(dirname "$spec")" && lean -j1 -DwarningAsError=true -o "/check/$module.olean" "$module.lean") | tee "/check/$module.log"
  test -s "/check/$module.olean"
  awk '/depends on axioms: \[/{report=$0; while (report !~ /\]$/) {if (getline <= 0) exit 1; report=report $0}; print report}' \
    "/check/$module.log" > "/check/$module.reports"
  while read -r name; do
    line=$(grep -E "^'${name//./\\.}' depends on axioms: " "/check/$module.reports")
    test "$(wc -l <<< "$line")" -eq 1
    [[ $line =~ \[(propext|Classical\.choice|Quot\.sound)(,\ (propext|Classical\.choice|Quot\.sound))*\]$ ]]
  done < <(sed -n 's/^#print axioms //p' "$spec.lean")
done
echo "LiftFactor and Probe compiled; every printed axiom list is within propext, Classical.choice, Quot.sound."
