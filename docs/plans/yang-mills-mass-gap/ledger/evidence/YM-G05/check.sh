#!/usr/bin/env bash
# Usage: bash check.sh PACKAGES O10_REPLAY
# PACKAGES is the compiled Lake package directory, O10_REPLAY a verified November replay.
set -euo pipefail
if [[ ${1:-} != --inside ]]; then
  packages=$(cd "$1" && pwd -P)
  replay=$(cd "$2" && pwd -P)
  here=$(cd "$(dirname "$0")" && pwd -P)
  test -s "$replay/chain/GapForm.olean"
  docker run --rm --pull never --network none --read-only --cap-drop ALL \
    --security-opt no-new-privileges --cpus 1 --memory 10g --memory-swap 10g \
    --tmpfs /tmp:size=64m --tmpfs /check:size=32m,mode=1777 \
    --mount "type=bind,src=$packages,dst=/packages,readonly" \
    --mount "type=bind,src=$replay/chain,dst=/chain,readonly" \
    --mount "type=bind,src=$replay/lib,dst=/libnov,readonly" \
    --mount "type=bind,src=$here/../YM-R57,dst=/isotropy,readonly" \
    --mount "type=bind,src=$here,dst=/source,readonly" \
    --workdir /source --entrypoint bash ym-lean:4.32.0 /source/check.sh --inside
  exit
fi
export LEAN_PATH="/check:/chain:/libnov"
for p in /packages/*/.lake/build/lib/lean; do LEAN_PATH="$LEAN_PATH:$p"; done
lean --version
for module in PhaseLaw SeedCollapse PhaseClustering PhaseExistence IsotropicBox PeriodicSeed; do
  source_dir=/source
  if [[ "$module" == IsotropicBox ]]; then source_dir=/isotropy; fi
  (cd "$source_dir" && lean -j1 -DwarningAsError=true -o "/check/$module.olean" "$module.lean") | tee "/check/$module.log"
  test -s "/check/$module.olean"
  # Lean sometimes wraps a long declaration's axiom list across several lines.
  awk '/depends on axioms: \[/{report=$0; while (report !~ /\]$/) {if (getline <= 0) exit 1; report=report $0}; print report}' \
    "/check/$module.log" > "/check/$module.reports"
  while read -r name; do
    line=$(grep -E "^'([[:alnum:]_]+\.)*${name}' depends on axioms: " "/check/$module.reports")
    test "$(wc -l <<< "$line")" -eq 1
    [[ $line =~ \[(propext|Classical\.choice|Quot\.sound)(,\ (propext|Classical\.choice|Quot\.sound))*\]$ ]]
  done < <(sed -n 's/^#print axioms //p' "$source_dir/$module.lean")
done
echo "All five G05 modules, the R57 axis invariance module, and their axiom reports passed."
