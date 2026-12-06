#!/usr/bin/env bash
# Usage, from this folder:          bash check.sh PACKAGES O10_REPLAY OUT
#    or, from the plan directory:   bash ledger/evidence/YM-G05b/check.sh PACKAGES O10_REPLAY OUT
# The script finds the YM-G05, YM-R57 and YM-G05b sources from its own location; relative
# arguments are resolved against the caller's working directory.
# PACKAGES is the compiled Lake package directory, O10_REPLAY a verified November replay (its
# chain/ and lib/ folders are used), OUT a new output folder that must not exist yet.
# Outside the container: refuses an existing OUT, and checks that the proof of the named dyadic
# theorem is the YM-G05 proof with the single added `rfl`. Inside the offline Lean image:
# recompiles the six YM-G05 modules from this checkout and then NamedFamily.lean into OUT, with
# warnings as errors, rejects any warning, error or sorry in the logs, and checks that every
# requested axiom report lists only propext, Classical.choice and Quot.sound.
set -euo pipefail
if [[ ${1:-} != --inside ]]; then
  [[ $# -eq 3 ]] || { echo "usage: bash check.sh PACKAGES O10_REPLAY OUT" >&2; exit 2; }
  packages=$(cd "$1" && pwd -P)
  replay=$(cd "$2" && pwd -P)
  here=$(cd "$(dirname "$0")" && pwd -P)
  if [[ -e "$3" ]]; then echo "refusing: the output folder already exists" >&2; exit 2; fi
  test -s "$replay/chain/GapForm.olean"
  body() { sed -n "/^theorem $1 (/,/^\$/p" "$2" | sed '1,/:= by$/d'; }
  original=$(body jointExistence_on_dyadic_requests "$here/../YM-G05/PhaseExistence.lean")
  named=$(body jointExistence_on_dyadic_requests_named "$here/NamedFamily.lean")
  test "$(wc -l <<< "$original")" -gt 60
  test "$(grep -c ', ?_, ⟨M, period⟩, ?_⟩$' <<< "$original")" -eq 1
  cmp <(sed 's/, ?_, ⟨M, period⟩, ?_⟩$/, ?_, rfl, ⟨M, period⟩, ?_⟩/' <<< "$original") <(cat <<< "$named")
  echo "Proof of jointExistence_on_dyadic_requests_named = YM-G05 proof with one added rfl ($(wc -l <<< "$named") lines)."
  mkdir "$3"
  out=$(cd "$3" && pwd -P)
  docker run --rm --pull never --network none --read-only --cap-drop ALL \
    --security-opt no-new-privileges --cpus 1 --memory 10g --memory-swap 10g \
    --tmpfs /tmp:size=64m \
    --mount "type=bind,src=$packages,dst=/packages,readonly" \
    --mount "type=bind,src=$replay/chain,dst=/chain,readonly" \
    --mount "type=bind,src=$replay/lib,dst=/libnov,readonly" \
    --mount "type=bind,src=$here/../YM-R57,dst=/isotropy,readonly" \
    --mount "type=bind,src=$here/../YM-G05,dst=/g05,readonly" \
    --mount "type=bind,src=$here,dst=/source,readonly" \
    --mount "type=bind,src=$out,dst=/check" \
    --workdir /source --entrypoint bash ym-lean:4.32.0 /source/check.sh --inside
  exit
fi
test -z "$(ls -A /check)"
export LEAN_PATH="/check:/chain:/libnov"
for p in /packages/*/.lake/build/lib/lean; do LEAN_PATH="$LEAN_PATH:$p"; done
lean --version > /check/lean-audit.txt
for module in PhaseLaw SeedCollapse PhaseClustering PhaseExistence IsotropicBox PeriodicSeed NamedFamily; do
  case $module in
    IsotropicBox) source_dir=/isotropy ;;
    NamedFamily) source_dir=/source ;;
    *) source_dir=/g05 ;;
  esac
  if ! (cd "$source_dir" && lean -j1 -DwarningAsError=true -o "/check/$module.olean" "$module.lean") \
      > "/check/$module.log" 2>&1; then
    cat "/check/$module.log"; echo "FAILED: $module did not compile"; exit 1
  fi
  test -s "/check/$module.olean"
  if grep -n -i -E ': (warning|error):|sorry' "/check/$module.log"; then
    echo "FAILED: $module log contains a warning, an error or sorry"; exit 1
  fi
  # Lean sometimes wraps a long declaration's axiom list across several lines.
  awk '/depends on axioms: \[/{report=$0; while (report !~ /\]$/) {if (getline <= 0) exit 1; report=report $0}; print report}' \
    "/check/$module.log" > "/check/$module.reports"
  requested=$(sed -n 's/^#print axioms //p' "$source_dir/$module.lean")
  test "$(wc -l < "/check/$module.reports")" -eq "$(grep -c . <<< "$requested")"
  while read -r name; do
    line=$(grep -E "^'([[:alnum:]_]+\.)*${name}' depends on axioms: " "/check/$module.reports")
    test "$(wc -l <<< "$line")" -eq 1
    [[ $line =~ \[(propext|Classical\.choice|Quot\.sound)(,\ (propext|Classical\.choice|Quot\.sound))*\]$ ]]
  done <<< "$requested"
  cat "/check/$module.reports" >> /check/lean-audit.txt
done
echo "The six YM-G05 modules, NamedFamily and all requested axiom reports passed." >> /check/lean-audit.txt
cat /check/lean-audit.txt
