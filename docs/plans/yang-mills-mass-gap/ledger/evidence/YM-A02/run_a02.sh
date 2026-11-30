#!/usr/bin/env bash
# YM-A02 runner. Runs INSIDE the container ym-a02:1 (see run_a02_docker.sh for the mounts).
#   run_a02.sh JUDGE RUN_ID STAGE [STAGE ...]
# JUDGE   4.34.0 or 4.35.0: the Lean version the Comparator binary is built with, hence its kernel.
# STAGE   controls | prepare | submission | acceptance | ope
# Mounts expected: /tools (pinned tools, read-only), /group (the review group's submission package,
# read-only), /evidence (this directory, read-only), /work (the rebuilt submission, read-write for
# its .lake), /runs (outputs).
# Every Comparator call uses the real landrun binary. With YM_A02_NANODA=on (the default) nanoda runs
# as a second kernel inside Comparator. With YM_A02_NANODA=off the three target stages run with the
# built-in kernel of the judge only, and their names end in "-leankernel"; the second kernel is then
# run separately by nanoda_standalone.sh. The controls always use both kernels.
set -uo pipefail
judge=$1; run_id=$2; shift 2
out=/runs/$run_id
mkdir -p "$out"
comparator=/tools/comparator-$judge/.lake/build/bin/comparator
export COMPARATOR_LANDRUN=/usr/local/bin/landrun
export COMPARATOR_LEAN4EXPORT=/tools/lean4export-4.32.0/.lake/build/bin/lean4export
export COMPARATOR_NANODA=/usr/local/bin/nanoda_bin
nanoda=${YM_A02_NANODA:-on}
if [ "$nanoda" = on ]; then suffix=""; kernels=("nanoda kernel accepts the solution" "Lean default kernel accepts the solution")
else suffix="-leankernel"; kernels=("Lean default kernel accepts the solution"); fi
summary=$out/summary.tsv
[ -f "$summary" ] || printf 'utc\tjudge\tname\texit\tseconds\tpeak_rss_kb\tverdict\n' > "$summary"

with_nanoda() {  # with_nanoda IN.json OUT.json [false] : the same configuration, second kernel on (or off)
  python3 - "$1" "$2" "${3:-true}" <<'PY'
import json, sys
c = json.load(open(sys.argv[1])); c["enable_nanoda"] = (sys.argv[3] == "true")
json.dump(c, open(sys.argv[2], "w"), indent=2)
PY
}

# call NAME CWD CONFIG EXPECT WANT_MESSAGE...
# EXPECT is "accept" (exit 0) or "reject" (nonzero exit). Every WANT_MESSAGE must occur in the log.
call() {
  local name=$1 cwd=$2 config=$3 expect=$4; shift 4
  local log=$out/$name.log start=$(date +%s) code verdict=PASS
  echo "== $name (judge $judge) started $(date -u +%FT%TZ)"
  ( cd "$cwd" && /usr/bin/time -f 'PEAK_RSS_KB %M' lake env "$comparator" "$config" ) > "$log" 2>&1
  code=$?
  local seconds=$(( $(date +%s) - start ))
  local rss=$(sed -n 's/^PEAK_RSS_KB //p' "$log" | tail -1)
  if [ "$expect" = accept ] && [ $code -ne 0 ]; then verdict=FAIL; fi
  if [ "$expect" = reject ] && [ $code -eq 0 ]; then verdict=FAIL; fi
  for want in "$@"; do grep -qF -- "$want" "$log" || verdict=FAIL; done
  grep -q 'NOT REAL LANDRUN' "$log" && verdict=FAIL
  printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$(date -u +%FT%TZ)" "$judge" "$name" "$code" "$seconds" "${rss:-}" "$verdict" >> "$summary"
  echo "   exit $code, ${seconds}s, peak ${rss:-?} kB: $verdict"
  [ "$verdict" = PASS ]
}

status=0
for stage in "$@"; do
  case $stage in
    controls)
      rm -rf "$out/controls"; mkdir -p "$out/controls"
      cp -r /group/verification/controls/. "$out/controls/"
      cp -r /evidence/controls/kernel_14576 /evidence/controls/kernel_14576_closed "$out/controls/"
      for c in "$out"/controls/*/; do with_nanoda "$c/comparator.json" "$c/comparator.nanoda.json"; done
      call control-accept "$out/controls/accept" comparator.nanoda.json accept \
        "Your solution is okay!" "nanoda kernel accepts the solution" "Lean default kernel accepts the solution" || status=1
      call control-statement_mismatch "$out/controls/statement_mismatch" comparator.nanoda.json reject \
        "Challenge and solution theorem statement do not match: 'comparatorSmoke'" || status=1
      call control-forbidden_axiom "$out/controls/forbidden_axiom" comparator.nanoda.json reject \
        "Illegal axiom detected: 'unapproved'" || status=1
      call control-definition_mismatch "$out/controls/definition_mismatch" comparator.nanoda.json reject \
        "Const does not match between challenge and target 'reference'" || status=1
      # Fifth control: the public reproducer of lean4 issue 14576, a proof of False that the
      # submission's own Lean 4.32.0 compiles. Its export is not closed (the structure `C` occurs
      # only as the name inside a projection), and the judge stops there.
      call control-kernel_14576 "$out/controls/kernel_14576" comparator.nanoda.json reject \
        "Constant not found in solution 'C'" || status=1
      # Sixth control: the same with `C` made reachable, so that the kernels decide. Both must reject.
      call control-kernel_14576_closed "$out/controls/kernel_14576_closed" comparator.nanoda.json reject \
        "nanoda kernel rejected the solution" "Lean default kernel rejects the solution" || status=1
      ;;
    prepare)
      python3 -B /group/scripts/verify.py prepare --source /work --run-dir "$out/prepare" \
        --tools-dir /tools/unused > "$out/prepare.log" 2>&1 || { echo "prepare failed"; status=1; }
      tail -2 "$out/prepare.log"
      ;;
    submission)
      mkdir -p "$out/configs"
      with_nanoda /group/verification/submission.json "$out/configs/submission.json" "$([ "$nanoda" = on ] && echo true || echo false)"
      call "comparator-submission$suffix" /work "$out/configs/submission.json" accept \
        "Your solution is okay!" "${kernels[@]}" || status=1
      ;;
    acceptance|ope)
      project=$out/prepare/project
      with_nanoda "$project/$stage.json" "$project/$stage.run.json" "$([ "$nanoda" = on ] && echo true || echo false)"
      call "comparator-$stage$suffix" "$project" "$stage.run.json" accept \
        "Your solution is okay!" "${kernels[@]}" || status=1
      ;;
    *) echo "unknown stage $stage"; status=2 ;;
  esac
done
exit $status
