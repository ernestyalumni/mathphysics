#!/usr/bin/env bash
# Second kernel on its own. Runs INSIDE the container ym-a02:1 (same mounts as run_a02.sh).
#   nanoda_standalone.sh RUN_ID PROJECT_DIR CONFIG.json THREADS [STEP ...]
# STEP  build | export | check   (default: all three)
#
# Why this exists: inside Comparator, nanoda runs while the Comparator process still holds the whole
# export in memory. On a 31 GB host that was not enough for the submission target. This script repeats
# Comparator's own three calls for the Solution module (Main.lean of Comparator v4.35.0: safeLakeBuild,
# safeExport, runExternalKernel) with the same landrun flags, the same exporter and the same nanoda
# configuration, but writes the export to a file, so that nanoda has the memory to itself.
# Differences from Comparator's call: num_threads is an argument (Comparator fixes 4), and
# print_success_message is on. Statement comparison and the axiom check are NOT done here; they are
# Comparator's part and run before any kernel.
set -uo pipefail
run_id=$1; project=$2; config=$3; threads=$4; shift 4
steps=("$@"); [ ${#steps[@]} -eq 0 ] && steps=(build export check)
out=/runs/$run_id; mkdir -p "$out"
landrun=/usr/local/bin/landrun
exporter=/tools/lean4export-4.32.0/.lake/build/bin/lean4export
nanoda=/usr/local/bin/nanoda_bin
base=(--best-effort --ro / --rw /dev -ldd -add-exec)
cd "$project" || exit 2
prefix=$(lean --print-prefix)
git=$(which git)
module=$(python3 -c 'import json,sys; print(json.load(open(sys.argv[1]))["solution_module"])' "$config")
# Comparator's export list: builtinTargets ++ theorem_names ++ permitted_axioms ++ primitiveTargets ++ definition_names
mapfile -t decls < <(python3 - "$config" <<'PY'
import json, sys
c = json.load(open(sys.argv[1]))
ax = c["permitted_axioms"]
builtin = ["Quot", "Quot.mk", "Quot.lift", "Quot.ind"] if "Quot.sound" in ax else []
prim = ["Nat.add", "Nat.sub", "Nat.mul", "Nat.pow", "Nat.gcd", "Nat.div", "Nat.mod", "Nat.beq", "Nat.ble",
        "Nat.land", "Nat.lor", "Nat.xor", "Nat.shiftLeft", "Nat.shiftRight", "String.ofList", "Char.ofNat",
        "List", "eagerReduce", "Nat", "String", "String.mk", "Char", "optParam", "autoParam",
        "semiOutParam", "outParam"]
print("\n".join(builtin + c["theorem_names"] + ax + prim + c.get("definition_names", [])))
PY
)
stamp() { echo "== $1: $(date -u +%FT%TZ)" | tee -a "$out/standalone.log"; }
status=0
for step in "${steps[@]}"; do
  case $step in
    build)
      stamp "sandboxed lake build $module"
      LEAN_ABORT_ON_PANIC=1 lake env "$landrun" "${base[@]}" --env PATH --env HOME --env LEAN_ABORT_ON_PANIC \
        --ro "$project" --rwx "$project/.lake" --rox "$prefix" --rox "$git" -- lake build "$module" \
        > "$out/build.log" 2>&1
      code=$?; echo "build exit $code" | tee -a "$out/standalone.log"; tail -1 "$out/build.log"
      [ $code -eq 0 ] || { status=1; break; }
      ;;
    export)
      stamp "sandboxed export of ${#decls[@]} names from $module"
      LEAN_ABORT_ON_PANIC=1 /usr/bin/time -f 'EXPORT_PEAK_RSS_KB %M SECONDS %e' -o "$out/export.time" \
        lake env "$landrun" "${base[@]}" --env PATH --env HOME --env LEAN_PATH --env LEAN_ABORT_ON_PANIC \
        --ro "$project" --ro "$project/.lake" --rox "$prefix" -- "$exporter" "$module" -- "${decls[@]}" \
        > "$out/solution.export" 2> "$out/export.log"
      code=$?; echo "export exit $code" | tee -a "$out/standalone.log"
      cat "$out/export.time" | tee -a "$out/standalone.log"
      [ $code -eq 0 ] || { status=1; break; }
      ( cd "$out" && sha256sum solution.export && wc -c solution.export && wc -l solution.export ) | tee -a "$out/standalone.log"
      ;;
    check)
      python3 - "$config" "$out/solution.export" "$threads" > "$out/nanoda.json" <<'PY'
import json, sys
c = json.load(open(sys.argv[1]))
print(json.dumps({"use_stdin": False, "export_file_path": sys.argv[2], "permitted_axioms": c["permitted_axioms"],
                  "unpermitted_axiom_hard_error": True, "num_threads": int(sys.argv[3]), "nat_extension": True,
                  "string_extension": True, "print_success_message": True}))
PY
      stamp "nanoda, $threads thread(s)"
      # memory and CPU of the checker, one line per 30 s
      ( while sleep 30; do
          pid=$(for s in /proc/[0-9]*/comm; do [ "$(cat "$s" 2>/dev/null)" = nanoda_bin ] && { s=${s%/comm}; echo "${s#/proc/}"; break; }; done); [ -n "$pid" ] || continue
          printf '%s rss_kb=%s threads=%s cpu_s=%s cgroup_bytes=%s\n' "$(date -u +%T)" \
            "$(awk '/VmRSS/{print $2}' /proc/$pid/status 2>/dev/null)" \
            "$(awk '/Threads/{print $2}' /proc/$pid/status 2>/dev/null)" \
            "$(awk '{print int(($14+$15)/100)}' /proc/$pid/stat 2>/dev/null)" \
            "$(cat /sys/fs/cgroup/memory.current 2>/dev/null)"
        done ) >> "$out/nanoda.mem.log" 2>/dev/null &
      sampler=$!
      /usr/bin/time -f 'NANODA_PEAK_RSS_KB %M SECONDS %e' -o "$out/nanoda.time" \
        "$landrun" "${base[@]}" --ro "$out/nanoda.json" --ro "$out/solution.export" -- "$nanoda" "$out/nanoda.json" \
        > "$out/nanoda.log" 2>&1
      code=$?
      kill $sampler 2>/dev/null
      echo "nanoda exit $code" | tee -a "$out/standalone.log"
      cat "$out/nanoda.time" | tee -a "$out/standalone.log"
      tail -5 "$out/nanoda.log" | cut -c1-400 | tee -a "$out/standalone.log"
      echo "cgroup memory.events: $(tr '\n' ' ' < /sys/fs/cgroup/memory.events)" | tee -a "$out/standalone.log"
      [ $code -eq 0 ] || status=1
      ;;
    *) echo "unknown step $step"; status=2 ;;
  esac
done
stamp "done, status $status"
exit $status
