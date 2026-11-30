#!/usr/bin/env bash
# Which declaration does nanoda not get through? Runs INSIDE the container ym-a02:1.
#   nanoda_progress.sh RUN_ID EXPORT_FILE THREADS
# Uses a DIAGNOSTIC build of nanoda (nanoda_lib at the pinned commit plus nanoda-progress.patch, which
# prints "S <index> <name>" when a worker starts a declaration and "D <index> <seconds>" when it is
# done). No verdict is taken from this binary. The run is expected to be killed by the memory cap;
# afterwards the declarations started and not finished are listed.
set -uo pipefail
out=/runs/$1; export_file=$2; threads=$3; mkdir -p "$out"
bin=/tools/nanoda_lib-progress/target/release/nanoda_bin
echo "diagnostic nanoda_bin sha256 $(sha256sum "$bin" | cut -c1-64)" | tee "$out/progress-run.log"
echo "export sha256 $(sha256sum "$export_file" | cut -c1-64)" | tee -a "$out/progress-run.log"
cat > "$out/nanoda.json" <<JSON
{"use_stdin": false, "export_file_path": "$export_file", "permitted_axioms": ["propext", "Quot.sound", "Classical.choice"], "unpermitted_axiom_hard_error": true, "num_threads": $threads, "nat_extension": true, "string_extension": true, "print_success_message": true}
JSON
echo "start $(date -u +%FT%TZ)" | tee -a "$out/progress-run.log"
/usr/local/bin/landrun --best-effort --ro / --rw /dev -ldd -add-exec --ro "$out/nanoda.json" --ro "$export_file" -- \
  "$bin" "$out/nanoda.json" > "$out/stdout.log" 2> "$out/progress.log"
code=$?
echo "exit $code at $(date -u +%FT%TZ)" | tee -a "$out/progress-run.log"
echo "cgroup memory.events: $(tr '\n' ' ' < /sys/fs/cgroup/memory.events)" | tee -a "$out/progress-run.log"
python3 -I - "$out/progress.log" <<'PY' | tee -a "$out/progress-run.log"
import sys
started, done = {}, {}
for line in open(sys.argv[1], errors="replace"):
    part = line.split(None, 2)
    if len(part) >= 2 and part[0] == "S" and part[1].isdigit():
        started[int(part[1])] = part[2].strip() if len(part) > 2 else ""
    elif len(part) >= 3 and part[0] == "D" and part[1].isdigit():
        done[int(part[1])] = float(part[2])
print(f"declarations started {len(started)}, finished {len(done)}, highest index started {max(started, default=-1)}")
print("slowest finished:")
for idx in sorted(done, key=done.get, reverse=True)[:8]:
    print(f"  {done[idx]:8.1f} s  #{idx}  {started.get(idx)}")
print("started and not finished:")
for idx in sorted(set(started) - set(done)):
    print(f"  #{idx}  {started[idx]}")
PY
exit 0
