#!/usr/bin/env bash
# nanoda on an export file, on a machine with more memory (written for macOS on Apple Silicon; no Docker,
# no landrun). The checker only reads the export; nothing from the submission is executed here.
#   nanoda_bigmem.sh DIR THREADS EXPECTED_SHA256
# DIR holds: nanoda_lib/ (the source at the pinned commit, copied from the Linux host), solution.export
# (written there by nanoda_standalone.sh, step `export`). Outputs go to DIR/out-tTHREADS/.
set -uo pipefail
dir=$(cd "$1" && pwd); threads=$2; want=$3
out=$dir/out-t$threads; mkdir -p "$out"
log=$out/run.log
say() { echo "$*" | tee -a "$log"; }
say "== start $(date -u +%FT%TZ)  $(uname -sm)  $(rustc --version)"
have=$(shasum -a 256 "$dir/solution.export" | awk '{print $1}')
say "export sha256 $have"
[ "$have" = "$want" ] || { say "EXPORT HASH MISMATCH (expected $want)"; exit 2; }
( cd "$dir/nanoda_lib" && cargo build --release --locked ) > "$out/cargo.log" 2>&1 || { say "cargo build failed"; exit 2; }
bin=$dir/nanoda_lib/target/release/nanoda_bin
say "nanoda_bin sha256 $(shasum -a 256 "$bin" | awk '{print $1}')"
cat > "$out/nanoda.json" <<EOT
{"use_stdin": false, "export_file_path": "$dir/solution.export", "permitted_axioms": ["propext", "Quot.sound", "Classical.choice"], "unpermitted_axiom_hard_error": true, "num_threads": $threads, "nat_extension": true, "string_extension": true, "print_success_message": true}
EOT
say "== nanoda, $threads thread(s): $(date -u +%FT%TZ)"
"$bin" "$out/nanoda.json" > "$out/nanoda.log" 2>&1 &
pid=$!
( while kill -0 $pid 2>/dev/null; do
    echo "$(date -u +%T) $(ps -o rss=,time= -p $pid 2>/dev/null)"; sleep 30
  done ) > "$out/nanoda.mem.log" 2>&1 &
wait $pid; code=$?
say "nanoda exit $code at $(date -u +%FT%TZ)"
say "peak rss kB (sampled every 30 s): $(awk '{if ($2>m) m=$2} END {print m}' "$out/nanoda.mem.log")"
tail -5 "$out/nanoda.log" | cut -c1-400 | tee -a "$log"
exit $code
