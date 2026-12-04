#!/usr/bin/env bash
set -euo pipefail

evidence=$(cd -- "$(dirname -- "$0")" && pwd)
build_dir=$(mktemp -d /tmp/ym-g03.XXXXXX)
trap 'rm -r -- "$build_dir"' EXIT
cpu=$(awk '/^Cpus_allowed_list:/ { split($2, range, /[-,]/); print range[1] }' /proc/self/status)

CARGO_TARGET_DIR="$build_dir" timeout 1500 taskset -c "$cpu" \
    cargo run --quiet --offline --locked -j 1 --release \
    --manifest-path "$evidence/Cargo.toml" > "$build_dir/exact.txt"
diff -u "$evidence/exact.txt" "$build_dir/exact.txt"
cat "$build_dir/exact.txt"
