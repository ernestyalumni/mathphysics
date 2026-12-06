#!/usr/bin/env bash
set -euo pipefail
: "${CARGO_TARGET_DIR:?Set CARGO_TARGET_DIR to an external build directory}"
evidence=$(cd -- "$(dirname -- "$0")" && pwd)
actual=$(mktemp)
trap 'rm -f -- "$actual"' EXIT
cargo run --quiet --offline --locked --release --manifest-path "$evidence/../YM-G03/Cargo.toml" --bin ym-g03b > "$actual"
diff -u "$evidence/exact.txt" "$actual"
cat "$actual"
