#!/usr/bin/env bash
# Regenerate the review output and compare it with the recorded one.
set -euo pipefail
: "${CARGO_TARGET_DIR:?Set CARGO_TARGET_DIR to an external build directory}"
evidence=$(cd -- "$(dirname -- "$0")" && pwd)
actual="$CARGO_TARGET_DIR/ym-g03b-claude-review.txt"
cargo run --quiet --offline --locked --release --manifest-path "$evidence/Cargo.toml" -- 6 > "$actual"
diff -u "$evidence/exact.txt" "$actual"
cat "$actual"
