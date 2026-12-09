#!/usr/bin/env bash
# YM-R109: rebuild the crate offline (one job) and reprint every number of output.txt.
# Build output goes to $CARGO_TARGET_DIR if set, otherwise to ./target (ignored by git).
# Sections (any subset may be passed): control theta gauss. With no argument all three run
# (well under a minute on one core). Exit status is nonzero if the build or an internal check fails.
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
cd "$here"
target="${CARGO_TARGET_DIR:-$here/target}"
if ! cargo build --release --offline --locked -j 1 --target-dir "$target" >&2; then
    echo "run.sh: cargo build failed; not running the executable" >&2
    exit 1
fi
exec "$target/release/r109-layer" "$@"
