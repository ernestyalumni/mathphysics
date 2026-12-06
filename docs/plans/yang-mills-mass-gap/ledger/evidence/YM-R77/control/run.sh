#!/usr/bin/env bash
# Build and run the YM-R77 finite controls. Offline, no dependencies.
# Usage: run.sh <target-dir>   (build products go there, outside the repository)
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
target="${1:?give a target directory for build products}"
CARGO_TARGET_DIR="$target" cargo build --offline --release --manifest-path "$here/Cargo.toml"
"$target/release/ym-r77-control" | tee "$here/control.txt"
