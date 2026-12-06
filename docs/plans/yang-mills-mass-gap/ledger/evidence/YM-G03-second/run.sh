#!/usr/bin/env bash
# YM-G03 second derivation: rebuild the crate offline and reprint every number.
# Build output stays in ./target (ignored by git). The recorded output is output.txt.
# Sections (any subset may be passed): o3 pointwise second rule second-quad finite-b
# chars corner fourth-real fourth. With no argument every section runs (about 6 minutes
# on 12 cores; the quadrature sections are multithreaded).
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
cd "$here"
cargo build --release --offline --target-dir "$here/target" 2>&1 | grep -E '^(error|warning: unused)' || true
"$here/target/release/g03-second" "$@"
