#!/usr/bin/env bash
# YM-G03 second derivation: rebuild the crate offline and reprint every number.
# Build output stays in ./target (ignored by git); compiler messages go to stderr.
# The recorded output is output.txt (stdout of this script).
# Sections (any subset may be passed): o3 pointwise second rule second-quad finite-b
# chars corner fourth-real fourth. With no argument every section runs (about 6 minutes
# on 12 cores; the quadrature sections are multithreaded).
# Exit status: nonzero if the build fails (the executable is then not run) or if any
# check fails.
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
cd "$here"
if ! cargo build --release --offline --locked --target-dir "$here/target"; then
    echo "run.sh: cargo build failed; not running the executable" >&2
    exit 1
fi
exec "$here/target/release/g03-second" "$@"
