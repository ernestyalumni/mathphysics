#!/usr/bin/env bash
# Replay only the four compact finite-law statements in the independent review.
set -euo pipefail
sources="$(cd "$(dirname "$0")" && pwd)"
upstream="$(cd "${1:?pass the pinned original checkout with compiled Mathlib}" && pwd)"
test "$(git -C "$upstream" rev-parse HEAD)" = 3456e5e75cf8d4cd558955a5c7638fba2d68f464
docker run --rm --pull never --network none --read-only --cap-drop ALL \
  --security-opt no-new-privileges --cpus 1 --memory 4g --memory-swap 4g \
  --tmpfs /tmp:size=128m --mount "type=bind,src=$upstream,dst=/work,readonly" \
  --mount "type=bind,src=$sources,dst=/review,readonly" --entrypoint bash ym-lean:4.32.0 -c '
    set -eu
    export LEAN_PATH=/work/.lake/build/lib/lean
    for package in /work/.lake/packages/*/.lake/build/lib/lean; do LEAN_PATH="$LEAN_PATH:$package"; done
    cd /review
    lean -j 1 FiniteReview.lean > /tmp/actual
    diff -u finite-lean-audit.txt /tmp/actual
    cat /tmp/actual
  '
