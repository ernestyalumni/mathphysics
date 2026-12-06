#!/usr/bin/env bash
# Usage: bash check.sh PACKAGES REPLAY_LIB MODULE...
#   PACKAGES   the Lake package directory of the pinned build (holds mathlib, batteries, ...)
#   REPLAY_LIB the lib directory of the compiled November replay
#   MODULE     a .lean file in this directory, without the suffix
# Runs Lean 4.32.0 in the offline image ym-lean:4.32.0 with all inputs mounted read-only.
# Same pattern as ledger/evidence/YM-R75/check.sh on the YM-R75 branch.
set -euo pipefail
if [[ ${1:-} != --inside ]]; then
  packages=$(cd "$1" && pwd -P)
  lib=$(cd "$2" && pwd -P)
  shift 2
  here=$(cd "$(dirname "$0")" && pwd -P)
  docker run --rm --pull never --network none --read-only --cap-drop ALL \
    --security-opt no-new-privileges --cpus 1 --memory 8g --memory-swap 8g \
    --tmpfs /tmp:size=64m \
    --mount "type=bind,src=$packages,dst=/packages,readonly" \
    --mount "type=bind,src=$lib,dst=/libnov,readonly" \
    --mount "type=bind,src=$here,dst=/source,readonly" \
    --workdir /source --entrypoint bash ym-lean:4.32.0 /source/check.sh --inside "$@"
  exit
fi
shift
export LEAN_PATH="/libnov"
for p in /packages/*/.lake/build/lib/lean; do LEAN_PATH="$LEAN_PATH:$p"; done
lean --version
for module in "$@"; do
  echo "=== $module"
  lean -j1 "$module.lean" 2>&1 || echo "EXIT $?"
done
