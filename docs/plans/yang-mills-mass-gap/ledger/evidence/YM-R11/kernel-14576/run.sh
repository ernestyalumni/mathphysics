#!/usr/bin/env bash
# Negative control for a Lean kernel: run the public reproducer of lean4 issue 14576 in a Docker
# image, with no network and a read-only mount. A sound kernel rejects the file.
# Usage: run.sh IMAGE [IMAGE ...]
# Prints, for each image, the Lean version, the first lines of output and one verdict line:
#   AFFECTED  the kernel accepted an axiom-free proof of False
#   REJECTED  the kernel refused the declaration
#   UNCLEAR   anything else (read the output)
set -uo pipefail
here=$(cd "$(dirname "$0")" && pwd)
status=0
for image in "$@"; do
  echo "== $image"
  output=$(docker run --rm --network none -u "$(id -u):$(id -g)" -v "$here":/work:ro -w /work \
    --entrypoint bash "$image" -c 'lean --version; timeout 300 lean --trust=0 Bug.lean 2>&1; echo "lean exit $?"')
  printf '%s\n' "$output" | head -12
  if grep -q "'boom' does not depend on any axioms" <<<"$output"; then
    echo "AFFECTED $image"; status=1
  elif grep -q "(kernel)" <<<"$output" && grep -q "lean exit 1" <<<"$output"; then
    echo "REJECTED $image"
  else
    echo "UNCLEAR  $image"; status=2
  fi
done
exit $status
