#!/usr/bin/env bash
# Run with the local submission checkout and a new or empty scratch directory.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
source_repo=${1:?provide the submission checkout}
scratch=${2:?provide an empty scratch directory}
pin=3456e5e75cf8d4cd558955a5c7638fba2d68f464
mkdir -p "$scratch"
scratch=$(cd "$scratch" && pwd)
if [ -n "$(ls -A "$scratch")" ]; then echo "scratch directory must be empty" >&2; exit 2; fi
for module in PublicTheory PublicWilson ChallengeSpec; do
  git -C "$source_repo" show "$pin:$module.lean" > "$scratch/$module.lean"
done
cp "$here/PhaseWitness.lean" "$scratch/"
image=${YM_FORMAL_IMAGE:-claw-work/lean-agent:lean4.35.0-mathlib}
docker run --rm --pull never --network none --memory 4g --cpus 2 -u "$(id -u):$(id -g)" \
  -v "$scratch:/audit" -w /audit --entrypoint bash "$image" -c '
    set -euo pipefail
    export LEAN_PATH=/audit:$LEAN_PATH
    for m in PublicTheory PublicWilson ChallengeSpec; do lean -o "$m.olean" "$m.lean"; done
    lean -DautoImplicit=false -o PhaseWitness.olean PhaseWitness.lean | tee result.log
  '
diff -u "$here/axioms.txt" "$scratch/result.log"
