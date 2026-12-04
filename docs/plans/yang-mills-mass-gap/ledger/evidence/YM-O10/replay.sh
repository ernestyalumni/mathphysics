#!/usr/bin/env bash
# replay.sh SOURCE PACKAGES OUT [NAME]
# Single-pass replay of this folder against OpenAI's November 4 source.
#   SOURCE    checkout of LEAN2 (see SOURCES.md) at c1bb5a5566b2bad9d593980d470439f815895317
#   PACKAGES  compiled Lake packages (Mathlib at 81a5d25 and its dependencies, built with Lean 4.32.0),
#             the directory that contains one folder per package
#   OUT       output folder; start from an empty one, or pass an interrupted one to continue it
#   NAME      container name (default ym-o10-replay)
# The container has no network and a read-only root file system. Progress: OUT/replay.log.
# Results: OUT/summary.txt and OUT/lean-audit.txt. The container runs detached.
set -eu
src=$(cd "$1" && pwd); packages=$(cd "$2" && pwd); mkdir -p "$3"; out=$(cd "$3" && pwd); name=${4:-ym-o10-replay}
here=$(cd "$(dirname "$0")" && pwd); evidence=$(dirname "$here")
pin=c1bb5a5566b2bad9d593980d470439f815895317
[ "$(git -C "$src" rev-parse HEAD)" = "$pin" ] || { echo "unexpected source revision"; exit 1; }
mkdir -p "$out/order" "$out/src"
bash "$here/closure.sh" "$src/lean" "$out/order" Comparators.Existence.Solution
cmp "$out/order/levels.txt" "$here/closure-9997-levels.txt" || { echo "module order differs from the recorded one"; exit 1; }
python3 -I -c 'import sys; from runpy import run_path; sys.stdout.write(run_path(sys.argv[1])["portable_source"]())' \
  "$evidence/YM-R42/portable.py" > "$out/src/Portable.lean"
rm -f "$out/src/PeriodCompanion.lean"
python3 -I "$here/period_companion.py" "$src" "$out/src/PeriodCompanion.lean"
docker run -d --pull never --network none --read-only --cap-drop ALL --security-opt no-new-privileges \
  --cpus "${CPUS:-8}" --memory "${MEMORY:-20g}" --memory-swap "${MEMORY:-20g}" --tmpfs /tmp:size=64m \
  --env JOBS="${JOBS:-6}" --name "$name" \
  --mount type=bind,src="$src/lean",dst=/nov,readonly \
  --mount type=bind,src="$packages",dst=/packages,readonly \
  --mount type=bind,src="$evidence",dst=/evidence,readonly \
  --mount type=bind,src="$out/order",dst=/order,readonly \
  --mount type=bind,src="$out",dst=/out \
  --entrypoint bash ym-lean:4.32.0 /evidence/YM-O10/replay-inner.sh
