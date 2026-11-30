#!/usr/bin/env bash
# Host-side launcher for run_a02.sh. No network, no capabilities, no new privileges, a memory cap.
#   YM_WORK=<directory holding tools/, submission/, runs/, tmp/>  YM_GROUP=<review group's package>
#   run_a02_docker.sh JUDGE RUN_ID STAGE [STAGE ...]
# Add YM_A02_DETACH=1 to start the container in the background; its name is ym-a02-RUN_ID.
# YM_A02_MEMORY (default 16g) is a hard cap with no swap. Choose it so that cap + the memory other
# jobs use stays below the host's RAM: a cap of 20g on a 31 GB host with 11 GB in use elsewhere let
# the host's own out-of-memory killer fire (run targets-4.35.0).
# YM_A02_NANODA=off runs Comparator without the second kernel (see run_a02.sh).
# YM_A02_SCRIPT=nanoda_standalone.sh runs that script instead; then the arguments are its own and
# the container name comes from the first one.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
: "${YM_WORK:?set YM_WORK}" "${YM_GROUP:?set YM_GROUP}"
mkdir -p "$YM_WORK/runs" "$YM_WORK/tmp"
mode=(--rm); [ "${YM_A02_DETACH:-0}" = 1 ] && mode=(-d)
script=${YM_A02_SCRIPT:-run_a02.sh}
name=$1; [ "$script" = run_a02.sh ] && name=$2
exec docker run "${mode[@]}" --name "ym-a02-$name" --network none --cap-drop ALL --security-opt no-new-privileges \
  --memory "${YM_A02_MEMORY:-16g}" --memory-swap "${YM_A02_MEMORY:-16g}" \
  -v "$YM_WORK/tools":/tools:ro -v "$YM_GROUP":/group:ro -v "$here":/evidence:ro \
  -v "$YM_WORK/submission":/work -v "$YM_WORK/runs":/runs -v "$YM_WORK/tmp":/tmp \
  -e YM_A02_NANODA="${YM_A02_NANODA:-on}" \
  -w /work ym-a02:1 bash "/evidence/$script" "$@"
