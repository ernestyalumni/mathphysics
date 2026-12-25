#!/usr/bin/env bash
# usage: start-sched.sh SOURCE_LEAN_DIR WORK_DIR [jobs] [memory] [preload]
# WORK_DIR: patch, packages, order2, out, sched.py, o1.txt (compiled first), alone.txt (compiled while nothing else runs)
S=$1; D=$2; J=${3:-2}; M=${4:-3500m}; L=${5:-prefetch.so}
docker run -d --rm --pull never --name ym-r110x-closure --network none --read-only --cap-drop ALL --security-opt no-new-privileges \
  --cpus $J --cpu-shares 64 --memory $M --memory-swap $M --oom-score-adj 1000 --tmpfs /tmp:size=64m \
  --mount type=bind,src=$S,dst=/nov,readonly --mount type=bind,src=$D/patch,dst=/patch,readonly \
  --mount type=bind,src=$D,dst=/own,readonly --mount type=bind,src=$D/packages,dst=/packages,readonly \
  --mount type=bind,src=$D/order2,dst=/order,readonly --mount type=bind,src=$D/out,dst=/out \
  --env LD_PRELOAD=/own/$L --entrypoint python3 ym-lean:4.32.0 /own/sched.py $J /own/o1.txt /own/alone.txt
