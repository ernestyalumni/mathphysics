#!/bin/bash
# YM-A01: clean rebuild of OpenAI-YM-20261028 at 3456e5e in Docker (ym-lean:4.32.0)
W=<repos>/yang-mills-work/OpenAI-YM-20261028-a01; S=<home>/.local/state/mathphysics/ym-a01; IMG=ym-lean:4.32.0
cd $S
( while true; do docker stats --no-stream --format '{{.Name}} {{.MemUsage}} {{.CPUPerc}}' 2>/dev/null | grep ym-a01 | sed "s/^/$(date +%s) /"; sleep 30; done ) > mem.log 2>&1 &
MON=$!
date -Is > t0-cache
docker run --rm --name ym-a01-cache --network bridge -v $W:/work -w /work $IMG bash -c 'lake exe cache get' > cache.log 2>&1; echo "cache exit $?" > cache.exit
date -Is > t1-build
docker run --rm --name ym-a01-build --network none -v $W:/work -w /work $IMG bash -c 'time lake build WilsonReference WilsonConstruction' > build.log 2>&1; echo "build exit $?" > build.exit
date -Is > t2-done
kill $MON
