#!/bin/sh
# Compile one of my own files in the offline container.  /own: my files, /packages: compiled packages,
# /out: objects of the patched source.  usage: run-own.sh NAME
PK=""; for p in /packages/*/.lake/build/lib/lean; do PK="$PK:$p"; done
export LEAN_PATH="/own/olean:/out/lib$PK" LEAN_NUM_THREADS=1
lean --version
mkdir -p /tmp/o; cd /own
if lean -j 1 -D maxHeartbeats=0 -D maxRecDepth=4096 -o "/tmp/o/$1.olean" "$1.lean"; then echo "PASS $1"; else echo "FAIL $1"; fi
