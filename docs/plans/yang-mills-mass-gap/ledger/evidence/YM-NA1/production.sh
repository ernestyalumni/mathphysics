#!/bin/bash
# YM-NA1 production, as registered (registration.md, Section 8; addendum-1.md).
#
#   NA1_BIN=<GPU build of ym_na1_window> NA1_OUT=<output directory> production.sh ACTION [QUEUE]
#
# ACTION: fixture | bench | run        QUEUE: 1 (groups U, A, S), 2 (group B) or all (default)
# The card is chosen by the caller with CUDA_DEVICE_ORDER=PCI_BUS_ID CUDA_VISIBLE_DEVICES=<index>.
# A finished output file is never overwritten; an interrupted run leaves a .part file and is started again.
set -euo pipefail
: "${NA1_BIN:?set NA1_BIN}" "${NA1_OUT:?set NA1_OUT}"
action="${1:?fixture, bench or run}"
queue="${2:-all}"
mkdir -p "$NA1_OUT"

one() { # name, then options
  local name="$1"
  shift
  if [ "$action" = bench ]; then
    echo "== $name"
    nice -n 19 "$NA1_BIN" bench "$@" --reps 10 | grep -E "measurement|torus heat|estimate"
  elif [ -e "$NA1_OUT/$name.txt" ]; then
    echo "$name exists, skipped"
  else
    date -u
    nice -n 19 /usr/bin/time -f "$name: %e s, peak resident %M KiB" "$NA1_BIN" run "$@" --out "$NA1_OUT/$name.txt" 2> >(grep -vE "^config .*[1-9]50 of|^config 50 " >&2)
  fi
}

if [ "$action" = fixture ]; then
  "$NA1_BIN" validate | tee "$NA1_OUT/validate-gpu.txt"
  action=run
  one fixture-haar --group su2 --beta 0 --n 2 --window 6 --side 10 --configs 3000 --cubes 16 --therm 1 --separation 1 --outer-or 0 --inner 2 --inner-or 0 --half-check 0 --steps 0,2 --seed 7310000920
  one fixture-b2.2 --group su2 --beta 2.2 --n 2 --window 8 --side 12 --configs 400 --cubes 16 --therm 200 --separation 5 --inner 20 --half-check 1 --seed 7310000960
  exit 0
fi

fine="--n 2 --side 24 --cubes 16 --therm 500 --separation 5 --inner 20"
half="--n 4 --side 32 --cubes 16 --therm 1000 --separation 10 --inner 40"
if [ "$queue" = 1 ] || [ "$queue" = all ]; then
  one U-w8  --group u1  --beta 2.0    --window 8  --configs 2000 --half-check 1 --seed 7310000100 $fine
  one U-w12 --group u1  --beta 2.0    --window 12 --configs 2000 --half-check 1 --seed 7310000110 $fine
  one U-w16 --group u1  --beta 2.0    --window 16 --configs 2000 --half-check 0 --seed 7310000120 $fine
  one A-w8  --group su2 --beta 2.3235 --window 8  --configs 2000 --half-check 1 --seed 7310000200 $fine
  one A-w12 --group su2 --beta 2.3235 --window 12 --configs 2000 --half-check 1 --seed 7310000210 $fine
  one A-w16 --group su2 --beta 2.3235 --window 16 --configs 2000 --half-check 0 --seed 7310000220 $fine
fi
if [ "$queue" = 2 ] || [ "$queue" = all ]; then
  one B-w12 --group su2 --beta 2.5275 --window 12 --configs 1000 --half-check 1 --seed 7310000300 $half
  one B-w16 --group su2 --beta 2.5275 --window 16 --configs 1000 --half-check 0 --seed 7310000310 $half
  one B-w24 --group su2 --beta 2.5275 --window 24 --configs 400  --half-check 0 --seed 7310000320 $half
fi
if [ "$queue" = 1 ] || [ "$queue" = all ]; then
  one S-w8  --group su2 --beta 1.0    --window 8  --configs 1000 --half-check 1 --seed 7310000400 $fine
  one S-w12 --group su2 --beta 1.0    --window 12 --configs 1000 --half-check 1 --seed 7310000410 $fine
  one S-w16 --group su2 --beta 1.0    --window 16 --configs 1000 --half-check 0 --seed 7310000420 $fine
fi
