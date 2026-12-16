#!/usr/bin/env bash
# YM-N23 E2d (registered, amendment 3): O(2) negative control at beta 1.5. Usage: run_e2d.sh <hotrg binary> <output dir>
set -euo pipefail
BIN=$1; OUT=$2; mkdir -p "$OUT"
for R in "4 32" "4 48" "6 48" "6 64" "8 64"; do
  set -- $R
  nice -n 10 "$BIN" o2 1.5 "$1" "$2" 7 > "$OUT/e2d_o2_b1.5_n$1_chi$2.txt"
done
