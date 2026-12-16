#!/usr/bin/env bash
# YM-N23 E1 (registered): O(3) HOTRG ladder. Usage: run_e1.sh <hotrg binary> <output dir> <beta>...
set -euo pipefail
BIN=$1; OUT=$2; shift 2; mkdir -p "$OUT"
for B in "$@"; do
  for R in "3 32" "3 48" "4 48" "4 64" "5 64"; do
    set -- $R
    nice -n 10 "$BIN" o3 "$B" "$1" "$2" 7 > "$OUT/e1_o3_b${B}_l$1_chi$2.txt"
  done
done
