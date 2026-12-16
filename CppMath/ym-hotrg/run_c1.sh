#!/usr/bin/env bash
# YM-N23 C1 (registered calibration): Ising HOTRG on the stated grid. Usage: run_c1.sh <hotrg binary> <output dir>
set -euo pipefail
BIN=$1; OUT=$2; mkdir -p "$OUT"
for K in 0.3 0.44068679350977147 0.6; do
  for CHI in 16 32 48; do
    nice -n 10 "$BIN" ising "$K" 0 "$CHI" 7 > "$OUT/c1_ising_K${K}_chi${CHI}.txt"
  done
done
sha256sum "$OUT"/c1_*.txt > "$OUT/c1.sha256"
