#!/bin/bash
# YM-N07b n = 12 fits. First written 2026-11-30 05:49 PST, after both runs ended and before any fit output was read.
# Corrected 05:58 PST after the first pass showed a miscount: the desktop ran FOUR streams per coupling (8751-8754 at
# 2.47, 8755-8758 at 2.52), not eight, so the pre-registered rule (40 jackknife bins per coupling) gives `12 10` for the
# desktop, which is also the automatic fit of run.sh; and the combined fit has six streams per coupling, not ten as the
# deviation note of 2026-11-29 says, so its registered command `12 4` gives 24 jackknife bins, not 40.
# Pinned binary: bin/dispersion_fit (sha256 in BINARIES-desktop.sha256).
#
# Pre-registered (PREREGISTRATION.md, "Analysis, fixed now" and "Deviations"):
#   laptop/    two laptop streams per coupling,              dispersion_fit 12 20   (40 jackknife bins)
#   desktop/   four desktop streams per coupling,            dispersion_fit 12 10   (40; identical to the automatic fit)
#   combined/  all six streams per coupling,                 dispersion_fit 12 4    (24; the registered command)
# Checks, not pre-registered:
#   combined-7/      all six streams per coupling,             dispersion_fit 12 7    (42, the nearest to 40)
#   desktop-5/       four desktop streams per coupling,        dispersion_fit 12 5    (20)
#   stream/          each stream alone,                        dispersion_fit 12 40
#   half1/, half2/   combined fit on the first and on the second half of every stream (bins below / from half its count)
#   skip20/          combined fit with the first 20 bins (2000 measurements, 10,000 updates) of every stream dropped
set -eu
R=${1:?usage: bash fits.sh <run directory>}   # holds bin/, laptop/, desktop/
FIT="$R/bin/dispersion_fit"
cd "$R"
sha256sum -c BINARIES-desktop.sha256
mkdir -p fits/{laptop,desktop,combined,combined-7,desktop-5,stream,half1,half2,skip20}
join() { paste -s -d: -; }
for b in 2.47 2.52; do
  lap=$(ls laptop/d-24x16-$b-*-disp.tsv | join)
  desk=$(ls desktop/d-24x16-$b-*-disp.tsv | join)
  "$FIT" 12 20 "$lap" > fits/laptop/d-24x16-$b.fit.txt 2> fits/laptop/d-24x16-$b.log
  "$FIT" 12 10 "$desk" > fits/desktop/d-24x16-$b.fit.txt 2> fits/desktop/d-24x16-$b.log
  # the automatic fit wrote stderr into the same file; its other lines must equal this fit
  diff <(grep -v "complete bins of" desktop/fit-$b.txt) fits/desktop/d-24x16-$b.fit.txt
  "$FIT" 12 4 "$lap:$desk" > fits/combined/d-24x16-$b.fit.txt 2> fits/combined/d-24x16-$b.log
  "$FIT" 12 7 "$lap:$desk" > fits/combined-7/d-24x16-$b.fit.txt 2> fits/combined-7/d-24x16-$b.log
  "$FIT" 12 5 "$desk" > fits/desktop-5/d-24x16-$b.fit.txt 2> fits/desktop-5/d-24x16-$b.log
  for f in laptop/d-24x16-$b-*-disp.tsv desktop/d-24x16-$b-*-disp.tsv; do
    s=$(basename "$f" -disp.tsv); s=${s##*-}
    "$FIT" 12 40 "$f" > fits/stream/d-24x16-$b-s$s.fit.txt 2> fits/stream/d-24x16-$b-s$s.log
  done
done
# trimmed copies of the streams for the checks, written next to the fits and removed afterwards
T="$R/fits/trimmed"
mkdir -p "$T"
for f in laptop/d-24x16-*-disp.tsv desktop/d-24x16-*-disp.tsv; do
  nb=$(grep -c '^GB' "$f")
  h=$((nb / 2))
  base=$(basename "$f")
  awk -v h=$h '/^#/ || $2 < h' "$f" > "$T/half1-$base"
  awk -v h=$h '/^#/ || $2 >= h' "$f" > "$T/half2-$base"
  awk '/^#/ || $2 >= 20' "$f" > "$T/skip20-$base"
  echo "$f: $nb complete bins; half1 bins 0..$((h - 1)), half2 bins $h..$((nb - 1)); skip20 bins 20..$((nb - 1))"
done > fits/trimmed.log
for b in 2.47 2.52; do
  for v in half1 half2 skip20; do
    "$FIT" 12 4 "$(ls $T/$v-d-24x16-$b-*-disp.tsv | join)" > fits/$v/d-24x16-$b.fit.txt 2> fits/$v/d-24x16-$b.log
  done
done
rm -r "$T"
sha256sum laptop/*-disp.tsv desktop/*-disp.tsv > fits/STREAMS.sha256
date > fits/DONE
