#!/usr/bin/env bash
# YM-N27Sfix step 0: are the outputs of the unmodified reducers (OUT/baseline) byte-identical to the archived tables?
#   OUT=<output dir of run.sh> baseline_check.sh <evidence dir YM-N27/supplement>
# The archived second-reducer tables of S1 begin with copies of the standard-error lines (`complete_bins=`), which are
# not part of the standard output and are dropped from the archive before the comparison.
set -u
arch=${1:?archive directory}
: "${OUT:?}"
same=0; differ=0
for pool in S1-d S1-e S1-e-t2345 S2-d S2-e-t2345 S3-d-desktop S3-d-laptop S3-d-macmini S3-e-desktop S3-e-laptop S3-e-macmini; do
  second=${pool/-/-second-}   # S1-d -> S1-second-d
  if cmp -s <(grep -v 'complete_bins=' "$arch/$pool.txt") "$OUT/baseline/producer/$pool.txt"; then same=$((same+1)); else differ=$((differ+1)); echo "producer $pool DIFFERS"; fi
  if cmp -s <(grep -v 'complete_bins=' "$arch/$second.txt") "$OUT/baseline/second/$pool.txt"; then same=$((same+1)); else differ=$((differ+1)); echo "second $pool DIFFERS"; fi
done
echo "byte-identical $same, different $differ (of 22)"
