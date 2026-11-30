#!/usr/bin/env bash
# YM-A01 follow-up checks on the rebuilt tree. Runs INSIDE a Lean 4.32.0 container, no network.
#   a01_checks.sh usage     mounts: /work = the rebuilt submission, read-only; /work/verification = a
#                           writable COPY of its verification directory (Usage.lean writes its two
#                           tables there); /out = outputs
#   a01_checks.sh review    mounts: /work = the rebuilt submission, read-only and unchanged (the
#                           group's runner checks every submitted file against its manifest first);
#                           /group = the review group's package, read-only; /out = outputs
set -uo pipefail
cd /work
case ${1:?usage or review} in
  usage)
    echo "== usage tables, regenerated from our build: $(date -u +%FT%TZ)"
    sha256sum verification/declaration-usage.tsv verification/module-usage.tsv > /out/usage-shipped.sha256
    /usr/bin/time -f 'PEAK_RSS_KB %M SECONDS %e' lake env lean -j1 -DmaxHeartbeats=0 verification/Usage.lean > /out/usage.log 2>&1
    echo "usage exit $?" | tee -a /out/usage.log
    sha256sum verification/declaration-usage.tsv verification/module-usage.tsv > /out/usage-regenerated.sha256
    tail -3 /out/usage.log
    diff <(cut -d' ' -f1 /out/usage-shipped.sha256) <(cut -d' ' -f1 /out/usage-regenerated.sha256) > /dev/null \
      && echo "USAGE_TABLES identical to the shipped ones" || echo "USAGE_TABLES differ"
    ;;
  review)
    echo "== review modules and axiom audit (the group's runner, stage review): $(date -u +%FT%TZ)"
    python3 -B /group/scripts/verify.py review --source /work --run-dir /out/review --tools-dir /out/unused > /out/review.log 2>&1
    echo "review exit $?" | tee -a /out/review.log
    tail -3 /out/review.log
    echo "== done $(date -u +%FT%TZ)"
    ;;
esac
