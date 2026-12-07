#!/usr/bin/env bash
set -euo pipefail
if [[ ${1:-} == --inside ]]; then
    path=/tmp:/chain:/nov
    for pkg in /packages/*/.lake/build/lib/lean; do path="$path:$pkg"; done
    export LEAN_PATH="$path"
    lean --version
    (cd /basis && lean -j1 -DwarningAsError=true -o /tmp/FourTime.olean FourTime.lean)
    for module in ChamberFourTime FourTimeBand; do
        (cd /source && lean -j1 -DwarningAsError=true -o "/tmp/$module.olean" "$module.lean") | tee /tmp/axioms.txt
        test -s "/tmp/$module.olean"
        awk '/depends on axioms: \[/{s=$0;while (s !~ /\]$/) {if (getline <= 0) exit 1;s=s $0}; print s}' /tmp/axioms.txt >/tmp/normalized
        while read -r name; do
            line=$(grep -E "^'YM\.(OS\.Chamber|EveryPhase)\.$name' depends on axioms: " /tmp/normalized)
            [[ $line =~ \[(propext|Classical\.choice|Quot\.sound)(,\ (propext|Classical\.choice|Quot\.sound))*\]$ ]]
        done < <(sed -n 's/^#print axioms //p' "/source/$module.lean")
    done
else
    packages=$(cd "$1" && pwd -P)
    replay=$(cd "$2/lib" && pwd -P)
    src=$(cd "$(dirname "$0")" && pwd -P)
    exec docker run --rm --pull never --network none --read-only --cap-drop ALL \
        --security-opt no-new-privileges --cpus 1 --memory 4g --memory-swap 4g \
        --tmpfs /tmp:size=96m,mode=1777 \
        --mount "type=bind,src=$packages,dst=/packages,readonly" \
        --mount "type=bind,src=$replay/../chain,dst=/chain,readonly" \
        --mount "type=bind,src=$replay,dst=/nov,readonly" \
        --mount "type=bind,src=$src/../YM-R91,dst=/basis,readonly" \
        --mount "type=bind,src=$src,dst=/source,readonly" \
        --workdir /source --entrypoint bash ym-lean:4.32.0 /source/check.sh --inside
fi
