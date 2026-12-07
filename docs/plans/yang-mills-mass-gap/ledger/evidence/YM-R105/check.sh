#!/usr/bin/env bash
set -euo pipefail
if [[ ${1:-} == --inside ]]; then
    path=/tmp:/chain:/nov
    for pkg in /packages/*/.lake/build/lib/lean; do path="$path:$pkg"; done
    export LEAN_PATH="$path"
    lean --version
    for name in FourTime ChamberFourTime FourTimeBand LocalGramBand; do
        case "$name" in
            FourTime) dir=/evidence/YM-R91 ;;
            LocalGramBand) dir=/evidence/YM-R105 ;;
            *) dir=/evidence/YM-R91b ;;
        esac
        (cd "$dir" && lean -j1 -DwarningAsError=true -o "/tmp/$name.olean" "$name.lean") | tee "/tmp/$name.log"
        test -s "/tmp/$name.olean"
    done
    awk '/depends on axioms: \[/{s=$0;while (s !~ /\]$/) {if (getline <= 0) exit 1;s=s $0}; print s}' /tmp/LocalGramBand.log > /tmp/deps
    while read -r theorem; do
        [[ "$theorem" == *.* ]] || theorem="YM.EveryPhase.$theorem"
        line=$(grep -F "'$theorem' depends on axioms: " /tmp/deps)
        [[ $line =~ \[(propext|Classical\.choice|Quot\.sound)(,\ (propext|Classical\.choice|Quot\.sound))*\]$ ]]
    done < <(sed -n 's/^#print axioms //p' /evidence/YM-R105/LocalGramBand.lean)
else
    packages=$(cd "$1" && pwd -P)
    replay=$(cd "$2" && pwd -P)
    evidence=$(cd "$(dirname "$0")/.." && pwd -P)
    exec docker run --rm --pull never --network none --read-only --cap-drop ALL \
        --security-opt no-new-privileges --cpus 1 --memory 4g --memory-swap 4g \
        --tmpfs /tmp:size=96m,mode=1777 \
        --mount "type=bind,src=$packages,dst=/packages,readonly" \
        --mount "type=bind,src=$replay/chain,dst=/chain,readonly" \
        --mount "type=bind,src=$replay/lib,dst=/nov,readonly" \
        --mount "type=bind,src=$evidence,dst=/evidence,readonly" \
        --entrypoint bash ym-lean:4.32.0 /evidence/YM-R105/check.sh --inside
fi
