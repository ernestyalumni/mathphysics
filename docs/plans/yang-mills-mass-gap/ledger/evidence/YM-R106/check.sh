#!/usr/bin/env bash
set -euo pipefail
if [[ ${1:-} == --inside ]]; then
    path=/tmp:/chain:/nov
    for pkg in /packages/*/.lake/build/lib/lean; do path="$path:$pkg"; done
    export LEAN_PATH="$path"
    lean --version
    (cd /basis && lean -j1 -DwarningAsError=true -o /tmp/WordDifferenceBand.olean WordDifferenceBand.lean)
    cd /evidence/YM-R106
    lean -j1 -DwarningAsError=true -o /tmp/PhaseSupport.olean PhaseSupport.lean | tee /tmp/PhaseSupport.log
    test -s /tmp/PhaseSupport.olean
    awk '/depends on axioms: \[/{s=$0;while (s !~ /\]$/) {if (getline <= 0) exit 1;s=s $0}; print s}' /tmp/PhaseSupport.log > /tmp/deps
    while read -r theorem; do
        [[ "$theorem" == *.* ]] || theorem="YM.EveryPhase.$theorem"
        line=$(grep -F "'$theorem' depends on axioms: " /tmp/deps)
        [[ $line =~ \[(propext|Classical\.choice|Quot\.sound)(,\ (propext|Classical\.choice|Quot\.sound))*\]$ ]]
    done < <(sed -n 's/^#print axioms //p' /evidence/YM-R106/PhaseSupport.lean)
else
    packages=$(cd "$1" && pwd -P)
    replay=$(cd "$2" && pwd -P)
    evidence=$(cd "$(dirname "$0")/.." && pwd -P)
    basis=$(mktemp -d)
    trap 'rm -f "$basis/WordDifferenceBand.lean"; rmdir "$basis"' EXIT
    git -C "$evidence" cat-file blob 37f165247166fe2b36258a7ddc8363b91c2dff1d > "$basis/WordDifferenceBand.lean"
    test "$(git hash-object "$basis/WordDifferenceBand.lean")" = 37f165247166fe2b36258a7ddc8363b91c2dff1d
    docker run --rm --pull never --network none --read-only --cap-drop ALL \
        --security-opt no-new-privileges --cpus 1 --memory 4g --memory-swap 4g \
        --tmpfs /tmp:size=96m,mode=1777 \
        --mount "type=bind,src=$basis,dst=/basis,readonly" \
        --mount "type=bind,src=$packages,dst=/packages,readonly" \
        --mount "type=bind,src=$replay/chain,dst=/chain,readonly" \
        --mount "type=bind,src=$replay/lib,dst=/nov,readonly" \
        --mount "type=bind,src=$evidence,dst=/evidence,readonly" \
        --entrypoint bash ym-lean:4.32.0 /evidence/YM-R106/check.sh --inside
fi
