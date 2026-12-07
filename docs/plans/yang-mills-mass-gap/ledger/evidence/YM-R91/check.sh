#!/usr/bin/env bash
set -euo pipefail
if [[ ${1:-} == --inside ]]; then
    path=/tmp
    for pkg in /packages/*/.lake/build/lib/lean; do path="$path:$pkg"; done
    export LEAN_PATH="$path"
    lean --version
    lean -j1 -DwarningAsError=true -o /tmp/FourTime.olean /source/FourTime.lean | tee /tmp/axioms.txt
    test -s /tmp/FourTime.olean
    count=0
    while read -r name; do
        line=$(grep -F "'YMFourTime.$name' depends on axioms: " /tmp/axioms.txt)
        [[ $line =~ \[(propext|Classical\.choice|Quot\.sound)(,\ (propext|Classical\.choice|Quot\.sound))*\]$ ]]
        count=$((count+1))
    done < <(sed -n 's/^#print axioms //p' /source/FourTime.lean)
    test "$count" -eq 10
else
    packages=$(cd "$1" && pwd -P)
    src=$(cd "$(dirname "$0")" && pwd -P)
    exec docker run --rm --pull never --network none --read-only --cap-drop ALL \
        --security-opt no-new-privileges --cpus 1 --memory 4g --memory-swap 4g \
        --tmpfs /tmp:size=96m,mode=1777 \
        --mount "type=bind,src=$packages,dst=/packages,readonly" \
        --mount "type=bind,src=$src,dst=/source,readonly" \
        --workdir /source --entrypoint bash ym-lean:4.32.0 /source/check.sh --inside
fi
