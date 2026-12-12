#!/usr/bin/env bash
# Require every registered stream exactly once. Never follow a supplied filename
# before checking its syntax and equality to the design's complete name set.
set -euo pipefail
export LC_ALL=C
[[ $# == 2 ]] || { echo "usage: bash check-streams.sh MANIFEST RAW_DIR" >&2; exit 2; }
seal=$(realpath -e -- "$1")
cd -- "$2"
awk 'length($1)!=64 || $1 !~ /^[0-9a-f]+$/ || $0 != $1 "  " $2 {exit 1}
     END {if (NR!=280) exit 1}' "$seal"
expected_names() {
    for ((j=0;j<8;j++)); do printf 's3-n6-c1-j%02d.zst\n' "$j"; done
    for ((j=0;j<16;j++)); do printf 's4-n6-c0-j%02d.zst\n' "$j"; done
    for ((j=0;j<256;j++)); do printf 's5-n6-c1-j%02d.zst\n' "$j"; done
}
diff -u <(expected_names | sort) <(awk '{print $2}' "$seal" | sort)
while read -r hash name; do
    [[ -f $name && ! -L $name ]] || exit 1
done < "$seal"
sha256sum --strict --quiet --check "$seal"
printf 'Verified 280 compressed streams, including the 24 controls.\n'
