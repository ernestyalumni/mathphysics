#!/usr/bin/env bash
# mkorder2.sh ROOT OUTDIR MODULE...
# Transitive closure of imports that resolve to a file under ROOT (any prefix, not only YM.).
# Writes OUTDIR/mods.txt, OUTDIR/edges.txt (dep module), OUTDIR/levels.txt (level module).
set -eu
root=$1; out=$2; shift 2
declare -A seen
queue=("$@")
: > "$out/edges.txt"
while [ ${#queue[@]} -gt 0 ]; do
  m=${queue[0]}; queue=("${queue[@]:1}")
  [ -n "${seen[$m]:-}" ] && continue
  seen[$m]=1
  f="$root/${m//.//}.lean"
  while read -r dep; do
    [ -f "$root/${dep//.//}.lean" ] || continue
    echo "$dep $m" >> "$out/edges.txt"
    [ -z "${seen[$dep]:-}" ] && queue+=("$dep")
  done < <(grep -oE '^(public )?import +(all +)?[A-Za-z0-9_.]+' "$f" | awk '{print $NF}')
done
printf '%s\n' "${!seen[@]}" | sort > "$out/mods.txt"
{ cat "$out/edges.txt"; awk '{print $1, $1}' "$out/mods.txt"; } | tsort > "$out/order.txt"
awk 'NR==FNR { deps[$2] = deps[$2] " " $1; next }
     { n = split(deps[$1], d, " "); l = 0; for (i = 1; i <= n; i++) if (lev[d[i]] > l) l = lev[d[i]]; lev[$1] = l + 1; print lev[$1], $1 }' \
    "$out/edges.txt" "$out/order.txt" | sort -n > "$out/levels.txt"
echo "modules: $(wc -l < "$out/mods.txt"); levels: $(tail -1 "$out/levels.txt" | awk '{print $1}')"
