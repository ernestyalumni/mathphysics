#!/usr/bin/env bash
# closure.sh ROOT OUTDIR MODULE...
# Import closure of the given modules among the Lean files under ROOT, in compilation order.
# The header of every file is parsed: comments are removed, the keywords module, prelude, public,
# private, meta, import and all are accepted, and parsing stops at the first other token. Indented
# imports and several imports on one line are therefore found. An import counts when a file for it
# exists under ROOT. Writes to OUTDIR: all-edges.txt (dependency, module; whole tree), mods.txt,
# edges.txt, order.txt and levels.txt (level, module). Supported header syntax: unquoted module names,
# line feeds only; anything else stops the script with an error. Sorting uses the C locale.
set -euo pipefail
export LC_ALL=C
root=$(cd "$1" && pwd); mkdir -p "$2"; out=$(cd "$2" && pwd); shift 2
( cd "$root" && find . -name '*.lean' -not -path './.lake/*' | sed 's|^\./||' | sort ) > "$out/files.txt"
( cd "$root" && gawk '
  FNR == 1 { incom = 0; expect = 0; m = FILENAME; sub(/\.lean$/, "", m); gsub(/\//, ".", m) }
  {
    line = $0; text = ""
    while (length(line) > 0) {
      if (incom > 0) {
        i = index(line, "-/"); j = index(line, "/-")
        if (j > 0 && (i == 0 || j < i)) { incom++; line = substr(line, j + 2); continue }
        if (i > 0) { incom--; line = substr(line, i + 2); continue }
        line = ""
      } else {
        j = index(line, "/-"); k = index(line, "--")
        if (k > 0 && (j == 0 || k < j)) { text = text substr(line, 1, k - 1); line = ""; continue }
        if (j > 0) { text = text substr(line, 1, j - 1) " "; incom = 1; line = substr(line, j + 2); continue }
        text = text line; line = ""
      }
    }
    n = split(text, t, /[ \t]+/)
    for (i = 1; i <= n; i++) {
      w = t[i]
      if (w == "") continue
      if (w == "module" || w == "prelude" || w == "public" || w == "private" || w == "meta" || w == "all") continue
      if (w == "import") { expect = 1; continue }
      if (expect) { print w, m; expect = 0; continue }
      nextfile
    }
  }' $(cat "$out/files.txt") ) > "$out/all-imports.txt"
sed 's|\.lean$||; s|/|.|g' "$out/files.txt" > "$out/all-mods.txt"
[ -s "$out/files.txt" ] || { echo "no Lean files under $root" >&2; exit 1; }
if grep -n -v -E '^[A-Za-z0-9_.]+ [A-Za-z0-9_.]+$' "$out/all-imports.txt" >&2; then echo "unsupported import syntax (quoted names or carriage returns); lines shown above" >&2; exit 1; fi
gawk 'FILENAME == ARGV[1] { have[$1] = 1; next } ($1 in have) { print }' "$out/all-mods.txt" "$out/all-imports.txt" > "$out/all-edges.txt"
printf '%s\n' "$@" > "$out/roots.txt"
gawk 'FILENAME == ARGV[1] { deps[$2] = deps[$2] " " $1; next }
      { queue[++qn] = $1 }
      END { for (h = 1; h <= qn; h++) { m = queue[h]; if (m in seen) continue; seen[m] = 1
              n = split(deps[m], d, " "); for (i = 1; i <= n; i++) if (!(d[i] in seen)) queue[++qn] = d[i] }
            for (m in seen) print m }' "$out/all-edges.txt" "$out/roots.txt" | sort > "$out/mods.txt"
gawk 'FILENAME == ARGV[1] { in_set[$1] = 1; next } ($2 in in_set) { print }' "$out/mods.txt" "$out/all-edges.txt" > "$out/edges.txt"
{ cat "$out/edges.txt"; gawk '{ print $1, $1 }' "$out/mods.txt"; } | tsort > "$out/order.txt"
gawk 'FILENAME == ARGV[1] { deps[$2] = deps[$2] " " $1; next }
      { n = split(deps[$1], d, " "); l = 0; for (i = 1; i <= n; i++) if (lev[d[i]] > l) l = lev[d[i]]; lev[$1] = l + 1; print lev[$1], $1 }' \
    "$out/edges.txt" "$out/order.txt" | sort -n > "$out/levels.txt"
echo "files: $(wc -l < "$out/files.txt"); modules in closure: $(wc -l < "$out/mods.txt"); levels: $(tail -1 "$out/levels.txt" | gawk '{ print $1 }')"
