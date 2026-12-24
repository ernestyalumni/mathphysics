#!/bin/sh
# scan.sh SOURCE_REPO REV OUT
# Text search of the November source at the revision REV for constructs that could add axioms or weaken the check of the
# kernel, sorted by the modules that the final chain of YM-R110x imports.  The source is read as data (git grep); nothing
# of it is run.  OUT must be an empty directory outside SOURCE_REPO.
set -e
R=$1; V=$2; O=$3
T=$(cd "$(dirname "$0")" && pwd)
cd "$R"
git ls-tree -r --name-only "$V" -- lean | grep '\.lean$' > "$O/files.txt"
git grep -n '^import ' "$V" -- lean > "$O/imports.txt" || true
git grep -n -w -E 'sorry|native_decide|bv_decide|implemented_by|extern|unsafe|partial|ofReduceBool|trustCompiler|reduceBool|lcProof|skipKernelTC|addDecl|unsafeCast|ofReduceNat|csimp' "$V" -- lean > "$O/hits-words.txt" || true
git grep -n -E '^[[:space:]]*(@\[[^]]*\][[:space:]]*)?((private|protected|noncomputable|unsafe|nonrec)[[:space:]]+)*(axiom|opaque)[[:space:]]' "$V" -- lean > "$O/hits-decl.txt" || true
git grep -n -E '^[[:space:]]*set_option[[:space:]]' "$V" -- lean > "$O/hits-setopt.txt" || true
git grep -n -E '^[[:space:]]*((local|scoped)[[:space:]]+)?(macro|elab|syntax|macro_rules|elab_rules|declare_syntax_cat|initialize|run_cmd|run_meta|#eval)[[:space:]]' "$V" -- lean > "$O/hits-meta.txt" || true
git grep -n -E 'decide[[:space:]]*\+native|decide!|by_native|Lean\.Meta|Lean\.Elab|open Lean' "$V" -- lean > "$O/hits-meta2.txt" || true
git grep -n -E "(^|[^A-Za-z0-9_'.])(partial|unsafe)[[:space:]]+(def|instance|theorem|abbrev|inductive|structure)|(^|[^A-Za-z0-9_'.])(admit|sorryAx|stop)([^A-Za-z0-9_']|$)|#exit|debug\.|@\[extern|decreasing_by" "$V" -- lean > "$O/hits-more.txt" || true
# the first field of every line is the revision; the tools expect it
python3 -I "$T/closure.py" "$O"
python3 -I "$T/classify.py" "$O"
