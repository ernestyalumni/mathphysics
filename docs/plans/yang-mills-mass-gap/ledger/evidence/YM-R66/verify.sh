#!/usr/bin/env bash
# Regenerate the four YM-R66 tables with the Rust checker and compare them with the stored ones.
#   ./verify.sh            Rust checker only (about two minutes)
#   ./verify.sh --python   also replay the standard-library Python validator (about three more minutes)
set -euo pipefail
here="$(CDPATH= cd -P "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
crate="$here/../../../../../../Rust/exact-transfer"
(cd "$crate" && cargo test --release --offline --quiet && cargo build --release --offline --quiet --example ym_r66)
checker="$(cd "$crate" && cargo metadata --offline --format-version 1 --no-deps | sed 's/.*"target_directory":"\([^"]*\)".*/\1/')/release/examples/ym_r66"
status=0
check() {  # check TABLE COMMAND...
  local table="$1"; shift
  if "$@" | diff -q - "$here/$table" > /dev/null; then echo "identical: $table  ($*)"; else echo "DIFFERENT: $table  ($*)"; status=1; fi
}
check stage1.tsv "$checker" stage1
check stage2.tsv "$checker" stage2
check stage3.tsv "$checker" stage3
check stage3_supplement.tsv "$checker" supplement
if [ "${1:-}" = --python ]; then
  cd "$here/python"
  check stage1.tsv python3 -B stage1_reference.py
  check stage2.tsv python3 -B stage2_ladder.py
  check stage3.tsv python3 -B stage3_budget.py
  check stage3_supplement.tsv python3 -B stage3_supplement.py
fi
exit "$status"
