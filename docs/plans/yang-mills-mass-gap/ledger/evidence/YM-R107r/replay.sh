#!/usr/bin/env bash
# Run from the review worktree. All build products and raw lines go to OUT.
set -euo pipefail
: "${OUT:?set OUT to a private output directory}"
: "${PYTHON:?set PYTHON to the interpreter with mpmath}"
: "${CPU_LOCK:?set CPU_LOCK to the shared replay lock}"
: "${BUILD_CPU:=0}"

root=$(git rev-parse --show-toplevel)
here="$root/docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R107r"
author="$here/../YM-R107"
export CARGO_TARGET_DIR="$OUT/target" CARGO_BUILD_JOBS=1 CARGO_PROFILE_RELEASE_CODEGEN_UNITS=1
export RAYON_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export BOX_EXE="$CARGO_TARGET_DIR/release/examples/twisted_tube"
export CASES="$OUT/cases"
mkdir -p "$CASES" "$OUT/check"
cp "$here"/{Cargo.toml,gaussian.rs,reduce.rs} "$OUT/check/"
(
    cd "$root/Rust/lattice-gauge"
    flock "$CPU_LOCK" nice -n 19 taskset -c "$BUILD_CPU" cargo build --release --offline -j 1 --example twisted_tube
)
flock "$CPU_LOCK" nice -n 19 taskset -c "$BUILD_CPU" cargo build --release --offline -j 1 --manifest-path "$OUT/check/Cargo.toml"
flock "$CPU_LOCK" nice -n 19 "$PYTHON" "$author/kappa_gauss.py" > "$OUT/kappa-float.txt"
flock "$CPU_LOCK" nice -n 19 "$PYTHON" "$author/kappa_gauss_interval.py" > "$OUT/kappa-iv.txt"
cmp "$OUT/kappa-iv.txt" "$author/kappa_gauss_interval.report.txt"
flock "$CPU_LOCK" nice -n 19 "$CARGO_TARGET_DIR/release/gaussian" > "$OUT/gaussian.txt"
flock "$CPU_LOCK" nice -n 19 "$CARGO_TARGET_DIR/release/reduce" "$author/ti_n2.lines.txt" > "$OUT/integral.txt"

# Two single-threaded jobs per lock acquisition. Each writes its own file.
# Pair by size, so an idle core need not wait for a longer chain.
sed -n '1p;4p' "$author/jobs_corr2.txt" > "$OUT/jobs.txt"
for extent in 4 2; do
    awk -v x="$extent,4,2,2" 'int((NR-1)/2)%8==0 && $2==x' "$author/jobs_ti_n2.txt" >> "$OUT/jobs.txt"
done
test "$(wc -l < "$OUT/jobs.txt")" -eq 24
run_case() {
    "$BOX_EXE" "$@" > "$CASES/$6.txt"
}
export -f run_case
while IFS= read -r first && IFS= read -r second; do
    printf '%s\n' "$first" "$second" | flock "$CPU_LOCK" nice -n 19 xargs -r -P 2 -L 1 bash -c 'run_case "$@"' run
done < "$OUT/jobs.txt"
for extent in 2 4; do
    awk -v x="$extent,4,2,2" '$1=="ti" && $2==x { print $6 }' "$OUT/jobs.txt" |
    while read -r seed; do cat "$CASES/$seed.txt"; done > "$OUT/ti-$extent.txt"
done
flock "$CPU_LOCK" nice -n 19 "$CARGO_TARGET_DIR/release/reduce" "$author/ti_n2.lines.txt" "$OUT/ti-2.txt" "$OUT/ti-4.txt" > "$OUT/energies.txt"
