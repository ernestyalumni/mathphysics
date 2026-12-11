# YM-R118r reproduction

Review object `b51af422`. The replay used `rustc 1.97.1 (8bab26f4f 2026-07-14)` on one logical CPU, sequentially at nice level 19. The Rust programs use the standard library and do not spawn workers. Binary64 evaluates finite partition polynomials with exact integer coefficients, except for the larger dual row contractions, which sum positive weights directly. There is no Monte Carlo sampling. The abstract spectral search uses the deterministic seed 118.

## Commands

Run from the repository root with `OUT` set to the designated private output directory. The submitted source files remain in the ledger. The branch, its worktree and its Git metadata are the only repository locations involved. On this machine logical CPU 0 was available. The CPU-only monitor invocation below omits the inaccessible GPU utility from the monitor's search path. The unmodified monitor then reports CPU, memory, pressure and disk normally.

```sh
set -eu
: "${OUT:?set OUT to the private output directory}"
CPU=0
PLAN=docs/plans/yang-mills-mass-gap
SRC="$PLAN/ledger/evidence/YM-R118"
AUDIT="$PLAN/ledger/evidence/YM-R118r"
MON=$(command -v ym-mon)
NICE=$(command -v nice)
mkdir -p "$OUT/cpu-tools"
for utility in bash getconf df pgrep date; do
    ln -sf "$(command -v "$utility")" "$OUT/cpu-tools/$utility"
done
sample_cpu() {
    PATH="$OUT/cpu-tools" "$NICE" -n 19 "$MON" -1
}
run_one() {
    nice -n 19 taskset -c "$CPU" "$@"
}

sha256sum "$SRC/WideTori.lean"
cat "$SRC/WideTori.check.txt"
sample_cpu > "$OUT/monitor-replay.txt"
for name in wide_constants transverse_z2; do
    run_one rustc -O -Ccodegen-units=1 "$SRC/$name.rs" -o "$OUT/$name"
    run_one "$OUT/$name" > "$OUT/$name.txt"
    cmp "$OUT/$name.txt" "$SRC/$name.txt"
done
for name in spectra surfaces clock4 widths; do
    sample_cpu > "$OUT/monitor-$name.txt"
    run_one rustc --edition=2021 -O -Ccodegen-units=1 "$AUDIT/$name.rs" -o "$OUT/$name"
    run_one "$OUT/$name" > "$OUT/$name.txt"
done
cat "$OUT/spectra.txt" "$OUT/surfaces.txt" "$OUT/clock4.txt" "$OUT/widths.txt" > "$OUT/checks.txt"
cmp "$OUT/checks.txt" "$AUDIT/checks.txt"
```

The monitor itself was also launched at nice level 19. Lean verification here was limited to source/statement inspection and digest comparison. No Lean invocation is needed for this receipt.

## Receipts and checks

| Object | Result |
|---|---|
| `WideTori.lean` | SHA-256 `abf129890e1fc022d49b3c1daa6e6f645ca7f1ef5749b2fb0b9cfbd08415d09c` matches the archived transcript. |
| `wide_constants.txt` | Byte-identical replay, SHA-256 `32085883d17395fe182ec9c2dfd0700fc3a95cf7702c17ad04c9b69ad4bf47b4`. The source program covers $k=0,\ldots,12$ and three choices of $\theta$. |
| `transverse_z2.txt` | Byte-identical replay, SHA-256 `eb264d90fdd68d5fb0ada645552f1d2bb1a26dd996ea93929b2ae935b4d4c0a8`. The final count is 1,281 checks and zero failures. |
| `spectra.rs` | Search bins in order are $Q\le1/9$, $1/9<Q\le0.16$, $0.16<Q<\log2$ and $Q\ge\log2$. Each program count is a comparison at one exponent. The search asserts the inequality with relative tolerance $10^{-12}$ in the first two bins. The final bisection evaluates the independently derived cutoff equation. |
| `surfaces.rs` | Six source cells match after rounding to the printed precision. One cell at $3\times3\times2$ is flagged in the review, with observed relative discrepancy between $8$ and $9$ parts in $10^6$. A strict archive comparison first exposed this discrepancy. Two separate integer algorithms give identical histograms there. Raw link sums check both normalized log partitions on a three-dimensional and a four-dimensional box to absolute tolerance $10^{-13}$. The $n=2$ dual row contraction also agrees at the initial box with the primal polynomial to $10^{-12}$ (relative for $\rho$, absolute for the reduced log partition). |
| `clock4.rs` | The dual clock sum includes all periods. The physical order-two twist pairs the even and odd sectors. A separate enumeration of 4,096 link assignments checks $\delta$ to absolute tolerance $10^{-12}$ at three couplings. |
| `widths.rs` | Checks width indices, parents, explicit cost majorants and full rectangle coverage at worst $\theta=1/2$ for $k=0,\ldots,32$. The all-scale argument is in the review. |
| `checks.txt` | Concatenated stdout of the four reviewer programs in the order shown. Rows marked outside a hypothesis are controls and do not count as theorem tests. |
