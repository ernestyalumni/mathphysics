# YM-N16r independent reduction

The scalar Rust program reads the measurements directly. It uses the YM-N16 design at `ebff7e79` and checks the header against the generator at `963fa16d`. The blind record consists of `reduce.rs` and `registered.txt`. The latter contains the 75 rows of point estimates and standard errors, the full-sample candidate roots, the 20 deletion roots for each size pair, and the four Boolean tests.

Run from the repository root on Linux with Rust 1.97.1. Set `RAW` to the directory of chain files and `OUT` to an existing private output directory. Core 0 was used for this reduction.

```sh
set -eu
ev=docs/plans/yang-mills-mass-gap/ledger/evidence/YM-N16r
TMPDIR="$OUT" nice -n 19 taskset -c 0 rustc --edition=2021 -O -C codegen-units=1 "$ev/reduce.rs" -o "$OUT/reduce"
nice -n 19 taskset -c 0 "$OUT/reduce" "$RAW" > "$OUT/registered.txt"
cmp "$OUT/registered.txt" "$ev/registered.txt"
(export LC_ALL=C; cd "$RAW" && nice -n 19 sha256sum L??_b????.txt) > "$OUT/raw.sha256"
nice -n 19 sha256sum "$OUT/raw.sha256" "$OUT/registered.txt"
```

The SHA-256 of the ordered manifest (with basenames and final newline) is `f64e7767a5e88c6d8721bc4954b0c7ea2cb911a7fdb825fe57921eb20fc818be`. The SHA-256 of the blind output is `281e550ed48081aadc0130eab91efce1b455724e283fe15081ad06d4755e1dac`.

Point estimates use all sweeps. Replicate $j$ deletes contiguous block $j$ from every chain and recomputes each observable, the larger-volume susceptibility maximum, every rising zero, and the selected root. The replicate rows give the pair, deletion index (one-based), peak coupling, lower bracket endpoint and selected root. The standard error is the square root of the sum of squared deviations from the replicate mean multiplied by $19/20$ under the radical.

## Post-commit comparison and exploratory diagnostics

The blind commit is `d3d6ad01`. Set `PI` to the PI's text reduction. These commands use Python 3.10.12 and its standard library. Run them after reproducing the blind output above.

```sh
nice -n 19 sha256sum "$PI"
nice -n 19 taskset -c 0 python3 -B "$ev/compare.py" "$ev/registered.txt" "$PI" > "$OUT/comparison.txt"
cmp "$OUT/comparison.txt" "$ev/comparison.txt"
nice -n 19 taskset -c 0 python3 -B "$ev/explore.py" "$RAW" "$ev/registered.txt" > "$OUT/exploratory.txt"
cmp "$OUT/exploratory.txt" "$ev/exploratory.txt"
```

The PI input has SHA-256 `049321c93ae56084a1b045693043bed491fdcf677afc2559920ceac5067381d5`. The comparison uses half a unit in the last printed decimal place, including equality at a rounding tie. The PI rounded each candidate to four places before printing it, including candidates whose trailing zeros were suppressed. Counts and maximum absolute differences appear in `comparison.txt`.

In `exploratory.txt`, autocorrelation times use sweeps as the unit. Each fit row gives the sizes, first and last coupling, grid-point count, fitted root and delete-block error. The blocking rows give the error and the range of the deletion estimates. The drift rows list every absolute standardized half-chain difference above three, or the largest when none crosses three. Each row ends with the number of exceedances for that observable across 75 chains. Full definitions and interpretation appear in the packet note.
