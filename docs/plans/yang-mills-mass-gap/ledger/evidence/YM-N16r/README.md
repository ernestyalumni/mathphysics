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

Point estimates use all sweeps. Replicate (j) deletes contiguous block (j) from every chain and recomputes each observable, the larger-volume susceptibility maximum, every rising zero, and the selected root. The replicate rows give the pair, deletion index (one-based), peak coupling, lower bracket endpoint and selected root. The standard error is the square root of (19/20) times the sum of squared deviations from the replicate mean.
