# YM-R119r finite-group comparison

`link_sums.rs` computes the three-dimensional $\mathbb Z_2$ Wilson model on a periodic $2\times2$ spatial slice in link coordinates. It enumerates temporal links at each slab, contracts 32 spatial gauge orbits by matrix multiplication, and obtains the ground vector by power iteration. It reads the archived table only to check the results. The model and the published observable definitions are shared with YM-R119. The matrix construction, basis and method of evaluating traces are independent.

## Reproduction

Use Bash from the repository root with `OUT` set to an existing private output directory on the data drive. The recorded run used one allowed logical CPU, numbered 0, Rust 1.97.1, and the Rust toolchain's LLD linker. Both binaries, compiler temporaries and full stdout go under `OUT`.

```sh
set -e
: "${OUT:?set OUT to the private output directory}"
export TMPDIR="$OUT"
p=docs/plans/yang-mills-mass-gap/ledger/evidence

nice -n 19 taskset -c 0 rustc -O -C codegen-units=1 -C link-arg=-Wl,--threads=1 \
  "$p/YM-R119/volume_compare_z2.rs" -o "$OUT/author-replay"
nice -n 19 taskset -c 0 "$OUT/author-replay" > "$OUT/author-replay.txt"
cmp "$p/YM-R119/volume_compare_z2.txt" "$OUT/author-replay.txt"

nice -n 19 taskset -c 0 rustc --edition=2021 -O -C codegen-units=1 -C link-arg=-Wl,--threads=1 \
  "$p/YM-R119r/link_sums.rs" -o "$OUT/link_sums"
nice -n 19 taskset -c 0 "$OUT/link_sums" \
  "$p/YM-R119/volume_compare_z2.txt" > "$OUT/link_sums.txt"
sha256sum "$OUT/author-replay.txt" "$OUT/link_sums.txt"
```

## Receipt

| Output | SHA-256 | Result |
|---|---|---|
| `author-replay.txt` | `1a3bcf01a04108f02432c92fc241636583a3239601b065009a4ba29562cd20e4` | Byte-identical to the archived output, 636 checks and zero failures. |
| `link_sums.txt` | `929b0bb04cb0d6c17a39fb1f5fcb0169c77eccd17b937eeda8b5dfac250ab75a` | 90 inequalities passed, including 18 comparisons against exact finite-sum suprema. Five reference rows matched in all eight numeric fields. |

All six costs lie in $(0,1/5]$. The extra case $\beta=0.3918$, $h=2$ gives $p=0.1997509902$. The full-slab supremum for the change under doubling is $0.04247579580$, against $5p=0.9987549509$. The main review reports the three errors and the individual plaquette, plaquette-pair and temporal-strip results.

The calculations exhaust finite configuration sums in binary64 arithmetic. The Perron residual tolerance is $3\cdot10^{-15}\lambda_0$. The 90 inequality comparisons use the displayed bounds directly. For archived numbers the tolerance is 0.5001 of a unit in the last printed digit plus $2\cdot10^{-13}$ absolute. The five comparison rows have resolved nonzero entries. These numerical checks concern this finite group and volume.
