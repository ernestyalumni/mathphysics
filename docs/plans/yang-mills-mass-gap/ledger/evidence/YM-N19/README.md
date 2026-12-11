# YM-N19 observation and reduction

Each `STAGE-nN-bB-cJJ.zst` decompresses to an `N18v1` header and little-endian records. The stage names are `train` (single-slice centering and median), `lambda` (independent interacting exponential-parameter fit), `pilot`, `control` (Haar), and `prod`. The full field layout and block order are in `../YM-N18/README.md`. The exact fresh N19 seeds, warm-up, stride and counts are in `design.md`. Only N19 files belong in the raw directory. The three geometry audits and three fixed analytical tests appear in `audit.txt`.

A blind analyst should work from the registration and raw layout before viewing the submitted reducer or its reports. Independent reduction must preserve the asymmetry between the fixed-time cut and the time-average of an observable from one chain pair. In particular, averaging the ranks of matched events and then applying an exponential would change the bound.

The registered Rust program uses only the standard library and an external `zstd` decompressor. Set `OUT` to a scratch directory, `RAW` to the sealed compressed data, and `N` to 4, 6 or 8. The following commands run from this evidence directory. For `B`, use the matching pilot's eligible block length. The classification accepts a complete qualifying Haar report and held-out interacting observations.

```sh
rustc --edition=2021 -C opt-level=2 -C overflow-checks=yes reduce.rs -o "$OUT/reduce"
rustc --edition=2021 --test reduce.rs -o "$OUT/fixtures"
"$OUT/fixtures" --test-threads=1
for FLAG in 0 1
do
    "$OUT/reduce" freeze "$RAW" "$N" "$FLAG" > "$OUT/score-$N-$FLAG.txt"
done
"$OUT/reduce" lambda "$RAW" "$N" 1 "$OUT/score-$N-1.txt" > "$OUT/lambda-$N.txt"
"$OUT/reduce" pilot "$RAW" "$N" 1 "$OUT/score-$N-1.txt" "$OUT/lambda-$N.txt" > "$OUT/pilot-$N.txt"
"$OUT/reduce" control "$RAW" "$N" 0 "$OUT/score-$N-0.txt" "$OUT/lambda-$N.txt" > "$OUT/haar-$N.txt"
"$OUT/reduce" prod "$RAW" "$N" 1 "$OUT/score-$N-1.txt" "$OUT/lambda-$N.txt" "$B" "$OUT/haar-$N.txt"
```

The acquisition example is `Rust/lattice-gauge/examples/boundary_information.rs`. Its `audit-n19` command checks all three native sizes. From the crate directory it can be built with `cargo build --release --offline --features cuda --example boundary_information`. The arguments to its data command are `run n beta seed hot|cold warm draws stride single|full`. Published stage manifests hash the complete compressed streams, with training anchored before selection and pilot anchored before production. GPU implementations and compression versions can affect regeneration at the byte level. The preserved streams support direct arithmetic replay.
