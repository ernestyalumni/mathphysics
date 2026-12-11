# Raw format and independent reduction

All scalar observables needed to redo the registration are preserved, independently for each chain. A `.zst` file decompresses to an ASCII header ending in a single line feed, then fixed-size binary records, all numbers little-endian. The per-stage public SHA-256 manifests name the **compressed** streams. Full gauge configurations are unnecessary for replaying the statistics. Raw acquisition and the gauge, orientation and center checks are inspectable in `Rust/lattice-gauge/examples/boundary_information.rs`.

Header fields in order are `N18v1 n=… beta=… seed=… start=… warm=… draws=… stride=… mode=…`. The seed and count formulas are in `design.md`. Each record contains the following.

1. `u32` cumulative number of update units, equal to `warm + (draw_index + 1) * stride`.
2. `f64` absolute spatially averaged temporal winding line (the diagnostic). Single-slice training writes the sentinel $-1$.
3. For each recorded time in increasing order: one byte with bit $d$ set when the raw spatial winding trace in direction $d$ is nonnegative, then $n^3$ binary32 block-feature values. Feature index is $(x/2)_{\mathrm{floor}}+n[(y/2)_{\mathrm{floor}}+n(z/2)_{\mathrm{floor}}]$. Training records only time zero. Full streams record all $n$ times.

A full draw has $12+n(1+4n^3)$ bytes, a training draw $12+(1+4n^3)$. Chain files are named `STAGE-nN-bFLAG-cJJ.zst`. Flag 1 is $\beta=2.30$, flag 0 is Haar. Filenames use `train`, `pilot`, `control` and `prod`.

For an independent analysis, rederive the score and half-period matching from `design.md` before inspecting `reduce.rs` or the numerical result. Recompute the frozen parameters to binary64 accuracy, verify every hash and record count, then compute one $D$ per paired draw after averaging over origins. In the product control a quadruple supplies $(X_a,Y_b)$ and $(X_c,Y_d)$, all four chain indices distinct. For the Haar control the formal diagnostic and observed null use full streams, independently of the single-slice Haar training.

The submitted implementation is a Rust standard-library executable. Its only external binary dependency during reduction is the `zstd` decompressor. From the evidence directory, set `RAW` to the directory containing the validated compressed streams, `OUT` to a scratch directory, and run the following commands for a chosen `N`. The pilot report determines `B`.

```sh
rustc --edition=2021 -C opt-level=2 -C overflow-checks=yes reduce.rs -o "$OUT/reduce"
"$OUT/reduce" freeze "$RAW" "$N" 0 > "$OUT/score-$N-0.txt"
"$OUT/reduce" freeze "$RAW" "$N" 1 > "$OUT/score-$N-1.txt"
"$OUT/reduce" pilot "$RAW" "$N" 1 "$OUT/score-$N-1.txt" > "$OUT/pilot-$N.txt"
"$OUT/reduce" control "$RAW" "$N" 0 "$OUT/score-$N-0.txt" > "$OUT/haar-$N.txt"
"$OUT/reduce" prod "$RAW" "$N" 1 "$OUT/score-$N-1.txt" "$B" "$OUT/haar-$N.txt"
```
