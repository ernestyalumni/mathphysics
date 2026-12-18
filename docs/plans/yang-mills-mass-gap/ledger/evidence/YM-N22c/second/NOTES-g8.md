# Notes for the independent YM-N22c G8 reducer

`reduce_independent_g8.rs` is the frozen G6 reducer (`reduce_independent_g6.rs`) with the changes below. `registration-G8.md` governs, then `registration-G6.md`, then `YM-N22-longer-seed-design.md` and the N20 documents. Statistical choices are those in `NOTES-g6.md`. They were not retuned for the finer mesh.

No sealed stream was read. Synthetic streams (exact headers, little-endian records, `zstd -1`) were used to check the parser and the statistics, then removed.

## Record size

`N20-format.md` gives one little-endian record as:

- one u32 update counter (4 bytes);
- three f64 diagnostics (24 bytes);
- two slices, time 0 then time n/2. Each slice is three f64 winding sums (24 bytes) and n³ f32 blocks (4 n³ bytes).

The same note states the closed form `76 + 8 n³`. The 76 is `4 + 3·8 + 2·3·8`. The `8 n³` is two slices of f32 blocks.

For n = 8, n³ = 512. The block index in that note, `x/2 + n (y/2 + n (z/2))` with integer division, runs over a spatial side of 2n = 16, so each coordinate half-index is 0…7 and the last index is 511. That is 512 blocks per slice.

Bytes: `4 + 24 + 2 (24 + 4·512) = 28 + 2·2072 = 4172`. The closed form gives the same number: `76 + 8·512 = 76 + 4096 = 4172`. This matches the registration's "512 blocks per slice and 4172 bytes per record." A synthetic body one byte short of `512 · 4172` was rejected with that record size.

The reducer reads the 512 blocks in stored order. It does not recompute the block index.

## Changes from G6

1. **Side and record.** `N = 8`, `N³ = 512`, record length `4172` (was 6, 216, 1804). The field order inside the record is unchanged.
2. **Coupling string.** Interacting headers must be exactly `beta=2.4108`. Haar headers must be exactly `beta=0`. `beta=2.4734` and `beta=2.3898` are rejected. Headers are compared as text, not as parsed floats, so `2.41080` or `0.0` would also be rejected.
3. **Seeds and names.** `seed = 6250000000 + 10^5 c + 1000 s + j`. Files are `s{s}-n8-c{c}-j{jjj}.zst` with `j` zero-padded to three digits. The header field is `n=8`.
4. **Text files the reducer reads.** A marginal file is four non-empty lines: `N22 marginal n=8 c=<c>`, then `m`, `u`, `vs`. A fit file is three non-empty lines: `N22 fit n=8`, then `joint <form> <a> <b> <w>`, then `winding <form> <a> <b> <w>`.
5. **Score form on input.** The G6 reader accepted only the names `sign` and `clipped`. The G8 reader also accepts a numeric token: an f64 parse equal to 0 is sign, equal to 1 is clipped. So `0`, `0.0`, `1`, and `1.0` work. A fraction such as `1/1` is not a form. Coefficients still accept fractions (`3/2`, `1/8`) and must lie on the same dyadic grid. The fit mode still **prints** the names `sign` and `clipped`, as G6 did.

Nothing else in the reducer changed: stage table, chain counts, warm-up, draws, stride, hot/cold rule, marginal definitions, score, grid order and tie rule, window, `B`, standard errors, hot-cold floors, null gates, precision gate, and the five labels.

## Stages (numbers unchanged, n and β substituted)

| Stage | s | c | Chains | Warm-up | Draws | Stride | beta string |
|---|---:|---:|---:|---:|---:|---:|---|
| 1a interacting marginals | 1 | 1 | 8 | 4096 | 512 | 8 | 2.4108 |
| 1b Haar marginals | 1 | 0 | 8 | 2 | 256 | 1 | 0 |
| 2 score training | 2 | 1 | 8 | 4096 | 512 | 8 | 2.4108 |
| 3 autocorrelation pilot | 3 | 1 | 8 | 4096 | 1024 | 8 | 2.4108 |
| 4 Haar null | 4 | 0 | 16 | 2 | 256 | 1 | 0 |
| 5 production | 5 | 1 | 384 | max(4096, 32B) | max(1024, 16B) | 8 | 2.4108 |

Chain `j` is hot when `floor(j/2)` is even, cold otherwise. `c` other than 0 or 1 is an error. The modes are `marginal RAW c`, `fit RAW MARGINAL_C1`, `pilot RAW MARGINAL_C1 FIT`, and `full RAW B MARGINAL_C1 MARGINAL_C0 FIT`.

## Inherited rules (see NOTES-g6.md)

The G6 notes' items 2–13 still hold, with n = 8 and β = 2.4108 in place of n = 6 and β = 2.3235. In particular:

- Record `i` (zero-based) must carry update counter `warm + (i + 1) · stride`.
- `m` is the mean block on chains 0–3, both slices, all draws. `v_s` is the midpoint median of the absolute winding sums on those chains. `u` is the midpoint median of the cross-chain block covariances on pairs (4, 5) and (6, 7), both crossed orders, centered at that `m`. A block promoted from binary32 must satisfy `|block| ≤ 1.000001`.
- `sign(0) = 0`, including negative zero. `H` is 1 only when the block covariance is strictly greater than `u`. The same `(form, a, b)` is used everywhere; Haar nulls substitute the Haar marginals.
- Grid order is sign then clipped, `a` ascending, `b` ascending. The winding arm fixes `b = 0`. The first entry within `1e-12` above the minimum wins. `a = b = 0` is trivial.
- `Γ_k = γ_{2k−1} + γ_{2k}` for `k = 1…64` (lags through (127, 128)). The closing pair is not summed. `τ = 1/2 + Σ ρ_t` on the lags that remain, with the common-divisor autocovariance. `B` is the least power of two at least `max(4, 8 max τ)`, and the pilot cap is `B ≤ 64`.
- Decision SE is the largest of the pair-mean SE (denominator `n − 1`) and the pooled batch SEs at `B` and `2B`. Haar nulls use batch lengths 8 and 16. Hot-cold uses plain pair-level SEs and the registered floors. Equality passes.
- Labels are exactly `EXCLUDES`, `WITNESS_ABOVE`, `INCONCLUSIVE_INTERVAL`, `INCONCLUSIVE_GATES`, and `TRIVIAL`. A trivial joint fit wins over a failed gate. The interval is the production joint mean ± 3.8 SE, compared with the f64 values `exp(−1/45)` and `exp(−1/80)`. Strict inequalities only.

Marginal mode prints three lines, `m`, `u`, `vs`, with `{:.16e}`. It does not print the `N22 marginal` header that the reader requires of a producer file. Fit mode prints the two score lines and not the `N22 fit` header. Pilot prints `B = <power of two>` and then `ELIGIBLE` or `NOT ELIGIBLE`. Full prints one line per gate, then `joint`, `winding`, and `paired`, then `classification: primary 1/45: <LABEL>; descriptive 1/80: <LABEL>`. Input violations abort with `error:` and a nonzero status. They are not turned into `INCONCLUSIVE_GATES`.

## Ambiguities

Inherited from G6, and still able to move a comparison:

- The update-counter formula is not written down. A producer that stamps `warm + i · stride` disagrees on every stream. This reducer requires `warm + (i + 1) · stride`.
- `τ` could include the closing pair, use `1/(n − t)`, pair lags as `(0, 1), (2, 3), …`, or drop Sokal's `1/2`. Any of those moves `B` when `8τ` sits near a power of two. If every nonconstant series is censored, this reducer still prints floor `B = 4` and `NOT ELIGIBLE`.
- Bessel's correction versus dividing by `n` moves SEs by about `1/(2n)`, which is far above `1e-12`. Hot-cold is pair-level because the registration says pair-level.
- Trivial-fit priority over a failed gate is a reading of two unconditional labels. The other order would report `INCONCLUSIVE_GATES` whenever a trivial instrument fails a null or `H`.
- `v_s ≤ 0` aborts the fit and aborts `full`. There is no special clipped `z` for a zero scale.
- Pilot and full parse the affinity `w` in the fit file and then ignore it. Agreement of the recomputed affinity with the producer, to relative `1e-12`, is the external comparison of fit-mode output, not a check inside pilot or full.

G8-specific:

- `format-extension.md` is the G6 coupling table. For n = 8 it lists only 0 and 2.4734. `N20-format.md` lists rendered couplings 0, 2.3898, and 2.4734. `registration-G8.md` admits `{0, 2.4734, 2.4108}` and this cell uses the header string `beta=2.4108`. The registration wins. 2.4734 is not accepted here.
- Fit-mode output spells the form as a name. A byte comparison with a producer file that writes `0` or `1` will differ even when the grid point and the affinity agree. The reader accepts both spellings, and also any token that parses as an f64 equal to 0 or 1 (`0.0`, `1.0`). It does not accept a fraction in the form position. The registration's agreement test, inherited from G6, is the marginal values to relative `1e-12` and the same grid choice.

## Synthetic checks that passed

Parser rejects: update counter `warm + i · stride` (draw 0 stamped 4096, expected 4104), block `1.25`, a NaN diagnostic, a body one byte short of `512 · 4172`, `beta=2.4734`, `beta=2.3898`, `n=6`, a wrong seed, and a hot label on chain `j = 2`. Blocks of exactly `-1` are accepted (`m = −1`, `u = 0`, `v_s = 1`).

Marginals with closed forms: `(m, u, v_s) = (0, −1/8, 1.5)`, `(1/4, −1/16, 1.5)` where `v_s` is the midpoint of absolute windings 1 and 2, and the same `(0, −1/8, 1.5)` on the Haar stage (`beta=0`, 256 draws, stride 1).

Fit: the all-tie point `sign 0 0` at affinity 1; `sign(0) = 0` selecting `sign a=3 b=0` at `exp(−3/2)`; the strong point `sign a=3 b=1` at `exp(−7)` with winding `sign a=3 b=0` at `exp(−6)`; a covariance sitting on `u` staying inactive, affinity `exp(−6.5)` rather than `exp(−7)`; a case in which clipped `a=3 b=0` beats every sign point. Names, `0`/`0.0`, `1`/`1.0`, and coefficient fractions `3/2` and `1/8` are accepted. Form `2`, form `1/1`, off-grid `a`, winding `b ≠ 0`, and an `n=6` fit or marginal header are rejected.

Pilot: a period-2 series gives `B = 4` and `ELIGIBLE`, and the name form and the numeric form print the same text. A constant nontrivial joint series gives `NOT ELIGIBLE`. A diagnostic ramp that stays positively autocorrelated out to lag 128 gives `NOT ELIGIBLE` with `B = 4`.

Full mode, 16 Haar chains and 384 production chains, `B = 4`: null gates pass, both `H` prevalences are `1/2`, batch SEs are 0, and the joint mean and SE match an independent pair-mean calculation inside relative `1e-12`. One such stream is `EXCLUDES` at both `1/45` and `1/80`. Another is `WITNESS_ABOVE` at both. The same witness streams with `a = b = 0` are `TRIVIAL`, and with `a = 3` fail the precision gate and are `INCONCLUSIVE_GATES`. Numeric and name forms of the same score produce identical full output. `INCONCLUSIVE_INTERVAL` is the remaining branch of the same comparison (the interval is not strictly on either side of the line). It was not given its own stream; the printed `lo` and `hi` did match `mean ± 3.8 SE` on the streams above.
