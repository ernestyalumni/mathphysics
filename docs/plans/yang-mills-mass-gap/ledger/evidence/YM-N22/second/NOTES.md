# Notes for the independent YM-N22 reducer

`reduce_independent.rs` is a second implementation of the G6 reduction. Where the design note and the N20 text differ from `registration.md`, the registration wins. N20b rules 1–8 are not in this directory; only the window rule and the hot-cold rule are restated. Everything else is taken from `N20-design.md`, the registration, the format notes, and the brief.

Synthetic streams (exact headers, little-endian records, `zstd -1`) were used to check the parser and the statistics, then removed. No sealed stream was read.

## Output

- `marginal`: three lines, `m`, `u`, `vs`, each with 17 significant digits (`{:.16e}`).
- `fit`: `joint <form> <a> <b> <w>` and `winding <form> <a> <b> <w>`. The last field is the stage-2 mean affinity. Coefficients are the short dyadic spellings (`0.125`, `1.5`, …).
- `pilot`: `B = <power of two>` and then `ELIGIBLE` or `NOT ELIGIBLE`.
- `full`: one line per gate, then `joint`, `winding`, and `paired` lines with mean, SE, the three SE pieces, and mean ± 3.8 SE. The last line is exactly `classification: primary 1/45: <LABEL>; descriptive 1/80: <LABEL>`.

Input violations abort with `error:` on stderr and a nonzero status. They are not turned into `INCONCLUSIVE_GATES`.

## Choices

1. **Stage index.** Both marginal passes use `s = 1`, distinguished by `c`. Files are `s{s}-n6-c{c}-j{jjj}.zst` with `j` zero-padded to three digits. Seeds are `6240000000 + 10^5 c + 1000 s + j`. Beta is the string `2.3235` or `0`. Chain `j` is hot when `floor(j/2)` is even. Chain counts are the registered ones (8, 8, 8, 16, 384), not whatever files happen to be present.

2. **Update counter.** Record `i` (zero-based) must carry `warm + (i + 1) * stride`. That is the usual pattern: warm-up, then a stride block before every retained draw, including the first. The documents name the field and say to check it, but they do not give this formula.

3. **Record checks.** The header line must match the expected text exactly. The body must be exactly `draws` records of `76 + 8 n^3` bytes (`n = 6`, 1804 bytes). Every f64 and f32 must be finite. A block, promoted from binary32 to binary64, must satisfy `|block| ≤ 1.000001` using that decimal literal. Windings are finite but not clipped to 1. Production (and the other stages) are read in quadruples so stage 5 never holds more than four chains.

4. **Marginals.** `m` is the mean of every neutral-block value on chains 0–3, both slices, all draws. `v_s` is the midpoint median of the absolute winding sums on those same chains, both slices, all three axes, all draws. Zeros are kept. `u` is the midpoint median of the cross-chain block covariances on pairs `(4, 5)` and `(6, 7)` only: at each draw, slice 0 of one chain against slice `n/2` of its partner, and the swapped order. Centering uses the `m` from chains 0–3. The covariance is the arithmetic mean over all `n^3` aligned blocks. “Midpoint median” means the average of the two central order statistics when the count is even. “Positive median” is read as that median of the absolute sums, not as a separate algorithm and not as dropping zeros.

5. **Score.** For an adjacent pair `(A, B) = (2p, 2p + 1)` the equilibrium boundaries are same-chain: `(x1, y1) = (X_A, Y_A)` and `(x2, y2) = (X_B, Y_B)`, with `X` the slice at time 0 and `Y` the slice at time `n/2`. `D = ½ (F11 + F22 − F12 − F21)`, `W = exp(−D)`, `S = sinh D`. `sign(0) = 0`, including negative zero; Rust’s `signum` is not used. Clipped `z` is `clip(s / v_s, −2, 2) / 2`. `H` is 1 only when the block covariance is **strictly** greater than `u`. The same frozen `(form, a, b)` is used everywhere; Haar nulls substitute the Haar `(m, u, v_s)`, and the product null and the production use the interacting marginals.

6. **Product null.** Quadruple `(A, B, C, D) = (4q, …, 4q+3)` is scored as the boundary pairs `(X_A, Y_B)` and `(X_C, Y_D)`. Slices that those four symbols do not name are not used.

7. **Fit.** The objective is the mean of the four pair-mean affinities (equal draw counts, so this is the mean affinity). Grid order is sign then clipped, `a` ascending, `b` ascending. The winding arm fixes `b = 0` and is minimized separately. The winner is the first grid entry whose affinity is at most `1e-12` **above** the minimum (absolute, not relative). `a = b = 0` is the trivial instrument. A fit file whose winding line has `b ≠ 0`, or whose coefficients are not exactly on the dyadic grid, is rejected. Fractions such as `1/8` and `3/2` are accepted.

8. **Autocorrelation and `B`.** This is the largest gap in the documents. The registration’s window is implemented as Geyer-style pairs shifted to end on lags `(127, 128)`:

   - `Γ_k = γ_{2k−1} + γ_{2k}` for `k = 1, …, 64`.
   - The raw lag sum uses one common divisor (the `1/n` convention). The divisor cancels in `ρ_t = γ_t / γ_0`, so `1/(n−t)` is not used.
   - The first `k` with `Γ_k ≤ 0` closes the series. That pair is **not** added into the sum.
   - `τ = 1/2 + Σ ρ_t` over the lags that remain. The `1/2` is Sokal’s normalization. It is the reading that makes the registered floor `max(4, 8τ)` bite at `τ = 1/2`, where `8τ = 4`.
   - A series is constant when every value equals the first, or when the lag-0 sum is 0. A nonconstant series with no nonpositive `Γ_k` inside the cap is censored.
   - Series that enter `max τ`: joint `W` and winding `W` on each of the four pairs, and each chain’s three recorded diagnostics.
   - `B` is the least power of two that is at least `max(4, 8 max τ)`. If every nonconstant series is censored, no finite `τ` exists and the floor `τ = 1/2` is used, so `B = 4`, and the pilot is still `NOT ELIGIBLE`.
   - Eligibility fails when any nonconstant series is censored, when `B > 64` (the N22 cap, not N20’s 256), or when the joint score is nontrivial and any joint pair series is constant. A trivial joint score (`a = b = 0`) does not fail just because its `W` series is constant. Censored diagnostics still fail eligibility.

9. **Standard errors.** The reported mean is the arithmetic mean of the pair means. The pair-mean SE uses the unbiased sample variance, denominator `n − 1`, then divides by `n` inside the square root. Pooled batch SE: within each series, unbiased variance of contiguous batch means of length `L`; average those variances across series; `SE = sqrt(s²_pool / (n_batches · n_series))`. The same length must divide the series; a remainder would be dropped, but the registered lengths divide evenly. The decision SE is the largest of the pair-mean SE and the batch SEs at `B` and `2B`. Haar nulls use batch lengths 8 and 16, not the pilot `B`. The product null uses the pilot `B`.

10. **Hot-cold.** Pair `p` is hot when `p` is even. The unit is the pair mean, not the chain. Diagnostics are averaged across the two chains of the pair at each draw and then over draws. `SE_combined = sqrt(SE_hot² + SE_cold²)`, plain pair-level SEs only (no batch SE). The absolute difference must be `≤ max(3.8 SE_combined, floor)`. Floors: `0.008` joint weight, `0.008` winding weight, `0.002` diagnostic 2 (mean neutral block), `0.015` diagnostic 1 (absolute temporal line), `0.05` for diagnostic 3 divided by the **interacting** `v_s` (mean absolute spatial line). Equality passes.

11. **Null gates.** For each of the joint and winding instruments, on the Haar null and on the product null: `|mean S| ≤ max(0.008, 3.8 SE(S))` and `mean W + 3.8 SE(W) ≥ 1`. Mismatched `H` is the average of the two **crossed** indicators `H(x1, y2)` and `H(x2, y1)` over draws and null units. It must lie in `[0.30, 0.70]`, inclusive, separately for the Haar null (Haar marginals, adjacent pairs) and the product null (interacting marginals). It is not gated on the production pairs themselves. `H` does not depend on `(a, b)`.

12. **Decision.** Gates that can produce `INCONCLUSIVE_GATES` are: both instruments on both nulls, both `H` prevalences, the five hot-cold comparisons, `B ≤ 64`, and, for a nontrivial joint score, a finite SE with `SE > 0` and `3.8 SE ≤ 0.006`. The full mode does not reread stage 3; the only pilot fact it can apply is the passed-in `B`. A trivial joint fit (`a = b = 0` in either form) is classified `TRIVIAL` on both thresholds even if some other gate fails. Otherwise any failed gate yields `INCONCLUSIVE_GATES` on both lines. Otherwise the interval is `mean ± 3.8 SE` of the production joint instrument, compared with the f64 values `exp(−1/45)` and `exp(−1/80)`. Strictly below on the upper end is `EXCLUDES`. Strictly above on the lower end is `WITNESS_ABOVE`. An endpoint sitting on the line is `INCONCLUSIVE_INTERVAL`. The winding mean and the paired difference `W_joint − W_winding` are printed with the same SE rule and are not gates. The design’s descriptive N20 constants `(a, b) = (3/2, 1/8)` are not printed; the brief does not ask for them.

13. **Sums.** Long means (blocks, affinities, pair means, squared deviations) use Kahan summation so the mathematical mean, not a particular left-to-right rounding, is what gets compared at relative `1e-12`. Medians of dyadic data in the synthetic checks came back exact.

## Ambiguities that can still move a real comparison

- The update-counter formula is not written down. A producer that stamps `warm + i * stride` (measure the warmed configuration before the first stride) will disagree on every stream.
- `τ` could instead include the closing pair, use the `1/(n−t)` autocovariance, pair lags as `(0,1), (2,3), …`, or define `τ` without Sokal’s `1/2` (the variance-inflation convention, about twice as large). Any of those moves `B` when `8τ` sits near a power of two. The registration fixes the window endpoint and the `B ≤ 64` cap, not the sum.
- If every series is censored, this reducer still prints a floor `B = 4` together with `NOT ELIGIBLE`. Another reducer might print the `B` implied by summing all 128 lags.
- Bessel versus divide-by-`n` changes SEs by about `1/(2n)`, far above `1e-12`. Batch pooling could also be defined on one stacked list of batch means. Hot-cold could have been chain-level rather than pair-level; the registration’s “pair-level” language is why it is pair-level.
- Trivial-fit priority over a failed gate is a reading of two unconditional labels. The other order would report `INCONCLUSIVE_GATES` whenever a trivial instrument fails `H` or a null.
- `v_s ≤ 0` aborts the fit (the clipped arm divides by it) and aborts `full` (the spatial line is normalized by the interacting `v_s`). A zero scale is not given a special `z`.

## Synthetic checks that passed

Parser rejects: bad counter, block `1.25`, a non-finite diagnostic, a short body, `beta=2.3898`, and a hot label on chain `j = 2`. Blocks of exactly `±1` are accepted. Marginal cases with closed forms: `(m, u, v_s) = (0, −1/8192, 256.5)` and `(-1/432, m², 128.5)`. Fit: the all-tie trivial point `sign 0 0`; `sign(0) = 0` selecting `sign a=3 b=0` with affinity `exp(−3/2)`; the strong grid point `sign a=3 b=1` at `exp(−7)` with winding `sign a=3 b=0` at `exp(−6)`; a covariance sitting on `u` staying inactive, affinity `exp(−6.5)` rather than `exp(−7)`. Pilot: period-2 series gives `B = 4` and `ELIGIBLE`; a constant nontrivial series gives `NOT ELIGIBLE`; a censored series gives `NOT ELIGIBLE`. Full mode on 16 Haar chains and 384 production chains: null gates, `H` prevalence `1/2`, hot-cold direction, batch SEs of 0, and `EXCLUDES` at both `1/45` and `1/80`, with mean and SE matching an independent two-point calculation inside relative `1e-12`.
