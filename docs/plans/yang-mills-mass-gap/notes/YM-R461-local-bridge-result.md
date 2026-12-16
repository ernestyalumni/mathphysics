# YM-R461. Native Wilson local bridge variance pilot

Both CUDA devices completed the 24 registered SU(2) chains.
The quaternion reader and Opus 5.5 complex matrix reader agreed
on all four bridge weights in all 2,688 sealed frames. The largest
relative difference was 6.19e-15, below the registered 2e-11
threshold. At beta zero all four weights were exactly one.
The auxiliary Bessel diagnostic correction at `60823257`
preceded the rerun of the first nonzero cell on unchanged sealed
fields. No matching tolerance or sampler was changed.

| Box | Beta | Marked faces | Conditioned/raw pooled influence variance | Conditioned/raw eight-frame block diagnostic |
|---|---:|---:|---:|---:|
| 4 × 4 × 4 × 4 | 0.5 | 1 | 0.07275 | 0.06242 |
| 4 × 4 × 4 × 4 | 2.3898 | 1 | 0.63329 | 0.53740 |
| 4 × 4 × 4 × 4 | 2.3898 | 2 | 0.63304 | 0.62878 |
| 6 × 12 × 12 × 12 | 2.3235 | 1 | 0.60406 | 0.64391 |
| 6 × 12 × 12 × 12 | 2.3235 | 2 | 0.67890 | 0.83325 |

All five nonzero cells passed the prediction requiring a ratio
below 0.75 in at least two. At G6 the singleton pooled variance
was 3.88704 raw and 2.34802 conditioned. The two-face counterpart
was 8.18520 raw and 5.55694 conditioned. The block diagnostic is
eight times the variance of nonoverlapping eight-frame influence
means within each chain. Its change is a finite sample diagnostic
and does not establish an integrated autocorrelation time.

The paired and singleton records measure differing stage changes.
The observed reductions support using multihit in a future
partial-seam estimator. The data do not supply the sum over
every seam stage, an equilibrium interval, or an infrared seed
measurement. Per-chain and initialization diagnostics are in
`ledger/evidence/YM-R461/`.
