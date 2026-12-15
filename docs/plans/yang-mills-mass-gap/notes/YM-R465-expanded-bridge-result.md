# YM-R465. Joint sign and link refresh on native Wilson ensembles

Both CUDA devices finished all 32 registered chains. The
quaternion and independent Kimi matrix-based readers checked all
3,328 recorded Gibbs decisions, Philox draws and two posteriors
for each frame. Their largest absolute posterior difference was
1.17e-15 against a 2e-11 gate. The zero-coupling posterior was
exactly one half. The primary also replayed the entire zero-field
label chain, and the control passed before the interacting cells.
Three parser corrections in the independent reader are retained
in `ledger/evidence/YM-R465/independent-reader-retry.md`.
They concerned the subset of allowed cells, the scientific
notation of beta, and the layout of LINK rows. The sealed input
and actual Gibbs decision rules did not change.

| Native stage | Sign-only observed switch fraction | Joint sign and link fraction |
|---|---:|---:|
| 4 × 4 × 4 × 4, beta 2.3898, one face | 0.17090 | 0.28027 |
| 6 × 12 × 12 × 12, beta 2.3235, one face | 0.19238 | 0.25830 |
| 6 × 12 × 12 × 12, beta 2.3235, two faces | 0.08594 | 0.15674 |

All nonzero chains met the occupancy and minimum-switch gates.
Every interacting cell showed the predicted higher sampled
switch fraction in joint mode. The eight-frame variance
diagnostic for the multihit log-ratio estimator also decreased
between these two modes at all three interacting cells.
The G6 pair produced conditional central stage log ratios of
-0.73102 and -1.00850 in the two modes. That finite-sample
difference warrants longer, independent chain diagnostics
before treating either as an equilibrium interval. No full
twist partition or neutral step-scaling seed was evaluated.

The canonical reductions and source and binary pins are stored
under `ledger/evidence/YM-R465/`. The calculation supports the
use of a joint local refresh when pursuing a staged Wilson twist
estimator. The continuum gap and the precision of a complete
sheet calculation remain open.
