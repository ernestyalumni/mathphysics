# December 1 closeout of the N07b dispersion predictions

**Reproduced.** The eight fresh CPU chains in the N07b restart addendum completed before the December 1 allocation ended. All six fitted band sums fell inside the 15% windows of Prediction 1. At all three sizes the measured points bracketed the threshold inside the coupling interval of Prediction 2. These are exploratory statistics of glueball and torelon correlators at finite lattice spacing. The larger-box result at $n=12$ still fails Prediction 3. [Preregistration, restart addendum and original results](YM-N07-dispersion.md).

## Prediction 1

The spatial lattice side is $2n$ and the temporal period is 16. Each coupling used 40 delete-group jackknife blocks. At $n=8$ each of the two streams supplied 20 blocks. The fit includes 2,120,000 measurements across the six couplings. The signed difference uses the prediction as its denominator.

| $n$ | Coupling $\beta$ | Registered sum | Fitted sum | Jackknife SE | Difference | 15% window |
|---:|---:|---:|---:|---:|---:|:---|
| 4 | 2.04 | 0.00745 | 0.00714195 | 0.00012933 | -4.13% | Inside |
| 4 | 2.07 | 0.01013 | 0.01023843 | 0.00013835 | +1.07% | Inside |
| 6 | 2.27 | 0.00653 | 0.00636944 | 0.00005707 | -2.46% | Inside |
| 6 | 2.285 | 0.00826 | 0.00801234 | 0.00007169 | -3.00% | Inside |
| 8 | 2.37 | 0.00416 | 0.00385005 | 0.00002557 | -7.45% | Inside |
| 8 | 2.385 | 0.00600 | 0.00565903 | 0.00003273 | -5.68% | Inside |

The original fitting executable used the registered effective-energy fallback rule. An independent SciPy/LAPACK implementation refit the raw measurements, including the variational vector after each group deletion. It matched the reported primary sums and standard errors, the fallback counts and all 2,232 displayed class-by-time entries at their published precision. Whole-file SHA-256 comparisons matched all eight archived streams to their originals.

## Prediction 2

Each size uses two previously published points and the two fresh couplings. The four point estimates increase with coupling in every row. The third column gives the adjacent measured points that straddle the fitted threshold $s_*=0.0062895$. The fourth column interpolates linearly in $\log s$ between those two points. The registration specified four couplings per size and a crossing window. It left the regression and weighting unspecified. The observed bracket lies within the registered window in all three rows, independently of the interpolation convention for a crossing between those two points.

| $n$ | Registered $\beta$ interval | Observed bracket | Interpolated $\beta$ | Window |
|---:|:---|:---|---:|:---|
| 4 | [2, 2.04] | [2, 2.04] | 2.02612 | Inside |
| 6 | [2.25, 2.285] | [2.25, 2.27] | 2.26914 | Inside |
| 8 | [2.37, 2.4] | [2.385, 2.4] | 2.38874 | Inside |

**Inconclusive for the physical seed.** These brackets use fitted point estimates. For example, the $n=6$, $\beta=2.27$ sum is only about 1.4 reported standard errors above the line. The brackets have no stated confidence coverage. The fitted bands omit other states, and the overall bias relative to the complete spectral sum has uncontrolled sign. At $n=12$ both sampled sums fell below the fitted threshold. The three registered moving energies at each of its two couplings did meet the 3% dispersion point criterion. [Independent review of Predictions 3 and 4](YM-O08-seam-and-dispersion-review.md).

## Deterministic hardware checks

**Reproduced.** Replaying the original $n=12$, $\beta=2.47$ streams on the opposite GPU gave byte-identical rows through all 204 of 240 scheduled bins in one direction and all 109 of 122 in the other. The header comparison allowed the scheduled measurement count to differ. Both runs ended at the allocation cutoff. Ten further queued replays had not started. The two preserved files each ended on a complete bin. These 313 matched bins add zero independent observations to the original ensemble. A separate device fixture reproduced the reachable upper endpoint in the original sampler and checked the prospective correction. [Sampler review and historical scope](YM-O08-sampler-endpoint.md).
