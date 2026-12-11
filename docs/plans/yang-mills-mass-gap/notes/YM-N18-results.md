# YM-N18. Center-neutral boundary information at two native Wilson geometries

## Result

On the untwisted periodic SU(2) Wilson boxes \(n\times(2n)^3\) at \(\beta=2.30\), a frozen event tested whether contractible, spatially smoothed plaquette-block patterns at opposite times align more often than independent boundaries. Each interacting size supplied 16 independent chain pairs, half hot and half cold, with 1,024 draws per chain at stride four after 2,048 update units. The comparison uses the probability difference \(v\) and the one-sided Pinsker bound \(2\max(0,v_{\mathrm{low}})^2\) on the information discarded by reconstructing from three spatial winding signs alone.

| Time extent | Batch length | Estimate of \(v\) | Standard error | Registered interval | Entropy lower estimate (nats) | Primary event vs. threshold |
|---:|---:|---:|---:|---:|---:|---|
| 4 | 32 | 0.106613 | 0.003538 | [0.094229, 0.118997] | 0.0177583888 | exceeds |
| 6 | 16 | 0.030497 | 0.002443 | [0.021947, 0.039047] | 0.0009633526 | below |

The primary swap allowance is 0.0055246920 nats, corresponding to an event threshold of 0.0525580250. At time extent 4 the lower endpoint exceeds that threshold and all three secondary thresholds. This supplies statistical evidence against this center-sign-only sufficient comparison on the smaller box. At time extent 6 the upper endpoint lies below all four thresholds. The closest comparison there is the swap threshold of 0.0394666596 at $d=1/80$, which exceeds the upper endpoint 0.039047341 by about 0.0004193. These intervals use the registered two-size adjustment and its approximate independent-pair error model.

## Labels

**Reproduced** for the registered Rust reduction on the sealed streams. A fresh build returned byte-identical scores, pilots, controls and production reports for both geometries. **Conjectured** for the finite-volume statistical interpretation pending an independent model-family reduction. The entropy comparison and finite-box claim boundaries are specified in `notes/YM-N18-neutral-information.md`.

## Evidence

The registration, predictions and freeze history are in `ledger/evidence/YM-N18/design.md`, `score-freeze.txt` and `pilot.txt`. The latter two paths are relative to that evidence directory. Each of the 120 compressed streams has a SHA-256 in `raw-manifest.sha256`. Four pilot chains per geometry fixed the batch lengths before production. The maximum pilot integrated autocorrelation estimates were 3.215377 and 1.082397 draws at \(n=4,6\), respectively. Training, pilot, Haar control and interacting production used disjoint seed ranges. The 120 uncompressed observation payloads were distinct apart from their headers, which were excluded from this comparison.

| Time extent | Haar \(v\) | Haar cross prevalence | Product-null \(v\) | Interacting cross prevalence | Interval half-width | Failed gates |
|---:|---:|---:|---:|---:|---:|---|
| 4 | -0.005981 | 0.462158 | 0.000641 | 0.521484 | 0.012384 | none |
| 6 | -0.007406 | 0.489827 | 0.000224 | 0.487315 | 0.008550 | none |

The raw-format guide and reproduction commands are in `ledger/evidence/YM-N18/README.md`. The decision inputs and all pair means, error components, hot/cold contrasts and decision thresholds to the printed precision are in `production.txt` and `controls.txt` in that directory. Physical time origins within a draw were averaged before estimating uncertainty. The hot/cold checks used the frozen event, the slice mean of the block feature and the absolute temporal winding observable. At both sizes, the orientation, site-gauge, three center-cut and flat-field checks passed. An ancillary author replay used NumPy outside the shift’s permitted methods. It supplied no number, decision or independent review in this report.

## Not done / not checked

The intervals assume adequate Markov-chain equilibration and the registered error approximation. A positive lower estimate constrains the class with separate boundary reconstructions conditioned solely on the three winding signs. An event below its threshold supplies no upper bound on total discarded information. The experiment does not decide a comparison using richer boundary observables, a returning family of regulators, the Wilson seed, or a continuum physical mass gap. A second family is asked to reconstruct the freeze, pilot and production statistics from the immutable raw data.
