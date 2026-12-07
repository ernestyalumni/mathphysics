# YM-N10. Small-twist validation of the D6 Wilson box

## Result

None of the four magnitudes triggered the registered T1 shoulder criterion. The achieved standard errors ranged from 0.01470 to 0.01655, with 2 of the four at or below the planning target 0.015. The matched inner free energy on [−0.09,+0.09] was -0.037048 ± 0.001798. The plain-trapezoid discrepancy was -0.000015 ± 0.000100 and the integrated discrepancy was -0.000337 ± 0.000350, using 10,500-update batches. The minimum empirical importance-weight effective fraction was 0.89783.

## Labels

**Measured.** The estimates and errors use all 16 registered hot/cold chains, each with 1,050,000 retained updates after 3,000 burn-in. **Reproduced.** A separate NumPy reduction matched the Rust calculation on ten registered quantities and both batch standard errors within 0.00e+00 at the printed precision. The thresholds and fit comparisons are from the prospective registration.

## Evidence

The two estimators of the stack sum were recorded on every update at beta=2.3898 in one twisted temporal plane on the (12,12,12,6) box. Each device contributed one chain at all eight signed nodes. Per-chain SHA-256 checks passed. The Rust readout checked all headers, seeds, ordered row indices, finite bounded observables and full completion. The independent reduction used the same draws and separate array-based exponential moment and jackknife calculations.

| Magnitude | Even sum g | SE, 10,500 | SE, 21,000 | Measured minus fit | T1 trigger value | Triggered |
|---|---:|---:|---:|---:|---:|---|
| 0.01 | 0.195142 | 0.014699 | 0.014590 | +0.033177 | 0.219887 | no |
| 0.03 | 0.155446 | 0.016548 | 0.015616 | -0.005448 | 0.223004 | no |
| 0.06 | 0.160638 | 0.015711 | 0.015286 | +0.003256 | 0.221561 | no |
| 0.09 | 0.183580 | 0.014875 | 0.013714 | +0.031708 | 0.220174 | no |

The sign convention for L is log Z(−0.09) minus log Z(+0.09). The signed differences above are L minus the corresponding trapezoids. The 21,000-update batch errors were 0.001733 for L, 0.000094 for the plain contrast and 0.000358 for the integrated contrast. The two secondary predictions both passed. Hot/cold, half-run or paired estimator discrepancies above three primary errors were int_minus_plain_z009 (-3.18 errors). Start and device are confounded within a signed node.

To reproduce, compile `docs/plans/yang-mills-mass-gap/ledger/evidence/YM-N10/reduce.rs` with `rustc --edition 2021 -O -Dwarnings`. Run `reduce control` and `reduce DEVICE_A DEVICE_B` on the private completed folders. Run `python3 independent.py DEVICE_A DEVICE_B` for the independent check. The registration, full published diagnostics and cross-check are in the same evidence directory.

## Not done / not checked

The pilot samples four inner magnitudes on one finite D6 box. An unsampled peak can escape the T1 tests. The exact reweighting identity controls the inner free energy with sampling error and finite-sample logarithm bias. The outer integral and the twelve-node quadrature error over the full interval are unmeasured here. The previous D6 result and the continuum seed remain separate.
