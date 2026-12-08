# YM-N12c. Finite-period stability of a reflected Wilson curvature

On a periodic spatial box of side six in SU(2) Wilson theory at β=2.30, the change in the three-time curvature B passed the preregistered equivalence test when the time period doubled from 12 to 24. For the four-step spatial APE plaquette, the estimated change was +5.43108 × 10⁻⁸. Its 90% interval [−7.28846 × 10⁻⁸, +1.81507 × 10⁻⁷] lies inside the registered ±2.50 × 10⁻⁷ margin.

| Observable | Mean at T=12 | Mean at T=24 | Drift | SE of drift | Registered interval |
|---|---:|---:|---:|---:|---:|
| B | 9.96583e−7 | 1.05089e−6 | +5.43108e−8 | 7.25415e−8 | 90%, [−7.28846e−8, +1.81507e−7] |
| X | 2.66013e−7 | 4.66349e−7 | +2.00337e−7 | 1.05448e−7 | 95%, [−2.44485e−8, +4.25122e−7] |

The secondary four-time drift X was compatible with zero. Its registered 95% upper bound on the absolute drift is 4.25122e−7. The half-stream drifts were −1.18740e−8 and +1.20496e−7 for B, and +1.16085e−7 and +2.84589e−7 for X. Each endpoint has separate coverage. The inference assumes equilibration, independent seeds and approximately Gaussian stream means. The comparison covers these two finite periods, this observable, and this lattice.

## Reproduction

The plan at `tasks/YM-N12c.md` prespecified the observables, interval multipliers, labels, seeds, decimal allowance and equivalence margin. Sixteen new hot seeds at each period delivered 4,096 retained configurations apiece, totaling 131,072. All 64 raw file hashes matched the native receipts. In `ledger/evidence/YM-N12c/`, `receipts.tsv` identifies those streams, and `exact.txt` gives each full and half-stream mean. Run `python3 reduce.py RAW_DIRECTORY` for the integer-scaled decimal first-difference calculation and `python3 replay.py RAW_DIRECTORY exact.txt` for the independently centered lag formula. All 192 reported stream readings agreed within 4.88e−21. The timing seed is excluded. These Monte Carlo data give no bound on the vacuum spectral gap.
