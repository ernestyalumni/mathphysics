# YM-N40-opus-review. Registered small controls

Registered before any run, December 21, 2026. Reviewed revisions: YM-N40 at 2a208e9e9, YM-N38f at
e96aa59ad, YM-N38g at fa0c7454a, with the YM-N38b electric envelope at fa0c7454a. The two
same-family reviews (7d4e52ebf, dfb406906) are unread. Both programs use the Rust standard library
only, one core at the lowest priority, and less than 0.5 GB. They test steps of the written proofs.
They are not measurements of the four-dimensional theory.

## Program 1: `Rust/exact-transfer/examples/ym_n40_opus_review.rs`

| Part | Test | Arithmetic | Prediction |
|---|---|---|---|
| I | Row incidences of the lifted slab law (coarse links X, frames G, seeds S) on periodic tori of side 3, 4, 5 | integers | The N40 table exactly: X: 2 temporal, 12 coarse, 56 interior from X; 4 and 32 from G; 32 from S. G: 12 and 96; 6 and 36; 48. S: 32; 16; 12. |
| II | 3 alpha² <= 1 at d\|beta_s\| = 1/267 and at stride ten, \|beta_s\| = 1/2000 | exact rationals | Both pass. The least integers for which the same rows pass are close to 267 and 2000. |
| III | Lifted slab with a three-valued bridge seed against the two-step transfer, Z2, two squares sharing an edge, 48 endpoint pairs | exact integers | Equality for every pair. |
| IV | Exact worst-case single-site total variations of the lifted one-square Z2 slab against the sum of per-factor charges | floating point, 10^-12 | No violation. |
| V | Pinned Z2 ring on one square: osc_j(Lf) against sum_i osc_i(f) H_ij for all characters and pins, and the top centered eigenvalue against alpha² | floating point, 10^-12 | No violation. With frames held fixed the ratio approaches one at zero magnetic coupling. |
| VI | Average of the six-link character over conjugation of one corner, on the quaternion group (a 3-design) | exact integers | Average chi chi/2; norms 1, 1/4 and 3/4. |

## Program 2: `Rust/exact-transfer/examples/ym_n38_opus_review.rs`

| Part | Test | Arithmetic | Prediction |
|---|---|---|---|
| I | Electric envelope e_d at temporal coupling 11949/5000, caps 5 and 7, d = 1, 2 | directed 60-bit fixed point | e_2 = .0448664 at cap 5, not larger at cap 7; 1 + e_1 = 2.20322 at cap 7. |
| II | D(+,+) and D(+,-) from products of dimensions, Bessel ratios and squared 6j symbols | floating point, positive terms, tail bounded | Ratio below .267 and below 2 - sqrt 3. |
| III | The same two numbers from quadrature over the three radial noises in position space | floating point, three grids | Agreement with part II to eight digits. |
| IV | The chain of inequalities (2) of N38g with the e_2 of part I | floating point; the published decimals are checked by hand | Pass at .3; failure not far above. |
| V | The e to v criterion on the exact Z2 three-face corner ring, all pins, several arcs, 19 temporal and 39 spatial couplings | floating point, 10^-12 | No violation when v < 1. Replacing the double half-weight by a single one gives violations, so the test can detect that error. |
| VI | -log(D(+,-)/D(+,+)) for temporal couplings 1 to 7 | quadrature | Local slope tends to 3, up to a logarithmic correction. |

## Correction and supplement after run 1, registered before run 2

Run 1 is kept in `n40-output-run1.txt` and `n38-output-run1.txt`.

- Program 1, part V reported 180 violations. All of them came from the eigenvalue test with free
  frames; none came from the oscillation inequality. The true eigenvalue there is of order
  rho^16 <= 10^-16, below round-off, and the power iteration returned to the constant mode with
  eigenvalue one. This is a defect of the program. Run 2 subtracts the constant mode in the kernel.
  Prediction: no violation.
- Program 2, part V: the single-half-weight control gave no violation, against the prediction. The
  slack of the criterion hides that error, so the control has no detecting power. Run 2 adds a direct
  identity test: the pinned conditional row equals D(u,.) F lambda / norm with lambda proportional to
  the square of the half-weight, and F lies within sqrt(e) of one. Prediction: defect below 10^-12 with
  two half-weights, a visible defect with one.
- Program 2, part I: the envelopes differ from the YM-N38b and N38d printouts by exactly the difference
  of the two omitted-tail bounds (this program sums the tail with the Bessel ratios themselves rather
  than their factorial majorant). The retained sums agree. No change.

## Decision rule

A violation in I to V of program 1, or in I to III and V of program 2, is reported as an error of the
corresponding note after the program itself has been checked. Agreement supports the hand derivation in
the review and does not replace it. Failures and corrections of these programs are recorded.
