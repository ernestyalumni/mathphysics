# Independent paper review of N41C0u

**Verdict. Accept** the prospective three-test reduction at `7fd19b2cdbc0165ac4e7ae3093157b115abdd138`. Independent same-family Codex review. References below are to `YM-N41C0u-combined-signed-tests.md`. **Source-claims** for N41 (16), C0s (1) and the N38k common-return diameter comparison. **GAP** for the three uniform physical cap-two signs. No required corrections.

**Lines 9–31.** At each pair of corners, expanding the proposed product b_A b_B dominates each mixed squared e-amplitude because (3/5)² exceeds 1/3 and both cross terms are nonnegative. The same calculation applies for w. Summing the two square roots and using the two-component Cauchy–Schwarz bound gives (B+J)² ≤ ℓ_A ℓ_B. For the axis at A, Young's inequality uses u_B ≤ U_* against w_A⁰, and the other axis reverses those indices. Since ℓ_A and ℓ_B each lie in [0,L_*], their product is bounded by L_* times their average. Inserting the bounds in N41 (16) gives the stated mean of S_A and S_B divided by (1−U_*)². Different corner values and common rotations are covered by the physical formula used as input.

**Lines 35–47.** At λ = 1/4 the two-axis single-corner budget 2a is 2.5e⁰ + .75w⁰. Adding .25ℓ gives diagonal weights 2.75, .15, 1, .15 on the four *disjoint* orthogonal components. Consequently the norm of the weighted projection on the error is at most √2.75 times its original norm. This use of orthogonality avoids paying the sum of four separate tail errors. The sharpest tail needed for u is the mean-channel bound m. Applying C0s (1) with rational upper multiplier 1.659 for √2.75 gives the following strict upper squares by rational arithmetic.

| Test | Exact finite allowance | Upper square-root trial | Propagated square below | Required ceiling |
| --- | ---: | ---: | ---: | ---: |
| u | .074 | .272030 | .074526 | .075 |
| ℓ | .245 | .494975 | .249062 | .25 |
| S | .171 | .413522 | .176393 | 1369/7680 |

Every squared trial exceeds the finite allowance, and 1.659² = 2.752281. The last ceiling is exactly (5/24)(37/40)². Thus the joined variance would be below 5/24. At the ceiling itself the N38k comparison gives 120/241 < 1/2, so the strict margin for q = 1/2 checks.

**Lines 51–64.** Substituting the raw formulas in N41 gives ℓM² = .6V + .4V0 − Z and (S+1.75)M² = 1.75U0 + .85V0 + .15V − Z. In particular the independent-frame raw U cancels completely. For each signed polynomial the absolute sum of coefficients of the moments other than M² is respectively 1, 2, and 3.75. These give the individual error charges in both directions. The coefficient of M² is positive each time and the rounded mean less its error is positive by the C0s bound, justifying both directed squares. These linear combinations require the existing degree and variables. An implementation must use the new coefficients and pay the error on each input as specified.

**Not checked.** No physical acquisition, production verification code, or all-ancestor sign was evaluated. A failure on the three tests would leave the physical graph question open. The conclusion, conditional on all three passing uniformly, is a fixed-coupling connected-row comparison. Spatial gluing and the estimate at a running physical scale remain open.
