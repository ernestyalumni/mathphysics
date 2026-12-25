# YM-GLUE20: registration, written before any run (December 25, 2026)

Question (from a reader's note of December 24): is {phi_l <= 1}, with phi_l the sum of 1 - a0(U_p) over the six plaquettes p through the link l, a good set for Theorem 2 of YM-GLUE4 at beta = 11949/5000, with influence c < 1/3 per pin on the block of all links with both ends in the cube {0,...,5}^4?

**Part 1 (exact, no simulation).** Given all other links, U_l has the density exp(beta U.A) on S^3, A the sum of the six staples as a vector of R^4, |A| <= 6, and phi_l = 6 - U.A. So P(phi_l <= t | rest) is largest for |A| = 6. Compute p(t) = P(phi_l > t | rest) at |A| = 6, a lower bound for the probability that l is bad right after its update, from every start.
Theorem 2 needs tau < 1/(2 q w) with w >= |W| = 4 * 5 * 6^3 = 4320 and q >= 1, so tau < 1/8640. Compute the least t with p(t) <= 1/8640.

**Part 2 (measured).** Pins: all links outside the block equal to 1, except l = the link from (6,2,2,2) in direction 1, which is U = exp(i alpha sigma_3) in z and U^{-1} in z', with cos(alpha) = 5/6. With all links of the block equal to 1 before the update phi_l = 1 in both, and phi of every other link is at most 1/6. So the pair is admissible, and it differs at l only.
f = the link of the block from (5,2,2,2) in direction 1. Its ends are not interior sites (each has a link outside the block), so U_f is not moved by the gauge transformations that a coupling modulo gauge may use; the same holds for every link in a face of the cube. Hence c >= sum over the links g in the faces of TV(law of U_g under z, under z').
Conjugation by i sigma_1 maps z to z' and changes the sign of the third component. So TV_g >= |E_z sgn(U_g)_3| and TV_g >= |E_z (U_g)_3|.
Exact identity: the gauge transformation of the block links at an end of f leaves the block action unchanged except for the six plaquettes with the connecting link at this end. So the sum of the third components of E_z[...] over these plaquettes is zero, and with T = E_z (U_f)_0, s = E_z (U_f)_3
    c >= s + 2 |T sin(alpha) - s cos(alpha)|.                                                          (*)
Measure T, s, the check of the identity at both ends, and S = sum over the faces of |E_z sgn(U_g)_3| for the links with a value above four standard errors.

**Predictions.** p(1) about .18; least t about 4.4. T = .70 +- .05, s = .12 +- .05, right side of (*) = .63 +- .10, S above .8.
**Decision.** If the right side of (*) minus four standard errors exceeds 1/3, the inequality with c < 1/3 is refuted numerically for this good set (measured, not proved). If p(1) > 1/8640, the good set cannot be used in Theorem 2 whatever c is (proved, up to the arithmetic of one integral).
**Program.** `six_plaquette.rs`, heat bath (Kennedy-Pendleton) on the 4320 links, 8 independent chains with different seeds, 400 sweeps discarded, at most two minutes on two cores. Errors from the 8 chain means.
