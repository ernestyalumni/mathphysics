# YM-GLUE14. Registration: does the difference of two coupled SU(2) runs die out?

Author: `claude-mac-b` (Claude Opus 5.6), December 24, 2026 (UTC). Written before any program for this packet exists.

## Question

Theorem 1 of YM-GLUE4 gives a gap that is uniform in the volume if R_T < 1 for one T. R_T has never been evaluated for SU(2). This experiment estimates the same quantity from above for one explicit coupling and for typical starts, and for a few special starts. It cannot prove R_T < 1, because R_T is a supremum over all starts.

## Setting

SU(2) Wilson action on L^4 with periodic boundary conditions, weight exp(beta sum_p w_p), w_p the half trace. Links are unit vectors u in R^4. The law of a link given the others is proportional to exp(<u, K>), K = beta times the sum of the six conjugate staples, kappa = |K|, c = K/kappa.

*Dynamics.* Single-link heat bath in eight half-steps (direction, parity of the site). A round is one sweep. No plaquette meets two links of a half-step. The range of a round is r = 8.

*Coupling.* Infinitesimal. If K changes by dK, the drawn value u moves by the velocity b(u) that transports the law with the least mean square displacement. With P the projection on the tangent space at u, s = <u,c>, and dK = k1 c + k2, k2 orthogonal to c:

    b = k1 B(s) P c + g(s) P k2 + g'(s) <u,k2> P c,
    (1-s^2) g'' + (kappa (1-s^2) - 5 s) g' - (3 + kappa s) g = -1,   g regular on [-1,1],
    B(s) (1-s^2)^(3/2) e^(kappa s) = integral over (-1,s) of (a - t)(1-t^2)^(1/2) e^(kappa t) dt,   a = I_2(kappa)/I_1(kappa).

Integrated along a path between two starts this is a coupling of the two runs. A tangent field d (one tangent vector at every link) thus evolves linearly for given noise.
After every half-step a gauge direction (phi_x U - U phi_y) is added to d that lowers the sum of squares (one overrelaxed sweep over the sites). This is allowed: the gauge transformation depends on the past only, and the cost is counted modulo gauge.

*Quantity.* Start with |d| = 1 at one link and zero elsewhere. n1(T) = sum over the links of |d_l| after T sweeps, in the gauge just described, which is an upper bound of the sum modulo gauge. A(T) = mean of n1(T) over the noise, the link and the start. For distances on the group instead of the count of differing links this is remark (iv) after Theorem 1 of YM-GLUE4. If A(T) <= C e^{-kT} held for all starts, the gap would be at least k/8 per lattice unit.

## Runs

| Run | beta | L | Start | T |
|---|---|---|---|---|
| 1 | 11949/5000 | 8 | thermal | 160 |
| 2 | 11949/5000 | 12 | thermal | 100 to 160, as time allows |
| 3 | 2.2 and 2.5 | 8 | thermal | 160 |
| 4 | 11949/5000 | 8 | cold; Haar random; random signs +-1; thermal with a flat center sheet | 100 |
| 5 | 1.0 | 6 | thermal | 40 |

At least 48 tangent fields for each thermal run (24 at L = 12) and 16 for each special start. Each program run about one to three minutes, four threads, lowest priority. If the error of the slope is too large for the rule, the same run is repeated with new seeds and pooled; no run is dropped.

## Checks before the runs

1. The velocity satisfies E[b . grad f] = Cov(f, <u,dK>) for f = <u,c>, <u,k2>, and two quadratic polynomials, by quadrature, relative error below 1e-6 for kappa between 0 and 6 beta.
2. beta = 10^4 and cold start: the vector sum of d over the links of one direction is conserved (Maxwell), relative error below 1e-2 after 20 sweeps.
3. Mean plaquette at 11949/5000 against the value in the repository, and at beta = 1.0 against the strong-coupling series.
4. A pure gauge field d stays a pure gauge field: after the gauge step its sum of squares goes to zero.
5. A finite difference: two runs whose starts differ by 1e-5 at one link, coupled with the finite map that is closest to b, agree with the tangent field to first order for one sweep.

## Rule

Slope k = minus the least-squares slope of log A(T) on the second half of the T range, error by bootstrap over the histories.

- **contracting** if k > 0 by three standard errors and A at the largest T is below one;
- **expanding** if k < 0 by three standard errors;
- **undecided** otherwise.

## Predictions

1. Run 1: contracting, k between .01 and .1 per sweep. Confidence 60 percent. The other outcome is real: a link whose staples nearly cancel amplifies a change, and nothing known here excludes growth.
2. Run 2: k agrees with run 1 within 30 percent.
3. Run 3: k decreases with beta.
4. Run 4: the same slope as run 1 in the second half, and A(T) at most ten times that of run 1.
5. Run 5: contracting, k above .5.

## What follows

- *Contracting:* the hypothesis of Theorem 1 is plausible at this coupling with a simple local coupling, and the open point is the supremum over starts. The next step is then a search for bad starts.
- *Expanding:* no infinitesimal coupling of this local kind proves the gap at this coupling. A coupling must then use the global structure of the laws (exact agreement as in (G) of YM-GLUE4), and R_T remains unknown.

## Corrections before any run

Written after the first test of the program and before any run of the table.

1. *Check 2 was stated wrongly.* The half-steps act one after the other, so for one starting link the vector sum of d is not conserved: a link that is updated first loses its difference at once. What is conserved is the average over the starting links of one direction (YM-GLUE4, Proposition 4). The check now averages over the two parities of the starting site and compares with the unit matrix in the directions.
   For the same reason A(T), which is an average over starting links, is at least one for the Maxwell field, and it is the right quantity for the rule.
2. *Check 1.* The table is interpolated with four points in both variables, and the integral over the direction uses a Gauss rule.

## Second registration: where does the sign change, and does the growth scale?

Written after runs 1 to 5 and before the runs below. Result of the first part by the rule: contracting at beta = 1.0; expanding at 2.2 and at 2.3898 (L = 8 and 12); undecided at 2.5 (L = 8). Prediction 1 failed.

**Runs.** (6) L = 8, T = 100, beta = 1.2, 1.4, 1.6, 1.8, 2.0; then two more values at spacing .05 around the sign change, at L = 8 and 12. (7) beta = 2.5 at L = 12 and 16, T = 160. (8) beta = 2.3 at L = 12, T = 100. At least 16 tangent fields each.

**Quantities.** k as before; and the quenched slope, the mean over histories of the slope of log n1(T), which is less sensitive to rare large values. The growth rate is written lambda = -k (quenched).

**Rule.** The sign change lies between the largest beta that is contracting and the smallest that is expanding, both by three standard errors of the quenched slope. "Scales" if lambda/(a^2 sigma), sigma the string tension, agrees within 40 percent between beta = 2.3, 2.3898 and 2.5, each at the largest L.

**Predictions.** Sign change between 1.4 and 1.9. lambda/(a^2 sigma) between .4 and 1.0 at the three couplings, so the growth is an effect at the confinement scale and not a lattice artifact. Confidence 65 percent.

## Third registration: robustness

Written after runs 6 to 8. (9) The sign change: beta = 1.40 and 1.45 at L = 8 and 12, T = 100, as announced. (10) beta = 1.8 at L = 8 and 11949/5000 at L = 12 with four gauge relaxations per half-step instead of one. (11) The same two with another coupling: the drawn value is rotated in the plane of c and dK (g = s/kappa, g' = -1/kappa, an exact transport for the transverse part), which is close to common noise in the frame of c.
**Predictions.** (9) The sign change lies between 1.40 and 1.45. (10) The quenched slope changes by less than 20 percent. (11) The growth is faster than with the least-squares transport.

## Fourth registration: the O(4) model in two dimensions

Written after runs 9 to 11. The O(4) model on L^2 is asymptotically free and has a mass gap by all numerical evidence, and its single-site law is the law of a link here. So the same transport applies, without gauge directions.
(12) beta = 1.0, 1.4, 1.8, 2.0, 2.2 with L about eight times the correlation length xi (second-moment definition, measured in the same run), T a few times xi^2.
*Why it is asked.* For O(N) with N large the tangent field feels a constant mass and must contract at the rate of xi^-2 (heuristic). If N = 4 contracts at every beta, the averaged derivative criterion is open in that model and the growth found above is special to the gauge theory. If it expands, the method fails already in the simpler model.
**Prediction.** Contracting at all five couplings, with k xi^2 between .2 and 1.5 for beta >= 1.8. Confidence 60 percent.
**Rule.** As above, with the quenched slope and three standard errors.

## Fifth registration: O(4) closer to the continuum

Written after run 12. Contracting by the rule at beta = 1.0, 1.4, 1.8, 2.0; undecided at 2.2. The product k xi^2 is .47, .52, .50 for the first three and then falls to .20 and -.05, so the prediction of a constant value fails for beta >= 2.0. The correlation length had no error; it is now estimated from the four chains.
(13) beta = 2.2 repeated with three new seeds and pooled with run 12, as the rule asks; beta = 2.0 with one new seed and 64 histories; (14) beta = 2.4, L = 192, T = 2000, at least 16 histories.
**Prediction.** k xi^2 below .2 at 2.2 and 2.4. Expanding at 2.4: confidence 50 percent.

## Sixth registration: how many sweeps at strong coupling, for the worst of five starts?

Written after run 14. Purpose: to judge whether a certified gap beyond beta = .62 can come from R_T < 1 with this coupling (route 2 of YM-SYN2). The box of Theorem 1 of YM-GLUE4 has side 4rT + 8 with r = 8.
(15) L = 6, T = 16, beta = .4, .6, .8, 1.0; starts: thermal, cold, Haar random, random signs, thermal with a flat center sheet; 64 histories with 4 fields each.
**Quantity.** T_1(beta) = the first T for which A(T) plus three standard errors is below one for all five starts. The five starts are examples, so T_1 is a lower estimate of the T that a proof needs.
**Rule.** "Out of reach for a direct certificate" if T_1 >= 2 at beta = .8, since the box then has a side of at least 72.
**Prediction.** T_1 = 3, 5, 8, 14 at the four couplings.

## Seventh registration: an independent program

Written after run 15 and after the built-in tests of the new program, before any run below. `independent.rs` was written by Kimi K3.1 Pro from a description of the model; it never saw `coupled_runs.rs`. I read it line by line and made two repairs, both marked in the file: the four threads drew the same random stream shifted by one step, and the equation for B was discretized in a singular form. Otherwise its methods differ from mine: collocation in Chebyshev points instead of integral formulas, another sampler for the link, bilinear interpolation, another generator, one field per history.
A trial with beta = 1.2, L = 8, T = 20 and 8 histories was made to measure the speed. It is not used.
(16) T as in the earlier runs: beta = 1.0 (L = 6, T = 40), 1.2 and 1.8 (L = 8, T = 100), 11949/5000 (L = 8, T = 160, and L = 12, T = 100), 2.3 (L = 12, T = 100). 64 histories at L = 6 and 8, 32 at L = 12. Seed 101.
**Rule.** The earlier result is **reproduced** if every quenched slope agrees within three combined standard errors and has the same sign by three standard errors of its own.
**Prediction.** Reproduced. Confidence 85 percent.
