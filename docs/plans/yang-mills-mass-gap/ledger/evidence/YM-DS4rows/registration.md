# YM-DS4rows registration: independent exact recomputation of the DS4/DS4b final rows

Session claude-sonnet55-ds4rows, Claude family. Branch base 5a0403c38. This file is committed before any code is compiled or run. The solver is written from the notes DS4 (fe2bb4305 and 4c802f6b5), DS4b (10c2d24b0), DS4c and DS4d, from the DS2 source audit and DS2 note (for the vMF constants and the roundings 1+x+x^2 and 289/1000), and from the registrations 9b7871428, 5ee43eedb, cb60f1d34 and 562ebf3cf. The only published data used as input are the survivor sets and positive integer weights printed in `ledger/evidence/YM-DS4/output-refined.txt`; the published coefficients and fractions are used only as expected values. The solver code of the author (fef9dc4e0, 7d0b41d6a, 8875e177e, 864a28c89, and the Python files in the evidence folder) is not opened before the output of this session is committed.

## Method

1. Arithmetic. A standard-library Rust program with its own unsigned big integer, signed big integer and reduced rational type (schoolbook product, Knuth division, Euclid gcd). Square roots are enclosed by integers from both sides at denominator 10^30 (integer square root by Newton). Every decision uses only exact rational comparisons; floating point appears only in printed decimals and in no decision.
2. Coefficients, from the notes. For a rational beta and a survivor with r eliminated partners (r = 0..6):
   - tau = 1/4. u(x) = 1 + sqrt(x^2 + 9). lambda_* >= (8 - u)/u^2 with u the upper enclosure at x = 6 beta. omega_0 = beta^2 (tau - lambda_*)/2. omega_rad = 121 beta^4/384. omega = min(omega_0, omega_rad) for the refined rows and omega_0 for the control rows of the original DS4.
   - E_r = 1 + r omega + (r omega)^2 (upper bound of exp(r omega), r omega <= 1). s_r = 1/4 + (E_r - 1) E_r kappa with kappa = 289/1000 (the convention of the DS2 note). A tight variant uses kappa = upper enclosure of sqrt(1/12) and a rigorous Taylor upper bound for the exponential, to show that the verdicts do not rest on the rounding. t_r = beta s_r.
   - A = 5 beta/(1 + sqrt_lower(25 beta^2 + 9)). L_t = 11 beta/96 + (25/768 + 5/576 + 1/1536) beta^3. C_r = beta s_r A + (5/3) beta^3 L_t E_r.
   - M = min(6 beta/16, max(6 beta/24, G)) with G = kappa_6 (5v + 8)/((v + 1) v^3), kappa_6 = 6 beta, v = 3/2 + sqrt_lower(kappa_6^2 + 25/4) (valid at 6 beta <= 2.088).
   - D_orig,r = beta^2 s_r/4 + beta^3 M E_r/3. D_ref,r = maximum over the 64 equal bins [i, i+1] 5 beta/64 of beta^2 s_r/(1 + sqrt_lower(rho_i^2 + 9)) + beta^3 E_r L_diff(rho_{i+1}, beta)/3, with rho_i the lower and rho_{i+1} the upper end of the bin and L_diff(rho, beta) = rho/48 + beta/96 + rho^3/384 + rho^2 beta/256 + rho beta^2/384 + beta^3/1536. D_r = min(D_orig,r, D_ref,r).
3. Rows. The fitting torus (sides 4, 6, 8) is built from its plaquettes. A survivor class pattern is given by the eliminated class list J (position mod 2 as four bits, direction) and the free set (union of the printed survivors and eliminated). Gates before any row: (a) J has at most one link in each plaquette; (b) every survivor class has a positive integer weight; (c) the free set has 60 classes for G116 and 49 for W4F (DS1 note); (d) the bit-order of the position string is fixed by gate (a) and by agreement of the unit-weight formula; both bit orders are tried and the choice is reported. For each survivor k on the torus the row is computed from the geometry as in DS4 Section 3: B(k) = sum over survivors h partner of k of w_h t_{r_h}, plus for every eliminated partner j of k the positive part of Delta_j(k) = sum over survivors h in the shared plaquette (h not k, not j) of w_h (C_{r_h} - t_{r_h}) + sum over survivors h in the other five plaquettes of j of w_h D_{r_h}. Here r_h is counted on the torus as the number of plaquettes of h containing an eliminated link. alpha = max_k B(k)/w_k, exact rational. All translates of a class must give the same exact value (checked on sides 4, 6 and 8).
4. Direct linear solve and residual. For each pattern the row selection at the published integer weights is frozen at class level; the matrix M_sel (survivor classes) is rounded outward to a common denominator 10^24 and (I - M_sel) w = 1 is solved exactly (fraction-free elimination). If w is componentwise positive and the nonlinear map f (with the max(0, .)) satisfies f(w)_k <= w_k - 1 + rounding, then w is a certificate independent of the published integer weights; if the active selection differs at the solved weights, the selection is replaced and the solve repeated, at most five times. The residual of the published integer weights, 1 - B(k)/w_k for every class k, is printed exactly (as a decimal of the exact fraction) and the worst class is named.
5. Universal pattern. The 16-class perfect set is the one printed in output-refined.txt. The unit formula alpha = 12 t_6 + 6 max(0, 2 (C_6 - t_6) + 15 D_6) is evaluated and compared with the geometric row at sides 4, 6, 8. The claim that the geometry gives 12 surviving and 6 eliminated partners, and per eliminated partner 2 same-plaquette and 15 other survivors, is counted from the torus, not assumed.
6. Capped thresholds. The exact computations of DS4c (K_0, K_ell, S_ell, j, thresholds (2)) and DS4d (r0, s_*, S, thresholds, row (1)) are redone with exact rationals, with exp(x) <= 1 + x + x^2 for x in [0,1], q = 1/(1 + ell), alpha = 983/1000, zeta = 1, ell = 1/200 (universal .32) and alpha = 965/1000, zeta = 27/20, ell = 3/250 (W4F .37), T = t_6 at the endpoint. The integers j, r0, s_*, N are found by exact rational comparison and the closing inequalities (C_F, R/N^4, delta, epsilon_c, eta^2, rho_bar^2 + eta < 1) are checked exactly at the certified N and at N - 2.
7. Monotonicity. The pass at an endpoint is tested at lower beta on a grid with the weights of the endpoint row: alpha(beta) (constants evaluated at each beta) must be nondecreasing and below one; and each of t_r, C_r, D_r must be nondecreasing in beta on the grid.

## Controls (before the published numbers are compared)

- Mutation: adding to J a class that shares a plaquette with a chosen class must be rejected by gate (a). A shifted universal pattern (one class direction altered to another) is expected to be rejected or to change alpha.
- Original DS4 coefficients (omega_0 only, D_orig): the universal "old" values printed in output-refined.txt are an additional comparison.
- All three torus sides must give equal exact alpha.

## Predictions (expected pass or fail; taken from the registered claims)

| Pattern | beta | Expected |
|---|---:|---|
| universal | .29 .30 .31 .32 | pass (alpha .883813, .916428, .949438, .982890) |
| universal | .33 .34 .35 .36 | no pass (1.047811, 1.116704, 1.188564, 1.263561) |
| G116 | .30 .31 .32 | pass (.888064, .922524, .961025) |
| G116 | .33 .34 .35 .36 | no pass (1.007881, 1.062622, 1.123398, 1.187451) |
| W4F | .35 .36 .37 | pass (.882498, .922031, .964403) |
| W4F | .38 .39 .40 | no pass (1.010810, 1.061719, 1.117127) |

Expected agreement of my decimals with the printed ones: to 1e-9 or better (different roundings only). Expected: t_6, C_6, D_6 at universal .32 equal .081907530394901, .031904000183736, .006654503919191 to 1e-9; the mediated difference 2(C - t) + 15 D negative at .32 so that alpha = 12 t_6; worst classes as printed (W4F .37: 0010:0). Expected thresholds: DS4c universal N = 1954855585091146 (j 2077), W4F N = 64361055658930 (j 875); DS4d universal N = 467052 (r0 1153, s_* 2219, S 2620), W4F N = 196686 (r0 488, s_* 862, S 1029.667). Any difference of an integer, of a pass/fail verdict, or of more than 1e-9 relative in a decimal is reported as a mismatch with its location.

## Decision rule

A point passes the sufficient condition iff the exact rational alpha is below one. A mismatch with the author's value is reported and not adjusted. A failure of a larger point is not an obstruction to the true mixing. Nothing here audits the analytic proofs (that is the task of the separate reviewer); the arithmetic is checked given the formulas of the notes.

## Resources

One core at `nice -n 19`, standard-library Rust compiled with the installed toolchain (no new dependency), under 0.5 GB, no GPU, expected under 10 minutes. Fresh `ym-mon -1` and a CLAIM and RELEASE in the coordination file around the run.
