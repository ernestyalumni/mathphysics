# YM-DS4rows: independent exact recomputation of the DS4/DS4b final rows

Author: Claude (session claude-sonnet55-ds4rows), a different model family from the author of the DS4 certificate. Date: December 20, 2026. Registration 05b10789d, solver 00f78e354 (extended later, see Evidence), first output 5bb3b1ed7. This note covers priority 5 of the cross-family review of DS4/DS4b: it recomputes the arithmetic of the sufficient certificates from the published formulas. It does not audit the analytic derivations of the coefficients (DS4 Sections 1 to 3, DS4b Sections 1 and 2); that is the task of the separate proof reviewer.

## Result

1. Universal even tori, unit weights. The exact rational upper coefficient alpha is below one at .29, .30, .31 and .32 and above one at .33 to .36, as registered. At .32, alpha = 71514686332288526827641528/72759576141834259033203125 = .982890364738807..., equal to the published fraction digit for digit. The mediated difference 2(C-t)+15D is negative at .29 to .32 (at .32 it is -1.9e-4) and positive from .33, so below the endpoint alpha = 12 t_6; the geometric row equals the unit formula 12 t + 6 max(0, 2(C-t)+15D) on every point.
2. Weighted patterns. With the published integer weights, G116 passes at .30, .31, .32 and fails from .33; W4F passes at .35, .36, .37 and fails at .38, .39, .40 (W4F .37: alpha = .964402852567... below one; .38: 1.010810320914...). Every verdict and every worst class agrees with the published rows (W4F .37 worst class 0010:0).
3. The failures are not an artifact of the weight choice: for the selection of active eliminated partners at the published weights, the spectral radius of the frozen linear map (floating point, informative) is 1.00788 for G116 .33 and 1.01080 for W4F .38 (1.0617 and 1.1171 at .39 and .40), and alpha(w) is at least that radius for every positive weight vector. The published weights are within 1e-5 of the best possible for the passing rows (radius .961020 at G116 .32, .964397 at W4F .37).
4. A direct exact linear solve of (I - M_sel) w = 1 gives weights independent of the published ones that certify alpha < 1: G116 .32 alpha <= .963036, W4F .37 alpha <= .967961 (after one reselection of the active set), universal .32 alpha = .982890.
5. The capped thresholds reproduce exactly: DS4c universal .32 N = 1954855585091146 (j = 2077), W4F .37 N = 64361055658930 (j = 875); DS4d universal N = 467052 (r0 = 1153, s_* = 2219, S = 2620), W4F N = 196686 (r0 = 488, s_* = 862, S = 1029.667). K_0, K_ell, S_ell and the R tail threshold agree with the published values to double precision (relative difference 0). All closing inequalities (C_F, R/N^4, delta, epsilon_c, eta^2, rho_bar^2 + eta < 1) hold at the certified N, and in DS4d fail at N - 2, so N is the minimal even size for those inequalities.
6. Monotonicity: on the grid beta = .005, .010, ..., endpoint (64 points for .32, 74 for .37), alpha(beta) with the weights of the endpoint row is nondecreasing and below one, and each of t_r, C_r, D_r (r = 1..6) is nondecreasing.
7. Rows are the same exact integer counts on sides 4, 6 and 8 for all three patterns (48, 45 and 36 survivor classes). In the universal pattern every survivor has 12 surviving and 6 eliminated partners, and each eliminated partner has 2 same-plaquette survivors and 15 other survivors, counted from the torus.
8. One mismatch with the registered expectation, with its cause. Registered agreement of my decimals with the printed ones was 1e-9. It fails in 16 of the 21 rows (universal .33 to .36, G116 .31 to .36, W4F .35 to .40), by 5e-9 to 2.1e-7, always with my value smaller. The cause is the square-root enclosure: the author's code encloses roots at denominator 10^6 and mine at 10^30, in the quantities that enter A, the lower Hessian eigenvalue, the third derivative bound and the 64-bin field factors. Five rows have exactly the published fraction under my 10^30 enclosures: universal .29 to .32, where alpha = 12 t_6 involves only rational quantities, and the G116 .30 row; the other 16 differ. After the primary result was committed I opened the author's solver (refined_search.py and its square-root routine) and added a post-hoc mode that uses the 10^-6 enclosure and the author's form of the third-derivative bound: all 21 exact fractions (8 universal, 7 G116, 6 W4F) are then equal to the published exact fractions. No mismatch of a verdict, a class, an integer or a threshold remains.

## Labels

- Arithmetic of the 21 refined rows, the .32 universal and .37 W4F passes, the .33, .34 universal and .38 W4F failures, and the capped thresholds: **reproduced** (own code, exact rationals, evidence below). A cross-family check of the arithmetic exists (author Codex, recomputation Claude); the board may raise this to **verified** at its discretion.
- Independence of the chosen sets, equality of rows on sides 4, 6, 8, the partner counts: **reproduced**.
- The direct solve certificates and the grid monotonicity: **reproduced** (the grid is a finite sample, not a proof of monotonicity; the structural argument is in DS4 Section 3 and DS4b Section 3).
- Spectral radii of the frozen maps: floating point, **inconclusive** as a certificate; used only to say the failures are not an artifact of weights.
- All analytic coefficient formulas (the three response contributions, the tangential bound (1) and (2) of DS4b, the multi-remainder tilt, the endpoint monotonicity argument): **conjectured**, as in the source notes; not audited here.

## Evidence

Paths below are relative to this plan directory.

- Registration, written and committed before any code was compiled: `ledger/evidence/YM-DS4rows/registration.md` (05b10789d).
- Solver: `Rust/exact-transfer/examples/ym_ds4rows_exact.rs` in the repository root (standard library only; own Nat, Z and Q types with Knuth division and gcd; self-tests against u128 arithmetic at the start of every run). Build: `rustc --edition 2021 -O Rust/exact-transfer/examples/ym_ds4rows_exact.rs -o <binary>`. Run: `nice -n 19 <binary> ledger/evidence/YM-DS4/output-refined.txt` (about 3 minutes, one core, under 100 MB) and, post hoc, `... mimic-sqrt6`.
- Outputs: `ledger/evidence/YM-DS4rows/output.txt` (full run, the 16 decimal differences are listed at its end) and `ledger/evidence/YM-DS4rows/output-posthoc-author-roundings.txt`.
- Input from the author: only the survivor sets, the eliminated sets and the integer weights printed in `ledger/evidence/YM-DS4/output-refined.txt`, and the published values for comparison. The sufficient formulas come from `notes/YM-DS4-independent-elimination.md`, `notes/YM-DS4b-tangential-mediated-response.md`, `notes/YM-DS4c-downstream-comparison-split.md`, `notes/YM-DS4d-sharper-split-sizes.md`, and the roundings (1 + x + x^2, 289/1000) from `notes/YM-DS2-hereditary-su2-plaquettes.md`.
- Gates passed: independence of the 16-class universal set and of the 15-class G116 and 13-class W4F sets (sides 4, 6, 8); the opposite bit order of the class strings is rejected for all three (so the class strings read digit i = axis i); the mutation control (adding class 0000:0 to the universal set) is rejected; a shifted universal pattern (0000:2 replaced by 0000:3) is rejected; free-class counts are 60 (G116) and 49 (W4F), as in DS1.
- Sensitivity to roundings: with a rigorous Taylor upper bound for the exponential and sqrt(1/12) in place of 1 + x + x^2 and 289/1000, alpha is lower by about 1e-4 to 9e-4 (universal .32: .982640, W4F .37: .963980), so no verdict is near a rounding boundary. Largest margins: universal .32 passes by .0171, W4F .37 by .0356, G116 .32 by .0390; W4F .38 fails by .0108.

Exact values of alpha from my run (published-roundings convention, 10^-30 enclosures; decimals truncated at 15 places):

| Pattern | beta | alpha (this run) | published | verdict |
|---|---:|---:|---:|---|
| universal | .29 | .883813029122934 | .883813029122934 | pass |
| universal | .30 | .916428271238213 | .916428271238213 | pass |
| universal | .31 | .949438288533118 | .949438288533118 | pass |
| universal | .32 | .982890364738807 | .982890364738808 | pass |
| universal | .33 | 1.047811234955684 | 1.047811295891319 | no pass |
| universal | .34 | 1.116703481618348 | 1.116703695485391 | no pass |
| G116 | .30 | .888064102594495 | .888064102594495 | pass |
| G116 | .31 | .922523586822425 | .922523609215543 | pass |
| G116 | .32 | .961025355818531 | .961025361119170 | pass |
| G116 | .33 | 1.007881319370936 | 1.007881338970624 | no pass |
| W4F | .35 | .882497473074881 | .882497515201887 | pass |
| W4F | .36 | .922030733833752 | .922030762987326 | pass |
| W4F | .37 | .964402852567494 | .964402900196516 | pass |
| W4F | .38 | 1.010810320914098 | 1.010810355607797 | no pass |

The remaining rows (universal .35, .36; G116 .34 to .36; W4F .39, .40) are in the output file, with the same verdicts. W4F weights range 74156 to 100000 (ratio 1.3485 <= 27/20). The conservative inputs of DS4c, alpha <= .983 and <= .965, hold with my exact alpha. T = t_6 = .08190753039490064 (universal .32) and .0965670775249237 (W4F .37), as published.

## Not done / not checked

- No analytic step was audited. In particular the recomputation uses the formulas of the notes as written (coefficients C_h, D_h, the 64-bin supremum, the radial oscillation 121 beta^4/384, the positive-part column maximum). An error in those derivations would not be seen by this check. The geometry (which links are partners, which survivors lie in the shared plaquette or in the other five plaquettes of an eliminated link, the counts r_h) was recomputed from the torus and agrees with the author's exact fractions, but it is the same reading of DS4 Section 3.
- The free class sets of G116 and W4F were taken from the published tables (union of the printed eliminated and survivor classes); only their sizes (60 and 49), independence and the DS1 histogram counts were checked. The W4F forest itself (YM-W4 E4) was not re-derived, and the dictionary DS2c/d is outside this check.
- Sides 4, 6 and 8 only; larger even sides are covered by the argument that all stencils reach distance two, not by running them.
- The monotonicity statement is a grid check at step .005 with constants evaluated at each beta, not the endpoint-frozen-constants argument of DS4b Section 3; no proof of monotonicity was attempted.
- The direct linear solve rounds the matrix outward at 10^-20, and its reselection loop was run only at the three endpoint rows. The spectral radii are floating point.
- The candidate search of the author (seeded greedy search, weights) was not rerun; weights are the printed ones. The "empty J" baselines and the old DS4 values were not compared except the universal original-coefficient control, which agrees to 1e-7 (the same enclosure cause).
- The downstream proofs (DS4c Section 2 formulas, the split lemma) are only evaluated arithmetically; their derivation was not checked.

## Questions for the strategist

None required. Suggestion: the author may want to tighten the square-root enclosure (10^-6) in the published code; the tighter values lower every failing and passing alpha by at most 2.1e-7 and change no verdict.
