# YM-N36b. Reciprocal-normalized 8x8 prediction Gram on the SU(2) corner (implementation)

> **Review notice, December 22, 2026.** Independent paper review YM-N36bcr (`8f94e363a`): the corrected centered pencil and Lemma H are accepted in the setting of this note, with the precision amendments listed there, which are not yet written into the text
> below. That review did not rerun the arithmetic.

Dependencies: N35C (6)-(7), N35D, N36, N35Cr (addenda), and the N36b packet note. Evidence in
`ledger/evidence/YM-N36b/`, registration `registration.md` committed first (8a5599036).

## Result

- The complete reciprocal-normalized prediction Gram of N35C (6)-(7) for the degree-one corner
  (rank eight) was implemented three ways: an exact Haar-moment oracle (Rust, i128, no quadrature),
  a CUDA exact modular moment table on the 600-cell spherical 11-design, and a CUDA double-precision
  nodal Gram kernel. The h-stripped reduction makes every reciprocal a ratio of two near-constant
  polynomials, so the Chebyshev residual delta falls from 5.7e-5 (n = 1) to 1.4e-18 (n = 4) at
  beta = 1/2 and from 7.6e-8 to 4.2e-30 at beta = 1/10.
- All 15444 moment residues equal the oracle exactly; the nodal Gram matrices lie in the interval
  enclosure of the exact contraction (worst 6e-14 relative to the absolute sum); the two GPUs
  (RTX 3060 and RTX 3070) give byte-identical output.
- Directed centered cost (addendum A1, the N35Cr hyperplane test): eta = 0 certified at all 10
  selected pins, both periods, orders 1 to 4, and every registered q0 down to 1e-8 at beta = 0,
  1/10, 1/2. The full-space test (1) is positive and sits at the interval-width floor (2e-13 to
  2.4e-6 of q0 at n = 4, beta = 1/2).
- An interval cover of the whole pin feature box certifies the centered test at eta = q0/10 for
  beta = 1/10 at every ladder q0 and for beta = 1/2 at q0 >= 1e-4.
- Degree one is code validation only. By N35Cr Lemma C (conjectured, not reviewed by a second
  family) every degree-one corner pin passes at q0 = 1/2, so these passes are not evidence about
  the angle; a failure would have indicated a bug. The extra margin down to q0 = 1e-8 is the same
  fact (the non-constant eigenvalues of the rank-eight transfer are tiny), not a physical bound.

## Labels

- Moment table equals the exact Haar integrals (R1): reproduced (review C4), exact integer agreement of two
  methods and of the 768 frozen N36 residues.
- Reduction G' / J'_j / B'_j = A_j J'_j A_j (R2): derived here and checked by the null-vector identity
  B'_j G' c_F = c_F and G' c_F = S c_{P-t} (to 2e-15 at n = 4); the first draft carried a spurious
  factor z, found by that identity and corrected before any result was kept (registration erratum).
- Nodal kernel agrees with the contraction (R3): reproduced (review C4) (1e-11 tolerance, 6e-14 observed).
- Interval arithmetic with exactly directed rounding (R4): implemented, not independently audited;
  the PD certificate is interval LDL^T, rigorous for each pivot test.
- Centered cost 0 at the selected pins and the box cover (R5): computed, finite corner and period
  only; the cover is over a superset of the realizable pin set and uses coefficient-sum ranges.
- Lemmas A, B, C of N35Cr: conjectured, not used as hypotheses by the code; Lemma B is not implemented.
- No ordinary Wilson claim (the N35C (4) whole-ring Hellinger charge is not paid), no continuum claim.

## Evidence

Commands and files are listed in `ledger/evidence/YM-N36b/result.md`; decision values in
`decision.json`. Hardware: desktop RTX 3060 (CUDA 13.0) and laptop RTX 3070 (CUDA 12.6), both
built with `nvcc -O3 -std=c++17 -arch=sm_86 -fmad=false`, runs of 4 s and 3 s, claims released.
Oracle: `Rust/exact-transfer/examples/ym_n36b_oracle.rs`; assembler and certifier:
`ym_n36b_gram.rs`; shared code: `support/ym_n36b_common.rs`.

## Not done / not checked

- N35Cr Lemma B pin-cover (cell oscillation kappa_C and q*) is not implemented; the box cover
  used instead certifies the centered test directly but is unresolved at beta = 1/2, q0 = 1e-6 and
  1e-8 within a 6000-box cap, and at larger orders or P only orders 2 and 3 were covered.
- The registered q0 ladder bottomed out without a failure, so no angle threshold is located; the
  smallest q0 passing is below 1e-8 and was not searched (the interval floor limits this to about
  1e-12 in any case).
- Temporal degree two and higher feature rank (physical trivalent intertwiners) not done; the
  whole-ring charge (N35C (4)), the pin weights and the spatial-volume dependence not done.
- The coefficient-sum denominator range is crude but sufficient here (largest range ratio 1.000115 over all denominators of the selected run; the earlier "about 60" mixed minima and maxima of different pins, review C3); a
  sharper kernel range is untested. The moment order is capped at six (orders up to four).
- An independent reduction by a second model family of `cost.csv` and `cover.csv` has not been done
  and is required before the program relies on them. The laptop run was a byte replay of the
  desktop executable's source, built separately; no third device.
- The CUDA kernels use a 600-cell vertex table computed from sqrt 5 in double (kernel B); its
  rounding is bounded rigorously by the review (item 3 of the N36br review: 1.3e-15 of the
  absolute sum from sqrt 5, 7.7e-13 with all arithmetic, against the tolerance 1e-11); no certificate
  uses kernel B (review C7).

## Questions for the PI

1. Is a deeper test wanted (temporal degree two, N35D successor) where Lemma C does not apply?
2. Should the whole-ring charge be paid for these corner periods before any use of the numbers?

## Review corrections

Source: same-family review of this note, `notes/YM-N36br-opus-review.md` at branch tip c1a3dfc0b
(verdict ACCEPT WITH CHANGES; no committed certificate changes; the Rust outputs replayed byte for byte).
Each change was checked against the committed files before it was applied. A CPU replay of this
branch (no GPU, no new data) reproduces `evals.csv`, `cost.csv`, `jobs.txt` and `cover.csv` byte for byte
after the code guards were added.

- **C1 (hyperplane).** Agreed. The code tests M on c . n = 0 with n = S c_{P-t} ∝ G c_F, not on
  c-hat orthogonal to G-hat c_F (N35Cr C2); the two differ at order delta_G and the registration gave
  only "proportional to G c_F, exact". The review's Lemma H supplies the step, with B G c_F = q0 c_F
  and no loss. Lemma H is **conjectured** (paper proof, no second family). The comment of `pass_centered`
  now says so.
- **C2 (null_defect blindness; controls).** Agreed and confirmed. `null_defect` checks B'_j G' c_F = c_F
  separately for each j, so it catches the spurious z (|z-1| is 9.5 at beta = 1/10 and 5.7e4 at beta = 1/2)
  but not an exchange of B'_1 and B'_2, a consistently wrong power of h, or any error that annihilates
  G' c_t. **Reviewer's false-pass finding:** in a patched copy of the program with B'_1 and B'_2
  exchanged, the centered test certifies q0 = 1e-9 with an unchanged `null_defect`. The new guard in
  `guards.csv` uses the Markov order K_2 <= K_1 on centered functions: the smallest eigenvalue of
  (G (B'_1 - B'_2) G, G) on the hyperplane is positive in the committed code (7.6e-14 at beta = 1/2,
  1.7e-20 at beta = 1/10, all pins and periods, n = 1..4), and an exchange would turn it into
  minus the largest eigenvalue (-2.19e-9 at beta = 1/2), a sign change. This is a midpoint f64 guard, not a
  certificate. `controls.csv` adds the failing and passing controls at beta = 1/2, n = 4: q0 = 1e-9
  fails with cost 1.197 at all ten pins and both periods, q0 = 3e-9 passes with cost 0. The top centered
  eigenvalue is 2.1925e-9 (double precision, not certified), just below the bottom of the registered
  ladder, so the certificates do discriminate. For temporal degree two the guard column alone will not
  protect the pencil; a failing control below the computed top eigenvalue should be part of the
  registration.
- **C3 (numbers).** Agreed. The largest denominator range ratio is 1.000115 (recomputed from `evals.csv`;
  the "about 60" compared the smallest lower end with the largest upper end across different pins).
  The pencil maximum divided by q0 at n = 4 differs from 1 by at most 1.46e-7 (`cost.csv`), not 7e-8.
  Both are corrected here and in `result.md`.
- **C4 (labels).** Agreed. "Verified" for the moment table and the nodal kernel is now "reproduced".
- **C5 (header).** Agreed: the header of `ym_n36b_gram.rs` stated the withdrawn B'_j = z A_j J'_j A_j.
  Corrected, with the reason for the cancellation of z.
- **C6 (guards).** Agreed and applied. `recip_poly` asserts a finite positive range and delta < 1 (so
  that 1/(1 - delta_1) is positive); `Iv::mul` aborts on a product that is nonfinite, a nonzero product
  below 2^-960, or an underflow to zero of nonzero factors (the fused multiply-add error term is
  exact only without underflow); `certify_pd` returns false on any non-finite endpoint (f64::min and
  f64::max drop NaN). In the selected run none of these fires, and in the cover a panic is counted as a
  box that is not certified. The smallest nonzero product of the run is 1.8e-62 (review R8a, not rechecked here).
- **C7 (rounding).** Applied: the rigorous bound of review item 3 replaces "not by a separate rigorous
  bound" (see the corrected bullet above). It was not re-derived here.
- **C8 (cover at eta = 0).** Not applied. The review's own reader certifies the cover at eta = 0, but the
  request is to state it once the author or another family replays it, and this change was limited to a
  CPU replay of the committed outputs. The committed statement stays at eta = q0/10.
- **C9 (citations; erratum).** Applied. The registration is cited by its gathered commit 8a5599036 in
  `result.md` and `decision.json`; ca2be6afb is not reachable from master. The erratum in
  `registration.md` now records what the discarded first non-Haar run showed (full-space cost 9.56 to 2436
  at beta = 1/10; no certificate up to 1e4 at beta = 1/2 in all 640 rows; nonzero centered cost at
  beta = 1/2). The private copy was kept, so the run is recoverable.
- **C10 (q0 and monotonicity).** Agreed. The ladder values are binary doubles, the nearest doubles to the
  decimal labels. The test is monotone in q (K_1 <= 1 makes (1+q) K_1 - K_2 - q nonincreasing), so a
  pass at the smallest q0 implies the larger ones: the eight ladder rows of a case carry one statement.
  The centered result "eta = 0 at every q0 down to 1e-8" is therefore one fact, the pass at 1e-8.

Labels added by the review: Lemma H, the cover statement and the a priori rounding bound are
conjectured; replay and the independent reader are reproduced; nothing here concerns the ordinary
Wilson ring, a volume or a continuum limit.
