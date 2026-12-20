# YM-N36b. Reciprocal-normalized 8x8 prediction Gram on the SU(2) corner (implementation)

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

- Moment table equals the exact Haar integrals (R1): verified, exact integer agreement of two
  methods and of the 768 frozen N36 residues.
- Reduction G' / J'_j / B'_j = A_j J'_j A_j (R2): derived here and checked by the null-vector identity
  B'_j G' c_F = c_F and G' c_F = S c_{P-t} (to 2e-15 at n = 4); the first draft carried a spurious
  factor z, found by that identity and corrected before any result was kept (registration erratum).
- Nodal kernel agrees with the contraction (R3): verified (1e-11 tolerance, 6e-14 observed).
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
- The coefficient-sum denominator range is crude but sufficient here (ratio up to about 60); a
  sharper kernel range is untested. The moment order is capped at six (orders up to four).
- An independent reduction by a second model family of `cost.csv` and `cover.csv` has not been done
  and is required before the program relies on them. The laptop run was a byte replay of the
  desktop executable's source, built separately; no third device.
- The CUDA kernels use a 600-cell vertex table computed from sqrt 5 in double (kernel B); its
  rounding is covered by the nodal tolerance, not by a separate rigorous bound.

## Questions for the PI

1. Is a deeper test wanted (temporal degree two, N35D successor) where Lemma C does not apply?
2. Should the whole-ring charge be paid for these corner periods before any use of the numbers?
