# YM-N35Cr-opus. Results of the registered checks

Registration: `registration.md`, committed before any code (20af3e804).
Sources: `Rust/exact-transfer/examples/ym_n35cr_pencil.rs` and
`Rust/exact-transfer/examples/ym_n35cr_budget.rs`, standard library only.
Built and run with

    rustc -O --edition 2021 -C overflow-checks=on -C codegen-units=1 \
          examples/ym_n35cr_budget.rs -o <tmp>/budget
    rustc -O --edition 2021 -C overflow-checks=on -C codegen-units=1 \
          examples/ym_n35cr_pencil.rs -o <tmp>/pencil
    nice -n 19 taskset -c 0 <tmp>/budget > budget-output.txt
    nice -n 19 taskset -c 0 <tmp>/pencil > pencil-output.txt

One core, 27 s wall time for the pencil program, 26 MB resident; the budget
program takes under one second. No GPU.

| File | SHA-256 prefix |
|---|---|
| `budget-output.txt` | `ba276fe40a15f4d2` |
| `pencil-output.txt` | `b26f314867979bcd` |
| `pencil-output-run1-gram-schmidt-bug.txt` | `a1527c3e2d9c8f8c` |
| `lemmas-output.txt` | `7fc443d953ec2989` |

## Outcome against the registered gates

- C1 (exact, modulo 2^61 - 1), all 3 couplings x 3 rings x 4 pins:
  E0, E1, E2, E3, E4 zero mismatches. Negative controls detected:
  N1 72/72, N2 72/72, N3 24/24.
- S2: no violation over all ordered pin pairs (576^2 per ring and coupling).
  The fixture has weak pin dependence (q* varies by less than 1e-3
  relative over the 576 pins), so the largest observed ratio
  log((1+q*(b'))/(1+q*(b)))/(2 kappa) is below 5e-5: consistent with the
  lemma, but not a stress test of it.
- S3: 144/144 decisions as predicted. In every case the full-space N36b
  test needs exactly the constant-direction floor
  [(1+q0)/(1-delta) - 1/(1+delta)]/(1-delta) - q0
  (3.0035e-3 at q0 = 1/2, delta = 1e-3), and the centered-hyperplane test
  certifies zero defect.
- S4: no violation; Birkhoff diameters and largest centered eigenvalues are
  in `pencil-output.txt`.
- H1-H4: zero failures; all registered predictions hold, including the
  N39b-consistent failure of the 1/20 Hellinger budget at (d_t,d_s) = (1,1)
  and (2,1) for every nonzero coupling, and the (2,2) case at beta = 1/10,
  P = 9 that passes with the sharp bound (0.0307) and fails with N35C (4)
  (0.0634).

## Addendum: stress test of Lemmas A-C (registered in 06631e776)

`Rust/exact-transfer/examples/ym_n35cr_lemmas.rs`, output
`lemmas-output.txt`. Build and run as above; under one second.
2400 random positive rings (n = 3..6 states, kernel scale s up to 4,
rings (6,3), (9,3), (9,4)): **zero violations** of Lemma B (sharp form
e^kappa), Lemma C and Lemma A. Pin dependence is strong: the log span of
1+q* over pins reaches 2.98. The largest observed ratios of the two sides
are 0.200 (B), 0.031 (C) and 0.194 (A), so the tests are not vacuous, and
a version of B or A weakened by a factor of 5 would already have been
violated.

## Run 1 (reviewer's own code error, retained)

The first run of the pencil program (`pencil-output-run1-gram-schmidt-bug.txt`)
reported 1244 failures of S2/S4. All exact gates already passed in that run.
Diagnosis: the orthonormal complement of G c_F was built by single-pass
classical Gram-Schmidt; when G c_F was nearly a coordinate axis the last
basis vector lost orthogonality and was close to G c_F itself
(W^T G c_F = -0.0193 at the failing pins), so the constant mode leaked into
the "centered" compression and returned lambda_c = q0 exactly. The routine
was replaced by a single Householder reflection (W^T G c_F below 1e-24
afterwards). No registered gate, tolerance or decision rule was changed.
This was an error in the review code, not in N35C.
