# YM-N36br-opus result

Registration: `registration.md` (b7597dd78; addendum A1 in 2d7635992 before any run; A2 in d289ed7c3 before R8;
A3 was written before R4b and R6b ran, but was committed only together with their results in cc2f7be85, so git does
not show that order). Program: `Rust/exact-transfer/examples/ym_n36br_review.rs`. One CPU core, nice 19,
address cap 512 MiB, about five minutes in total. No GPU.

Commands, from the example directory, with a build directory outside the repository:

    rustc --edition 2021 -O -C codegen-units=1 -o BUILD/review ym_n36br_review.rs
    BUILD/review hyper ; BUILD/review ops ; BUILD/review nonfinite
    BUILD/review moments ORACLE ; BUILD/review guard ORACLE ; BUILD/review reader ORACLE
    BUILD/review cover ORACLE ; BUILD/review cover-small ORACLE
    BUILD/review nodal JOBS GPU_NODAL

ORACLE, JOBS and GPU_NODAL are `oracle-moments.csv`, `jobs.txt` and the decompressed `gpu-nodal.csv.gz` of
`../YM-N36b/`.

| Check | Outcome | File |
|---|---|---|
| R0 replay of the author's programs | oracle-moments, evals, cost, jobs and cover byte-identical; nodal comparison 25920 of 25920, worst 6.17e-14 | this file |
| R1 fresh prime 2147483399 | 5148 residues, 0 mismatches | `r1.txt` |
| R2 reduction | unprimed and primed forms agree to 1e-15; closed one-chord S agrees with the table to 1.4e-15 | `r2.txt` |
| R2 guard mutations | caught: spurious z, h in J' only, shifted index. Not caught: h everywhere, wrong loop exponent, exchanged ancestors, error annihilating G'c_t | `r2.txt` |
| R3 hyperplane lemma | 20000 instances, 11061 with eta > 0, 0 violations of q0+eta | `r3.txt` |
| R4 directed operations | 10^7 pairs, 0 enclosure failures, all at most one ulp wide; 1e-200*1e-200 returns [0,0] | `r4.txt` |
| R4 certify_pd | 10^6 matrices, 735408 positive definite, all certified, 0 wrong | `r4.txt` |
| R4b non-finite input | NaN in both triangles or infinite diagonal: never certified. NaN in one triangle: certified, 8 of 8 | `r4b.txt` |
| R5 independent reader | 40 of 40 pin cases certify the whole ladder; at beta = 1/2, 3e-9 certifies and 2e-9 does not; lambda_c = 2.1925e-9 | `r5.txt` |
| R6 cover, eta = 0 | 28 of 28 rows complete, at most 31 boxes | `r6.txt` |
| R6b, beta = 1/2, q0 = 1e-6 and 1e-8 | unresolved: 0 of 6000 boxes certified | `r6b.txt` |
| R7 sqrt 5 enclosure | 432 entries, GPU value within 4.8e-14 of the farthest endpoint, relative to the absolute sum | `r7.txt` |
| R8 stress of the author's program | below | this file |

**R8.** Scratch copies of `ym_n36b_gram.rs` and `support/ym_n36b_common.rs` with three patches: the ladder starts with
1e-9 and 3e-9; every nonzero product and dividend in `Iv::mul` and `Iv::div` is recorded; variant c also returns
`Eval { b1: b2, b2: b1, .. }`.

- (a) Smallest nonzero product or dividend 1.76e-62, none below 1e-289 (selected run; the cover was not instrumented).
- (b) At beta = 1/2, rho_centered = 1.19709 at q0 = 1e-9 for all pins, periods and orders, and 0 at 3e-9. The value
  predicted from lambda_c is 1.1925, with search factor 1.01. The other 1920 rows equal the committed cost.csv.
- (c) With the ancestors exchanged, rho_centered = 0 at q0 = 1e-9, and null_defect is unchanged (1.84e-15 at n = 4).

**Predictions that failed.** The first R3 prediction (some instances exceed q0+eta) is false; A1 replaced it before the
run. All other registered predictions held.

**Faults in my checks, corrected after a first run whose output is kept.**

- `r3-first.txt`: 246 violations for both hyperplanes. Cause: in 484 draws the random block had no positive
  eigenvalue, so the recorded lambda_c was not the top eigenvalue; 246 of these had the recorded value above q0. The
  corrected run counts the same 484 and 246 and has no violation.
- `r4-first.txt`: my exact comparison refused shifts above 74 bits although they fit in 128 bits.
- The first replay of the oracle did not start its output filter under the address cap; it was rerun without the filter.
