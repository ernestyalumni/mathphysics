# YM-N38jar-opus. Registration of the checks for the proof audit of N38ja

Reviewer `claude-opus55-n38ja-rev`, December 21, 2026. Reviewed pin 972eb64e1. One CPU core at
nice 19, address space at most 500000 KiB, no GPU. The cover itself is not repeated.

## Program 1: closed-form audit

Source `Rust/exact-transfer/examples/ym_n38jar_opus_audit.rs`, committed with this file and not run before it.

- Part A, exact integers: d = 7116/10^6, sqrt 8 < 283/100, E = (1 - 17 d/150)^2/8, the comparison
  v(E) <= 57069/100000, and q = v^2/(1-v^2).
- Part B, exact integers: the 47 features are harmonic and homogeneous in each chord, invariant under common
  conjugation, eigenvectors of the three radial Casimirs with the stated labels, mutually orthogonal, and of
  the stated Haar norm. The admissible labelings with twice-spins at most two are exactly the 47 states.
- Part C, exact integers: the 349-term dictionary expands to the features.
- Part D, double precision with positive series: the Gram at the density prod exp(beta tau)/Z, the
  omitted-spin tail, the row-mean upper bound, and the agreement of P in the two sets of variables at 20000
  configurations, including degenerate ones.

Decision: every line must read `ok`. A `FAIL` in parts A to C is a finding against the proof. A `FAIL` in
part D is a finding unless it is traced to round-off. Prediction: all pass.

Command, from `Rust/exact-transfer`:

    rustc --edition 2021 -O -C overflow-checks=on -o <binary> examples/ym_n38jar_opus_audit.rs
    <binary> ../../docs/plans/yang-mills-mass-gap/ledger/evidence

Program 2, on the gluing question, will be registered separately below before it is run.
