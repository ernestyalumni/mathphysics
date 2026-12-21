# YM-N36b result

Registration: `registration.md` (commit 8a5599036 on master) with addendum A1 (centered hyperplane test).
Files here: `gram36b.cu` (CUDA), `oracle-moments.csv` (exact integers J), `gpu-moments.csv`
(residues, both GPUs identical), `gpu-nodal.csv.gz` (nodal double Gram sums), `jobs.txt`,
`evals.csv` (ranges, deltas, identity and null-vector defects), `cost.csv` (full and centered
cost), `cover.csv` (interval cover), `decision.json`.

Code sources: `Rust/exact-transfer/examples/ym_n36b_oracle.rs`, `ym_n36b_gram.rs`,
`support/ym_n36b_common.rs`. Commands, from the example directory with a build directory outside
the repository:

    cargo build --release --offline --example ym_n36b_oracle --example ym_n36b_gram
    ym_n36b_oracle moments oracle-moments.csv
    ym_n36b_oracle selftest ../../docs/plans/yang-mills-mass-gap/ledger/evidence/YM-N36/desktop.csv
    nvcc -O3 -std=c++17 -arch=sm_86 -fmad=false gram36b.cu -o gram36b
    gram36b moments > gpu-moments.csv ; ym_n36b_oracle compare oracle-moments.csv gpu-moments.csv
    ym_n36b_gram selftest oracle-moments.csv
    ym_n36b_gram selected oracle-moments.csv OUTDIR ; ym_n36b_gram jobs oracle-moments.csv jobs.txt
    gram36b nodal jobs.txt > nodal.csv ; ym_n36b_gram nodal oracle-moments.csv nodal.csv
    ym_n36b_gram cover oracle-moments.csv cover.csv

Agreement with the oracle.
- Moment table: all 15444 residues (3 couplings x 1716 multisets x 3 primes) equal J mod p, CRT
  returns the oracle integer exactly, max |J| is 6.1e-10 of half the modulus. The oracle's own table
  reproduces all 768 frozen N36 residues.
- Nodal Gram matrices: 25920 entries of 240 jobs lie in the interval enclosure of the exact
  moment contraction; worst deviation 6.2e-14 of the absolute sum (registered tolerance 1e-11).
- RTX 3060 (CUDA 13.0) and RTX 3070 (CUDA 12.6): both CSV outputs are byte-identical.

Reciprocal quantities (10 pins, P = 9 and 18). Largest delta over pins and periods:

| beta | n=1 | n=2 | n=3 | n=4 |
|---|---|---|---|---|
| 1/10 | 7.6e-8 | 2.9e-15 | 1.1e-22 | 4.2e-30 |
| 1/2 | 5.7e-5 | 1.6e-9 | 4.7e-14 | 1.4e-18 |

Interval enclosure relative width of the Gram entries is at most 5e-14. The null-vector identity
B_j G c_F = c_F holds to 1.8e-15 at n = 4 (1.1e-5 at beta = 1/2, n = 1, equal to the delta size).

Directed cost (eta/q0), over all 10 pins, both periods, orders 1 to 4, q0 in
{1e-8,1e-6,1e-4,1e-3,1e-2,1e-1,1/2,9/10}:
- Centered test (A1): certified at eta = 0 in every case (no failure, no nonzero cost), including
  beta = 1/2 at q0 = 1e-8. Haar: eta = 0 exactly.
- Full-space test (1): positive; at n = 4, beta = 1/2 it lies between 2e-13 (q0 = 9/10) and 2.4e-6
  (q0 = 1e-8), which is the width of the interval enclosure divided by q0, not the delta floor
  (delta is 1e-18 there). It fails (no pass up to 1e4) only for beta = 1/2, n = 1, q0 = 1e-8, where
  the delta floor 1e-4 exceeds 1e4 q0. Haar: at most 1.6e-8 (arithmetic floor 1.6e-16/q0).
- The largest generalized eigenvalue of (G B G, G) divided by q0 is 1 within 1.46e-7 at n = 4 (corrected from 7e-8, review C3): it is
  the constant mode; every other mode lies below q0 = 1e-8 on these pins.

Pin cover (interval bisection of the box phi_S in [-2,2]^7, which contains every realizable pin;
centered test at eta = q0/10; orders 2 and 3, both periods): complete certificates for beta = 1/10 at
every q0 on the ladder (at most 31 boxes), and for beta = 1/2 at every q0 >= 1e-4 (at most 255 boxes);
at beta = 1/2, q0 = 1e-6 and 1e-8 the 6000-box cap was reached with unresolved boxes.

An earlier non-Haar run carried a spurious factor z in B' (corrected in registration.md, erratum);
its output was discarded from the evidence (the private working copy still exists). What it showed:
at beta = 1/10 the full-space cost was 9.56 to 2436 (independent of n and nearly of q0), at beta = 1/2
the full-space test failed to certify up to 1e4 in all 640 rows, and the centered cost was nonzero (up
to about 2.8e3) at beta = 1/2. The null-vector column was added after it.

Review corrections (review tip 68d973934): see the note, section "Review corrections". The
q0 values are binary doubles, the nearest doubles to the decimal labels. The test is monotone in
q0 (K_1 <= 1 makes (1+q) K_1 - K_2 - q nonincreasing), so a pass at the smallest q0 implies all larger
ones: the eight ladder rows of a case carry one statement (review C10). Added after the review, CPU only:
`guards.csv` (order guard K_2 <= K_1, with the value an exchange of B'_1 and B'_2 would give) and
`controls.csv` (centered test at beta = 1/2, n = 4, q0 = 1e-9 fails with cost 1.197 and q0 = 3e-9
passes at every pin and both periods).
