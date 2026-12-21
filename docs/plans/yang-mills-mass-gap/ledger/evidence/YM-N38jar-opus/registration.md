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

**Run 1** (`audit-output-run1.txt`): 29 lines `ok`, one `FAIL`. The failing line compared my row-mean upper
bound with the registered one at 1e-9. My tail sums the Bessel ratios, and the registered tail uses their
factorial majorants. The two mean bounds differ by .000107574192, which is the difference of the two tails to
all printed digits. The check was wrong, not N38h. Run 2 compares the parts without the tail, and requires my
bound to be at most the registered one. No other line of the program changes.

## Program 2: numbers for the gluing question

Source `Rust/exact-transfer/examples/ym_n38jar_opus_gluing.rs`, committed with this section and not run
before it. Double precision; nothing in it is a directed enclosure. Fixed seed.

1. The supremum over rows of the truncated ratio V/u^2 by local search, and a Monte Carlo evaluation of e at
   five rows from the definition of the Wilson kernel (three replicas of the site frames, 3 x 10^6 samples, 30
   batches). Closed: the residual frame is averaged, as in N38g. Open: the frame at one end of a radial edge
   is kept, as a second corner on that edge requires.
   Decision: the closed value must agree with the 47-state value within four standard errors plus .002 for the
   omitted spins; otherwise it is a finding against the expansion.
2. The total variation response of a corner to a second corner on one radial edge, and to 24 independent exterior
   plaquettes with the incidence of the cubic lattice, over 20 ancestors and 5 return profiles. These are
   numerical lower bounds for suprema. They are compared with the budget sqrt(q/(1+q)) - .57069.
   Decision: if one neighbor alone exceeds the budget, the certified row constant is insufficient for a
   row-sum argument at that q.
3. The infrared bound for the frames between two flat slices.
4. The Gaussian limit on an open box: the first side at which the stride-one comparison fails.
5. The split angles needed in YM-R552bi, with .57069 used for the temporal splits.

Predictions: supremum of V/u^2 between .027 and .06; pair influence between .01 and .04; the 24 plaquettes flipped
together between .04 and .10; the certified constant insufficient at q = 1/2 and at q = .483.

Command, from `Rust/exact-transfer`:

    rustc --edition 2021 -O -C overflow-checks=on -o <binary> examples/ym_n38jar_opus_gluing.rs
    <binary> ../../docs/plans/yang-mills-mass-gap/ledger/evidence

**Run 1 of program 2** (`gluing-output-run1.txt`): all predictions held. One result was not anticipated: the open-frame
value at the row (i,i,1) is .0345(6), above the numerical supremum .0276 of the closed quantity. The supremum that a
second corner on the edge requires is therefore larger than the one N38ja certifies.

**Run 2 of program 2** (argument `rows`, output `gluing-output-run2.txt`), registered before it is run: the same Monte
Carlo at sixteen structured rows with 10^6 samples each, to see how much larger. It gives a numerical lower bound for the
open supremum. Prediction: between .03 and .06, at a row with q1 = q2. Section 4 of the program now prints the failing
period for both values of q. No other change.

**Audit run 3** (`audit-output-run3.txt`): the audit program with an added part E, which checks that the 470 recorded
leaves form a complete prefix-free partition of both charts and that no recorded lower bound exceeds P at the center
of its box. It does not repeat the interval arithmetic. Prediction: all pass.

**Outcomes.** Run 2 of program 2: the largest open-frame value is .0353(13), at (i,-i,1). The prediction of the range held, and the
prediction q1 = q2 for the row did not. All closed values agree with the 47-state values. Audit run 2: 31 of 31 lines pass. Audit run 3: 34
of 34 lines pass.

**Run 3 of program 2** (`gluing-output-run3.txt`) was not planned above. The mode `rows` returns before section 4, so the full program was
run once more to print the failing period at q = 1/2. All other lines are identical to run 1.
