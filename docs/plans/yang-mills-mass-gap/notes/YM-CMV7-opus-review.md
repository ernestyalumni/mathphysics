# YM-CMV7 — Independent cross-family review of the energy split, CMV7a and CMV7b

Reviewer: Claude Opus 5.5 session `claude-opus55-r552rev` (different model family from the authors).
Reviewed tips: CMV7 energy split 4e1545e51; corrected CMV7a 6376a4be0 (same branch line, which also
contains CMV7b 43bbf9b69 and CMV7c 8b47277d1). Dependencies opened at their cited pins: R552ayr2
57f883515, LEM8za cc04f83db, CMV6/6a/6b on the same line, R552be on master 365c97ce9.

## Registered check (committed before running)

**CMV7-X1 (exact rational, Rust standard library).** Example
`Rust/exact-transfer/examples/ym_cmv7r_split_check.rs`.

Design. Random finite joint laws of (A, B, C, X) with integer weights in {0,...,4} on alphabets
|A| = |B| = |C| = 2 and |X| = 3, plus structured extremal families (A a deterministic function of
(B, C) with a flip of probability t; X a deterministic function of A). The test f = f(B, X) takes
integer values in {0, 1, 2} (oscillation O = 2). With h = E[f | A, B, C], g = E[f | A, C],
Q = P_C P_{A|C} P_{B|C} and delta = TV(P_ABC, Q), the program computes in exact i128 rationals:

1. the identity E Var(h | B, C) = E Var(f | B, C) - E Var(f | A, B, C);
2. kappa_1 = [E Var(g | C) - E Var(h | B, C)] / (delta O^2) whenever delta > 0;
3. kappa_2 = [E Var(g | C) - (E Var(f | B) - E Var(f | B, A, C))] / (delta O^2), the form of CMV7 (1).

Decision rule. Any failure of identity 1, or any kappa above 3 (the constant claimed in CMV7 (1)),
is a FINDING against CMV7 (1). Prediction: identity 1 holds in every case and the maximum of both
kappas is at most 2, because the projection argument of CMV6 (2) applied to h gives the constant 2
(Section 2 of this note). If some kappa exceeds 2 the prediction fails and the constant 3 stands as
stated; this does not affect any conclusion of CMV7.

Execution limits: one core, `nice -n 19`, release build, below 0.5 GB.
