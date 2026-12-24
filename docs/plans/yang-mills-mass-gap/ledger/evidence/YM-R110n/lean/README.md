# YM-R110n: the recursions for single charges in Lean

`Charges.lean` contains Propositions 1 and 4 of the note as real analysis about sequences of eigenvalues with charges.

- `Charged lam ch tau`: `lam y` are the eigenvalues on the circle of length `y`, `ch y` their charges, `tau k x` the eigenvalues of the operator that reads the same box in the other direction with the k-th symmetry inserted. The fields say what the note proves on paper in its Section 1.
- `neutral` (Proposition 1), `charged` (Proposition 4): the bounds for the eigenvalues on the circles of length 2^(i+1) n.
- `neutral_step`, `charged_step`: the inequalities (1) and (5).

The file imports `Criterion.lean` from `ledger/evidence/YM-R110x/lean/` (Lemma 2 and Proposition 3 of YM-R110x) and through it only Mathlib. To repeat the check, compile first `Criterion.lean`, then `Charges.lean`, in an offline container with Lean 4.32.0 and the Mathlib objects of the November source; `run-own.sh` in the folder of YM-R110x shows the search path.

Result, December 24, 2026: both files compile, no `sorry`, axioms `propext`, `Classical.choice`, `Quot.sound`.
