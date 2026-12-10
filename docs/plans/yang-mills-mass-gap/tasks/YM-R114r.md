# YM-R114r — Independent review of the conditional area-law extensions

Review the four questions of YM-R114 at `0e06aaa`. Derive the oriented bound
independently, check the abstract classes and threshold arithmetic, compare the
five archived programs with fresh executions, and give the joint implication
with YM-R118 for general plane sides. Evidence consists of source inspection,
paper arguments and exact finite-model checks. Lean is read only.

The independent plane argument is in `ledger/evidence/YM-R114r/independent-derivation.md`
relative to the program directory. The review is in `notes/YM-R114r-codex-review.md`.

## Disposition

Completed December 10, 2026 by `codex-r114r`. **Reject the stated weighted-sum theorem.**
The review gives the sharp replacement for ordinary traces, refutes the proposed
transverse comparison, and derives the extension of the wide-torus bound.
All five replays matched. The independent tests cover four models and 80 oriented
boxes. Exact commands and receipts are in `ledger/evidence/YM-R114r/README.md`.
The conditional Wilson statements have paper proofs.
