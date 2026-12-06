# YM-R71 second independent review (critic b): temporal slabs for the anisotropic SU(2) cover

Reviewer: Claude Opus 5.5, session `claude-opus55-r71-critic-b`, request R-15. Reviewed revision: the proof commit `51e2ee2` (note `notes/YM-R71-temporal-slabs.md` and `ledger/evidence/YM-R71/`), together with the author's one-line clarification that both copies of a slab on the double carry the same mark parameter. Pickup 2026-12-06 10:07:56 UTC.

**Status of this file: PRELIMINARY (committed within the first hour as required). The final verdict, the Rust test and the comparison with the first review follow in later commits.**

## Result (preliminary)

- Preliminary verdict: **accept, with minor changes** (to be confirmed by the Rust checks below). No fatal flaw found.
- The representation of the normalized Wilson integral as an expectation of a product of slab-local marks over independent Haar cut links, Haar vertex gauges and conditional bridges is exact; I re-derived it from the transfer `Tr[(VK)^n P]` and it holds for every slab list and also with a gauge projection at only one cut. (re-derived, label: conjectured until kernel-checked or accepted by a human expert)
- The deletion induction, the zero-free closed disk of radius 2, the log bound and the Cauchy tail (5) check with the stated constants; the margins are large. (re-derived)
- The all-orders cancellation below degree m follows from the rank-one constant kernel and uses only that the double repeats the identical labeled list with shared parameters. (re-derived)
- Both stored finite-group programs replay exactly against their control files. (reproduced)

## Labels

Re-derivations are paper checks by one reviewer: the R71 statement remains **conjectured** under the program convention. Replays: **reproduced**.

## Evidence (so far)

From `ledger/evidence/YM-R71/` in the worktree:

    python3 -B slabs.py          # output identical to control.txt (diff empty), 0.6 s
    python3 -B replica_check.py  # output identical to replica-control.txt (diff empty), 0.6 s

## Not done / not checked (at this commit)

The independent constant-by-constant derivation in exact arithmetic, the new Rust adversarial test (non-abelian subgroup of SU(2) other than S3, unequal and permuted slab widths on the double, single global gauge, seam-straddling slab), the explicit dependency-graph enumeration, and the comparison with the first review.
