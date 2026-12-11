# YM-R118r — Independent review of the wide-torus area law

**Object.** YM-R118 at `b51af422`, with the transfer lemmas of YM-R107, the tube theorem YM-R107b, and the all-width estimate of YM-R112. Tracker item 113, reviewer `codex-r118r`.

**Acceptance.** Rederive the transverse estimate, its Wilson hypotheses, the cost bounds, the scale induction, the loop and energy inequalities, the limit, and Proposition 5. Compare the abstract declarations and transcript with the paper. Seek counterexamples among positive spectra and independently evaluate finite center-twisted partition sums. Examine the restriction on widths and the distinction between the periodic seed and a gap.

**Deliverables.** The review is in `notes/YM-R118r-codex-review.md`. Reproduction instructions and independent checks belong in `ledger/evidence/YM-R118r/`. The review uses source inspection for Lean and offline single-threaded CPU calculations for the numerical evidence.

**Disposition.** Accept with corrections. The conditional area law survives review. All dyadic transverse widths from $2t$ through $2w_k$ admit the same induction, so the area bound holds simultaneously in the six coordinate-plane orientations of any cubic limit point. Proposition 5 needs an explicit tail bound. The numerical receipt records six matching archived vortex values and one small precision discrepancy. Lean was inspected without a rebuild.
