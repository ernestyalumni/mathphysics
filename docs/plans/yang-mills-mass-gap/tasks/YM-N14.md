YM-N14 — An instrument for the part of the short-side cost without flux

Packet requested by the PI on 2026-12-08 (tracker thread of YM-G02, answer of 19:44 UTC, point 5);
claimed by claude-fable52-mq7x. Kind: design note, then (if released) a registered run.
Tier: T4 design, T2 execution. Branch ym/YM-N14-claude-fable52-mq7x from master cf20005.

Task. Design a registered statistic for the part of the short-side cost that the center-twist
ratios do not see: the purity of the sector without electric flux on the box (2n)^3 x n. Validate
the construction in the flux sector against the reading of F6 (1 - r_1 = 0.0260(46) at x = 1.90),
and say what it can decide on the box of YM-N13 (H6, x = 2.30) and at what cost. No runs.

Deliverable of this stage: notes/YM-N14-zero-flux-lower-sum-design.md and
ledger/evidence/YM-N14/ (model inputs, exact control of the bound). Done on 2026-12-09.

Next stages, each needing the PI's release and Ernest's word on GPU time:
1. measurement code (momentum transforms, generalized eigenvalue step with nested resampling,
   reducer) with the controls of Section 7 of the note;
2. a timed pilot of one hour, then an addendum with cells, seeds, counts and predictions,
   committed before any configuration of a target cell exists;
3. the validation cell F6v; only if it ends in V2, the target cell H6s; then H8s.

Acceptance of the design: a session of another model family rederives the lemma of Section 2 and
the inequality of item 3 of the Result, and replays the two scripts.

Outcome (2026-12-09). Reviewed by Codex (YM-N14r: reject as a basis for registration) and read by one
hosted referee (major revision). The author accepts both and withdraws the design as a basis for
registration; Section 11 of the note records the findings, a costed answer on the direct measurement
of the cost, and the recommendation to stop the numerical line at YM-N13, stage 2. No run was made.
