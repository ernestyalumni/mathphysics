# YM-N22 — Joint-seed probe at longer physical length (N08 cell G6)

Design a registered joint-swap measurement at nominal $L\sqrt{\sigma}\simeq 2.05$ on the N08 G6 cell $(n,\beta)=(6,2.3235)$, after N20b/N21 excluded $\kappa\le 1/45$ at $x\simeq 1.65$. Commit design, decision rule and predictions before any acquisition. Refit marginals and scores at the new coupling; do not reuse N20's $\beta=2.3898$ marginals as primary.

## State

December 14, 2026: design written (`notes/YM-N22-longer-seed-design.md`). Not registered for acquisition; no data taken.

**Working tree (December 14):** Sampler allows $\beta=2.3235$ for $n=6$; `format-extension.md` + `audit-fixtures.txt` (PASS). Producer `ledger/evidence/YM-N22/reduce.rs` adapted for G6 (seed $6240\ldots$, 384-chain held-out, $B\le 64$); compiles and `audit` PASS. Registration sibling: `registration-draft.md` (**not** a registration). Second-family commission draft: `BRIEF-second-reducer.md` (owed after registration). Haar ($\beta=0$) may cite N20 `marginal-n6-c0.txt` or remeasure; interacting marginals/scores must be refit at G6. Seed band checked clear of N20/N20b/N21 generous ranges. Still not registered; no data taken. Awaits commit + PI acceptance before stages 1–5.
