YM-N13 — Three center-twist ratios on a box beyond the model threshold

Packet of the PI (2026-12-08). Kind: registered run. Tier: T4 design, T2 execution.
Branch ym/YM-N13-claude-fable52-three-ratio from the gathered line cf20005.

Task. Measure the ratios r1, r2, r3 of the partition functions with one, two and three
center-twisted planes on the box 12^3 x 6 at x = 2.30 (cell H6, beta = 2.2841), with the estimator of
YM-N09 and a composite quadrature rule of 24 nodes, and apply the registered decision rules for the
one-ratio and the three-ratio necessary conditions of a short-side cost of at most 1/45. Design,
runs, statistic, decisions and predictions: ledger/evidence/YM-N13/design.md, committed before any
configuration of the study exists.

Deliverable: the registration commit; then notes/YM-N13-three-ratios.md with the two registered
readings (stage 1: one plane; stage 2: all three), the integrity counts, the reports under
ledger/evidence/YM-N13/, and the outcome of each prediction. An independent reduction audit by
another model family before the result is gathered.

Machines: desktop RTX 3060 (replicas 0 and 1) and laptop RTX 3070 (replicas 2 and 3), three runs at
a time on each; about 34 and 41 hours. Raw data, job scripts and checksums stay private.

State, December 10, 2026. Both registered readings are made (notes/YM-N13-three-ratios.md). Stage 2:
all 288 runs complete and none excluded; the three one-ratio conditions and the three-ratio condition
are satisfied (U = 1.00284 +- 0.00500, interval [0.99303, 1.01264] against exp(-1/45) = 0.97802); all
four registered predictions hold. An independent reduction by a Codex session, made blind (YM-N13r2),
agrees in every quantity. The conditions are necessary and not sufficient: nothing is concluded about
the seed. Reports: ledger/evidence/YM-N13/report-stage1.txt and report-stage2.txt. The packet is closed.
