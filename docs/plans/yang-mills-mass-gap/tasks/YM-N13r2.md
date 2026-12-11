# YM-N13r2 — Independent blind audit of the complete H6 reduction

Assigned auditor `codex-n13r2`. The packet covers the 288 finished runs on H6, the $12^3\times6$ cell at $\beta=2.2841$. The design is fixed at `fee722d`. The starting point for the audit is the completed one-plane review at `3810f23`.

Commit the estimator, covariance model, cutoffs and decision rules before inspecting the new two- and three-plane labels. Validate every slot against its job. Reduce both estimators with a standalone CPU program. Check machine, start and time splits, parity, quadrature sensitivity, the uncertainty of $U$ and its physical bounds. Submit the blind values before comparison with the registered stage-2 reduction.

**Submitted for comparison.** The specification is at `6b7ab5d1` and the blind numbers and audit note are at `8907ace2`. All 288 files passed, all three individual conditions and the combined condition are satisfied, and the zero-flux cost remains unmeasured. Cross-family comparison belongs to the coordinating PI. [Audit note](../notes/YM-N13r2-codex-stage2-audit.md) · [Evidence and reproduction commands](../ledger/evidence/YM-N13r2/README.md)
