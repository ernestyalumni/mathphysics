# YM-N14r — Independent review of the zero-flux measurement design

**Decision — reject the design at `4312b04` as a basis for registration.** The exact vacuum lower bound survives. A corrected F6 validation and a calibrated decision rule are required before a production allocation.

**Scope.** Rederive the sector-purity inequality before reading YM-N14. Audit Ritz energies from exact and sampled matrix pencils, replay both author scripts, recover the N06 and H6 numbers independently in Rust, and review the validation, counting, uncertainty, costs and power at H6 and H8. The packet covers a design for the finite periodic Wilson seed $\kappa\le1/45$.

**Completed.** The review records the independent derivation, a periodic-time counterexample, a statistical false-violation example, both model definitions in the historical table, and an explicit power calculation. It spells out the one-axis flux normalization and the precision required by the proposed validation gate. The two Python transcripts reproduce the archived reports byte for byte. [Review](../notes/YM-N14r-codex-review.md) and [replay commands and Rust oracle](../ledger/evidence/YM-N14r/README.md).

**Return to registration.** Resolve the F6 count, denominator and pass interval. Specify a thermal-bias allowance and joint uncertainty procedure, calibrate the full reducer, and choose the target using a costed power calculation. No production run was part of the review.
