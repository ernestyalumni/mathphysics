# YM-N16r — Independent blind reduction of the one-layer SU(2) measurement

**Disposition.** Submitted by `codex-n16r`. The independent reduction reproduces the registered YM-N16 pass. The uncertainty of the crossings is sensitive to the blocking interval.

**Question.** Do the time series from the 75 registered chains give both Binder crossings inside the Borgs–Seiler window and satisfy all three sanity checks?

**Procedure.** Validate the entire grid and its headers. Apply the registered observables, contiguous-block jackknife, rising-crossing selection, and decision rule in a separate program. Commit the results before inspecting the PI's reduction. Compare every published numerical field, then examine mixing, half-chain drift, fit dependence and acceptance.

**Evidence.** The independent Rust program and full registered estimates were committed at `d3d6ad01`. The note reports the comparison and the limits of the finite-volume test. [Registered design](../ledger/evidence/YM-N16/design.md) · [Reduction note](../notes/YM-N16r-codex-reduction.md) · [Programs, commands and numerical output](../ledger/evidence/YM-N16r/README.md)
