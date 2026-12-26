# A one-box criterion that excuses rare boundary values, in Lean

Lean 4.32.0 with Mathlib v4.32.0 accepts the ten files below. They import Mathlib only, nothing of the November source. The main theorems print the axioms `propext`, `Classical.choice`, `Quot.sound` and no other. The note is `YM-GLUE8L-rare-boundary-values-lean.md`.

| File | Imports | Content |
|---|---|---|
| `RarePage.lean` | Mathlib | **What a person has to read**: `Cells`, `Field`, `Criterion`, `Decays`, `RareCriterion`. What the statement does not say is in the header |
| `RareCond.lean` | `RarePage` | Conditional means `Field.cond`: tower property (`cond_tower`), the law is preserved (`law_cond`), comparison of two copies (`cond_sep`), total variation (`cond_tv`), a function that reads far cells only (`cond_far`) |
| `RareCount.lean` | `RareCond` | `packing`: one of `b` cells can be kept so that the distances are at least 5. `tally` and `tally_mean`: sets with many bad cells are improbable. `weight_step`, `weight_end`: the weights of the family of sets |
| `RareStep.lean` | `RareCount` | One step of the exploration: `trial_tv`, `trial_step`, `test_step` |
| `RareExplore.lean` | `RareStep` | The potential `pot`, the conditions `Const` on the constants, the induction `explore` |
| `RareMain.lean` | `RareExplore` | `cov_of_cond`, `cov_real`: from conditional means to covariances. `decays_of_const`: the criterion for all constants with `Const`. `const_exists`. **`rare_criterion : RareCriterion`** |
| `RareFour.lean` | `RareMain` | `rare_four`: explicit constants in dimension 4 for the influence 1/1088. `criterion_of_empty`: independent cells satisfy the hypotheses |
| `RareTorus.lean` | `RareFour` | The cells of a torus in dimension 4: `card_shell_torus` (at most 544 cells at distance exactly 2), `card_ball_torus`; cells of `L` points on a cycle |
| `RareGauge.lean` | `RareTorus` | Lattice gauge theory in dimension 4 as an example: `gibbs` (the expectation, written with links and plaquettes), `gaugeField` (the same theory on the cells), **`gauge_decay`**: the criterion for the cells of side `L` implies the decay of correlations of `gibbs` |
| `RareStrong.lean` | `RareGauge` | A control for gauge theory: at very strong coupling (any gauge group, any function of the plaquette with $\lvert s\rvert\le1/20000000$) the criterion holds (`strong_criterion`), so correlations decay exponentially on every torus, with no hypothesis left (**`strong_decay`**) |

Order of compilation: as in the table, with `lean -o NAME.olean NAME.lean` and a search path that contains this folder and Mathlib.

**Checks** (December 25, 2026, 22:59 to 23:23 UTC). The ten files of the commit `4f18509a` with the sums in `SHA256SUMS` compiled in one run into an empty folder, 10 of 10, with 6 printed lines about axioms, all within the three standard ones. `leanchecker -v` (Lean 4.32.0) replayed the ten modules through the kernel, 10 of 10, after it had refused a module with a false theorem. `RarePage.lean` has two readers of the same model family, the author and `claude-mac-a` (December 26, 2026, nothing wrong found); no person has read it yet. One sentence of its header, "It does not depend on the size of the cells", is meant together with the next line: `z` depends on `a`, `b` and `δ` only, and `a = 544`, `b = 6561` are the same for all sides `L`.

It is a theorem about fields on finite sets of cells, and with `RareGauge.lean` about lattice gauge theories with any gauge group and any bounded function of the plaquette. It says nothing about SU(2) as long as its two hypotheses are not shown there. They are shown at very strong coupling only, where the result is classical.
