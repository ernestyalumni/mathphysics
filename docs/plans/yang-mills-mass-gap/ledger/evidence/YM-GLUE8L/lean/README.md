# A one-box criterion that excuses rare boundary values, in Lean

Lean 4.32.0 with Mathlib v4.32.0 accepts the seven files below. They import Mathlib only, nothing of the November source. The main theorems print the axioms `propext`, `Classical.choice`, `Quot.sound` and no other. The note is `YM-GLUE8L-rare-boundary-values-lean.md`.

| File | Imports | Content |
|---|---|---|
| `RarePage.lean` | Mathlib | **What a person has to read**: `Cells`, `Field`, `Criterion`, `Decays`, `RareCriterion`. What the statement does not say is in the header |
| `RareCond.lean` | `RarePage` | Conditional means `Field.cond`: tower property (`cond_tower`), the law is preserved (`law_cond`), comparison of two copies (`cond_sep`), total variation (`cond_tv`), a function that reads far cells only (`cond_far`) |
| `RareCount.lean` | `RareCond` | `packing`: one of `b` cells can be kept so that the distances are at least 5. `tally` and `tally_mean`: sets with many bad cells are improbable. `weight_step`, `weight_end`: the weights of the family of sets |
| `RareStep.lean` | `RareCount` | One step of the exploration: `trial_tv`, `trial_step`, `test_step` |
| `RareExplore.lean` | `RareStep` | The potential `pot`, the conditions `Const` on the constants, the induction `explore` |
| `RareMain.lean` | `RareExplore` | `cov_of_cond`, `cov_real`: from conditional means to covariances. `decays_of_const`: the criterion for all constants with `Const`. `const_exists`. **`rare_criterion : RareCriterion`** |
| `RareFour.lean` | `RareMain` | `rare_four`: explicit constants in dimension 4 for the influence 1/1088. `criterion_of_empty`: independent cells satisfy the hypotheses |

Order of compilation: as in the table, with `lean -o NAME.olean NAME.lean` and a search path that contains this folder and Mathlib.

It is a theorem about fields on finite sets of cells. It says nothing about SU(2) as long as its two hypotheses are not shown there.
