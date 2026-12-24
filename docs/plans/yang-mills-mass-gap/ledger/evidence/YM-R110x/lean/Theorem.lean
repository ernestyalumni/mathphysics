import Final
import HypothesisS
/-!
# YM-R110x: Theorem 1 of the small-torus text, without a hypothesis

`Final.lean` derives the theorem from the existence of the histories for `sheetGroup`; `HypothesisS.lean` proves this existence with
the changed November source.  This file only puts the two together.  Its axioms are printed at the end.

`small_torus` is the statement of `Main.lean`, `small_torus_onepage` the same statement in the terms of `OnePage.lean`.  It is
about SU(2) lattice gauge theory on `ℤ² × (small torus with an 't Hooft twist)`.  It is not a statement about `ℝ⁴`.
-/
set_option autoImplicit false
namespace YM.Sheets

theorem small_torus : Theorem1 := theorem1_of_histories PhysicalNext.Repeat.Legato.sheet_history

theorem small_torus_onepage : OnePage.Theorem1 := onepage_of_histories PhysicalNext.Repeat.Legato.sheet_history
end YM.Sheets
#print axioms YM.Sheets.small_torus
#print axioms YM.Sheets.small_torus_onepage
