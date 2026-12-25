import LimitFinal
import HypothesisS
/-!
# YM-R110xo: the limit of zero lattice spacing for the spectrum, without a hypothesis

`small_torus_limit`: the statement `Theorem4` of `LimitPage.lean`.  It is about SU(2) lattice gauge theory on `ℤ² × (small torus with an
't Hooft twist)` along a subsequence of lattice spacings that go to zero.  It is not a statement about `ℝ⁴`.
-/
set_option autoImplicit false
namespace YM.Sheets

theorem small_torus_limit : OnePage.Theorem4 := OnePage.theorem4_of_history PhysicalNext.Repeat.Legato.sheet_history

end YM.Sheets
#print axioms YM.Sheets.small_torus_limit
