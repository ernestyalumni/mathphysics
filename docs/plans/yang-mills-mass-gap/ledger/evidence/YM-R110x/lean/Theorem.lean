import Final
import HypothesisS
import WinMain
import InfiniteJoin
/-!
# YM-R110x: Theorem 1 of the small-torus text, without a hypothesis

`Final.lean` derives the theorem from the existence of the histories for `sheetGroup`; `HypothesisS.lean` proves this existence with
the changed November source.  This file only puts the two together.  Its axioms are printed at the end.

`small_torus` is the statement of `Main.lean`, `small_torus_onepage` the same statement in the terms of `OnePage.lean`.  It is
about SU(2) lattice gauge theory on `ℤ² × (small torus with an 't Hooft twist)`.  It is not a statement about `ℝ⁴`.

`small_torus_decay` adds the decay of the correlations in the time, in the sum of the two classes of twist, for bounded functions of any
number of time slices that do not contain the links of the direction 1 which leave the layer `x₁ = -1` (`window`; these are the links
that the center symmetry changes, and without this condition it would be false).  The statement is in `ClusterPage.lean` of YM-R110xk, the
proof from the gap in `WinMain.lean` of YM-R110xm.

`small_torus_plane` is the same on the infinite long plane: on every lattice of the theorem the states on the boxes `(x, y, l, l)`
have a limit for `x, y → ∞`, a probability measure that is invariant under the translations of the long plane, and its correlations
decay in both long directions (the statement is in `InfinitePage.lean` of YM-R110xn, the proof ends in `InfiniteJoin.lean`).
-/
set_option autoImplicit false
namespace YM.Sheets

theorem small_torus : Theorem1 := theorem1_of_histories PhysicalNext.Repeat.Legato.sheet_history

theorem small_torus_onepage : OnePage.Theorem1 := onepage_of_histories PhysicalNext.Repeat.Legato.sheet_history

theorem small_torus_decay : OnePage.Theorem2 := OnePage.theorem2_of_theorem1 small_torus_onepage

theorem small_torus_plane : OnePage.Theorem3 := OnePage.theorem3_of_history PhysicalNext.Repeat.Legato.sheet_history
end YM.Sheets
#print axioms YM.Sheets.small_torus
#print axioms YM.Sheets.small_torus_onepage
#print axioms YM.Sheets.small_torus_decay
#print axioms YM.Sheets.small_torus_plane
