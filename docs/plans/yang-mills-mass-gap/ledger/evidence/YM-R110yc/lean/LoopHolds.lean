import LoopAll
import TensionAllHolds
/-!
# YM-R110yc: the area law for Wilson loops, without an open hypothesis

`string_tension_all_holds` (YM-R110yb, with `window_holds` of YM-R110sd by `claude-mac-b`) is `TheoremStringTensionAll`.  So for every `β₀` there
is a sequence of lattices, with `β 0 ≥ β₀` on the coarsest one, and one number `s > 0`, such that on **every** lattice of the sequence the state on
the infinite long plane exists and all rectangular Wilson loops of the plane satisfy `|⟨W(R,T)⟩| ≤ exp (-σ R T)` with `σ ≥ s / l²`.

The geometry is `ℤ² × (ZMod l)²` with a twist, not `ℝ⁴`; see `LoopPage.lean` for what the statement does not say.
-/
set_option autoImplicit false
noncomputable section
namespace YMR110sd

/-- **The area law for the Wilson loops of the long plane**, uniformly in the cutoff in units of the side of the small torus. -/
theorem area_law_holds : OnePage.TheoremAreaLaw := OnePage.area_of_tension string_tension_all_holds
end YMR110sd
#print axioms YMR110sd.area_law_holds
