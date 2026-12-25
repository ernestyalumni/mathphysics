import LimitMain
import Rearrange
import Laplace
/-!
# YM-R110xo: the limit of zero lattice spacing for the spectrum, from the existence of the histories alone

`rearrange_pow` (`Rearrange.lean`) puts the ratios of the eigenvalues in order; `coarse_all` (`Laplace.lean`) are the estimates on the
coarsest lattice.  So `Theorem4` has the same single hypothesis as `Theorem1`, and `HypothesisS.lean` proves this hypothesis.
-/
set_option autoImplicit false
namespace OnePage

theorem sortedExists : SortedExists := fun _ _ _ h => by
  obtain ⟨ρ, h1, h2, -, h4, -, -, h7⟩ := YMR110x.rearrange_pow h
  exact ⟨ρ, h1, h2, h4, h7⟩

theorem theorem4 (h : Theorem1box) : Theorem4 := theorem4_of h sortedExists

theorem theorem4_of_history (h : YM.RG.HypothesisS YM.Sheets.sheetGroup) : Theorem4 :=
  theorem4 (YM.Sheets.theorem1box YM.Sheets.coarse_all h)

end OnePage
#print axioms OnePage.theorem4
#print axioms OnePage.theorem4_of_history
