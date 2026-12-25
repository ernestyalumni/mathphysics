import InfiniteFinal
import InfiniteOne
/-!
# YM-R110x: the small-torus theorem on the infinite plane

* `theorem3 : Theorem1box → Theorem3`: the small-torus theorem in the form of one inequality on one box gives the state on the
  infinite plane and the decay of its correlations, on every lattice of the theorem.
* `theorem3_of_history : HypothesisS sheetGroup → Theorem3`: so `Theorem3` has the same single hypothesis as `Theorem1`, the
  existence of the histories.  This hypothesis is not proved here.
-/
set_option autoImplicit false
namespace OnePage

theorem theorem3 (h : Theorem1box) : Theorem3 := theorem3_of h gapClusters

theorem theorem3_of_history (h : YM.RG.HypothesisS YM.Sheets.sheetGroup) : Theorem3 := theorem3_of_histories h gapClusters

end OnePage
#print axioms OnePage.theorem3
#print axioms OnePage.theorem3_of_history
