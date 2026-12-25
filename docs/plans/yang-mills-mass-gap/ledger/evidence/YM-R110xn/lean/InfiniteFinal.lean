import InfiniteMain
import Laplace
/-!
# YM-R110x: the infinite plane from the existence of the histories alone

`coarse_all` (`Laplace.lean`) are the estimates on the coarsest lattice.  So the only hypothesis left is
`HypothesisS sheetGroup`, as for `Theorem1`; for `Theorem3` in addition `GapClusters`.
-/
set_option autoImplicit false
namespace OnePage

theorem theorem3slice_of_histories (h : YM.RG.HypothesisS YM.Sheets.sheetGroup) : Theorem3slice :=
  theorem3slice_of (YM.Sheets.theorem1box YM.Sheets.coarse_all h)

theorem theorem3_of_histories (h : YM.RG.HypothesisS YM.Sheets.sheetGroup) (hG : GapClusters) : Theorem3 :=
  theorem3_of (YM.Sheets.theorem1box YM.Sheets.coarse_all h) hG

end OnePage
#print axioms OnePage.theorem3slice_of_histories
#print axioms OnePage.theorem3_of_histories
