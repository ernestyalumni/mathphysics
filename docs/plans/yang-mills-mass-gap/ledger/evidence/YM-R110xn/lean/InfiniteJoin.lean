import InfiniteFinal
import InfiniteCheck
import WinMain
/-!
# YM-R110x: the infinite plane, for functions of any finite number of links

`WinMain.lean` (YM-R110xm) proves `GapClusters`.  So the decay of correlations on the plane holds for all functions of a
rectangle of any size:

* **`box_plane : BoxPlane`**: a statement about one lattice.  One inequality between the partition functions of the boxes
  `(3l, 6l, l, l)` and `(6l, 6l, l, l)`, in both sectors of flux, gives the state on `ℤ² × (ZMod l)²`: a unique probability
  measure that is invariant under translations, is the limit of the states on the boxes with an explicit rate, and whose
  correlations decay like `exp (-1.3 r / l)`.  No renormalization group is in it, and nothing of the source.
* `theorem3 : Theorem1box → Theorem3`, `theorem3_of_history : HypothesisS sheetGroup → Theorem3`.
-/
set_option autoImplicit false
namespace OnePage

theorem box_plane : BoxPlane := box_plane_of gapClusters

theorem theorem3 (h : Theorem1box) : Theorem3 := theorem3_of h gapClusters

theorem theorem3_of_history (h : YM.RG.HypothesisS YM.Sheets.sheetGroup) : Theorem3 := theorem3_of_histories h gapClusters

end OnePage
#print axioms OnePage.box_plane
#print axioms OnePage.theorem3
#print axioms OnePage.theorem3_of_history
