import InfiniteCheck
import WinMain
/-!
# YM-R110x: one box is enough, for functions of any finite number of links

* **`box_plane : BoxPlane`**: a statement about one lattice.  One inequality between the partition functions of the boxes
  `(3l, 6l, l, l)` and `(6l, 6l, l, l)` gives the state on `ℤ² × (ZMod l)²`: a probability measure that is invariant under
  translations, is the limit of the states on the boxes with an explicit rate, and whose correlations decay like
  `exp (-1.3 r / l)`.  (`InfiniteCheck.lean`: there is only one such measure.)

`WinMain.lean` (YM-R110xm) proves `GapClusters`, so the decay holds for functions of a rectangle of any size.  No
renormalization group is in this theorem.  This file imports, directly or indirectly, only Mathlib and files of the packets
YM-R110x to YM-R110xn that do not use the November source.
-/
set_option autoImplicit false
namespace OnePage

theorem box_plane : BoxPlane := box_plane_of gapClusters

end OnePage
#print axioms OnePage.box_plane
