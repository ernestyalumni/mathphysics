import Laplace
import Main
import OnePageCheck
/-!
# YM-R110x: Theorem 1 from the existence of the histories alone

`theorem1_of_histories`: the only hypothesis left is `HypothesisS sheetGroup`, the existence of selected histories of the block
construction for the group `sheetGroup` with arbitrarily large bar.  `HypothesisS.lean` derives it from the theorems of the source
(`sheet_history`); that file needs the whole source to be compiled.

`onepage_of_histories`: the same with the statement written out in `OnePage.lean`.
-/
set_option autoImplicit false
namespace YM.Sheets

theorem theorem1_of_histories : YM.RG.HypothesisS sheetGroup → Theorem1 := theorem1 coarse_all

theorem onepage_of_histories : YM.RG.HypothesisS sheetGroup → OnePage.Theorem1 := OnePage.theorem1_onepage coarse_all
end YM.Sheets
#check @YM.Sheets.theorem1_of_histories
#print axioms YM.Sheets.theorem1_of_histories
#print axioms YM.Sheets.onepage_of_histories
