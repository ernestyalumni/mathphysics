import LevelClauses
import ShortHistory
import SheetSimple
/-!
# YM-R110xq, hypothesis (S′) holds for every group with the changed hypothesis "simple"

`levels_of_simple`: for every function `e` that is given in advance.  `sheet_levels`: for the group of the small-torus theorem,
with `e x = 2 log x`, that is for all levels with `d_(m-1) < bar^2`.
-/
set_option autoImplicit false
noncomputable section
namespace YM.PhysicalNext.Repeat.Legato
open RG

theorem levels_of_simple {G : Gauge} (hG : G.Simple) (e : ℝ → ℝ) : HypothesisLevels G e := by
  obtain ⟨K, h1, h2, h3, h4⟩ := small_kernel G 3 (by norm_num)
  exact ⟨K, h1, h2, h3, short_history_levels hG h4 e⟩

theorem sheet_levels : HypothesisLevels YM.Sheets.sheetGroup fun x => 2 * Real.log x :=
  levels_of_simple YM.Sheets.sheetGroup_simple _

end YM.PhysicalNext.Repeat.Legato
#print axioms YM.PhysicalNext.Repeat.Legato.levels_of_simple
#print axioms YM.PhysicalNext.Repeat.Legato.sheet_levels
