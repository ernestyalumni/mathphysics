import ShortHistory
import TubeGroup
import SheetSimple
import Clauses
/-!
# YM-R110x: hypothesis (S) for the groups of the notes

`sheet_history`: the group of Section 4 of the text, `sheetGroup`.  The other Lean files about Theorem 1 are about this group.
`tube_history`: the group of the working note, with quaternion units in the finite part (also 36 copies of SU(2), but not the
same group).  `seed_history`: the group of Theorem 9 of the working note (16 copies).
`HypothesisS` and its translation into the terms of the text are in `Clauses.lean`.
`sheet_clauses`, `tube_clauses`, `seed_clauses`: the hypothesis in the terms of the text.
-/
set_option autoImplicit false
noncomputable section
namespace YM.PhysicalNext.Repeat.Legato
open RG

theorem hypothesisS {G : Gauge} (hG : G.Simple) : HypothesisS G := by
  obtain ⟨K, h1, h2, h3, h4⟩ := small_kernel G 3 (by norm_num)
  exact ⟨K, h1, h2, h3, short_history hG h4⟩

theorem sheet_history : HypothesisS YM.Sheets.sheetGroup := hypothesisS YM.Sheets.sheetGroup_simple

theorem tube_history : HypothesisS Gauge.tubeGroup := hypothesisS Gauge.tubeGroup_simple

theorem seed_history : HypothesisS Gauge.seedGroup := hypothesisS Gauge.seedGroup_simple

theorem sheet_clauses := sheet_history.clauses

theorem tube_clauses := tube_history.clauses

theorem seed_clauses := seed_history.clauses

end YM.PhysicalNext.Repeat.Legato
#print axioms YM.PhysicalNext.Repeat.Legato.sheet_history
#print axioms YM.PhysicalNext.Repeat.Legato.sheet_clauses
#print axioms YM.PhysicalNext.Repeat.Legato.tube_history
#print axioms YM.PhysicalNext.Repeat.Legato.seed_history
#print axioms YM.PhysicalNext.Repeat.Legato.tube_clauses
