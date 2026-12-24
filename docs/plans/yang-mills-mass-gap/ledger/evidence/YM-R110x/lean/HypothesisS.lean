import ShortHistory
import TubeGroup
import Clauses
/-!
# YM-R110x: hypothesis (S) for the two groups of the note

`tube_history`: the group of Theorem 8 (36 copies of SU(2)).  `seed_history`: the group of Theorem 9 (16 copies).
`HypothesisS` and its translation into the terms of the note are in `Clauses.lean`.
`tube_clauses`, `seed_clauses`: the hypothesis in the terms of the note.
-/
set_option autoImplicit false
noncomputable section
namespace YM.PhysicalNext.Repeat.Legato
open RG

theorem hypothesisS {G : Gauge} (hG : G.Simple) : HypothesisS G := by
  obtain ⟨K, h1, h2, h3, h4⟩ := small_kernel G 3 (by norm_num)
  exact ⟨K, h1, h2, h3, short_history hG h4⟩

theorem tube_history : HypothesisS Gauge.tubeGroup := hypothesisS Gauge.tubeGroup_simple

theorem seed_history : HypothesisS Gauge.seedGroup := hypothesisS Gauge.seedGroup_simple

theorem tube_clauses := tube_history.clauses

theorem seed_clauses := seed_history.clauses

end YM.PhysicalNext.Repeat.Legato
#print axioms YM.PhysicalNext.Repeat.Legato.tube_history
#print axioms YM.PhysicalNext.Repeat.Legato.seed_history
#print axioms YM.PhysicalNext.Repeat.Legato.tube_clauses
