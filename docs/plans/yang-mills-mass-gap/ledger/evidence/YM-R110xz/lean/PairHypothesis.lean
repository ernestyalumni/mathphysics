import HypothesisS
import PairSlope
/-!
# YM-R110xz: hypothesis (S) for the groups with one pair of signs for every copy

`pair_history`: for every finite abelian group `C` the changed November source gives selected histories of `pairGroup C` with
an arbitrarily large bar and a short first period.  This is `hypothesisS` of `HypothesisS.lean` (YM-R110x) applied to
`pairGroup_simple` (YM-R110xy); nothing else about the group is used.

`pair_history_144`: the group with the 144 copies `ZMod 12 × ZMod 12`, and the condition on its slope that the sector
estimates need (`SectorWeights.lean`).
-/
set_option autoImplicit false
noncomputable section
namespace YM.Pairs
open RG

theorem pair_history (C : Type) [AddCommGroup C] [Fintype C] [DecidableEq C] : HypothesisS (pairGroup C) :=
  PhysicalNext.Repeat.Legato.hypothesisS pairGroup_simple

theorem pair_history_144 : HypothesisS (pairGroup (ZMod 12 × ZMod 12)) ∧
    9 ≤ (pairGroup (ZMod 12 × ZMod 12)).slopeConstant - 1 / 16 := by
  refine ⟨pair_history _, pairGroup_nine ?_⟩
  rw [Fintype.card_prod, ZMod.card]
  norm_num

end YM.Pairs
#print axioms YM.Pairs.pair_history
#print axioms YM.Pairs.pair_history_144
