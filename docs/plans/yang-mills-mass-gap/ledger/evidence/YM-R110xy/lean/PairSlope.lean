import PairGroup
import CopyCasimir
/-!
# YM-R110xy: the slope of the coupling for `pairGroup C`

`pairGroup_slope`: it is `card C` times the one-loop slope `11 / (3 π²)` of SU(2).  So at the coupling `β / card C` every copy
runs like SU(2).  `pairGroup_nine`: the condition of `flow_test` (YM-R110s) and of `SectorWeights.lean` holds for 25 copies or
more.
-/
set_option autoImplicit false
noncomputable section
namespace YM.Pairs
open YM.Gauge

variable {C : Type} [AddCommGroup C] [Fintype C] [DecidableEq C]

theorem pairGroup_casimir : (pairGroup C).casimir = 8 * Fintype.card C :=
  casimir_of_copies (G := pairGroup C) (numC C) Fintype.card_pos pairGroup_simple copies_mem pow_copies

theorem pairGroup_slope : (pairGroup C).slopeConstant = Fintype.card C * (11 / (3 * Real.pi ^ 2)) :=
  slope_of_copies (G := pairGroup C) (numC C) Fintype.card_pos pairGroup_simple copies_mem pow_copies

theorem pairGroup_nine (h : 25 ≤ Fintype.card C) : 9 ≤ (pairGroup C).slopeConstant - 1 / 16 :=
  slope_nine (G := pairGroup C) (numC C) Fintype.card_pos pairGroup_simple copies_mem pow_copies h
end YM.Pairs
#print axioms YM.Pairs.pairGroup_casimir
#print axioms YM.Pairs.pairGroup_slope
#print axioms YM.Pairs.pairGroup_nine
