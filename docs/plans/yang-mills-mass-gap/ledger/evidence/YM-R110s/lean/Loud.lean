import Majorant
/-!
# YM-R110s: the integral over the fields with a large plaquette

`loud Q`: the integral of the density `Q` over the fields with a large plaquette, after every cluster weight has been replaced by its
supremum on the eligible fields.  This is `Z Phat` in the notation of the note.
-/
set_option autoImplicit false
set_option maxHeartbeats 800000
noncomputable section

namespace YMR110s
open YM YM.RG YM.Lattice YM.Wilson MeasureTheory Filter Set
open scoped BigOperators Classical
variable {n : Side} {G : Gauge} {A : Activities G n} {p : BudgetPoint} {q δ w : ℝ}

/-- The factor `q ≥ 1` is gained at least once on a field with a flagged site. -/
theorem majorant_gas_scale (hq : 1 ≤ q) (H : A.Valid p δ w) {U : Config G n} (hU : flags p.threshold U ≠ ∅) :
    (majorant A p 1).gas p U ≤ q⁻¹ * (majorant A p q).gas p U := by
  have hq0 : 0 < q := lt_of_lt_of_le zero_lt_one hq
  have hs (r : ℝ) (hr : 0 ≤ r) : Summable fun b => (majorant A p r).gasOccurrence p b U := by
    obtain ⟨c, hc, h⟩ := Activities.gasSeries (majorant_valid hr H)
    exact Summable.of_norm_bounded hc fun b => h b U
  unfold Activities.gas
  rw [← tsum_mul_left]
  refine (hs 1 zero_le_one).tsum_le_tsum (fun b => ?_) ((hs q hq0.le).mul_left _)
  unfold Activities.gasOccurrence
  by_cases ha : A.admissible p U b
  · have ha1 : (majorant A p 1).admissible p U b := ha
    have ha' : (majorant A p q).admissible p U b := ha
    rw [if_pos ha1, if_pos ha']
    have hb : b.Nonempty := by
      rw [Finset.nonempty_iff_ne_empty]
      rintro rfl
      apply hU
      rw [← ha.2]; simp
    have h2 : ∏ i ∈ b, (majorant A p q).K i U = q ^ b.card * ∏ i ∈ b, (majorant A p 1).K i U := by
      simp_rw [majorant_scale (A := A) (p := p) (q := q)]
      rw [Finset.prod_mul_distrib, Finset.prod_const]
    have h3 : 0 ≤ ∏ i ∈ b, (majorant A p 1).K i U :=
      Finset.prod_nonneg fun i _ => majorant_nonneg zero_le_one i U
    have h4 : q ≤ q ^ b.card := le_self_pow₀ hq (Finset.card_pos.mpr hb).ne'
    rw [h2, ← mul_assoc]
    refine le_mul_of_one_le_left h3 ?_
    rw [← div_eq_inv_mul, le_div_iff₀ hq0, one_mul]
    exact h4
  · have ha1 : ¬ (majorant A p 1).admissible p U b := ha
    have ha' : ¬ (majorant A p q).admissible p U b := ha
    rw [if_neg ha1, if_neg ha', mul_zero]

theorem majorant_gas_nonneg (hq : 0 ≤ q) (U : Config G n) : 0 ≤ (majorant A p q).gas p U := by
  unfold Activities.gas
  refine tsum_nonneg fun b => ?_
  unfold Activities.gasOccurrence
  split_ifs
  · exact Finset.prod_nonneg fun i _ => majorant_nonneg hq i U
  · exact le_rfl

/-- The part of the integral that belongs to fields with a large plaquette, with all weights replaced by their suprema. -/
def loud (Q : Rep G n) : ℝ :=
  ∫ U, (if flags Q.p.threshold U = ∅ then 0 else Real.exp (Q.exponent U) * (majorant Q.activities Q.p 1).gas Q.p U) ∂(prior G n)
end YMR110s
#print axioms YMR110s.majorant_gas_scale
#print axioms YMR110s.majorant_gas_nonneg
