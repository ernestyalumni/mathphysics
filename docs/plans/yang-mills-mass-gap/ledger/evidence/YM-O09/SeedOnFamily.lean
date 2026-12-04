import PeriodAudit
import DyadicOrder
import FinalSeed

/-!
# The seed alone, on one family of the original construction

`PeriodAudit` is the companion that the R25 generator produces from the pinned sources: the
original existence proof with the period formula `4(M+i+1)` carried along. On its Wilson family
the period hypothesis of the seed theorem is met by a suitable order, the original record
`Spec.Final` exists on a refinement of that order, and the hypothesis survives the refinement.
What is left is the short-side seed.
-/
set_option autoImplicit false
noncomputable section
namespace YM.EveryPhase
open Spec Extraction.Banks GraphWilson
variable {G : Gauge}

/-- For every simple gauge group and every positive `L` there are, on the Wilson family of the
period-audited original construction, an extraction order with dyadic periods, a limiting table
and the original record `Spec.Final`, such that the short-side seed at physical length `L`
empties the band `0 < E ≤ b` of the reconstructed Wightman theory for every `b < log(45/44)/L`. -/
theorem seed_band_on_period_family (hG : G.Simple) {β₀ : ℝ} (hβ : 0<β₀) {L : ℕ} (hL : 0<L) :
    ∃ (f : Extraction.Order)
      (S : Table (Independent.constructionRunPeriod hG hβ).choose.family.book)
      (F : Spec.Final (Independent.constructionRunPeriod hG hβ).choose.family f S),
      DyadicPeriods (Independent.constructionRunPeriod hG hβ).choose.family f L ∧
      (SeedAtScale (Independent.constructionRunPeriod hG hβ).choose.family f L →
        ∀ b : ℝ, (44/45:ℝ)<Real.exp (-(L:ℝ)*b) → F.action.momentum.region (energyBand b)=0) := by
  obtain ⟨shape,-,all⟩ := Nonperturbative.continuumPeriods.{0,0} hG hβ
  obtain ⟨per,dy⟩ := dyadic_order_of_shape shape Extraction.Sequence.full hL
  obtain ⟨q,S,F,-⟩ := all (Extraction.Order.mk Extraction.Sequence.full per)
  exact ⟨_,S,F,dy.refine q,fun seed b hb =>
    final_band_from_wilson_seed F hL (dy.refine q) seed b hb⟩

#print axioms seed_band_on_period_family
end YM.EveryPhase
end
