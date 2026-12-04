import FinalSeed
import YM.Nonperturbative.Continuum

/-!
# The seed-to-band implication on the family that the original existence theorem chooses

`YM.Nonperturbative.continuum` chooses one Wilson family for each simple gauge group and, for
every requested extraction order, a refinement with a limiting table and a record `Spec.Final`.
The implication from the short-side seed to the empty energy band holds for that record.
-/
set_option autoImplicit false
noncomputable section
namespace YM.EveryPhase
open Spec Extraction.Banks GraphWilson
variable {G : Gauge}

theorem funded_band_from_wilson_seed (hG : G.Simple) {β₀ : ℝ} (hβ : 0<β₀) (p : Extraction.Order) :
    ∃ (q : Extraction.Order) (S : Table (Independent.fundedRun hG hβ).family.book)
      (F : Spec.Final (Independent.fundedRun hG hβ).family (p.refine q) S),
      ∀ L : ℕ, 0<L → DyadicPeriods (Independent.fundedRun hG hβ).family (p.refine q) L →
        SeedAtScale (Independent.fundedRun hG hβ).family (p.refine q) L →
        ∀ b : ℝ, (44/45:ℝ)<Real.exp (-(L:ℝ)*b) → F.action.momentum.region (energyBand b)=0 := by
  obtain ⟨-, all⟩ := Nonperturbative.continuum.{0,0} hG hβ
  obtain ⟨q,S,F,-⟩ := all p
  exact ⟨q,S,F,fun _ hL shape seed b hb => final_band_from_wilson_seed F hL shape seed b hb⟩

#print axioms funded_band_from_wilson_seed
end YM.EveryPhase
end
