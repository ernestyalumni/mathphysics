import ChallengeSpec
import PeriodArithmetic

namespace YangMills

/-- Geometric selection on the very Wilson family having all four public
hierarchy properties. Further strict extraction is harmless. -/
theorem dyadic_period_family {g : GaugeGroup} (C : WilsonFamily g)
    (shape : ∃ M : ℕ, ∀ i, (C.period i).val = 4*(M+i+1))
    (orders : ∀ p : ℕ → ℕ, StrictMono p → ∃ q : ℕ → ℕ, StrictMono q ∧
      ∃ T : Hierarchy C, T.Properties (p ∘ q)) (L : ℕ) (hL : 0 < L) :
    ∃ K : ℕ, ∃ r j : ℕ → ℕ, StrictMono r ∧ StrictMono j ∧
      (∀ k, (C.period (r k)).val = 4*L*2^(K+j k)) ∧
      ∃ T : Hierarchy C, T.Properties r := by
  obtain ⟨M, hm⟩ := shape
  obtain ⟨K,p,hp,hper⟩ := PeriodSelection.dyadic_request M L hL
  obtain ⟨q,hq,T,ht⟩ := orders p hp
  exact ⟨K,p ∘ q,q,hp.comp hq,hq,fun k => (hm _).trans (hper (q k)),T,ht⟩

#print axioms dyadic_period_family
end YangMills
