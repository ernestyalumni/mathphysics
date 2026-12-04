import WilsonSeedBand
import PeriodArithmetic

/-!
# The period hypothesis of the seed theorem can be met and survives refinement

`DyadicPeriods C order L` asks that the periods along `order.per` are eventually `2·2^j·L` with
`j → ∞`. The original existence theorem returns its record `Spec.Final` on a refinement of the
requested order, so the hypothesis has to pass to refinements; and on a family whose periods are
all multiples of four from some point on, a period sequence with this property exists for every
positive `L`.
-/
set_option autoImplicit false
noncomputable section
namespace YM.GraphWilson
open Filter
variable {G : Gauge}

/-- Dyadic periods survive every refinement of the extraction order. -/
theorem DyadicPeriods.refine {C : Family G} {p : Extraction.Order} {L : ℕ}
    (h : DyadicPeriods C p L) (q : Extraction.Order) : DyadicPeriods C (p.refine q) L := by
  obtain ⟨j,hj,hp⟩ := h
  unfold DyadicPeriods
  exact ⟨j ∘ q.per,hj.comp q.per.cofinal,q.per.cofinal.eventually hp⟩

/-- If the periods of the family are `4(M+i+1)`, then for every positive `L` and every mesh
sequence there is a period sequence along which the periods are `2·2^(K+k+1)·L`. -/
theorem dyadic_order_of_shape {C : Family G}
    (shape : ∃ M : ℕ, ∀ i, (C.S.period i).val = 4*(M+i+1))
    (mesh : Extraction.Sequence) {L : ℕ} (hL : 0<L) :
    ∃ per : Extraction.Sequence, DyadicPeriods C (Extraction.Order.mk mesh per) L := by
  obtain ⟨M,hM⟩ := shape
  obtain ⟨K,p,hp,hper⟩ := YangMills.PeriodSelection.dyadic_request M L hL
  refine ⟨⟨p,hp⟩,?_⟩
  unfold DyadicPeriods
  refine ⟨fun k => K+k+1,?_,Eventually.of_forall fun k => ?_⟩
  · exact tendsto_atTop_mono (f := id) (fun k => Nat.le_succ_of_le (Nat.le_add_left k K)) tendsto_id
  · show (C.S.period (p k)).val = 2*2^(K+k+1)*L
    rw [hM,hper,pow_succ]
    ring

#print axioms DyadicPeriods.refine
#print axioms dyadic_order_of_shape
end YM.GraphWilson
end
