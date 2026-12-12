import StrictWilson

/-!
The independent binding check deliberately spells out both integrals.
No strength of the lower flux bound is assumed.
-/
set_option autoImplicit false
set_option maxHeartbeats 1400000
noncomputable section
namespace YM.GraphWilson.Seam.Audit

open MeasureTheory YM.Lattice YM.Slice Next.Foundations YMA07 YMA08
open scoped Topology BigOperators Classical Matrix.Norms.Frobenius ComplexOrder

def base (β : ℝ) (x : Box) : ℝ :=
  (∫ U : FullField (sides x) SUtwo,
    ((Real.exp (-β * spaceEnergy U) : ℝ) : ℂ) ∂fullLaw (sides x) SUtwo).re

def marked (β : ℝ) (x : Box) : ℝ :=
  (∫ U : FullField (sides x) SUtwo,
    ((Real.exp (-β * (spaceEnergy U +
        ∑ p : Vertex (sides x), if p 0 = 0 ∧ p 1 = 0 then
          2 * (1 - SUtwo.price (loop U p 0 1)) else 0)) : ℝ) : ℂ)
     ∂fullLaw (sides x) SUtwo).re

theorem strict_integrals {β : ℝ} (hb : 0 < β) (x : Box) (hx : PositiveBox x) :
    0 < marked β x ∧ marked β x < base β x :=
  ⟨positive_V SUtwo β x hx, strict_su_two hb x hx⟩

theorem paired_integrals {β : ℝ} (hb : 0 ≤ β) (x : Box) :
    Nonempty (PairedWilsonTrace (base β) (marked β) x 0) :=
  su_two_paired hb x

theorem both_inputs {β : ℝ} (hb : 0 < β) :
    YMR112W.Hyp (lifted (base β)) ∧
    YMR118.Hyp (lifted (base β)) (lifted (marked β))
      (physicalFlux (base β) (marked β)) :=
  su_two_hyp hb

theorem flux_open_unit {β : ℝ} (hb : 0 < β) (a b c d : ℕ)
    (ha : 0 < a) (hb' : 0 < b) (hc : 0 < c) (hd : 0 < d) :
    0 < physicalFlux (base β) (marked β) a b c d ∧
    physicalFlux (base β) (marked β) a b c d < 1 := by
  have hx : PositiveBox (YMA08.rect a b c d) := YMA08.rect_pos.mpr ⟨ha, hb', hc, hd⟩
  obtain ⟨hv, hs⟩ := strict_integrals hb _ hx
  have hp := add_pos (lt_trans hv hs) hv
  simp only [physicalFlux, YMA08.extend, hx, ↓reduceIte]
  exact ⟨div_pos (sub_pos.mpr hs) hp, (div_lt_one hp).mpr (by linarith only [hv])⟩

#print axioms strict_integrals
#print axioms paired_integrals
#print axioms both_inputs
#print axioms flux_open_unit
end YM.GraphWilson.Seam.Audit
end
