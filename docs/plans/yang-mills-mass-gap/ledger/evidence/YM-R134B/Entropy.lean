import Realization

/-!
An elementary entropy inequality on a probability space. The event
that all links are near identity will provide the partition lower bound.
-/
set_option autoImplicit false
set_option maxHeartbeats 1800000
noncomputable section
namespace YMR134B

open Set Function Filter Matrix MeasureTheory YM YM.Lattice YM.Slice YM.GraphWilson YM.TimeKernel
open scoped Topology BigOperators Classical ComplexOrder Matrix.Norms.Frobenius

namespace Cold

theorem entropy {Ω : Type*} [MeasurableSpace Ω] (μ : Measure Ω) [IsProbabilityMeasure μ]
    (S : Ω → ℝ) (β C : ℝ)
    (hi : Integrable (fun x => Real.exp (-β * S x)) μ)
    (hs : Integrable (fun x => S x * Real.exp (-β * S x)) μ)
    (lower : Real.exp (-C) ≤ ∫ x, Real.exp (-β * S x) ∂μ) :
    β * (∫ x, S x * Real.exp (-β * S x) ∂μ) ≤ C * (∫ x, Real.exp (-β * S x) ∂μ) := by
  have point : (fun x => β * (S x * Real.exp (-β*S x))) ≤
      fun x => (C-1) * Real.exp (-β*S x) + Real.exp (-C) := by
    intro x
    have h := mul_le_mul_of_nonneg_right (Real.add_one_le_exp (β*S x-C))
      (Real.exp_pos (-β*S x)).le
    rw [← Real.exp_add,show β*S x-C + -β*S x = -C by ring] at h
    linarith only [h]
  have h := integral_mono (hs.const_mul β) ((hi.const_mul (C-1)).add (integrable_const _)) point
  dsimp only [Pi.add_apply] at h
  rw [integral_add (hi.const_mul _) (integrable_const _), integral_const_mul,
    integral_const_mul, integral_const, probReal_univ, one_smul] at h
  linarith only [h,lower]

theorem event_lower {Ω : Type*} [MeasurableSpace Ω] (μ : Measure Ω) [IsProbabilityMeasure μ]
    (S : Ω → ℝ) {β : ℝ} (bp : 0 ≤ β)
    (hi : Integrable (fun x => Real.exp (-β * S x)) μ)
    (s : Set Ω) (meas : MeasurableSet s) (cap : ℝ) (low : ∀ x ∈ s, S x ≤ cap) :
    μ.real s * Real.exp (-β*cap) ≤ ∫ x, Real.exp (-β * S x) ∂μ := by
  apply le_trans _ (setIntegral_le_integral (s := s) hi
    (Eventually.of_forall fun _ => (Real.exp_pos _).le))
  have h := setIntegral_mono_on (integrable_const (Real.exp (-β*cap))) hi.integrableOn meas
    (fun x hx => Real.exp_le_exp.mpr (mul_le_mul_of_nonpos_left (low x hx) (neg_nonpos.mpr bp)))
  simpa only [setIntegral_const,smul_eq_mul] using h

#print axioms entropy
#print axioms event_lower
end Cold
end YMR134B
end
