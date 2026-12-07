import BoundaryGap
import ChamberFourTime

set_option autoImplicit false
noncomputable section
namespace YM.EveryPhase
open Function Set Filter MeasureTheory Measure Boundary Probe Spec Next.BOUNDARY
open Spectral OS
open scoped NNReal InnerProductSpace

variable {G : Gauge} {L : Register G} {S : Table L} (C : Chamber S timeAxis)

/-- The four-time estimate excludes a positive-energy band for the actual
November joint PVM even in a chamber with a multidimensional ground space. -/
theorem four_time_chamber_band (t delay : ℝ≥0) (ht : 0 < t) (q b : ℝ)
    (hq : 0 ≤ q) (h1 : q ≤ 1) (hb : q < Real.exp (-(t:ℝ)*b))
    (words : ∀ z : Future L timeAxis →₀ ℂ,
      0 ≤ q*C.wordCorrelation delay z - (2*q+1)*C.wordCorrelation (delay+t) z +
        (q+2)*C.wordCorrelation (delay+2 • t) z - C.wordCorrelation (delay+3 • t) z) :
    C.flow.ℚmeasure.region (energyBand b) = 0 := by
  let P := C.flow.ℚmeasure
  let I := energyBand b
  have hI : MeasurableSet I := measurable_energyBand b
  ext1 x
  let y := P.region I x
  have zeroI : zeroE ∩ I = ∅ := by
    apply Set.eq_empty_iff_forall_notMem.mpr
    rintro p ⟨h0,hi⟩
    exact hi.1.ne' h0
  have groundZero : C.flow.orth y = 0 := by
    rw [reflection_projection C.flow]
    change P.region zeroE (P.region I x) = 0
    rw [← ContinuousLinearMap.comp_apply, P.joins zeroE_m hI, zeroI, P.none]
    rfl
  have contracted : ‖C.flow.E t y‖ ≤ q * ‖y‖ := by
    simpa only [one_nsmul, zero_add, groundZero, sub_zero, pow_one] using
      C.shifted_ground_decay t delay ht q hq h1 words 1 0 y
  have support : ∀ᵐ p ∂P.diagonal y, p ∈ I := by
    rw [ae_iff]
    change P.diagonal y Iᶜ = 0
    apply (P.null_pair hI.compl y).mpr
    dsimp only [y]
    rw [← ContinuousLinearMap.comp_apply,P.joins hI.compl hI,compl_inter_self,P.none]
    rfl
  have mass : (P.diagonal y).real univ = ‖y‖^2 := by
    rw [P.same MeasurableSet.univ,P.all,ContinuousLinearMap.id_apply]
  have integ := boltz_int (P.diagonal y) (C.flow.bright y) t
  have lower : Real.exp (-(t:ℝ)*b) * ‖y‖^2 ≤ ∫ p, boltz t p ∂P.diagonal y := by
    have pointwise : ∀ᵐ p ∂P.diagonal y, Real.exp (-(t:ℝ)*b) ≤ boltz t p := by
      filter_upwards [support] with p hp
      exact Real.exp_le_exp.mpr (mul_le_mul_of_nonpos_left hp.2 (neg_nonpos.mpr t.property))
    have ha := integral_mono_ae (integrable_const (Real.exp (-(t:ℝ)*b))) integ pointwise
    simpa only [integral_const, smul_eq_mul, mass, mul_comm (‖y‖^2)] using ha
  have upper : (∫ p, boltz t p ∂P.diagonal y) ≤ q*‖y‖^2 := by
    have hp := congrArg Complex.re (boltzmann C.flow y t)
    calc
      _ = (inner ℂ y (C.flow.E t y)).re := hp.symm
      _ ≤ ‖y‖ * ‖C.flow.E t y‖ := (Complex.re_le_norm _).trans (norm_inner_le_norm _ _)
      _ ≤ ‖y‖ * (q*‖y‖) := mul_le_mul_of_nonneg_left contracted (norm_nonneg _)
      _ = q*‖y‖^2 := by ring
  change y = 0
  by_contra hn
  exact (not_lt_of_ge (lower.trans upper)) (mul_lt_mul_of_pos_right hb (sq_pos_of_pos (norm_pos_iff.mpr hn)))

variable {F : Family G} {U : Table F.book} {T : Table F.book}
    {X : Wightman U} {R : U.Rotation} {W : Surface U} {s : U.RealSpin}
    {V : Chamber T timeAxis} {J : X.operators.H →L[ℂ] V.H}

/-- Transfer through the source spectral attachment to its Minkowski PVM. -/
theorem four_time_attached_band (I : Attachment X V J) (H : FieldCore W R s X)
    (t delay : ℝ≥0) (ht : 0 < t) (q b : ℝ) (hq : 0 ≤ q) (h1 : q ≤ 1)
    (hb : q < Real.exp (-(t:ℝ)*b))
    (words : ∀ z : Future F.book timeAxis →₀ ℂ,
      0 ≤ q*V.wordCorrelation delay z - (2*q+1)*V.wordCorrelation (delay+t) z +
        (q+2)*V.wordCorrelation (delay+2 • t) z - V.wordCorrelation (delay+3 • t) z) :
    X.momentum.region (energyBand b) = 0 := by
  ext1 x
  apply (show Injective J from
    (⟨J.toLinearMap,I.acts.scale⟩ : X.operators.H →ₗᵢ[ℂ] V.H).injective)
  rw [I.projections H _ (measurable_energyBand b), four_time_chamber_band V t delay ht q b hq h1 hb words]
  simp

#print axioms four_time_chamber_band
#print axioms four_time_attached_band
end YM.EveryPhase
