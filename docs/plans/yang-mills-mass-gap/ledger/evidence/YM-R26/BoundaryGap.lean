import YM.EveryPhase.Projection
import ChamberGap

set_option autoImplicit false
noncomputable section
namespace YM.EveryPhase

open Function Set Filter MeasureTheory Measure Boundary Probe Spec Next.BOUNDARY
open Spectral OS
open scoped NNReal InnerProductSpace

def energyBand (b : ℝ) : Set E4 := {p | 0 < p timeAxis ∧ p timeAxis ≤ b}

lemma measurable_energyBand (b : ℝ) : MeasurableSet (energyBand b) :=
  (isOpen_lt continuous_const Mink.clock_cont).measurableSet.inter
    (isClosed_le Mink.clock_cont continuous_const).measurableSet

variable {G : Gauge} {L : Register G} {S : Table L} (C : Chamber S timeAxis)

/-- A contraction on the vacuum complement excludes an entire positive-energy
band of the source's joint four-momentum PVM. -/
theorem chamber_band_zero (t : ℝ≥0) (q b : ℝ) (hb : q < Real.exp (-(t:ℝ)*b))
    (cut : ∀ y : C.H, inner ℂ C.omega y = 0 → ‖C.flow.E t y‖ ≤ q*‖y‖) :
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
  have ortho : inner ℂ C.omega y = 0 := by
    have ground : P.region zeroE C.omega = C.omega := by
      rw [show P.region zeroE = C.flow.orth from (reflection_projection C.flow).symm]
      exact C.flow.ground.starProjection_eq_self_iff.mpr C.omega0.property
    have py : P.region zeroE y = 0 := by
      dsimp only [y]
      rw [← ContinuousLinearMap.comp_apply, P.joins zeroE_m hI, zeroI, P.none]
      rfl
    calc
      _ = inner ℂ (P.region zeroE C.omega) y := by rw [ground]
      _ = inner ℂ ((P.region zeroE).adjoint C.omega) y := by rw [P.real zeroE_m]
      _ = inner ℂ C.omega ((P.region zeroE) y) := by rw [ContinuousLinearMap.adjoint_inner_left]
      _ = 0 := by rw [py,inner_zero_right]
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
      _ ≤ ‖y‖ * (q*‖y‖) := mul_le_mul_of_nonneg_left (cut y ortho) (norm_nonneg _)
      _ = q*‖y‖^2 := by ring
  change y = 0
  by_contra hn
  exact (not_lt_of_ge (lower.trans upper)) (mul_lt_mul_of_pos_right hb (sq_pos_of_pos (norm_pos_iff.mpr hn)))

variable {F : Family G} {U : Table F.book} {T : Table F.book}
    {X : Wightman U} {R : U.Rotation} {W : Surface U} {s : U.RealSpin}
    {V : Chamber T timeAxis} {J : X.operators.H →L[ℂ] V.H}

/-- The same interval is empty in the actual attached Minkowski momentum PVM. -/
theorem boundary_band_zero (I : Attachment X V J) (H : FieldCore W R s X)
    (t : ℝ≥0) (q b : ℝ) (hb : q < Real.exp (-(t:ℝ)*b))
    (cut : ∀ y : V.H, inner ℂ V.omega y = 0 → ‖V.flow.E t y‖ ≤ q*‖y‖) :
    X.momentum.region (energyBand b) = 0 := by
  ext1 x
  apply (show Injective J from
    (⟨J.toLinearMap,I.acts.scale⟩ : X.operators.H →ₗᵢ[ℂ] V.H).injective)
  rw [I.projections H _ (measurable_energyBand b), chamber_band_zero V t q b hb cut]
  simp

/-- From finite positive-word tests of the mixed table to the actual momentum PVM
of the attached theory at the selected character, through the same resolution. -/
theorem boundary_band_from_mixed_words {B : Table F.book} (C : Chamber B timeAxis)
    {P : Spread C} (res : P.Resolution) (out : res.Out) (ens : res.X → Table F.book)
    (receives : ∀ i, res.receives (ens i) i) (basic : B.Basic) (hom : B.Homogeneous)
    (i : res.X) (D : Chamber (ens i) timeAxis) (K : X.operators.H →L[ℂ] D.H)
    (att : Attachment X D K) (core : FieldCore W R s X)
    (t : ℝ≥0) (q b : ℝ) (hq : 0 ≤ q) (h1 : q < 1) (hb : q < Real.exp (-(t:ℝ)*b))
    (words : ∀ z : Future F.book timeAxis →₀ ℂ, let x := C.GNS.stems z
      (inner ℂ x (C.flow.E (t+t) x)).re - ‖inner ℂ C.omega x‖^2 ≤
        q^2*(‖x‖^2 - ‖inner ℂ C.omega x‖^2)) : X.momentum.region (energyBand b) = 0 := by
  have one := C.cutoff_unique_heat basic t q hq h1 words
  have agree := res.selected_words_of_unique out one ens receives hom i
  exact boundary_band_zero (F := F) att core t q b hb (C.selected_contraction D agree t q hq words)

#print axioms boundary_band_from_mixed_words
#print axioms chamber_band_zero
#print axioms boundary_band_zero
end YM.EveryPhase
