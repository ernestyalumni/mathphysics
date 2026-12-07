import BoundaryGap

set_option autoImplicit false
noncomputable section
namespace YM.EveryPhase
open Function Set Filter MeasureTheory Measure Boundary Probe Spec Next.BOUNDARY
open Spectral OS
open scoped NNReal InnerProductSpace

variable {G : Gauge} {L : Register G} {S : Table L} (C : Chamber S timeAxis)

/-- The actual autocorrelation of one future word in the native chamber. -/
def oneCorrelation (w : Future L timeAxis) (u : ℝ≥0) : ℝ :=
  (inner ℂ (C.GNS.plant w) (C.flow.E u (C.GNS.plant w))).re

lemma oneCorrelation_eq (w : Future L timeAxis) (u : ℝ≥0) :
    oneCorrelation C w u = (S.gram timeAxis w.val (travel w u).val).re := by
  rw [oneCorrelation, ← C.atBirth, C.GNS.measure]

private lemma boltz_add (s t : ℝ≥0) (p : E4) : boltz (s+t) p = boltz s p * boltz t p := by
  simp only [boltz, NNReal.coe_add, neg_add, add_mul, Real.exp_add]

private lemma boltz_step (n : ℕ) (t : ℝ≥0) (p : E4) : boltz (n • t) p = boltz t p ^ n := by
  simp only [boltz, nsmul_eq_mul, NNReal.coe_mul, NNReal.coe_natCast, ← Real.exp_nat_mul]
  congr 1
  ring

/-- An eventual rate estimate on one actual word kills its projection into
the prescribed positive band. The prefactor may depend on that word. -/
theorem one_word_band_of_eventually (w : Future L timeAxis) (t d : ℝ≥0)
    (ht : 0 < t) (q b K : ℝ) (hq : 0 ≤ q) (hb : q < Real.exp (-(t:ℝ)*b))
    (bounds : ∀ᶠ n : ℕ in atTop, oneCorrelation C w (d+n • t) -
      oneCorrelation C w (d+n • t+t) ≤ K*q^n) :
    C.flow.ℚmeasure.region (energyBand b) (C.GNS.plant w) = 0 := by
  apply (C.flow.ℚmeasure.null_pair (measurable_energyBand b) _).mp
  let μ := C.flow.ℚmeasure.diagonal (C.GNS.plant w)
  let r := Real.exp (-(t:ℝ)*b)
  have hr : 0 < r := Real.exp_pos _
  let f := fun p : E4 => boltz d p - boltz (d+t) p
  let g := (energyBand b).indicator f
  have hi (s : ℝ≥0) : Integrable (boltz s) μ := boltz_int μ (C.flow.bright _) s
  have fi : Integrable f μ := (hi d).sub (hi (d+t))
  have gi : Integrable g μ := fi.indicator (measurable_energyBand b)
  have decomp (p : E4) : f p = boltz d p * (1-boltz t p) := by
    simp only [f,boltz_add]
    ring
  have fpos (p : E4) (hp : 0 < p timeAxis) : 0 < f p := by
    rw [decomp]
    exact mul_pos (Real.exp_pos _) (sub_pos.mpr (Real.exp_lt_one_iff.mpr (mul_neg_of_neg_of_pos (neg_lt_zero.mpr (show (0:ℝ)<t from ht)) hp)))
  have gp (p : E4) : 0 ≤ g p := by
    by_cases hp : p ∈ energyBand b
    · simpa [g, hp] using (fpos p hp.1).le
    · simp [g,hp]
  have f_nonneg : ∀ᵐ p ∂μ, 0 ≤ f p := by
    filter_upwards [C.flow.bright (C.GNS.plant w)] with p hp
    rw [decomp]
    exact mul_nonneg (Real.exp_pos _).le (sub_nonneg.mpr (Real.exp_le_one_iff.mpr (mul_nonpos_of_nonpos_of_nonneg (neg_nonpos.mpr t.property) hp)))
  have upper : ∀ᶠ n : ℕ in atTop, r^n * (∫ p, g p ∂μ) ≤ K*q^n := by
    filter_upwards [bounds] with n hK
    have ba := congrArg Complex.re (boltzmann C.flow (C.GNS.plant w) (d+n • t))
    have bb := congrArg Complex.re (boltzmann C.flow (C.GNS.plant w) (d+n • t+t))
    change oneCorrelation C w _ = ∫ p, boltz _ p ∂μ at ba bb
    rw [ba,bb,← integral_sub (hi _) (hi _)] at hK
    apply le_trans _ hK
    rw [← integral_const_mul]
    apply integral_mono_ae (gi.const_mul _) ((hi _).sub (hi _))
    filter_upwards [f_nonneg] with p hp
    have product : boltz (d+n • t) p - boltz (d+n • t+t) p = boltz t p ^ n * f p := by
      simp only [f,boltz_add,boltz_step]
      ring
    change r^n * g p ≤ boltz (d+n • t) p - boltz (d+n • t+t) p
    rw [product]
    by_cases h : p ∈ energyBand b
    · have hrx : r ≤ boltz t p := Real.exp_le_exp.mpr
          (mul_le_mul_of_nonpos_left h.2 (neg_nonpos.mpr t.property))
      simpa only [g,indicator_of_mem h] using mul_le_mul_of_nonneg_right (pow_le_pow_left₀ hr.le hrx n) hp
    · simp only [g,indicator_of_notMem h,mul_zero]
      exact mul_nonneg (pow_nonneg (Real.exp_pos _).le _) hp
  have negligible : ∀ᶠ n : ℕ in atTop, (∫ p, g p ∂μ) ≤ K*(q/r)^n := by
    filter_upwards [upper] with n hn
    rw [div_pow, ← mul_div_assoc, le_div_iff₀ (pow_pos hr n), mul_comm]
    exact hn
  have decay := tendsto_pow_atTop_nhds_zero_of_lt_one (div_nonneg hq hr.le) ((div_lt_one hr).mpr hb)
  have gz : (∫ p, g p ∂μ) = 0 := by
    refine le_antisymm ?_ (integral_nonneg gp)
    simpa only [mul_zero] using ge_of_tendsto (decay.const_mul K) negligible
  have gae := (integral_eq_zero_iff_of_nonneg_ae (Eventually.of_forall gp) gi).mp gz
  have excluded : ∀ᵐ p ∂μ, p ∉ energyBand b := by
    filter_upwards [gae] with p hp h
    have hh : f p = 0 := by simpa [g,h] using hp
    exact (fpos p h.1).ne' hh
  change μ (energyBand b) = 0
  simpa only [ae_iff, not_not, setOf_mem_eq] using excluded

/-- One exponential upper bound per word, with its own prefactor, eliminates
a band for the entire OS space. No common word prefactor is assumed. -/
theorem word_difference_band (t d : ℝ≥0) (ht : 0 < t) (q b : ℝ) (hq : 0 ≤ q)
    (hb : q < Real.exp (-(t:ℝ)*b))
    (words : ∀ w : Future L timeAxis, ∃ K : ℝ, ∀ n : ℕ,
      oneCorrelation C w (d+n • t) - oneCorrelation C w (d+n • t+t) ≤ K*q^n) :
    C.flow.ℚmeasure.region (energyBand b) = 0 := by
  apply C.GNS.by_bud
  intro w
  change C.flow.ℚmeasure.region (energyBand b) (C.GNS.plant w) = 0
  obtain ⟨K,hK⟩ := words w
  exact one_word_band_of_eventually C w t d ht q b K hq hb (Eventually.of_forall hK)

variable {F : Family G} {U : Table F.book} {T : Table F.book}
    {X : Wightman U} {R : U.Rotation} {W : Surface U} {s : U.RealSpin}
    {V : Chamber T timeAxis} {J : X.operators.H →L[ℂ] V.H}

/-- The same one-word test removes a band of the attached Minkowski momentum PVM. -/
theorem attached_word_difference_band (I : Attachment X V J) (H : FieldCore W R s X)
    (t d : ℝ≥0) (ht : 0 < t) (q b : ℝ) (hq : 0 ≤ q) (hb : q < Real.exp (-(t:ℝ)*b))
    (words : ∀ w : Future F.book timeAxis, ∃ K : ℝ, ∀ n : ℕ,
      oneCorrelation V w (d+n • t) - oneCorrelation V w (d+n • t+t) ≤ K*q^n) :
    X.momentum.region (energyBand b) = 0 := by
  ext1 x
  apply (show Injective J from
    (⟨J.toLinearMap,I.acts.scale⟩ : X.operators.H →ₗᵢ[ℂ] V.H).injective)
  rw [I.projections H _ (measurable_energyBand b), word_difference_band V t d ht q b hq hb words]
  simp

#print axioms one_word_band_of_eventually
#print axioms oneCorrelation_eq
#print axioms word_difference_band
#print axioms attached_word_difference_band
end YM.EveryPhase
