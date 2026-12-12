import TripleTest

/-! Positive word measures with all energies measured in the assumed time
unit. This module constructs neither physical words nor their measures. -/
set_option autoImplicit false
set_option maxHeartbeats 2500000
noncomputable section
namespace YMR139
open Filter Set MeasureTheory Measure YM YMR134S
open scoped NNReal Topology

def factor (t : ℝ) (E : ℝ≥0) := Real.exp (-t * (E : ℝ))

def weight (t : ℝ) (j : ℕ) (E : ℝ≥0) := factor t E ^ j * (1 - factor t E)

def diff (ν : Measure ℝ≥0) (t : ℝ) (j : ℕ) := ∫ E, weight t j E ∂ν

variable {t q : ℝ} (ν : Measure ℝ≥0) [IsFiniteMeasure ν]

theorem factor_range (ht : 0 < t) (E : ℝ≥0) :
    0 < factor t E ∧ factor t E ≤ 1 := by
  refine ⟨Real.exp_pos _, Real.exp_le_one_iff.mpr ?_⟩
  exact mul_nonpos_of_nonpos_of_nonneg (neg_nonpos.mpr ht.le) E.coe_nonneg

theorem weight_nn (ht : 0 < t) (j : ℕ) (E : ℝ≥0) : 0 ≤ weight t j E :=
  mul_nonneg (pow_nonneg (factor_range ht E).1.le _) (sub_nonneg.mpr (factor_range ht E).2)

theorem weight_int (ht : 0 < t) (j : ℕ) : Integrable (weight t j) ν := by
  have hc : Continuous (weight t j) := by unfold weight factor; fun_prop
  apply (integrable_const (μ := ν) (1:ℝ)).mono' hc.aestronglyMeasurable
  filter_upwards with E
  rw [Real.norm_of_nonneg (weight_nn ht j E)]
  obtain ⟨low, high⟩ := factor_range ht E
  exact (mul_le_of_le_one_left (sub_nonneg.mpr high) (pow_le_one₀ low.le high)).trans
    (sub_le_self _ low.le)

theorem diff_convex (ht : 0 < t) (j : ℕ) :
    diff ν t (j+1)^2 ≤ diff ν t j * diff ν t (j+2) := by
  refine convex_mean ν (weight t) (weight_int ν ht) (weight_nn ht) ?_ j
  intro n E
  unfold weight
  rw [pow_succ _ (n+1), pow_succ _ n]
  exact le_of_eq (by ring)

/-- An atom of the measure at zero contributes nothing to a difference.
The strictly positive part of the closed upper band is tested by the
positive factor 1-exp(-tE) on that very set. -/
theorem exclude_interval (ht : 0 < t) (hq : 0 ≤ q)
    (step : ∀ j, diff ν t (j+1) ≤ q * diff ν t j)
    (b : ℝ≥0) (hb : q < factor t b) : ν (Ioc 0 b) = 0 := by
  let U := Ioc (0 : ℝ≥0) b
  let f := weight t 0
  have fw : ∀ E, 0 ≤ f E := weight_nn ht 0
  have fi : Integrable f ν := weight_int ν ht 0
  have decay (j : ℕ) : diff ν t j ≤ diff ν t 0 * q^j := by
    induction j with
    | zero => simp
    | succ j ih =>
      rw [pow_succ]
      exact (step j).trans ((mul_le_mul_of_nonneg_left ih hq).trans_eq (by ring))
  let a := ∫ E in U, f E ∂ν
  have r := (factor_range ht b).1
  have low (j : ℕ) : factor t b ^ j * a ≤ diff ν t j := by
    calc
      _ = ∫ E in U, factor t b ^ j * f E ∂ν := (integral_const_mul _ _).symm
      _ ≤ ∫ E in U, weight t j E ∂ν := by
        apply setIntegral_mono_on (fi.integrableOn.const_mul _)
          (weight_int ν ht j).integrableOn measurableSet_Ioc
        intro E hE
        have h : (E:ℝ) ≤ (b:ℝ) := hE.2
        have m : factor t b ≤ factor t E :=
          Real.exp_le_exp.mpr (mul_le_mul_of_nonpos_left h (neg_nonpos.mpr ht.le))
        simpa only [f, weight, pow_zero, one_mul] using
          mul_le_mul_of_nonneg_right (pow_le_pow_left₀ r.le m j) (fw E)
      _ ≤ _ := setIntegral_le_integral (weight_int ν ht j) (ae_of_all ν (weight_nn ht j))
  have small (j : ℕ) : a ≤ diff ν t 0 * (q / factor t b)^j := by
    rw [div_pow, ← mul_div_assoc, le_div_iff₀ (pow_pos r j), mul_comm a]
    exact (low j).trans (decay j)
  have lim := tendsto_pow_atTop_nhds_zero_of_lt_one (div_nonneg hq r.le)
    ((div_lt_one r).mpr hb)
  have az : a = 0 := by
    have up : a ≤ 0 := by
      simpa only [mul_zero] using ge_of_tendsto' (lim.const_mul (diff ν t 0)) small
    exact le_antisymm up (integral_nonneg fw)
  have he := (integral_eq_zero_iff_of_nonneg_ae (ae_of_all (ν.restrict U) fw)
    fi.integrableOn).mp az
  have empty : ∀ᵐ _ ∂(ν.restrict U), False := by
    filter_upwards [he, ae_restrict_mem (μ := ν) (show MeasurableSet U from measurableSet_Ioc)]
      with E hz hm
    have pos : 0 < (E : ℝ) := hm.1
    have lt : factor t E < 1 :=
      Real.exp_lt_one_iff.mpr (mul_neg_of_neg_of_pos (neg_neg_of_pos ht) pos)
    have fp : 0 < f E := by simpa only [f, weight, pow_zero, one_mul] using sub_pos.mpr lt
    exact fp.ne' hz
  simpa [U] using ae_iff.mp empty

variable {Γ I : Type*} {F : Filter Γ} {H : Gauge} {β : Γ → ℝ}
    {n M P : Γ → ℕ} {L : ℕ}
    [TopologicalSpace I] [MeasurableSpace I] [BorelSpace I]

/-- Sparse matching of integrated differences excludes a band for every
member of the family of supplied positive spectral measures. -/
theorem every_measure_band (hL : 0 < L) (hM : Tendsto M F atTop)
    (hP : Tendsto P F atTop) (period : ∀ᶠ r in F, 2*n r = P r*M r)
    (seed : RawSeed F H β (fun r => L*M r))
    (μ : Measure I) [IsFiniteMeasure μ] [μ.IsOpenPosMeasure]
    (σ : I → Measure ℝ≥0) [∀ i, IsFiniteMeasure (σ i)]
    (cont : ∀ j, Continuous (fun i => diff (σ i) (2*L) j))
    (hi : ∀ j, Integrable (fun i => diff (σ i) (2*L) j) μ)
    (data : Sparse F H β n M P L (fun j => ∫ i, diff (σ i) (2*L) j ∂μ))
    (b : ℝ≥0) (hb : (99/100:ℝ)^2 < Real.exp (-(2*L:ℝ) * b)) :
    ∀ i, σ i (Ioc 0 b) = 0 := by
  have ht : (0:ℝ) < 2*L := by positivity
  have step := sparse_character hL hM hP period seed μ
    (fun j i => diff (σ i) (2*L) j) cont hi
    (fun j _ => integral_nonneg (weight_nn ht j)) (fun j i => diff_convex (σ i) ht j) data
  exact fun i => exclude_interval (σ i) ht (sq_nonneg _) (fun j => step j i) b hb

#print axioms factor_range
#print axioms weight_nn
#print axioms weight_int
#print axioms diff_convex
#print axioms exclude_interval
#print axioms every_measure_band
end YMR139
end
