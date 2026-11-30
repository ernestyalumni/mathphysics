import Mathlib

namespace YMFormal
open MeasureTheory

/-- A continuous nonnegative response cannot be hidden at a measure-zero phase
when every nonempty open set has positive measure. -/
theorem phase_response_zero {X : Type*} [TopologicalSpace X] [MeasurableSpace X]
    (μ : Measure X) [μ.IsOpenPosMeasure] (f : X → ℝ)
    (hn : 0 ≤ f) (hc : Continuous f) (hi : Integrable f μ)
    (hz : ∫ x, f x ∂μ = 0) : ∀ x, f x = 0 := by
  have ha := (integral_eq_zero_iff_of_nonneg hn hi).mp hz
  have he : f = 0 := Measure.eq_of_ae_eq ha hc continuous_zero
  exact fun x => congrFun he x

/-- A bounded energy filter vanishes as an operator in every phase if its averaged
squared response vanishes for each member of a common dense test family. The
Hilbert spaces may vary with the phase. -/
theorem phase_filter_zero {X ι : Type*} [TopologicalSpace X] [MeasurableSpace X]
    (μ : Measure X) [μ.IsOpenPosMeasure] (E : X → Type*)
    [∀ x, NormedAddCommGroup (E x)] [∀ x, NormedSpace ℂ (E x)]
    (filterOp : ∀ x, E x →L[ℂ] E x) (word : ∀ x, ι → E x)
    (hd : ∀ x, Dense (Set.range (word x)))
    (hc : ∀ i, Continuous (fun x => ‖filterOp x (word x i)‖^2))
    (hi : ∀ i, Integrable (fun x => ‖filterOp x (word x i)‖^2) μ)
    (hz : ∀ i, ∫ x, ‖filterOp x (word x i)‖^2 ∂μ = 0) : ∀ x, filterOp x = 0 := by
  have hw (x : X) (i : ι) : filterOp x (word x i) = 0 := by
    have h := phase_response_zero μ _ (fun y => sq_nonneg _) (hc i) (hi i) (hz i) x
    simpa using h
  intro x
  have he : (fun v => filterOp x v) = (fun _ => (0 : E x)) := by
    apply Continuous.ext_on (hd x) (filterOp x).continuous continuous_const
    rintro _ ⟨i,rfl⟩
    exact hw x i
  ext v
  exact congrFun he v

/-- An interval strictly above a proposed spectral edge has zero mass if its
positive lower moment estimate and the global upper estimate hold at every order.
The application takes b = (1-s) times the spectral mass of [r,s]. -/
theorem phase_moment_interval_zero {b C q r : ℝ} (hb : 0 ≤ b) (hq : 0 ≤ q)
    (hr : q < r) (h : ∀ m : ℕ, b * r^m ≤ C * q^m) : b = 0 := by
  have hrpos : 0 < r := lt_of_le_of_lt hq hr
  have hdec := tendsto_pow_atTop_nhds_zero_of_lt_one (div_nonneg hq hrpos.le)
    ((div_lt_one hrpos).mpr hr)
  have hlim : Filter.Tendsto (fun m : ℕ => C * (q/r)^m) Filter.atTop (nhds 0) := by
    simpa using hdec.const_mul C
  apply le_antisymm _ hb
  apply ge_of_tendsto hlim
  filter_upwards with m
  rw [div_pow, ← mul_div_assoc, le_div_iff₀ (pow_pos hrpos m)]
  exact h m

/-- The doubly excited contribution to a positive thermal two-point trace is
bounded by the full-period excited trace times the row and column sum bound.
For a bounded insertion the latter can be its squared operator norm. -/
theorem thermal_excited_block_le {ι : Type*} [Fintype ι] (w : ι → ℝ) (a : ι → ι → ℝ)
    (K θ : ℝ) (hθ : 0 ≤ θ) (hθ' : θ ≤ 1) (hw : ∀ i, 0 ≤ w i)
    (ha : ∀ i j, 0 ≤ a i j) (hr : ∀ i, ∑ j, a i j ≤ K)
    (hc : ∀ j, ∑ i, a i j ≤ K) :
    (∑ i, ∑ j, w i ^ (1-θ) * w j ^ θ * a i j) ≤ K * ∑ i, w i := by
  have hA : (∑ i, ∑ j, w i * a i j) ≤ K * ∑ i, w i := by
    calc
      (∑ i, ∑ j, w i * a i j) = ∑ i, w i * (∑ j, a i j) := by
        simp only [Finset.mul_sum]
      _ ≤ ∑ i, w i * K := by
        apply Finset.sum_le_sum
        intro i hi
        exact mul_le_mul_of_nonneg_left (hr i) (hw i)
      _ = K * ∑ i, w i := by
        rw [← Finset.sum_mul]
        ring
  have hB : (∑ i, ∑ j, w j * a i j) ≤ K * ∑ i, w i := by
    calc
      (∑ i, ∑ j, w j * a i j) = ∑ j, ∑ i, w j * a i j := by
        rw [Finset.sum_comm]
      _ = ∑ j, w j * (∑ i, a i j) := by
        simp only [Finset.mul_sum]
      _ ≤ ∑ j, w j * K := by
        apply Finset.sum_le_sum
        intro j hj
        exact mul_le_mul_of_nonneg_left (hc j) (hw j)
      _ = K * ∑ i, w i := by
        rw [← Finset.sum_mul]
        ring
  calc
    (∑ i, ∑ j, w i ^ (1 - θ) * w j ^ θ * a i j)
        ≤ ∑ i, ∑ j, ((1 - θ) * w i + θ * w j) * a i j := by
      apply Finset.sum_le_sum
      intro i hi
      apply Finset.sum_le_sum
      intro j hj
      exact mul_le_mul_of_nonneg_right
        (Real.geom_mean_le_arith_mean2_weighted
          (sub_nonneg.mpr hθ') hθ (hw i) (hw j) (by ring))
        (ha i j)
    _ = (∑ i, ∑ j, (1 - θ) * (w i * a i j)) +
        (∑ i, ∑ j, θ * (w j * a i j)) := by
      simp only [add_mul, mul_assoc, Finset.sum_add_distrib]
    _ = (1 - θ) * (∑ i, ∑ j, w i * a i j) +
        θ * (∑ i, ∑ j, w j * a i j) := by
      simp only [Finset.mul_sum]
    _ ≤ (1 - θ) * (K * ∑ i, w i) + θ * (K * ∑ i, w i) := by
      exact add_le_add
        (mul_le_mul_of_nonneg_left hA (sub_nonneg.mpr hθ'))
        (mul_le_mul_of_nonneg_left hB hθ)
    _ = K * ∑ i, w i := by ring

end YMFormal
