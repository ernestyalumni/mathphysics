import Mathlib

/-! Finite reference-law and density-ratio inequalities used to audit the R66 estimates. -/

open scoped BigOperators

namespace YM.Review.Seam


theorem abs_sum_mul_le_half_range_mul_sum_abs
    {ι : Type*} [Fintype ι] (d f : ι → ℝ) (lo hi : ℝ)
    (hd : ∑ i, d i = 0)
    (hf : ∀ i, f i ∈ Set.Icc lo hi)
    (_hlo_hi : lo ≤ hi) :
    |∑ i, d i * f i| ≤ (hi - lo) / 2 * ∑ i, |d i| := by
  let m : ℝ := (lo + hi) / 2
  have hcenter : ∑ i, d i * f i = ∑ i, d i * (f i - m) := by
    have hsub : ∑ i, d i * (f i - m) = (∑ i, d i * f i) - (∑ i, d i) * m := by
      simp only [mul_sub, Finset.sum_sub_distrib, Finset.sum_mul]
    rw [hsub, hd, zero_mul, sub_zero]
  have hpt : ∀ i, |f i - m| ≤ (hi - lo) / 2 := by
    intro i
    obtain ⟨hlo, hhi⟩ := Set.mem_Icc.mp (hf i)
    rw [abs_le]
    dsimp only [m]
    constructor <;> linarith
  calc
    |∑ i, d i * f i| = |∑ i, d i * (f i - m)| := by rw [hcenter]
    _ ≤ ∑ i, |d i * (f i - m)| := by apply Finset.abs_sum_le_sum_abs
    _ = ∑ i, |d i| * |f i - m| := by
      refine Finset.sum_congr rfl fun i _ => ?_
      exact abs_mul (d i) (f i - m)
    _ ≤ ∑ i, |d i| * ((hi - lo) / 2) := by
      refine Finset.sum_le_sum fun i _ => ?_
      exact mul_le_mul_of_nonneg_left (hpt i) (abs_nonneg (d i))
    _ = (hi - lo) / 2 * ∑ i, |d i| := by
      rw [← Finset.sum_mul, mul_comm]

theorem importance_weights_log_identity
    {ι : Type*} [Fintype ι] (p r q : ι → ℝ) (z : ℝ)
    (hp : ∀ i, 0 < p i) (hr : ∀ i, 0 < r i) (hz : 0 < z)
    (hp_sum : ∑ i, p i = 1) (hq : ∀ i, q i = p i * r i / z) :
    ∑ i, p i * (-Real.log (r i)) =
      -Real.log z + ∑ i, p i * Real.log (p i / q i) := by
  have hterm (i : ι) :
      p i * Real.log (p i / q i) =
        p i * Real.log z + p i * (-Real.log (r i)) := by
    have hq0 : q i ≠ 0 := by
      rw [hq i]
      exact ne_of_gt (div_pos (mul_pos (hp i) (hr i)) hz)
    rw [Real.log_div (ne_of_gt (hp i)) hq0, hq i,
      Real.log_div (mul_ne_zero (ne_of_gt (hp i)) (ne_of_gt (hr i)))
        (ne_of_gt hz),
      Real.log_mul (ne_of_gt (hp i)) (ne_of_gt (hr i))]
    ring
  symm
  calc
    -Real.log z + ∑ i, p i * Real.log (p i / q i) =
        -Real.log z + ∑ i, (p i * Real.log z + p i * (-Real.log (r i))) := by
      apply congrArg (fun x : ℝ => -Real.log z + x)
      exact Finset.sum_congr rfl (fun i _ => hterm i)
    _ = ∑ i, p i * (-Real.log (r i)) := by
      rw [Finset.sum_add_distrib, ← Finset.sum_mul, hp_sum]
      ring

theorem log_error_bound (a b d : ℝ) (hb : b > 0) (hd_lt_b : d < b) (hle : b - d ≤ a) : -Real.log a ≤ -Real.log b - Real.log (1 - d / b) :=
by
  have h_one_minus_d_over_b_pos : 0 < 1 - d / b := by
    have hdiv : d / b < 1 := (div_lt_one hb).mpr hd_lt_b
    linarith
  have h_mul : b * (1 - d / b) = b - d := by
    field_simp [hb.ne.symm]
  have h_log_mul : Real.log (b * (1 - d / b)) = Real.log b + Real.log (1 - d / b) :=
    Real.log_mul hb.ne.symm h_one_minus_d_over_b_pos.ne.symm
  have ha_ge_mul : b * (1 - d / b) ≤ a := by
    linarith
  have hpos_mul : 0 < b * (1 - d / b) := mul_pos hb h_one_minus_d_over_b_pos
  have h_log_ineq : Real.log (b * (1 - d / b)) ≤ Real.log a :=
    Real.log_le_log hpos_mul ha_ge_mul
  have h_sum_le_log_a : Real.log b + Real.log (1 - d / b) ≤ Real.log a := by
    linarith
  linarith

/-- A finite-law thermal comparison. The strict error margin makes the logarithm usable. -/
theorem finite_law_log_bound {ι : Type*} [Fintype ι]
    (p q f : ι → ℝ) (lo hi : ℝ)
    (hp : ∑ i, p i = 1) (hq : ∑ i, q i = 1)
    (hf : ∀ i, f i ∈ Set.Icc lo hi) (hrange : lo ≤ hi)
    (hb : 0 < ∑ i, q i * f i)
    (hmargin : (hi - lo) / 2 * ∑ i, |q i - p i| < ∑ i, q i * f i) :
    -Real.log (∑ i, p i * f i) ≤ -Real.log (∑ i, q i * f i) -
      Real.log (1 - ((hi - lo) / 2 * ∑ i, |q i - p i|) / (∑ i, q i * f i)) := by
  have hzero : ∑ i, (q i - p i) = 0 := by
    rw [Finset.sum_sub_distrib, hq, hp, sub_self]
  have hbound := abs_sum_mul_le_half_range_mul_sum_abs (fun i => q i - p i) f lo hi hzero hf hrange
  have hdiff : (∑ i, q i * f i) - (∑ i, p i * f i) ≤
      (hi - lo) / 2 * ∑ i, |q i - p i| := by
    calc
      _ = ∑ i, (q i - p i) * f i := by simp only [sub_mul, Finset.sum_sub_distrib]
      _ ≤ |∑ i, (q i - p i) * f i| := le_abs_self _
      _ ≤ _ := hbound
  exact log_error_bound _ _ _ hb hmargin (by linarith only [hdiff])

#print axioms abs_sum_mul_le_half_range_mul_sum_abs
#print axioms importance_weights_log_identity
#print axioms log_error_bound
#print axioms finite_law_log_bound
end YM.Review.Seam
