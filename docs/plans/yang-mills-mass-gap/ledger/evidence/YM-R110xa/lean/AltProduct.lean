import Mathlib

/-!
# YM-R110xa, part 3: the product formula and the alternating sum of logarithms

For real `U > 1` and `m ≥ 1`,
`∏_{j<m} (U² - 2U cos(2πj/m) + 1) = (U^m - 1)²`, `∏_{j<m} (U² - 2U cos((2πj+π)/m) + 1) = (U^m + 1)²`,
and therefore
`∑_{k<2m} (-1)^k log (2 - 2 cos(πk/m) + (U + 1/U - 2)) = 2 log (U^m - 1) - 2 log (U^m + 1)`.
`Uof W` solves `U + 1/U - 2 = W`.

Mathlib only.
-/

set_option maxHeartbeats 400000

open Finset Real

noncomputable section

namespace YMAlt

theorem prod_sub_root (U : ℂ) {m : ℕ} (hm : 0 < m) (α a : ℂ) (h : α ^ m = a) :
    U ^ m - a = ∏ i ∈ range m, (U - Complex.exp (2 * π * Complex.I / m) ^ i * α) := by
  have hζ := Complex.isPrimitiveRoot_exp m hm.ne'
  have h1 := congrArg (Polynomial.eval U) (X_pow_sub_C_eq_prod hζ hm h)
  simpa [Polynomial.eval_prod] using h1

theorem normSq_sub_exp (U φ : ℝ) :
    Complex.normSq ((U : ℂ) - Complex.exp (φ * Complex.I)) = U ^ 2 - 2 * U * cos φ + 1 := by
  rw [Complex.normSq_apply]
  simp only [Complex.sub_re, Complex.sub_im, Complex.ofReal_re, Complex.ofReal_im,
    Complex.exp_ofReal_mul_I_re, Complex.exp_ofReal_mul_I_im]
  linear_combination sin_sq_add_cos_sq φ

theorem prod_cos_zero (U : ℝ) {m : ℕ} (hm : 0 < m) :
    ∏ j ∈ range m, (U ^ 2 - 2 * U * cos (2 * π * j / m) + 1) = (U ^ m - 1) ^ 2 := by
  have h1 := prod_sub_root (U : ℂ) hm 1 1 (one_pow m)
  have h2 := congrArg (fun z => Complex.normSq z) h1
  simp only [map_prod] at h2
  have h3 : ∀ j ∈ range m,
      Complex.normSq ((U : ℂ) - Complex.exp (2 * π * Complex.I / m) ^ j * 1)
      = U ^ 2 - 2 * U * cos (2 * π * j / m) + 1 := by
    intro j _
    have e : Complex.exp (2 * π * Complex.I / m) ^ j * 1
        = Complex.exp (((2 * π * j / m : ℝ) : ℂ) * Complex.I) := by
      rw [mul_one, ← Complex.exp_nat_mul]
      congr 1
      push_cast
      ring
    rw [e, normSq_sub_exp]
  rw [Finset.prod_congr rfl h3] at h2
  rw [← h2]
  have e2 : ((U : ℂ) ^ m - 1) = (((U ^ m - 1 : ℝ)) : ℂ) := by simp
  rw [e2, Complex.normSq_ofReal]
  ring

theorem prod_cos_pi (U : ℝ) {m : ℕ} (hm : 0 < m) :
    ∏ j ∈ range m, (U ^ 2 - 2 * U * cos ((2 * π * j + π) / m) + 1) = (U ^ m + 1) ^ 2 := by
  have hm0 : (m : ℂ) ≠ 0 := by exact_mod_cast hm.ne'
  have hα : Complex.exp (π * Complex.I / m) ^ m = -1 := by
    rw [← Complex.exp_nat_mul]
    have e0 : (m : ℂ) * (π * Complex.I / m) = π * Complex.I := by field_simp
    rw [e0, Complex.exp_pi_mul_I]
  have h1 := prod_sub_root (U : ℂ) hm _ _ hα
  have h2 := congrArg (fun z => Complex.normSq z) h1
  simp only [map_prod] at h2
  have h3 : ∀ j ∈ range m,
      Complex.normSq ((U : ℂ) - Complex.exp (2 * π * Complex.I / m) ^ j
        * Complex.exp (π * Complex.I / m))
      = U ^ 2 - 2 * U * cos ((2 * π * j + π) / m) + 1 := by
    intro j _
    have e : Complex.exp (2 * π * Complex.I / m) ^ j * Complex.exp (π * Complex.I / m)
        = Complex.exp ((((2 * π * j + π) / m : ℝ) : ℂ) * Complex.I) := by
      rw [← Complex.exp_nat_mul, ← Complex.exp_add]
      congr 1
      push_cast
      ring
    rw [e, normSq_sub_exp]
  rw [Finset.prod_congr rfl h3] at h2
  rw [← h2]
  have e2 : ((U : ℂ) ^ m - (-1)) = (((U ^ m + 1 : ℝ)) : ℂ) := by simp
  rw [e2, Complex.normSq_ofReal]
  ring

theorem sum_range_two_mul (f : ℕ → ℝ) (m : ℕ) :
    ∑ k ∈ range (2 * m), f k = ∑ j ∈ range m, (f (2 * j) + f (2 * j + 1)) := by
  induction m with
  | zero => simp
  | succ n ih =>
    have e : 2 * (n + 1) = 2 * n + 1 + 1 := by ring
    rw [e, Finset.sum_range_succ, Finset.sum_range_succ, ih, Finset.sum_range_succ]
    ring

/-- The alternating sum of the logarithms of the symbol along one line of the grid. -/
theorem alt_log_sum {U : ℝ} (hU : 1 < U) {m : ℕ} (hm : 0 < m) :
    ∑ k ∈ range (2 * m),
        (-1 : ℝ) ^ k * Real.log ((2 - 2 * cos (π * k / m)) + (U + 1 / U - 2))
      = 2 * Real.log (U ^ m - 1) - 2 * Real.log (U ^ m + 1) := by
  have hU0 : 0 < U := by linarith
  have hterm : ∀ φ : ℝ, (2 - 2 * cos φ) + (U + 1 / U - 2) = (U ^ 2 - 2 * U * cos φ + 1) / U := by
    intro φ; field_simp; ring
  have hpos : ∀ φ : ℝ, 0 < U ^ 2 - 2 * U * cos φ + 1 := by
    intro φ
    have h1 := mul_nonneg hU0.le (sub_nonneg.mpr (cos_le_one φ))
    have h2 : 0 < (U - 1) ^ 2 := pow_pos (sub_pos.mpr hU) 2
    nlinarith [h1, h2]
  have h0 : ∀ j : ℕ,
      (-1 : ℝ) ^ (2 * j)
          * Real.log ((2 - 2 * cos (π * ((2 * j : ℕ) : ℝ) / m)) + (U + 1 / U - 2))
        + (-1 : ℝ) ^ (2 * j + 1)
          * Real.log ((2 - 2 * cos (π * ((2 * j + 1 : ℕ) : ℝ) / m)) + (U + 1 / U - 2))
      = Real.log (U ^ 2 - 2 * U * cos (2 * π * j / m) + 1)
        - Real.log (U ^ 2 - 2 * U * cos ((2 * π * j + π) / m) + 1) := by
    intro j
    rw [hterm, hterm, Real.log_div (hpos _).ne' hU0.ne', Real.log_div (hpos _).ne' hU0.ne']
    have e1 : (-1 : ℝ) ^ (2 * j) = 1 := by rw [pow_mul]; norm_num
    have e2 : (-1 : ℝ) ^ (2 * j + 1) = -1 := by rw [pow_succ, e1]; norm_num
    have a1 : π * ((2 * j : ℕ) : ℝ) / m = 2 * π * j / m := by push_cast; ring
    have a2 : π * ((2 * j + 1 : ℕ) : ℝ) / m = (2 * π * j + π) / m := by push_cast; ring
    rw [e1, e2, a1, a2]; ring
  rw [sum_range_two_mul]
  refine Eq.trans (Finset.sum_congr rfl (fun j _ => h0 j)) ?_
  rw [Finset.sum_sub_distrib,
    ← Real.log_prod (f := fun j : ℕ => U ^ 2 - 2 * U * cos (2 * π * j / m) + 1)
      (fun j _ => (hpos _).ne'),
    ← Real.log_prod (f := fun j : ℕ => U ^ 2 - 2 * U * cos ((2 * π * j + π) / m) + 1)
      (fun j _ => (hpos _).ne'),
    prod_cos_zero U hm, prod_cos_pi U hm, Real.log_pow, Real.log_pow]
  norm_num

/-- The solution `U > 1` of `U + 1/U - 2 = W`. -/
def Uof (W : ℝ) : ℝ := 1 + W / 2 + √(W + W ^ 2 / 4)

theorem Uof_gt_one {W : ℝ} (hW : 0 < W) : 1 < Uof W := by
  unfold Uof
  have h1 := Real.sqrt_nonneg (W + W ^ 2 / 4)
  linarith

theorem Uof_eq {W : ℝ} (hW : 0 < W) : Uof W + 1 / Uof W - 2 = W := by
  have hU := Uof_gt_one hW
  have hU0 : Uof W ≠ 0 := by linarith
  have hD : √(W + W ^ 2 / 4) ^ 2 = W + W ^ 2 / 4 := Real.sq_sqrt (by positivity)
  have hq : Uof W ^ 2 - (2 + W) * Uof W + 1 = 0 := by
    unfold Uof
    linear_combination hD
  have e : Uof W + 1 / Uof W - 2 - W = (Uof W ^ 2 - (2 + W) * Uof W + 1) / Uof W := by
    field_simp; ring
  rw [hq, zero_div] at e
  linarith

theorem Uof_ge {W : ℝ} (hW : 0 ≤ W) : (1 + √W / 2) ^ 2 ≤ Uof W := by
  unfold Uof
  have h1 : √W ≤ √(W + W ^ 2 / 4) := Real.sqrt_le_sqrt (by nlinarith [sq_nonneg W])
  have h2 : √W ^ 2 = W := Real.sq_sqrt hW
  nlinarith [h1, h2]

end YMAlt

end
