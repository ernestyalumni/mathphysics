import Mathlib

set_option autoImplicit false
set_option maxHeartbeats 1200000

noncomputable section
namespace YMR134
open Real Finset Set Filter
open scoped Topology

/-! For the Wilson short-side iteration we need both rational bounds on
logarithms above one. A single term and remainder of the inverse hyperbolic
tangent series suffice, including for the tight calibration constant. -/

lemma log_bounds {z : ℝ} (hz : 1 ≤ z) :
    2 * (z - 1) / (z + 1) ≤ log z ∧ log z ≤ (z ^ 2 - 1) / (2 * z) := by
  have zp : 0 < z := by linarith
  let u := (z - 1) / (z + 1)
  have hu : 0 ≤ u := div_nonneg (by linarith) (by positivity)
  have lt : u < 1 := by
    rw [show u = (z - 1) / (z + 1) from rfl, div_lt_iff₀ (by positivity)]
    linarith
  have rat : (1 + u) / (1 - u) = z := by
    rw [div_eq_iff (by linarith : 1 - u ≠ 0)]
    dsimp [u]
    field_simp
    ring
  have lo := Real.sum_range_le_log_div hu lt 1
  have hi := Real.log_div_le_sum_range_add hu lt 0
  rw [rat] at lo hi
  norm_num at lo hi
  constructor
  · rw [mul_div_assoc]
    change 2 * u ≤ log z
    linarith
  · have ud : 0 < 1 - u ^ 2 := by nlinarith
    have eq : 2 * (u / (1 - u ^ 2)) = (z ^ 2 - 1) / (2 * z) := by
      rw [← mul_div_assoc, div_eq_div_iff ud.ne' (by positivity)]
      dsimp [u]
      field_simp
      ring
    rw [← eq]
    linarith

theorem log34 :
    35263 / 10000 < log 34 ∧ log 34 < 353 / 100 := by
  have hh := log_bounds (show (1 : ℝ) ≤ 17 / 16 by norm_num)
  have e : log 34 = 5 * log 2 + log (17 / 16) := by
    conv_lhs => rw [show (34 : ℝ) = 2 ^ 5 * (17/16) by norm_num]
    rw [Real.log_mul (by norm_num) (by norm_num), Real.log_pow]
    norm_num
  rcases hh with ⟨a,b⟩
  norm_num at a b
  constructor
  · linarith only [e,a,Real.log_two_gt_d9]
  · linarith only [e,b,Real.log_two_lt_d9]

/-- A transverse step of size h costs at most this factor. -/
def factor (h : ℝ) := 1 + 9 * h / 8

lemma factor_one {h : ℝ} (hp : 0 ≤ h) : 1 ≤ factor h := by
  unfold factor
  linarith

lemma factor_cap {h : ℝ} (hp : 0 ≤ h) (hm : h ≤ 1 / 128) :
    factor h ^ 3 * (1 / 18) < 68 / 1191 := by
  have hc := factor_one hp
  have hb : factor h ≤ 1 + 9 / 1024 := by unfold factor; linarith
  calc
    _ ≤ (1 + 9 / 1024 : ℝ) ^ 3 * (1 / 18) :=
      mul_le_mul_of_nonneg_right (pow_le_pow_left₀ (by linarith) hb 3) (by norm_num)
    _ < _ := by norm_num

lemma factor_log {h : ℝ} (hp : 0 ≤ h) (hm : h ≤ 1/128) :
    3 * (1 + h) * log (factor h) ≤ h * ((27/8) * (1+1/256)) := by
  have hc := factor_one hp
  have hcp : 0 < factor h := by linarith
  calc
    _ ≤ 3 * (1 + h) * ((factor h ^ 2 - 1) / (2 * factor h)) :=
      mul_le_mul_of_nonneg_left (log_bounds hc).2 (by positivity)
    _ ≤ h * ((27/8) * (1+h/2)) := by
      rw [← mul_div_assoc, div_le_iff₀ (by positivity)]
      unfold factor
      nlinarith only [sq_nonneg h]
    _ ≤ _ := mul_le_mul_of_nonneg_left (by linarith) hp

lemma exp_factor {h : ℝ} (hp : 0 ≤ h) (hm : h ≤ 1 / 128) :
    17 * ((factor h ^ 3) ^ (1 + h) * exp (h * (138 / 1000 - log 2)))
      ≤ (17 : ℝ) ^ (1 + h) := by
  have hc : 0 < factor h := by linarith [factor_one hp]
  have eq : log 34 = log 2 + log 17 := by
    rw [← Real.log_mul (by norm_num) (by norm_num)]
    norm_num
  have hsum : 27 / 8 * (1 + 1 / 256 : ℝ) + 138 / 1000 ≤ log 34 :=
    le_trans (by norm_num) log34.1.le
  have ha := mul_le_mul_of_nonneg_left hsum hp
  rw [Real.rpow_def_of_pos (by positivity : 0 < factor h ^ 3),
    Real.rpow_def_of_pos (by norm_num : (0 : ℝ) < 17),
    Real.log_pow, ← Real.exp_add]
  have he : (17 : ℝ) = exp (log 17) := (Real.exp_log (by norm_num)).symm
  conv_lhs => lhs; rw [he]
  rw [← Real.exp_add, Real.exp_le_exp]
  push_cast
  rw [eq] at ha
  linarith only [factor_log hp hm, ha]

/-- Combine the transverse allowance and the short-direction contraction.
The two input costs can vanish. -/
theorem endpoint {h K P Q : ℝ} (hp : 0 ≤ h) (hm : h ≤ 1/128)
    (hK : 0 ≤ K) (hP : 0 ≤ P) (hc : P ≤ factor h ^ 3 * K)
    (hs : Q ≤ P ^ (1 + h) * exp (h * (138 / 1000 - log 2))) :
    17 * Q ≤ (17 * K) ^ (1 + h) := by
  have hcp : 0 < factor h := by linarith [factor_one hp]
  calc
    _ ≤ 17 * ((factor h ^ 3 * K) ^ (1 + h) * exp (h * (138 / 1000 - log 2))) :=
      mul_le_mul_of_nonneg_left (hs.trans
        (mul_le_mul_of_nonneg_right (Real.rpow_le_rpow hP hc (by positivity))
          (Real.exp_pos _).le)) (by norm_num)
    _ = 17 * ((factor h ^ 3) ^ (1 + h) * exp (h * (138 / 1000 - log 2))) * K ^ (1 + h) := by
      rw [Real.mul_rpow (by positivity) hK]
      ring
    _ ≤ (17 : ℝ) ^ (1 + h) * K ^ (1 + h) :=
      mul_le_mul_of_nonneg_right (exp_factor hp hm) (by positivity)
    _ = _ := (Real.mul_rpow (by norm_num : (0:ℝ) ≤ 17) hK).symm

/-- The one-step bound iterates without divisibility assumptions. -/
theorem iterate (K : ℕ → ℝ)
    (nn : ∀ m, 128 ≤ m → 0 ≤ K m)
    (step : ∀ m, 128 ≤ m → K m ≤ 1/18 →
      17 * K (m+1) ≤ (17 * K m) ^ (1 + 1 / (m : ℝ)))
    {m n : ℕ} (hm : 128 ≤ m) (hmn : m ≤ n) (seed : K m ≤ 1/18) :
    17 * K n ≤ (17 * K m) ^ ((n : ℝ) / m) := by
  have mp : 0 < (m : ℝ) := by exact_mod_cast (by omega : 0 < m)
  have init : 0 ≤ 17 * K m := mul_nonneg (by norm_num) (nn m hm)
  induction n, hmn using Nat.le_induction with
  | base => rw [div_self mp.ne',Real.rpow_one]
  | succ n hn ih =>
    have h128 := hm.trans hn
    have np : 0 < (n : ℝ) := by exact_mod_cast (by omega : 0 < n)
    have hr : 1 ≤ (n : ℝ) / m := (one_le_div mp).2 (by exact_mod_cast hn)
    have uk := ih.trans (Real.rpow_le_self_of_le_one init (by linarith) hr)
    refine (step n h128 (by linarith)).trans ?_
    refine (Real.rpow_le_rpow (mul_nonneg (by norm_num) (nn n h128)) ih
      (by positivity : (0:ℝ) ≤ 1 + 1/(n:ℝ))).trans_eq ?_
    rw [← Real.rpow_mul init, Nat.cast_add, Nat.cast_one]
    congr 1
    field_simp

#print axioms log34
#print axioms endpoint
#print axioms iterate

end YMR134
end
