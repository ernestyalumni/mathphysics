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

/-- Explicit conditions on the constants in a one-step certificate.
The seed bound and the spectral scale are distinct. -/
structure Budget where
  start : ℕ
  bound : ℝ
  radius : ℝ
  eta : ℝ
  eps : ℝ
  scale : ℝ
  start_pos : 0 < start
  bound_nn : 0 ≤ bound
  bound_half : bound ≤ 1/2
  radius_pos : 0 < radius
  radius_small : radius ≤ 1/4
  eta_nn : 0 ≤ eta
  scale_min : 16 ≤ scale
  valid : scale * bound ≤ 1
  entropy : (1+radius+radius^2) * (radius + 2*radius*(-log radius)) ≤ 2*eta
  error : (radius + radius^2) * (1+(-log radius)) ≤ eps
  bootstrap : (1 + (1+eta)*(1/(start:ℝ)))^3 * bound < 2*radius/(1+radius+radius^2)
  budget : eps + 3*(1+eta)*(1+(1/(start:ℝ))/2) ≤ log (2*scale)

lemma log_inverse34 : log (1/34) = -log 34 := by rw [one_div, Real.log_inv]

def classic : Budget where
  start := 128
  bound := 1/18
  radius := 1/34
  eta := 1/8
  eps := 138/1000
  scale := 17
  start_pos := by norm_num
  bound_nn := by norm_num
  bound_half := by norm_num
  radius_pos := by norm_num
  radius_small := by norm_num
  eta_nn := by norm_num
  scale_min := by norm_num
  valid := by norm_num
  entropy := by rw [log_inverse34]; linarith only [log34.2]
  error := by rw [log_inverse34]; linarith only [log34.2]
  bootstrap := by norm_num
  budget := by
    rw [show (2:ℝ)*17=34 by norm_num]
    norm_num
    linarith only [log34.1]

lemma log_inverse_wide : -log (2/65) < 3482/1000 := by
  have eq : -log (2/65) = 5 * log 2 + log (65/64) := by
    rw [← Real.log_inv, show (2/65 : ℝ)⁻¹ = 2 ^ 5 * (65/64) by norm_num,
      Real.log_mul (by norm_num) (by norm_num), Real.log_pow]
    norm_num
  linarith only [eq, Real.log_two_lt_d9, Real.log_le_sub_one_of_pos
    (by norm_num : (0:ℝ) < 65/64)]

lemma log_wide : 35263/10000 - 1/1699 < log (2*(1699/100)) := by
  have eq : log (2*(1699/100)) = log 34 - log (1700/1699) := by
    rw [← Real.log_div (by norm_num) (by norm_num)]
    norm_num
  linarith only [eq, log34.1, Real.log_le_sub_one_of_pos
    (by norm_num : (0:ℝ) < 1700/1699)]

def wide : Budget where
  start := 512
  bound := 1/17
  radius := 2/65
  eta := 253/2000
  eps := 57/400
  scale := 1699/100
  start_pos := by norm_num
  bound_nn := by norm_num
  bound_half := by norm_num
  radius_pos := by norm_num
  radius_small := by norm_num
  eta_nn := by norm_num
  scale_min := by norm_num
  valid := by norm_num
  entropy := by linarith only [log_inverse_wide]
  error := by linarith only [log_inverse_wide]
  bootstrap := by norm_num
  budget := le_trans (by norm_num) log_wide.le

def Budget.cut (B : Budget) := 2 * B.radius / (1 + B.radius + B.radius^2)

lemma Budget.scale_pos (B : Budget) : 0 < B.scale := by linarith [B.scale_min]

lemma Budget.cut_small (B : Budget) : B.cut ≤ 1/2 := by
  have r := B.radius_pos
  unfold cut
  rw [div_le_iff₀ (by positivity)]
  nlinarith only [B.radius_small,r,sq_nonneg B.radius]

lemma Budget.radius_log (B : Budget) : 1 ≤ -log B.radius := by
  have tr := Real.log_le_log B.radius_pos B.radius_small
  rw [show (1/4:ℝ)=(2^2:ℝ)⁻¹ by norm_num,Real.log_inv,Real.log_pow] at tr
  push_cast at tr
  linarith only [tr,Real.log_two_gt_d9]

/-- A transverse step of size h costs at most this factor. -/
def factor (B : Budget) (h : ℝ) := 1 + (1+B.eta)*h

variable (B : Budget)

lemma factor_one {h : ℝ} (hp : 0 ≤ h) : 1 ≤ factor B h :=
  le_add_of_nonneg_right (mul_nonneg (by linarith [B.eta_nn]) hp)

lemma factor_cap {h : ℝ} (hp : 0 ≤ h) (hm : h ≤ 1/(B.start:ℝ)) :
    factor B h ^ 3 * B.bound < B.cut := by
  have hc := factor_one B hp
  have hb : factor B h ≤ factor B (1/(B.start:ℝ)) :=
    add_le_add_right (mul_le_mul_of_nonneg_left hm (by linarith [B.eta_nn])) _
  exact lt_of_le_of_lt
    (mul_le_mul_of_nonneg_right (pow_le_pow_left₀ (by linarith) hb 3) B.bound_nn) B.bootstrap

lemma factor_log {h : ℝ} (hp : 0 ≤ h) (hm : h ≤ 1/(B.start:ℝ)) :
    3 * (1 + h) * log (factor B h) ≤ h * (3*(1+B.eta)*(1+(1/(B.start:ℝ))/2)) := by
  have hc := factor_one B hp
  have hcp : 0 < factor B h := by linarith
  have eta := B.eta_nn
  calc
    _ ≤ 3 * (1 + h) * ((factor B h ^ 2 - 1) / (2 * factor B h)) :=
      mul_le_mul_of_nonneg_left (log_bounds hc).2 (by positivity)
    _ ≤ h * (3*(1+B.eta) * (1+h/2)) := by
      rw [← mul_div_assoc, div_le_iff₀ (by positivity)]
      unfold factor
      apply sub_nonneg.mp
      convert (show 0 ≤ 3*(1+B.eta)*B.eta*h^2 by positivity) using 1
      ring
    _ ≤ _ := mul_le_mul_of_nonneg_left
      (mul_le_mul_of_nonneg_left (by linarith) (by positivity)) hp

lemma exp_factor {h : ℝ} (hp : 0 ≤ h) (hm : h ≤ 1/(B.start:ℝ)) :
    B.scale * ((factor B h ^ 3) ^ (1 + h) * exp (h * (B.eps - log 2)))
      ≤ B.scale ^ (1 + h) := by
  have hc : 0 < factor B h := by linarith [factor_one B hp]
  have hs := B.scale_pos
  have ha := mul_le_mul_of_nonneg_left B.budget hp
  rw [Real.log_mul (by norm_num) hs.ne'] at ha
  rw [Real.rpow_def_of_pos (by positivity : 0 < factor B h ^ 3),
    Real.rpow_def_of_pos hs, Real.log_pow, ← Real.exp_add]
  have he : B.scale = exp (log B.scale) := (Real.exp_log hs).symm
  conv_lhs => lhs; rw [he]
  rw [← Real.exp_add, Real.exp_le_exp]
  push_cast
  linarith only [factor_log B hp hm, ha]

/-- Combine the transverse allowance and the short-direction contraction.
The two input costs can vanish. -/
theorem endpoint {h K P Q : ℝ} (hp : 0 ≤ h) (hm : h ≤ 1/(B.start:ℝ))
    (hK : 0 ≤ K) (hP : 0 ≤ P) (hc : P ≤ factor B h ^ 3 * K)
    (hs : Q ≤ P ^ (1 + h) * exp (h * (B.eps - log 2))) :
    B.scale * Q ≤ (B.scale * K) ^ (1 + h) := by
  have hcp : 0 < factor B h := by linarith [factor_one B hp]
  calc
    _ ≤ B.scale * ((factor B h ^ 3 * K) ^ (1 + h) * exp (h * (B.eps - log 2))) :=
      mul_le_mul_of_nonneg_left (hs.trans
        (mul_le_mul_of_nonneg_right (Real.rpow_le_rpow hP hc (by positivity))
          (Real.exp_pos _).le)) B.scale_pos.le
    _ = B.scale * ((factor B h ^ 3) ^ (1 + h) * exp (h * (B.eps - log 2))) * K ^ (1 + h) := by
      rw [Real.mul_rpow (by positivity) hK]
      ring
    _ ≤ B.scale ^ (1 + h) * K ^ (1 + h) :=
      mul_le_mul_of_nonneg_right (exp_factor B hp hm) (by positivity)
    _ = _ := (Real.mul_rpow B.scale_pos.le hK).symm

/-- The one-step bound iterates without divisibility assumptions. -/
theorem iterate (K : ℕ → ℝ)
    (nn : ∀ m, B.start ≤ m → 0 ≤ K m)
    (step : ∀ m, B.start ≤ m → K m ≤ B.bound →
      B.scale * K (m+1) ≤ (B.scale * K m) ^ (1 + 1 / (m : ℝ)))
    {m n : ℕ} (hm : B.start ≤ m) (hmn : m ≤ n) (seed : K m ≤ B.bound) :
    B.scale * K n ≤ (B.scale * K m) ^ ((n : ℝ) / m) := by
  have mp : 0 < (m : ℝ) := by exact_mod_cast B.start_pos.trans_le hm
  have init : 0 ≤ B.scale * K m := mul_nonneg B.scale_pos.le (nn m hm)
  have small := mul_le_mul_of_nonneg_left seed B.scale_pos.le
  induction n, hmn using Nat.le_induction with
  | base => rw [div_self mp.ne',Real.rpow_one]
  | succ n hn ih =>
    have hk := hm.trans hn
    have np : 0 < (n : ℝ) := by exact_mod_cast B.start_pos.trans_le hk
    have hr : 1 ≤ (n : ℝ) / m := (one_le_div mp).2 (by exact_mod_cast hn)
    have uk := ih.trans (Real.rpow_le_self_of_le_one init (small.trans B.valid) hr)
    have next := (mul_le_mul_iff_right₀ B.scale_pos).mp (uk.trans small)
    refine (step n hk next).trans ?_
    refine (Real.rpow_le_rpow (mul_nonneg B.scale_pos.le (nn n hk)) ih
      (by positivity : (0:ℝ) ≤ 1 + 1/(n:ℝ))).trans_eq ?_
    rw [← Real.rpow_mul init, Nat.cast_add, Nat.cast_one]
    congr 1
    field_simp

#print axioms log34
#print axioms log_wide
#print axioms classic
#print axioms wide
#print axioms endpoint
#print axioms iterate

end YMR134
end
