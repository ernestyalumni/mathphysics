import Marginal

set_option autoImplicit false
set_option maxHeartbeats 2200000

noncomputable section
namespace YMR195

open Real

theorem coshSmall : cosh (13/50) - 1 < 7/200 := by
  have h₁ := (abs_le.mp <| Real.exp_bound
    (by norm_num : |(13:ℝ)/50| ≤ 1) (by decide : 0 < 5)).2
  have h₂ := (abs_le.mp <| Real.exp_bound
    (by norm_num : |-((13:ℝ)/50)| ≤ 1) (by decide : 0 < 5)).2
  norm_num [Finset.sum_range_succ, Nat.factorial] at h₁ h₂
  rw [Real.cosh_eq]
  linarith

theorem coshCompare (x y : ℝ) (hx : 0 ≤ x) (hxy : x ≤ y) :
    cosh x ≤ cosh y := by
  have h₁ : 1 ≤ exp x := by linarith [Real.add_one_le_exp x]
  have h₂ : exp x ≤ exp y := Real.exp_le_exp.mpr hxy
  have h₃ : 0 ≤ exp x * exp y - 1 := by nlinarith
  have h₄ := mul_nonneg (sub_nonneg.mpr h₂) h₃
  rw [Real.cosh_eq, Real.cosh_eq, Real.exp_neg, Real.exp_neg]
  field_simp
  linarith only [h₄]

theorem weightRate (t : ℝ) (ht : 0 < t) (hu : t ≤ 7/20) :
    13/50 ≤ arcosh (1 + 1/(3*t*27)) := by
  have hp : 1 ≤ 1 + 1/(3*t*27) := by
    have : 0 < 1/(3*t*27) := by positivity
    linarith
  have h₁ : 7/200 < 1/(3*t*27) := by
    apply (lt_div_iff₀ (by positivity)).mpr
    linarith
  by_contra! h
  have h₂ := coshCompare _ _ (Real.arcosh_nonneg hp) h.le
  rw [Real.cosh_arcosh hp] at h₂
  linarith only [h₂, h₁, coshSmall]

theorem tiltHeight (t : ℝ) (hu : t ≤ 7/20) : exp (3*t) < 3 := by
  have hm : exp (3*t) ≤ exp 1 * exp (1/20) := by
    rw [← Real.exp_add, Real.exp_le_exp]
    linarith
  have h : exp (1/20) ≤ 1 / (1 - 1/20) :=
    Real.exp_bound_div_one_sub_of_interval (by norm_num) (by norm_num)
  have h₁ := mul_le_mul (Real.exp_one_lt_d9.le) h (Real.exp_pos _).le
    (by norm_num : (0:ℝ) ≤ 2.7182818286)
  linarith only [hm, h₁]

theorem prefactor (t h : ℝ) (ht : 0 < t) (hu : t ≤ 7/20)
    (hh : 0 ≤ h) (he : h ≤ exp (3*t)) :
    72 * 11 * 8 * t^2 * √(18*27) * h ≤ 2^16 := by
  have ha := pow_le_pow_left₀ ht.le hu 2
  have hb : √(18*27:ℝ) ≤ 23 := by
    apply (Real.sqrt_le_iff).mpr
    norm_num
  have hc := mul_le_mul (mul_le_mul ha hb (by positivity) (by positivity)) (he.trans
    (tiltHeight t hu).le) hh (by positivity)
  calc
    _ = (72*11*8) * (t^2 * √(18*27) * h) := by ring
    _ ≤ (72*11*8) * ((7/20)^2 * 23 * 3) := mul_le_mul_of_nonneg_left hc (by norm_num)
    _ ≤ _ := by norm_num

theorem expThree : 20 < exp 3 := by
  have h₁ := pow_le_pow_left₀ (by norm_num : (0 : ℝ) ≤ 2.7182818283)
    Real.exp_one_gt_d9.le 3
  rw [← show (↑(3:ℕ) : ℝ)*1 = 3 from by norm_num, Real.exp_nat_mul]
  exact lt_of_lt_of_le (by norm_num) h₁

theorem widthLog (m : ℝ) (hm : 512 ≤ m) :
    log (2^16 * m^3 * exp (-(13/100)*(m/2-2))) < -3 := by
  have h : 0 < m := by linarith
  have h₁ := Real.log_le_sub_one_of_pos (by positivity : 0 < m / 512)
  rw [Real.log_div h.ne' (by norm_num), show (512:ℝ) = 2^9 from by norm_num,
    Real.log_pow] at h₁
  rw [Real.log_mul (by positivity) (by positivity),
    Real.log_mul (by positivity) (by positivity), Real.log_exp, Real.log_pow, Real.log_pow]
  norm_num at h₁ ⊢
  linarith only [hm, h₁, Real.log_two_lt_d9]

theorem widthSmall (m : ℝ) (hm : 512 ≤ m) :
    2^16 * m^3 * exp (-(13/100)*(m/2-2)) < 1/20 := by
  have h : 0 < m := by linarith
  have hp : 0 < 2^16 * m^3 * exp (-(13/100)*(m/2-2)) := by positivity
  have h₁ := Real.exp_lt_exp.mpr (widthLog m hm)
  rw [Real.exp_log hp, Real.exp_neg] at h₁
  rw [one_div]
  apply h₁.trans
  simpa only [one_div] using one_div_lt_one_div_of_lt (by norm_num) expThree

/-- Scalar consequence of the one-sided propagation bound.
The per-link input and the transfer comparison are hypotheses. -/
theorem stripWidth (m K t h k : ℝ) (hm : 512 ≤ m) (ht : 0 < t) (hu : t ≤ 7/20)
    (hh : 0 ≤ h) (he : h ≤ exp (3*t))
    (hk : arcosh (1+1/(3*t*27)) ≤ k)
    (hK : K ≤ 72 * (11*(2*m)^3) * t^2 * √(18*27) * h * exp (-k*(m/2-2)/2)) :
    K < 1/20 := by
  have hp : 0 < m := by linarith
  have h₁ : 13/50 ≤ k := (weightRate t ht hu).trans hk
  have h₂ : exp (-k*(m/2-2)/2) ≤ exp (-(13/100)*(m/2-2)) := by
    apply Real.exp_le_exp.mpr
    linarith only [mul_le_mul_of_nonneg_right h₁ (by linarith : 0 ≤ m/2-2)]
  have h₃ := mul_le_mul_of_nonneg_right (prefactor t h ht hu hh he) (pow_nonneg hp.le 3)
  have h₄ : 72 * (11*(2*m)^3) * t^2 * √(18*27) * h ≤ 2^16 * m^3 := by
    linarith only [h₃]
  exact lt_of_le_of_lt (hK.trans (mul_le_mul h₄ h₂ (by positivity) (by positivity)))
    (widthSmall m hm)

#print axioms coshSmall
#print axioms coshCompare
#print axioms weightRate
#print axioms tiltHeight
#print axioms prefactor
#print axioms expThree
#print axioms widthLog
#print axioms widthSmall
#print axioms stripWidth

end YMR195
end
