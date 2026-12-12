import JointSum

set_option autoImplicit false
set_option maxHeartbeats 3200000

noncomputable section
namespace YMR212

open Real

theorem coshSmall : cosh (53/100) - 1 < 29/200 := by
  have h₁ := (abs_le.mp <| Real.exp_bound
    (by norm_num : |(53:ℝ)/100| ≤ 1) (by decide : 0 < 7)).2
  have h₂ := (abs_le.mp <| Real.exp_bound
    (by norm_num : |-((53:ℝ)/100)| ≤ 1) (by decide : 0 < 7)).2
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

theorem thinRate (t C : ℝ) (ht : 0 < t) (hu : t ≤ 7/20) (hc : 0 < C)
    (hv : C ≤ 19/3) : 53/100 ≤ arcosh (1 + 1/(3*t*C)) := by
  have hp : 1 ≤ 1 + 1/(3*t*C) := by
    have : 0 < 1/(3*t*C) := by positivity
    linarith
  have h₁ : 29/200 < 1/(3*t*C) := by
    apply (lt_div_iff₀ (by positivity)).mpr
    linarith only [mul_le_mul hu hv hc.le (by norm_num)]
  by_contra! h
  have h₂ := coshCompare _ _ (Real.arcosh_nonneg hp) h.le
  rw [Real.cosh_arcosh hp] at h₂
  linarith only [h₂, h₁, coshSmall]

theorem expHeight : exp (21/10) < 41/5 := by
  have h₁ := (abs_le.mp <| Real.exp_bound
    (by norm_num : |(1:ℝ)/10| ≤ 1) (by decide : 0 < 4)).2
  norm_num [Finset.sum_range_succ, Nat.factorial] at h₁
  have h₂ : exp (1/10) ≤ 553/500 := by linarith only [h₁]
  have h₃ := mul_le_mul (pow_le_pow_left₀ (Real.exp_pos _).le Real.exp_one_lt_d9.le 2)
    h₂ (Real.exp_pos _).le (by positivity)
  rw [show (21:ℝ)/10 = ↑(2:ℕ)*1 + 1/10 by norm_num, Real.exp_add, Real.exp_nat_mul]
  exact h₃.trans_lt (by norm_num)

theorem haarHeight (j H : ℝ)
    (hj : 1 + (21/10)^2/8 + (21/10)^4/192 ≤ j) (hh : H ≤ exp (21/10)/j) :
    H < 5 := by
  have h : 33/20 < j := by linarith
  apply hh.trans_lt
  apply (div_lt_iff₀ (show 0 < j by linarith)).mpr
  linarith only [expHeight, h]

theorem expThree : 20 < exp 3 := by
  have h₁ := pow_le_pow_left₀ (by norm_num : (0 : ℝ) ≤ 2.7182818283)
    Real.exp_one_gt_d9.le 3
  rw [← show (↑(3:ℕ) : ℝ)*1 = 3 from by norm_num, Real.exp_nat_mul]
  exact lt_of_lt_of_le (by norm_num) h₁

theorem baseNinetySix :
    20 * 1680 * (96:ℝ)^3 < exp ((53/100)*46) := by
  have h₁ : (20:ℝ)^8 ≤ exp (24) := by
    rw [show (24:ℝ) = ↑(8:ℕ)*3 by norm_num, Real.exp_nat_mul]
    exact pow_le_pow_left₀ (by norm_num) expThree.le 8
  have h₂ : 1 + 38/100 ≤ exp (38/100) := by linarith [Real.add_one_le_exp (38/100)]
  have h := mul_le_mul h₁ h₂ (by norm_num) (by positivity)
  rw [← Real.exp_add] at h
  rw [show (53:ℝ)/100*46 = 24 + 38/100 by norm_num]
  exact lt_of_lt_of_le (by norm_num) h

theorem volumeDecay (m : ℝ) (hm : 96 ≤ m) :
    1680*m^3*exp (-(53/100)*(m/2-2)) < 1/20 := by
  have hp : 0 < m := by linarith
  have h1 : m/96 ≤ exp (m/96-1) := by linarith [Real.add_one_le_exp (m/96-1)]
  have h2 := pow_le_pow_left₀ (by positivity) h1 3
  rw [← Real.exp_nat_mul] at h2
  have h3 := mul_lt_mul_of_pos_right baseNinetySix (show 0 < (m/96)^3 by positivity)
  have h4 := mul_le_mul_of_nonneg_left h2 (Real.exp_pos ((53/100)*46)).le
  rw [← Real.exp_add] at h4
  have h5 : 20*1680*m^3 < exp (53/100*(m/2-2)) := by
    apply lt_of_lt_of_le _ (Real.exp_le_exp.mpr
      (show 53/100*46 + ↑(3:ℕ)*(m/96-1) ≤ 53/100*(m/2-2) by push_cast; linarith))
    linarith only [h3,h4]
  rw [neg_mul, Real.exp_neg, ← div_eq_mul_inv]
  apply (div_lt_iff₀ (by positivity)).mpr
  linarith only [h5]

theorem thinStrip (m t C k N H K : ℝ) (hm : 96 ≤ m) (ht : 0 < t) (hu : t ≤ 7/20)
    (hc : 0 < C) (hv : C ≤ fullCost t) (hk : arcosh (1+1/(3*t*C)) ≤ k)
    (hn : 0 ≤ N) (hn' : N ≤ (21/4)*(2*m)^3) (hh : H ≤ 5)
    (hK : K ≤ 10*N*(H-1)*exp (-k*(m/2-2))) : K < 1/20 := by
  have hp : 0 < m := by linarith
  have h := endpointBound t ht.le hu
  have h1 := (thinRate t C ht hu hc (hv.trans (h.2.1.trans h.2.2.le))).trans hk
  have h2 : exp (-k*(m/2-2)) ≤ exp (-(53/100)*(m/2-2)) := by
    apply Real.exp_le_exp.mpr
    linarith only [mul_le_mul_of_nonneg_right h1 (by linarith : 0 ≤ m/2-2)]
  have h3 : 10*N*(H-1) ≤ 1680*m^3 := by
    linarith only [mul_le_mul_of_nonneg_left hh hn, hn']
  exact lt_of_le_of_lt (hK.trans (mul_le_mul h3 h2 (by positivity) (by positivity)))
    (volumeDecay m hm)

#print axioms coshSmall
#print axioms coshCompare
#print axioms thinRate
#print axioms expHeight
#print axioms haarHeight
#print axioms expThree
#print axioms baseNinetySix
#print axioms volumeDecay
#print axioms thinStrip

end YMR212
end
