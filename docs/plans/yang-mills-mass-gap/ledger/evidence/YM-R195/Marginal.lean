import RouteAlgebra

set_option autoImplicit false
set_option maxHeartbeats 2200000

noncomputable section
namespace YMR195

/-- The interval used for the scalar checks is t^2 ≤ 60/473. -/
theorem tiltBound (r u : ℝ) (hr : r ≤ 8/3) (hu : u ≤ r) :
    3/64*(r^2 - u^2) + u/4 ≤ r/4 := by
  linarith only [mul_nonneg (sub_nonneg.mpr hu) (by linarith : 0 ≤ 16 - 3*(r+u))]

theorem diagonalPrice (k z t : ℝ) (hz : z^2 ≤ k*(10-k)) (ht : t^2 ≤ 60/473) :
    max (6-k) 0 + 18/64*t^2*z^2 ≤ 6 := by
  have h := kappaRange k z hz
  have h₀ := mul_le_mul_of_nonneg_right
    (show 18/64*t^2 ≤ 1/10 from by linarith) (sq_nonneg z)
  rcases le_total k 6 with hk | hk
  · rw [max_eq_left (by linarith : 0 ≤ 6-k)]
    linarith only [hz, h₀, sq_nonneg k]
  · rw [max_eq_right (by linarith : 6-k ≤ 0)]
    linarith only [h₀, h.2.2]

theorem diagonalCost (t val price : ℝ) (hp : val ≤ 6*6) (hr : price ≤ t^2/16*val) :
    price ≤ 9/4*t^2 := by
  linarith only [hr, mul_le_mul_of_nonneg_left hp (sq_nonneg t)]

theorem marginalGain (H R t : ℝ) (hh : H ≤ 107/5*t^2) (hr : R ≤ 9/4*t^2) :
    3 - 473/20*t^2 ≤ 3-H-R := by
  linarith

theorem positiveRange (t : ℝ) (ht : t^2 < 60/473) :
    0 < 3 - 473/20*t^2 ∧ 0 < 3 - 15/2*t ∧ 6*t < 8/3 := by
  have h : t < 2/5 := by nlinarith [sq_nonneg (t-2/5)]
  constructor
  · linarith
  constructor <;> linarith

theorem twoMode (a b : ℝ) :
    0 ≤ a^2 + 57/20*b^2 - 63/20*a*b := by
  linarith only [sq_nonneg (a - 63/40*b), sq_nonneg b]

theorem conditionalSphere (a b r W energy : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b)
    (hr : 0 ≤ r) (hu : r ≤ 21/10) (hw : W ≤ a*b + b^2)
    (he : 3*a^2 + 8*b^2 - 3/2*r*W ≤ energy) :
    2*(a^2+b^2) ≤ energy := by
  have h₁ := mul_le_mul_of_nonneg_left hw hr
  have h₂ := mul_le_mul_of_nonneg_right hu (add_nonneg (mul_nonneg ha hb) (sq_nonneg b))
  linarith only [h₁, h₂, he, twoMode a b]

theorem gradientCost (a b f g : ℝ) (hf : 0 ≤ f) (hg : f ≤ a+g*b) :
    f^2 ≤ (1+g^2)*(a^2+b^2) := by
  linarith only [pow_le_pow_left₀ hf hg 2, sq_nonneg (g*a-b)]

/-- The conditional variance and variance of the conditional expectation
are supplied as two separate numbers. -/
theorem descent (t X Y E A B U : ℝ) (hx : 0 ≤ X)
    (ha : A ≤ Y*E) (hb : B ≤ X*U)
    (hu : U ≤ (1+27*t^2*Y)*E) :
    A + B ≤ (Y + X*(1+27*t^2*Y))*E := by
  linarith only [ha, hb, mul_le_mul_of_nonneg_left hu hx]

theorem endpoint (t : ℝ) (ht : 0 ≤ t) (hu : t ≤ 7/20) :
    823/8000 ≤ 3 - 473/20*t^2 ∧ 3/8 ≤ 3 - 15/2*t ∧ 6*t ≤ 21/10 := by
  have h := pow_le_pow_left₀ ht hu 2
  constructor
  · linarith
  constructor <;> linarith

theorem varianceConstant (t : ℝ) (ht : 0 ≤ t) (hu : t ≤ 7/20) :
    1/2 + (3 - 473/20*t^2)⁻¹ * (1 + 27*t^2/2) < 27 := by
  have h := pow_le_pow_left₀ ht hu 2
  have hp := (endpoint t ht hu).1
  have h₁ : 0 < 3 - 473/20*t^2 := by linarith
  rw [inv_mul_eq_div]
  apply (lt_sub_iff_add_lt'.mp ?_)
  apply (div_lt_iff₀ h₁).mpr
  linarith

#print axioms tiltBound
#print axioms diagonalPrice
#print axioms diagonalCost
#print axioms marginalGain
#print axioms positiveRange
#print axioms twoMode
#print axioms conditionalSphere
#print axioms gradientCost
#print axioms descent
#print axioms endpoint
#print axioms varianceConstant

end YMR195
end
