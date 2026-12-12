import JointCost

set_option autoImplicit false
set_option maxHeartbeats 3200000

noncomputable section
namespace YMR212

theorem gammaPrice (g t : ℝ) (hg : g ≤ t^2/4) (ht : t^2 ≤ 4/27) :
    (18/64)*g ≤ 1/96 := by
  linarith

theorem routeKinematics (a b h : ℝ) :
    a^2+b^2+h^2 = (a+b+h)^2/3+(a-h)^2/2+(a-2*b+h)^2/6 ∧
    (a-b)^2+(b-h)^2 = ((a-h)^2+(a-2*b+h)^2)/2 ∧
    (a-b)^2+(b-h)^2 ≤ 3*(a^2+b^2+h^2) := by
  refine ⟨by ring, by ring, ?_⟩
  linarith only [sq_nonneg (a+b+h), sq_nonneg (a-h)]

theorem routeMajorant (e p : ℝ) (he : 0 ≤ e) (hp : p ≤ 3*e) :
    0 ≤ 18*e - (43/8)*p := by
  linarith

/- J is the price inside the factor γ, including the diagonal terms.
Its sign is unrestricted. E and P already sum the six routes. -/
theorem sumPrice {ι : Type*} (s : Finset ι) (g J E P : ι → ℝ) (v t : ℝ)
    (hg : ∀ i ∈ s, 0 ≤ g i) (hu : ∀ i ∈ s, g i ≤ t^2/4)
    (he : ∀ i ∈ s, 0 ≤ E i) (hp : ∀ i ∈ s, P i ≤ 3*E i)
    (hj : ∀ i ∈ s, J i ≤ 18*E i - (43/8)*P i)
    (hE : ∑ i ∈ s, E i = 6*v) (hP : 4*v ≤ ∑ i ∈ s, P i) :
    ∑ i ∈ s, g i*J i ≤ (173/8)*t^2*v := by
  calc
    _ ≤ ∑ i ∈ s, t^2/4*(18*E i-(43/8)*P i) := by
      apply Finset.sum_le_sum
      intro i hi
      apply le_trans (mul_le_mul_of_nonneg_left (hj i hi) (hg i hi))
      exact mul_le_mul_of_nonneg_right (hu i hi)
        (routeMajorant _ _ (he i hi) (hp i hi))
    _ ≤ _ := by
      rw [← Finset.mul_sum, Finset.sum_sub_distrib, ← Finset.mul_sum,
        ← Finset.mul_sum, hE]
      linarith only [mul_le_mul_of_nonneg_left hP (sq_nonneg t)]

theorem positiveRate (t : ℝ) (ht : t^2 < 24/173) :
    t^2 ≤ 4/27 ∧ 0 < 3-(173/8)*t^2 := by
  constructor <;> linarith

theorem derivativeMean (x y a t : ℝ) (ha : a^2 ≤ (27*t^2)/3) :
    (x+a*y)^2 ≤ (1+9*t^2)*(x^2+y^2) := by
  linarith only [sq_nonneg (a*x-y),
    mul_le_mul_of_nonneg_right ha (add_nonneg (sq_nonneg x) (sq_nonneg y))]

def fullCost (t : ℝ) : ℝ := 1/3+(1+9*t^2)/(3-173*t^2/8)

theorem marginalSum (t V varY varX D : ℝ) (ht : t^2 < 24/173)
    (hx : varX ≤ ((1+9*t^2)*D)/(3-173*t^2/8))
    (hy : varY ≤ D/3) (hv : V = varY+varX) :
    0 < fullCost t ∧ V ≤ fullCost t*D := by
  have h : 0 < 3-173*t^2/8 := by linarith
  unfold fullCost
  refine ⟨by positivity, ?_⟩
  rw [hv, add_mul]
  apply add_le_add
  · linarith
  · convert hx using 1
    ring

theorem endpointBound (t : ℝ) (ht : 0 ≤ t) (hu : t ≤ 7/20) :
    t^2 < 24/173 ∧ fullCost t ≤ 1/3+6728/1123 ∧ 1/3+6728/1123 < (19:ℝ)/3 := by
  have h := pow_le_pow_left₀ ht hu 2
  have hp : 0 < 3-173*t^2/8 := by linarith
  refine ⟨by linarith, ?_, by norm_num⟩
  unfold fullCost
  exact add_le_add le_rfl ((div_le_iff₀ hp).mpr (by linarith))

theorem centerObstruction (t largest top : ℝ) (ht : 8/11 ≤ t^2)
    (hl : 18 ≤ largest) (hp : (largest-6/4)*t^2/4 ≤ top) :
    3 ≤ (33/8)*t^2 ∧ (33/8)*t^2 ≤ top := by
  refine ⟨by linarith, ?_⟩
  linarith only [hp, mul_le_mul_of_nonneg_right hl (sq_nonneg t)]

#print axioms gammaPrice
#print axioms routeKinematics
#print axioms routeMajorant
#print axioms sumPrice
#print axioms positiveRate
#print axioms derivativeMean
#print axioms marginalSum
#print axioms endpointBound
#print axioms centerObstruction

end YMR212
end
