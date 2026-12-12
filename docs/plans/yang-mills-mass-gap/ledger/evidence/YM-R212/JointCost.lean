import Mathlib

set_option autoImplicit false
set_option maxHeartbeats 3200000

noncomputable section
namespace YMR212

/- The variable R is the squared norm of the common staple sum. -/
def price (c z : ℝ) := c/4 + z^2/96
def weight (R c : ℝ) := (36-11*R/12)/(6-11*c/12)
def coeff (c : ℝ) := 11/(72-11*c)-1/288
def beta (c z : ℝ) := (18-price c z-43/8)/2
def delta (c z : ℝ) := (18-price c z)/6-43/16

theorem admissibleWeight (R c : ℝ) (hR : R ≤ 36) (hc : c ≤ 6) :
    0 < 6-11*c/12 ∧ 0 < 36-11*R/12 ∧ 0 < weight R c := by
  have h1 : 0 < 6-11*c/12 := by linarith
  have h2 : 0 < 36-11*R/12 := by linarith
  exact ⟨h1,h2,div_pos h2 h1⟩

theorem sixWeights (R : ℝ) (c : Fin 6 → ℝ) (hR : R ≤ 36)
    (hs : ∑ i, c i = R) : ∑ i, (weight R (c i))⁻¹ = 1 := by
  have h : 0 < 36-11*R/12 := by linarith
  simp only [weight, inv_div, ← Finset.sum_div, Finset.sum_sub_distrib,
    Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul,
    ← Finset.mul_sum, hs]
  apply (div_eq_iff h.ne').mpr
  norm_num

theorem sixSquares (u d : Fin 6 → ℝ) (hd : ∀ i, 0 < d i)
    (hs : ∑ i, (d i)⁻¹ = 1) :
    (∑ i, u i)^2 ≤ ∑ i, d i*(u i)^2 := by
  let x := ∑ i, u i
  have aux (i : Fin 6) : 0 ≤ d i*(u i)^2 - (2*x)*u i + x^2*(d i)⁻¹ := by
    have hh := hd i
    have eq : d i*(u i)^2 - (2*x)*u i + x^2*(d i)⁻¹ =
        (d i*u i - x)^2 / d i := by field_simp; ring
    rw [eq]
    positivity
  have h := Finset.sum_nonneg (s := Finset.univ) (fun i _ => aux i)
  rw [Finset.sum_add_distrib, Finset.sum_sub_distrib, ← Finset.mul_sum,
    ← Finset.mul_sum, hs] at h
  dsimp [x] at h
  linarith only [h]

theorem priceBounds (c z : ℝ) (hc : c ≤ 6) (hz : z^2 ≤ (6-c)*(4+c)) :
    price c z ≤ 3/2 ∧ 1/16 ≤ delta c z ∧
    156-26*c+c^2 ≤ 576*delta c z ∧
    (1188-26*c+c^2)/192 ≤ beta c z := by
  have h : price c z ≤ 3/2 := by
    unfold price
    linarith only [hz, mul_nonneg (sub_nonneg.mpr hc) (show 0 ≤ 20-c by linarith)]
  refine ⟨h, ?_, ?_, ?_⟩
  · unfold delta
    linarith
  · unfold delta price
    linarith
  · unfold beta price
    linarith

theorem alphaIdentity (c z : ℝ) (hc : c ≤ 6) :
    6-price c z/3 - weight (c^2+z^2) c + c =
    11*c^2/(12*(72-11*c)) + coeff c*z^2 := by
  have h2 : 0 < 72-11*c := by linarith
  unfold price weight coeff
  rw [show 6-11*c/12 = (72-11*c)/12 by ring]
  have h := congrArg (fun v : ℝ => (6+11*c/12)*v) (mul_inv_cancel₀ h2.ne')
  simp only [div_eq_mul_inv, mul_inv_rev, inv_inv]
  linarith only [h]

theorem firstCost (c : ℝ) (hl : -4 ≤ c) (hu : c ≤ 6) :
    0 < coeff c ∧ 4/(9*coeff c) ≤ (72-11*c)/23 := by
  have h : 0 < 72-11*c := by linarith
  have a : 0 < coeff c := by
    unfold coeff
    exact sub_pos.mpr ((lt_div_iff₀ h).mpr (by linarith))
  refine ⟨a, (div_le_iff₀ (by positivity)).mpr ?_⟩
  unfold coeff
  field_simp
  nlinarith only [mul_nonneg h.le (by linarith : 0 ≤ 152+11*c)]

theorem secondPolynomial (c : ℝ) (hl : -4 ≤ c) :
    16*(24+2*c-c^2) < (3+c/3)*(156-26*c+c^2) := by
  by_cases h : c ≤ 0
  · linarith only [h, mul_nonneg (show 0 ≤ 31+c by linarith) (sq_nonneg c)]
  · linarith only [mul_nonneg (not_le.mp h).le (sq_nonneg c), sq_nonneg (31*c-87)]

theorem secondCost (c z : ℝ) (hl : -4 ≤ c) (hu : c ≤ 6)
    (hz : z^2 ≤ (6-c)*(4+c)) :
    0 < 156-26*c+c^2 ∧ 0 < delta c z ∧
    z^2/(36*delta c z) ≤ 16*(24+2*c-c^2)/(156-26*c+c^2) ∧
    16*(24+2*c-c^2)/(156-26*c+c^2) ≤ 3+c/3 := by
  obtain ⟨_,h1,h2,_⟩ := priceBounds c z hu hz
  have hd : 0 < delta c z := by linarith
  have hp : 0 < 156-26*c+c^2 := by
    linarith only [mul_nonneg (sub_nonneg.mpr hu) (show 0 ≤ 20-c by linarith)]
  refine ⟨hp, hd, (div_le_div_iff₀ (by positivity) hp).mpr ?_,
    (div_le_iff₀ hp).mpr (secondPolynomial c hl).le⟩
  linarith only [mul_le_mul_of_nonneg_left h2 (sq_nonneg z),
    mul_le_mul_of_nonneg_right hz hd.le]

theorem combinedCost (c z : ℝ) (hl : -4 ≤ c) (hu : c ≤ 6)
    (hz : z^2 ≤ (6-c)*(4+c)) :
    4/(9*coeff c) + z^2/(36*delta c z) ≤ beta c z := by
  have h1 := (firstCost c hl hu).2
  obtain ⟨_,_,h2,h3⟩ := secondCost c z hl hu hz
  have h4 := (priceBounds c z hu hz).2.2.2
  linarith only [h1,h2,h3,h4,sq_nonneg (23*c+21)]

theorem squareCost (a b x : ℝ) (ha : 0 < a) :
    2*b*x ≤ a*x^2 + b^2/a := by
  rw [← sub_le_iff_le_add', le_div_iff₀ ha]
  linarith only [sq_nonneg (a*x-b)]

/- u, U, D stand for the three lengths in one route. -/
theorem routeEstimate (R c z u U D E P : ℝ)
    (hR : R = c^2+z^2) (hl : -4 ≤ c) (hu : c ≤ 6)
    (hz : z^2 ≤ (6-c)*(4+c))
    (he : E = u^2/3 + U^2/2 + D^2/6) (hp : P = (U^2+D^2)/2) :
    weight R c*u^2 - c*u^2 + (4*z*u*U + z*D*U)/3 + price c z*E ≤
      18*E - (43/8)*P := by
  have ha := (firstCost c hl hu).1
  have hd := (secondCost c z hl hu hz).2.1
  have h1 := squareCost _ (2*U/3) (z*u) ha
  have h2 := squareCost _ (z*U/6) D hd
  have h3 := mul_le_mul_of_nonneg_right (combinedCost c z hl hu hz) (sq_nonneg U)
  have h4 := congrArg (fun v => v*u^2) (alphaIdentity c z hu)
  have h5 : 0 ≤ 11*c^2/(12*(72-11*c))*u^2 := by
    have : 0 < 72-11*c := by linarith
    positivity
  subst R E P
  unfold beta at h3
  unfold delta at h2 h3
  simp only [div_eq_mul_inv, mul_inv_rev] at h1 h2 h3 h4 h5 ⊢
  linarith only [h1,h2,h3,h4,h5]

theorem selectedEdge (R J : ℝ) (c z u U D E P : Fin 6 → ℝ)
    (hR : R ≤ 36) (hs : ∑ i, c i = R)
    (ha : ∀ i, R = (c i)^2+(z i)^2) (hl : ∀ i, -4 ≤ c i)
    (hu : ∀ i, c i ≤ 6) (hz : ∀ i, (z i)^2 ≤ (6-c i)*(4+c i))
    (he : ∀ i, E i = (u i)^2/3 + (U i)^2/2 + (D i)^2/6)
    (hp : ∀ i, P i = ((U i)^2+(D i)^2)/2)
    (hJ : J ≤ (∑ i, u i)^2 + ∑ i,
      (-(c i)*(u i)^2 + (4*z i*u i*U i + z i*D i*U i)/3)) :
    J + ∑ i, price (c i) (z i)*E i ≤ ∑ i, (18*E i - (43/8)*P i) := by
  have h := sixSquares u (fun i => weight R (c i))
    (fun i => (admissibleWeight R (c i) hR (hu i)).2.2) (sixWeights R c hR hs)
  apply le_trans (add_le_add_left (hJ.trans (add_le_add_left h _)) _)
  rw [← Finset.sum_add_distrib, ← Finset.sum_add_distrib]
  apply Finset.sum_le_sum
  intro i _
  linarith only [routeEstimate R (c i) (z i) (u i) (U i) (D i)
    (E i) (P i) (ha i) (hl i) (hu i) (hz i) (he i) (hp i)]

#print axioms admissibleWeight
#print axioms sixWeights
#print axioms sixSquares
#print axioms priceBounds
#print axioms alphaIdentity
#print axioms firstCost
#print axioms secondPolynomial
#print axioms secondCost
#print axioms combinedCost
#print axioms squareCost
#print axioms routeEstimate
#print axioms selectedEdge

end YMR212
end
