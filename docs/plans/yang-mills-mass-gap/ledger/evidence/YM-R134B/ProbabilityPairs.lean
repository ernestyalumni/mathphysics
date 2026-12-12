import DiagonalWords

/-!
A positive transition matrix gives a nonnegative joint weight on the two
marked sites. The row and column marginals coincide after cycling the trace.
The argument is uniform in the time shift and in the matrix dimension.
-/
set_option autoImplicit false
set_option maxHeartbeats 650000
noncomputable section
namespace YMR134B

open Filter Matrix YMR134S
open scoped Topology BigOperators Classical ComplexOrder

variable {s : ℕ}

def mass (A B : MatrixAt s) (i l : Fin s) : ℂ := A i l * B l i

theorem trace_mass (A B : MatrixAt s) :
    (A*B).trace = ∑ i, ∑ l, mass A B i l := by
  simp only [Matrix.trace, Matrix.diag_apply, Matrix.mul_apply, mass]

theorem trace_left (A B : MatrixAt s) (v : Fin s → ℂ) :
    (diagonal v * (A*B)).trace = ∑ i, ∑ l, v i * mass A B i l := by
  change (∑ i, (diagonal v * (A*B)) i i) = _
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [Matrix.diagonal_mul, Matrix.mul_apply, Finset.mul_sum]
  rfl

theorem trace_right (A B : MatrixAt s) (v : Fin s → ℂ) :
    (diagonal v * (B*A)).trace = ∑ i, ∑ l, v l * mass A B i l := by
  rw [trace_left, Finset.sum_comm]
  exact Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun l _ => by
    simp only [mass, mul_comm (B l i) (A i l)]

theorem trace_both (A B : MatrixAt s) (v w : Fin s → ℂ) :
    ((diagonal v)ᴴ * A * diagonal w * B).trace =
      ∑ i, ∑ l, star (v i) * w l * mass A B i l := by
  change (∑ i, ((diagonal v)ᴴ * A * diagonal w * B) i i) = _
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [Matrix.mul_apply]
  refine Finset.sum_congr rfl fun l _ => ?_
  rw [Matrix.mul_diagonal, Matrix.diagonal_conjTranspose, Matrix.diagonal_mul]
  simp only [Pi.star_apply, mass]
  ring

theorem near_product {v : ℂ} (hv : ‖v‖ ≤ 1) (w : ℂ) :
    ‖1 - star v * w‖ ≤ ‖1-v‖ + ‖1-w‖ := by
  calc
    _ = ‖(1 - star v) + star v * (1-w)‖ := by congr 1; ring
    _ ≤ ‖1 - star v‖ + ‖star v * (1-w)‖ := norm_add_le _ _
    _ ≤ _ := by
      rw [← star_one, ← star_sub, norm_star, norm_mul, norm_star]
      simpa only [one_mul,star_one] using
        add_le_add_right (mul_le_mul_of_nonneg_right hv (norm_nonneg (1-w))) ‖1-v‖

theorem positive_double (f : Fin s → Fin s → ℂ) (hf : ∀ i l, 0 ≤ f i l) :
    ‖∑ i, ∑ l, f i l‖ = ∑ i, ∑ l, ‖f i l‖ := by
  rw [positive_sum _ (fun i => Finset.sum_nonneg fun l _ => hf i l)]
  exact Finset.sum_congr rfl fun i _ => positive_sum (f i) (hf i)

theorem double_bound (A B : MatrixAt s) (ha : Entries A) (hb : Entries B)
    (v w : Fin s → ℂ) (nv : ∀ i, ‖v i‖ ≤ 1)
    (pv : ∀ i, 0 ≤ 1-v i) (pw : ∀ l, 0 ≤ 1-w l) :
    ‖(A*B).trace - ((diagonal v)ᴴ * A * diagonal w * B).trace‖ ≤
      ‖(A*B).trace - (diagonal v * (A*B)).trace‖ +
      ‖(A*B).trace - (diagonal w * (B*A)).trace‖ := by
  have weight (i l) : 0 ≤ mass A B i l := mul_nonneg (ha i l) (hb l i)
  have dif (x y : ℂ) : y - x*y = (1-x)*y := by ring
  rw [trace_mass, trace_both, trace_left, trace_right]
  simp only [← Finset.sum_sub_distrib, dif]
  rw [positive_double _ (fun i l => mul_nonneg (pv i) (weight i l)),
      positive_double _ (fun i l => mul_nonneg (pw l) (weight i l)),
      ← Finset.sum_add_distrib]
  refine (norm_sum_le _ _).trans (Finset.sum_le_sum fun i _ => ?_)
  rw [← Finset.sum_add_distrib]
  refine (norm_sum_le _ _).trans (Finset.sum_le_sum fun l _ => ?_)
  rw [norm_mul, norm_mul, norm_mul, ← add_mul]
  exact mul_le_mul_of_nonneg_right (near_product (nv i) (w l)) (norm_nonneg _)

theorem pair_distance {N t : ℕ} (K : MatrixAt s) (e : Entries K)
    (ht : t ≤ N) (nz : (K^N).trace ≠ 0) (v w : Fin s → ℂ)
    (nv : ∀ i, ‖v i‖ ≤ 1) (pv : ∀ i, 0 ≤ 1-v i) (pw : ∀ l, 0 ≤ 1-w l) :
    ‖1 - thermalPair K N t v w‖ ≤ ‖1 - thermalMean K N v‖ + ‖1 - thermalMean K N w‖ := by
  have h := double_bound (K^t) (K^(N-t)) (e.pow t) (e.pow (N-t)) v w nv pv pw
  have h₁ : K^t * K^(N-t) = K^N := by rw [← pow_add, Nat.add_sub_of_le ht]
  have h₂ : K^(N-t) * K^t = K^N := by rw [← pow_add, Nat.sub_add_cancel ht]
  rw [h₁,h₂] at h
  have q := div_le_div_of_nonneg_right h (norm_nonneg (K^N).trace)
  rw [← norm_div, add_div, ← norm_div, ← norm_div] at q
  simpa only [sub_div, div_self nz, thermalMean, thermalPair] using q

#print axioms trace_mass
#print axioms trace_left
#print axioms trace_right
#print axioms trace_both
#print axioms near_product
#print axioms double_bound
#print axioms pair_distance
end YMR134B
end
