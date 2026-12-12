import Clamp

/-! Two-point mass and the two exact one-point marginals. The three
trace expansions adapt YM-R134B ProbabilityPairs, now with a real
normalized joint weight in the final formulas. -/
set_option autoImplicit false
set_option maxHeartbeats 2400000
noncomputable section
namespace YMR148
open Filter Matrix YMR134S YMR134B YMR147
open scoped Topology BigOperators Classical ComplexOrder

variable {s N t : ℕ}

def mass (A B : MatrixAt s) (i l : Fin s) : ℂ := A i l * B l i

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

variable (K : MatrixAt s) (e : Entries K)

def joint (K : MatrixAt s) (N t : ℕ) (i l : Fin s) : ℝ :=
  (mass (K^t) (K^(N-t)) i l / (K^N).trace).re

theorem tr_nn (e : Entries K) (N : ℕ) : 0 ≤ (K^N).trace :=
  Finset.sum_nonneg fun i _ => e.pow N i i

theorem weight_nn' (e : Entries K) (N t : ℕ) (i l : Fin s) :
    0 ≤ mass (K^t) (K^(N-t)) i l / (K^N).trace :=
  div_nonneg (mul_nonneg (e.pow t i l) (e.pow (N-t) l i)) (tr_nn K e N)

theorem joint_nn (e : Entries K) (N t : ℕ) (i l : Fin s) :
    0 ≤ joint K N t i l :=
  (Complex.nonneg_iff.mp (weight_nn' K e N t i l)).1

theorem weighted_sum (e : Entries K) (N t : ℕ) (u : Fin s → Fin s → ℂ) :
    ((∑ i, ∑ l, u i l * mass (K^t) (K^(N-t)) i l) / (K^N).trace).re =
      ∑ i, ∑ l, (u i l).re * joint K N t i l := by
  simp only [Finset.sum_div,Complex.re_sum]
  refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun l _ => ?_
  rw [mul_div_assoc, Complex.mul_re, ← (Complex.nonneg_iff.mp (weight_nn' K e N t i l)).2,
    mul_zero, sub_zero]
  rfl

theorem two_sum (e : Entries K) (v : Fin s → ℂ) (N t : ℕ) :
    corr K v N t = ∑ i, ∑ l, (star (v i) * v l).re * joint K N t i l := by
  rw [corr,trace_both]
  exact weighted_sum K e N t (fun i l => star (v i) * v l)

theorem zero (v : Fin s → ℂ) (N : ℕ) :
    corr K v N 0 =
      ((diagonal (fun i => ((‖v i‖^2 : ℝ) : ℂ)) * K^N).trace / (K^N).trace).re := by
  have eq : (fun i => star (v i) * v i) = fun i => ((‖v i‖ ^ 2 : ℝ) : ℂ) := by
    funext i
    rw [mul_comm,Complex.star_def,Complex.mul_conj,Complex.sq_norm]
  simp only [corr,pow_zero,mul_one,Nat.sub_zero,Matrix.diagonal_conjTranspose,
    Matrix.diagonal_mul_diagonal,Pi.star_apply]
  rw [eq]

theorem left_sum (e : Entries K) (v : Fin s → ℂ) (ht : t ≤ N) :
    corr K v N 0 = ∑ i, ∑ l, ‖v i‖ ^ 2 * joint K N t i l := by
  have m : K^t * K^(N-t) = K^N := by rw [← pow_add,Nat.add_sub_of_le ht]
  have b := trace_left (K^t) (K^(N-t)) (fun i => ((‖v i‖^2 : ℝ) : ℂ))
  rw [m] at b
  rw [zero,b]
  exact weighted_sum K e N t (fun i _ => ((‖v i‖^2 : ℝ) : ℂ))

theorem right_sum (e : Entries K) (v : Fin s → ℂ) (ht : t ≤ N) :
    corr K v N 0 = ∑ i, ∑ l, ‖v l‖ ^ 2 * joint K N t i l := by
  have m : K^(N-t) * K^t = K^N := by rw [← pow_add,Nat.sub_add_cancel ht]
  have b := trace_right (K^t) (K^(N-t)) (fun i => ((‖v i‖^2 : ℝ) : ℂ))
  rw [m] at b
  rw [zero,b]
  exact weighted_sum K e N t (fun _ l => ((‖v l‖^2 : ℝ) : ℂ))

#print axioms joint_nn
#print axioms weighted_sum
#print axioms two_sum
#print axioms left_sum
#print axioms right_sum
end YMR148
end
