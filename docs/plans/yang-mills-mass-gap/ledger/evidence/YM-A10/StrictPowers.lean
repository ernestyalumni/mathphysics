import PairedKernel

/-!
For a common sequence of positive approximants, positivity of the
second limiting moment implies positivity of every positive moment.
Positivity of only the first moment would not suffice.
-/
set_option autoImplicit false
noncomputable section
namespace YM.GraphWilson.Seam

open Filter Finset YMA07 YMA08
open scoped Topology BigOperators Classical ComplexOrder

variable {ι : Type*} [Fintype ι] [DecidableEq ι]

theorem matrix_moment_nonneg {M : Mat ι} (h : M.PosSemidef) (n : ℕ) :
    0 ≤ ((M ^ n).trace).re := by
  rw [raw_trace _ h, Complex.ofReal_re]
  exact sum_nonneg fun i _ => pow_nonneg (h.eigenvalues_nonneg i) n

theorem matrix_moment_convex {M : Mat ι} (h : M.PosSemidef) (n : ℕ) :
    ((M ^ (n+1)).trace).re ^ 2 ≤ ((M ^ n).trace).re * ((M ^ (n+2)).trace).re := by
  simp only [raw_trace _ h, Complex.ofReal_re]
  refine sum_sq_le_sum_mul_sum_of_sq_le_mul univ
    (fun i _ => pow_nonneg (h.eigenvalues_nonneg i) n)
    (fun i _ => pow_nonneg (h.eigenvalues_nonneg i) (n+2)) ?_
  intro i _
  rw [← pow_add, ← pow_mul, show (n+1)*2 = n+(n+2) by omega]

theorem positive_powers {B : Box → ℝ} {x : Box} {i : Fin 4}
    (Q : AxisQuadrature B x i) (h2 : 0 < B (Function.update x i 2)) (t : ℕ) (ht : 0 < t) :
    0 < B (Function.update x i t) := by
  let b := fun n => B (Function.update x i n)
  have nn (n : ℕ) (h : 0 < n) : 0 ≤ b n :=
    ge_of_tendsto (Q.tends n h) (Eventually.of_forall fun q => matrix_moment_nonneg (Q.psd q) n)
  have cv (n : ℕ) (h : 0 < n) : b (n+1) ^ 2 ≤ b n * b (n+2) :=
    le_of_tendsto_of_tendsto ((Q.tends (n+1) (by omega)).pow 2)
      ((Q.tends n h).mul (Q.tends (n+2) (by omega)))
      (Eventually.of_forall fun q => matrix_moment_convex (Q.psd q) n)
  have next_pair (n : ℕ) (h : 0 < n) (hp : 0 < b (n+1)) :
      0 < b n ∧ 0 < b (n+2) := by
    have p : 0 < b n * b (n+2) := lt_of_lt_of_le (pow_pos hp 2) (cv n h)
    exact ⟨pos_of_mul_pos_left p (nn _ (by omega)), pos_of_mul_pos_right p (nn n h)⟩
  have later (n : ℕ) : 0 < b (n+2) := by
    induction n with
    | zero => exact h2
    | succ n ih => exact (next_pair (n+1) (by omega) ih).2
  rcases t with _ | _ | n
  · omega
  · exact (next_pair 1 (by decide) h2).1
  · exact later n

theorem all_odd {Z V : Box → ℝ} {x : Box} {i : Fin 4} (W : PairedWilsonTrace Z V x i)
    (h2 : V (Function.update x i 2) < Z (Function.update x i 2)) (hx : 0 < x i) :
    V x < Z x := by
  obtain ⟨s⟩ := paired_kernel_seam W
  obtain ⟨q⟩ := sector_quadrature_of_seam s
  obtain ⟨p⟩ := (projected_quadratures q).2
  have h := positive_powers p (by unfold oddPart; linarith) (x i) hx
  rw [Function.update_eq_self] at h
  unfold oddPart at h
  linarith

#print axioms matrix_moment_convex
#print axioms positive_powers
#print axioms all_odd
end YM.GraphWilson.Seam
end
