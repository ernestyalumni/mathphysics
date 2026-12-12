import Mathlib
/-!
The real trace of the product of two complex Gram matrices is a
nonnegative test on a pair of slices. Its lower bound uses only
the number of rows and the squared distance after one alignment.
-/
set_option autoImplicit false
set_option maxHeartbeats 1000000
noncomputable section
namespace YMR143

open Filter Matrix MeasureTheory
open scoped Classical BigOperators Topology Matrix.Norms.Frobenius ComplexConjugate

variable {α ι : Type*} [Fintype α] [Fintype ι]

def gram (U : Matrix α ι ℂ) := Uᴴ * U

def norm2 (U : Matrix α ι ℂ) := ∑ i, ∑ j, ‖U i j‖ ^ 2

def overlap (U V : Matrix α ι ℂ) := ((gram U * gram V).trace).re

theorem trace_square (U : Matrix α ι ℂ) :
    (U * Uᴴ).trace.re = norm2 U := by
  simp only [Matrix.trace,diag_apply,mul_apply,conjTranspose_apply,Complex.re_sum,
    Complex.star_def,Complex.mul_conj,Complex.ofReal_re,Complex.sq_norm,norm2]

theorem gram_trace (U : Matrix α ι ℂ) :
    (gram U).trace.re = norm2 U := by
  rw [gram,trace_mul_comm,trace_square]

theorem unit_trace (U : Matrix α ι ℂ) (diag : ∀ i, gram U i i = 1) :
    norm2 U = Fintype.card ι := by
  rw [← gram_trace,Matrix.trace]
  simp [diag]

theorem cross_square (U V : Matrix α ι ℂ) :
    overlap U V = norm2 (U * Vᴴ) := by
  rw [← trace_square,conjTranspose_mul,conjTranspose_conjTranspose]
  unfold overlap gram
  rw [Matrix.mul_assoc Uᴴ,trace_mul_comm Uᴴ]
  simp only [Matrix.mul_assoc]

theorem overlap_nn (U V : Matrix α ι ℂ) : 0 ≤ overlap U V := by
  rw [cross_square]
  exact Finset.sum_nonneg fun i _ => Finset.sum_nonneg fun j _ => sq_nonneg _

theorem trace_cs (A : Matrix α α ℂ) :
    (A.trace.re)^2 ≤ (Fintype.card α : ℝ) * norm2 A := by
  have c := Finset.sum_mul_sq_le_sq_mul_sq Finset.univ (fun _ : α => (1:ℝ))
    (fun i => (A i i).re)
  simp only [one_mul,one_pow,Finset.sum_const,Finset.card_univ,nsmul_eq_mul,mul_one] at c
  rw [Matrix.trace,Complex.re_sum]
  apply c.trans
  refine mul_le_mul_of_nonneg_left (Finset.sum_le_sum fun i _ => ?_) (Nat.cast_nonneg _)
  have r := pow_le_pow_left₀ (abs_nonneg _) (Complex.abs_re_le_norm (A i i)) 2
  rw [sq_abs] at r
  exact r.trans (Finset.single_le_sum (f := fun j => ‖A i j‖ ^ 2)
    (fun j _ => sq_nonneg _) (Finset.mem_univ i))

theorem polar (U V : Matrix α ι ℂ) :
    norm2 (U - V) = norm2 U + norm2 V - 2*(U*Vᴴ).trace.re := by
  have flip : (V*Uᴴ).trace.re = (U*Vᴴ).trace.re := by
    have eq := trace_conjTranspose (U*Vᴴ)
    rw [conjTranspose_mul,conjTranspose_conjTranspose] at eq
    rw [eq,Complex.star_def,Complex.conj_re]
  rw [← trace_square,conjTranspose_sub,Matrix.sub_mul,Matrix.mul_sub,Matrix.mul_sub,
    trace_sub,trace_sub,trace_sub,Complex.sub_re,Complex.sub_re,Complex.sub_re,
    trace_square,trace_square,flip]
  ring

theorem aligned_bound (U V : Matrix α ι ℂ)
    (du : ∀ i, gram U i i = 1) (dv : ∀ i, gram V i i = 1) :
    ((Fintype.card ι : ℝ) - norm2 (U-V)/2)^2 ≤
      (Fintype.card α : ℝ) * overlap U V := by
  rw [polar,unit_trace _ du,unit_trace _ dv,cross_square]
  convert trace_cs (U*Vᴴ) using 1
  ring

#print axioms trace_square
#print axioms gram_trace
#print axioms unit_trace
#print axioms cross_square
#print axioms overlap_nn
#print axioms trace_cs
#print axioms polar
#print axioms aligned_bound
end YMR143
end
