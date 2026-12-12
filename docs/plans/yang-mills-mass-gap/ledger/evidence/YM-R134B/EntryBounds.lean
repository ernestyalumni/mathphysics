import Chronological

/-!
Entrywise comparison with a power of a nonnegative kernel. The coefficient
is independent of the dimension. Positivity here is entrywise and is used
separately from Hermitian symmetry.
-/
set_option autoImplicit false
set_option maxHeartbeats 650000
noncomputable section
namespace YMR134B

open Filter Matrix YMR134S
open scoped Topology BigOperators Classical ComplexOrder

variable {s : ℕ} {K A B : MatrixAt s} {p q : ℕ} {c d : ℝ}

def Entries (K : MatrixAt s) : Prop := ∀ i j, 0 ≤ K i j

theorem Entries.pow (h : Entries K) (p : ℕ) : Entries (K^p) := by
  induction p with
  | zero =>
    intro i j
    rw [pow_zero, Matrix.one_apply]
    split <;> simp
  | succ r ih =>
    intro i j
    rw [pow_succ, Matrix.mul_apply]
    exact Finset.sum_nonneg fun l _ => mul_nonneg (ih i l) (h l j)

theorem positive_norm {x : ℂ} (hx : 0 ≤ x) : ‖x‖ = x.re := by
  obtain ⟨a,b⟩ := Complex.nonneg_iff.mp hx
  have eq : (x.re : ℂ) = x := Complex.ext rfl b
  exact (congrArg norm eq).symm.trans (Complex.norm_of_nonneg a)

theorem positive_sum {ι : Type*} [Fintype ι] (f : ι → ℂ) (h : ∀ i, 0 ≤ f i) :
    ‖∑ i, f i‖ = ∑ i, ‖f i‖ := by
  rw [positive_norm (Finset.sum_nonneg fun i _ => h i), Complex.re_sum]
  exact Finset.sum_congr rfl fun i _ => (positive_norm (h i)).symm

/-- A pulse of duration p is bounded entrywise by c times the free
transfer of that duration. -/
structure Dominated (K : MatrixAt s) (p : ℕ) (c : ℝ) (A : MatrixAt s) : Prop where
  nn : 0 ≤ c
  bound : ∀ i j, ‖A i j‖ ≤ c * ‖(K^p) i j‖

namespace Dominated

theorem step (K : MatrixAt s) (p : ℕ) : Dominated K p 1 (K^p) :=
  ⟨zero_le_one, fun i j => by simp⟩

theorem multiplier (K : MatrixAt s) (p : ℕ) (f : Fin s → ℂ) (hc : 0 ≤ c)
    (hf : ∀ i, ‖f i‖ ≤ c) :
    Dominated K p c (diagonal f * K^p) := by
  refine ⟨hc, fun i j => ?_⟩
  rw [diagonal_mul, norm_mul]
  exact mul_le_mul_of_nonneg_right (hf i) (norm_nonneg _)

theorem adjoint (a : Dominated K p c A) (h : K.IsHermitian) :
    Dominated K p c Aᴴ := by
  refine ⟨a.nn, fun i j => ?_⟩
  have he : ‖(K^p) j i‖ = ‖(K^p) i j‖ := by
    calc
      _ = ‖(K^p)ᴴ i j‖ := by simp [Matrix.conjTranspose_apply]
      _ = _ := by rw [(h.pow p).eq]
  rw [conjTranspose_apply, norm_star, ← he]
  exact a.bound j i

theorem mul (a : Dominated K p c A) (h : Entries K) (b : Dominated K q d B) :
    Dominated K (p+q) (c*d) (A*B) := by
  refine ⟨mul_nonneg a.nn b.nn, fun i j => ?_⟩
  rw [pow_add, Matrix.mul_apply, Matrix.mul_apply]
  rw [positive_sum _ (fun l => mul_nonneg (h.pow p i l) (h.pow q l j)), Finset.mul_sum]
  refine (norm_sum_le _ _).trans (Finset.sum_le_sum fun l _ => ?_)
  rw [norm_mul, norm_mul]
  calc
    _ ≤ c * ‖(K^p) i l‖ * (d * ‖(K^q) l j‖) :=
      mul_le_mul (a.bound i l) (b.bound l j) (norm_nonneg _)
        (mul_nonneg a.nn (norm_nonneg _))
    _ = _ := by ring

theorem trace_bound (a : Dominated K p c A) (h : Entries K) :
    ‖A.trace‖ ≤ c * ‖(K^p).trace‖ := by
  change ‖∑ i, A i i‖ ≤ c * ‖∑ i, (K^p) i i‖
  rw [positive_sum _ (fun i => h.pow p i i), Finset.mul_sum]
  exact (norm_sum_le _ _).trans (Finset.sum_le_sum fun i _ => a.bound i i)

theorem norm_ratio (a : Dominated K p c A) (h : Entries K) :
    ‖A.trace / (K^p).trace‖ ≤ c := by
  by_cases z : (K^p).trace = 0
  · simpa only [z, div_zero, norm_zero] using a.nn
  rw [norm_div]
  exact (div_le_iff₀ (norm_pos_iff.mpr z)).mpr (a.trace_bound h)

end Dominated

#print axioms Entries.pow
#print axioms positive_norm
#print axioms positive_sum
#print axioms Dominated.step
#print axioms Dominated.multiplier
#print axioms Dominated.adjoint
#print axioms Dominated.mul
#print axioms Dominated.trace_bound
#print axioms Dominated.norm_ratio
end YMR134B
end
