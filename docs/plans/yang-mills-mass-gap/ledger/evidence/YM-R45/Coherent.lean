import TopBasis

set_option autoImplicit false
set_option format.width 200
noncomputable section
namespace YM.Independent.FiniteTransfer
open Matrix Unitary Finset
open scoped BigOperators ComplexOrder
variable {ι α : Type*} [Fintype ι] [DecidableEq ι] [Fintype α]

def coherent (c : α → ℂ) (D : α → Mat ι) : Mat ι := ∑ u, c u • D u

def groundPair (w : ι → ℝ) (o : ι) (s : ℕ) (D E : Mat ι) : ℂ :=
  (D.conjTranspose*(diagHeat w)^s*E) o o

omit [Fintype ι] [DecidableEq ι] in
theorem coherent_mean (c : α → ℂ) (D : α → Mat ι) (o : ι) :
    coherent c D o o = ∑ u, c u*D u o o := by simp [coherent,Matrix.sum_apply]

theorem coherent_pair (c : α → ℂ) (D : α → Mat ι) (w : ι → ℝ) (o : ι) (s : ℕ) :
    groundPair w o s (coherent c D) (coherent c D) =
      ∑ u,∑ v, star (c u)*c v*groundPair w o s (D u) (D v) := by
  simp only [groundPair,coherent,conjTranspose_sum,conjTranspose_smul,Finset.sum_mul,Finset.mul_sum,
    smul_mul_assoc,mul_smul_comm,Matrix.sum_apply,Matrix.smul_apply,smul_eq_mul]
  rw [Finset.sum_comm]
  apply Finset.sum_congr rfl
  intro i _
  apply Finset.sum_congr rfl
  intro j _
  ring

theorem ground_column (w : ι → ℝ) (o : ι) (t : ℕ) (M : Mat ι) :
    (groundPair w o t M M).re = ∑ i, w i^t*‖M i o‖^2 := by
  have h : groundPair w o t M M = ((∑ i, w i^t*‖M i o‖^2 :ℝ):ℂ) := by
    unfold groundPair
    rw [mul_apply,Complex.ofReal_sum]
    apply Finset.sum_congr rfl
    intro i _
    rw [diagHeat,diagonal_pow,mul_diagonal]
    simp only [conjTranspose_apply,Pi.pow_apply,Complex.ofReal_mul,Complex.ofReal_pow]
    have z : M i o * star (M i o) = ((‖M i o‖:ℝ):ℂ)^2 := by
      rw [Complex.star_def,Complex.mul_conj,←Complex.ofReal_pow,Complex.sq_norm]
    rw [←z]
    ring
  rw [h,Complex.ofReal_re]

theorem coherent_ground_gap (c : α → ℂ) (D : α → Mat ι) (w : ι → ℝ) (o : ι)
    (one : w o=1) (nn : ∀ i, 0≤w i) (n : ℕ) (q : ℝ) (gate : ∀ i, i≠o → w i^n≤q) :
    let F := fun t => ∑ u,∑ v, star (c u)*c v*groundPair w o t (D u) (D v)
    let b := ∑ u, c u*D u o o
    (F (2*n)).re-‖b‖^2 ≤ q^2*((F 0).re-‖b‖^2) := by
  intro F b
  let M := coherent c D
  have H (t : ℕ) : (F t).re=∑ i,w i^t*‖M i o‖^2 := by
    change (∑ u,∑ v, star (c u)*c v*groundPair w o t (D u) (D v)).re=_
    rw [←coherent_pair,ground_column]
  have base : b=M o o := (coherent_mean c D o).symm
  rw [H,H,base]
  have separate (t : ℕ) : (∑ i,w i^t*‖M i o‖^2)-‖M o o‖^2 =
      ∑ i ∈ univ.erase o, w i^t*‖M i o‖^2 := by
    rw [←sum_erase_add _ _ (mem_univ o),one,one_pow,one_mul,add_sub_cancel_right]
  rw [separate,separate,Finset.mul_sum]
  apply Finset.sum_le_sum
  intro i hi
  simp only [pow_zero,one_mul,Nat.mul_comm 2 n,pow_mul]
  exact mul_le_mul_of_nonneg_right (pow_le_pow_left₀ (pow_nonneg (nn i) _) (gate i (mem_erase.mp hi).1) 2) (sq_nonneg _)

#print axioms coherent_mean
#print axioms coherent_pair
#print axioms ground_column
#print axioms coherent_ground_gap
end YM.Independent.FiniteTransfer
end
