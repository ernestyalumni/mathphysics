import Mathlib

set_option autoImplicit false
noncomputable section
namespace YM.CenterEndpoint
open Finset
open scoped BigOperators
variable {H : Type*} [Fintype H] [AddCommGroup H] [Nonempty H]

def affinity (v : H → ℝ) (d : H) := ∑ z,v z*v (z-d)
def gram (v : H → ℝ) (x y : H) :=
  (∑ z,v (z-x)*v (z-y))/(Fintype.card H:ℝ)

omit [Nonempty H] in
theorem shifted_gram (v : H → ℝ) (x y : H) :
    gram v x y=affinity v (y-x)/(Fintype.card H:ℝ) := by
  unfold gram affinity
  congr 1
  have eq (z : H) : z-y=(z-x)-(y-x) := by abel
  simp_rw [eq]
  exact (Equiv.subRight x).sum_comp (fun z => v z*v (z-(y-x)))

theorem difference_purity (v : H → ℝ) :
    (∑ x,∑ y,gram v x y^2)=(∑ d,affinity v d^2)/(Fintype.card H:ℝ) := by
  have row (x : H) : (∑ y,affinity v (y-x)^2)=∑ d,affinity v d^2 :=
    (Equiv.subRight x).sum_comp (fun d => affinity v d^2)
  have card : (Fintype.card H:ℝ)≠0 := by exact_mod_cast Fintype.card_ne_zero
  simp only [shifted_gram,div_pow,←Finset.sum_div,row,Finset.sum_const,Finset.card_univ,nsmul_eq_mul]
  field_simp

omit [Fintype H] [Nonempty H] in
theorem center_table (p : H → H → ℝ) (inv : ∀ x y g,p (x+g) (y+g)=p x y) (x y : H) :
    p x y=p 0 (y-x) := by
  simpa [sub_eq_add_neg] using (inv x y (-x)).symm

omit [Nonempty H] in
theorem difference_law (p : H → H → ℝ) (inv : ∀ x y g,p (x+g) (y+g)=p x y) (d : H) :
    (∑ x,p x (x+d))=(Fintype.card H:ℝ)*p 0 d := by
  have eq (x : H) : p x (x+d)=p 0 d := by simpa only [add_sub_cancel_left] using center_table p inv x (x+d)
  simp [eq]

#print axioms shifted_gram
#print axioms difference_purity
#print axioms center_table
#print axioms difference_law
end YM.CenterEndpoint
end
