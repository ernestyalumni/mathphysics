import CenterTable

set_option autoImplicit false
noncomputable section
namespace YM.CenterEndpoint
open Finset
open scoped BigOperators Classical

theorem opposite_affinity {H : Type*} [Fintype H] (v w f : H → ℝ)
    (v1 : ∑ x,v x^2=1) (w1 : ∑ x,w x^2=1) (sign : ∀ x,f x^2=1)
    {r : ℝ} (left : ∑ x,f x*v x^2=r) (right : ∑ x,f x*w x^2 = -r) :
    (∑ x,v x*w x)^2≤1-r^2 := by
  let a := fun x => f x*(v x-w x)
  let b := fun x => v x+w x
  have ab (x) : a x*b x=f x*v x^2-f x*w x^2 := by unfold a b; ring
  have aa (x) : a x^2=v x^2+w x^2-2*(v x*w x) := by unfold a; rw [mul_pow,sign,one_mul]; ring
  have bb (x) : b x^2=v x^2+w x^2+2*(v x*w x) := by unfold b; ring
  have cs := sum_mul_sq_le_sq_mul_sq univ a b
  simp only [ab,aa,bb,Finset.sum_add_distrib,Finset.sum_sub_distrib,←Finset.mul_sum,left,right,v1,w1] at cs
  nlinarith only [cs]

abbrev Bits := Fin 3 → ZMod 2
def coordinate (i : Fin 3) (x : Bits) : ℝ := if x i=0 then 1 else -1

theorem center_seven (v : Bits → ℝ) (norm : ∑ x,v x^2=1) {r : ℝ}
    (isotropic : ∀ i, ∑ x,coordinate i x*v x^2=r) :
    (∑ x,∑ y,gram v x y^2)≤1-7*r^2/8 := by
  have zero : affinity v 0=1 := by simpa only [affinity,sub_zero,←sq] using norm
  have bound (d : Bits) (nd : d≠0) : affinity v d^2≤1-r^2 := by
    obtain ⟨i,hi⟩ : ∃ i,d i≠0 := by
      by_contra! all; exact nd (funext all)
    have toggle (x : Bits) : coordinate i x= -coordinate i (x-d) := by
      have ar : ∀ a b : ZMod 2,b≠0 → (a=0 ↔ a-b≠0) := by decide
      have h := ar (x i) (d i) hi
      by_cases e : x i=0
      · simp [coordinate,Pi.sub_apply,e,hi]
      · have eq : x i-d i=0 := by by_contra neq; exact e (h.mpr neq)
        simp [coordinate,Pi.sub_apply,e,eq]
    have flipped : (∑ x,coordinate i x*v (x-d)^2)= -r := by
      calc
        _=∑ x,-(coordinate i (x-d)*v (x-d)^2) := by
          apply Finset.sum_congr rfl; intro x _; rw [toggle x,neg_mul]
        _= -r := by
          rw [Finset.sum_neg_distrib]
          exact congrArg Neg.neg (((Equiv.subRight d).sum_comp (fun x => coordinate i x*v x^2)).trans (isotropic i))
    apply opposite_affinity v (fun x => v (x-d)) (coordinate i) norm
      ((Equiv.subRight d).sum_comp (fun x => v x^2) |>.trans norm) _ (isotropic i) flipped
    intro x; by_cases h : x i=0 <;> simp [coordinate,h]
  have cap (d : Bits) : affinity v d^2 ≤ if d=0 then 1 else 1-r^2 := by
    by_cases h : d=0
    · simp [h,zero]
    · simpa [h] using bound d h
  have sum := Finset.sum_le_sum (s:=Finset.univ) (fun d _ => cap d)
  have card : Fintype.card Bits=8 := by decide
  have tab : (∑ d : Bits,if d=0 then (1:ℝ) else 1-r^2)=1+7*(1-r^2) := by
    rw [←Finset.sum_erase_add _ _ (Finset.mem_univ (0:Bits))]
    simp only [ite_true]
    have off : (∑ d ∈ Finset.univ.erase (0:Bits),if d=0 then (1:ℝ) else 1-r^2)=
        ∑ _d ∈ Finset.univ.erase (0:Bits),(1-r^2) :=
      by
        apply Finset.sum_congr rfl
        intro x hx
        simp [Finset.ne_of_mem_erase hx]
    rw [off]
    simp [card,add_comm]
    ring
  rw [tab] at sum
  rw [difference_purity,card]
  norm_num at *
  linarith

#print axioms opposite_affinity
#print axioms center_seven
end YM.CenterEndpoint
end
