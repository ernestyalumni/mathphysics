import Walsh

set_option autoImplicit false
noncomputable section
namespace YM.CenterWalsh
open Finset
open scoped BigOperators Classical

theorem resolvent_bound (w : V) (s : ℝ) (sign : s=1 ∨ s= -1)
    (norm : 8*(∑ i,w i^2)=1) (large : 98888/100000 ≤ spec w 0^2) :
    s*spin w < 61/500 := by
  let g := fun i => 1 / ((28/5 : ℝ)-s*f i)
  have pos (i) : 0<g i := by rcases sign with rfl|rfl <;> fin_cases i <;> norm_num [g,f]
  have total : (∑ i,g i)=7706720/5336529 := by rcases sign with rfl|rfl <;> norm_num [g,f,Fin.sum_univ_succ]
  have cs := Finset.sq_sum_div_le_sum_sq_div Finset.univ w (g:=g) (fun i _ => pos i)
  have hz : spec w 0=∑ i,w i := by
    unfold spec
    apply sum_congr rfl
    intro i _
    have h : ∀ i,signTable 0 i=1 := by decide
    simp [had,h]
  have prod (i) : w i^2/g i=(28/5)*(w i)^2-s*(f i*(w i)^2) := by
    simp only [g,div_div_eq_mul_div,div_one]; ring
  rw [←hz,total] at cs
  simp only [prod,Finset.sum_sub_distrib,←Finset.mul_sum] at cs
  unfold spin
  linarith only [norm,large,cs]

theorem spin_seed_test (w : V) (pos : ∀ i,0≤w i) (norm : 8*(∑ i,w i^2)=1)
    (seed : Real.exp (-1/45) ≤ purity w) : abs (spin w) < 61/500 := by
  have large := concentration (spec w) ((transform_norm w).trans norm) (leading w pos)
    ((exp_floor.trans seed).trans_eq (transform_purity w).symm)
  have upper := resolvent_bound w 1 (Or.inl rfl) norm large
  have lower := resolvent_bound w (-1) (Or.inr rfl) norm large
  rw [abs_lt]
  constructor <;> linarith

#print axioms resolvent_bound
#print axioms spin_seed_test
end YM.CenterWalsh
end
