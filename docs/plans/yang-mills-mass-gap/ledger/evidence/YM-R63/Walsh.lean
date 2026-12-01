import Mathlib

set_option autoImplicit false
set_option maxHeartbeats 8000000
set_option maxRecDepth 100000
noncomputable section
namespace YM.CenterWalsh
open Finset
open scoped BigOperators Classical

abbrev V := Fin 8 → ℝ
def signTable : Fin 8 → Fin 8 → ℤ :=
  ![![1,1,1,1,1,1,1,1],
   ![1,-1,1,-1,1,-1,1,-1],
   ![1,1,-1,-1,1,1,-1,-1],
   ![1,-1,-1,1,1,-1,-1,1],
   ![1,1,1,1,-1,-1,-1,-1],
   ![1,-1,1,-1,-1,1,-1,1],
   ![1,1,-1,-1,-1,-1,1,1],
   ![1,-1,-1,1,-1,1,1,-1]]
def had (i j : Fin 8) : ℝ := signTable i j

def shift : Fin 8 → Fin 8 → Fin 8 :=
  ![![0,1,2,3,4,5,6,7],
   ![1,0,3,2,5,4,7,6],
   ![2,3,0,1,6,7,4,5],
   ![3,2,1,0,7,6,5,4],
   ![4,5,6,7,0,1,2,3],
   ![5,4,7,6,1,0,3,2],
   ![6,7,4,5,2,3,0,1],
   ![7,6,5,4,3,2,1,0]]

theorem shift_xor : ∀ i j : Fin 8,(shift i j).val=i.val ^^^ j.val := by decide
def f : V := ![1,1/3,1/3,-1/3,1/3,-1/3,-1/3,-1]
def spec (w : V) (k : Fin 8) := ∑ i,had k i*w i
def purity (w : V) := 8*∑ d,(∑ i,w i*w (shift i d))^2
def spin (w : V) := 8*∑ i,f i*(w i)^2

theorem transform_norm (w : V) : (∑ k,spec w k^2)=8*∑ i,w i^2 := by
  norm_num [Fin.sum_univ_succ,spec,had,signTable]
  ring

theorem transform_purity (w : V) : (∑ k,spec w k^4)=purity w := by
  norm_num [Fin.sum_univ_succ,purity,spec,had,signTable,shift]
  ring!

theorem leading (w : V) (pos : ∀ i,0≤w i) (k : Fin 8) : abs (spec w k) ≤ spec w 0 := by
  have hz : spec w 0=∑ i,w i := by
    unfold spec
    apply sum_congr rfl
    intro i _
    have h : ∀ i,signTable 0 i=1 := by decide
    simp [had,h]
  rw [hz,spec]
  apply (Finset.abs_sum_le_sum_abs _ _).trans
  apply sum_le_sum
  intro i _
  rw [abs_mul,abs_of_nonneg (pos i)]
  have signs : ∀ k i,signTable k i=1 ∨ signTable k i= -1 := by decide
  have h : abs (had k i) = 1 := by rcases signs k i with eq|eq <;> norm_num [had,eq]
  rw [h,one_mul]

theorem concentration (a : V) (norm : ∑ k,a k^2=1)
    (dominates : ∀ k, abs (a k) ≤ a 0) (high : 978015/1000000 ≤ ∑ k,a k^4) :
    98888/100000 ≤ a 0^2 := by
  have maxp (k) : a k^2≤a 0^2 := sq_le_sq' ((abs_le.mp (dominates k)).1) ((abs_le.mp (dominates k)).2)
  have coarse : (∑ k,a k^4)≤a 0^2 := by
    calc
      _≤∑ k,(a k)^2*(a 0)^2 := by
        apply sum_le_sum; intro k _; rw [show a k^4=(a k)^2*(a k)^2 by ring]
        exact mul_le_mul_of_nonneg_left (maxp k) (sq_nonneg _)
      _=_ := by rw [←Finset.sum_mul,norm,one_mul]
  have tail := Finset.sum_sq_le_sq_sum_of_nonneg (s:=Finset.univ.erase (0 : Fin 8))
      (f:=fun k => a k^2) (fun k _ => sq_nonneg _)
  simp_rw [show ∀ k,(a k^2)^2=a k^4 by intro k; ring] at tail
  have e2 := Finset.sum_erase_add (s:=Finset.univ) (fun k => a k^2) (Finset.mem_univ (0:Fin 8))
  have e4 := Finset.sum_erase_add (s:=Finset.univ) (fun k => a k^4) (Finset.mem_univ (0:Fin 8))
  rw [norm] at e2
  have h2 : (∑ k ∈ Finset.univ.erase (0:Fin 8),a k^2)=1-a 0^2 := by linarith
  rw [h2] at tail
  by_contra! small
  have h := mul_pos (sub_pos.mpr small) (show 0<98888/100000+a 0^2-1 by linarith)
  nlinarith only [e4,high,tail,h]

theorem exp_floor : (978015/1000000 : ℝ) ≤ Real.exp (-1/45) := by
  have h : (2879/2880 : ℝ)≤Real.exp (-1/2880) := by linarith only [Real.add_one_le_exp (-1/2880)]
  have hp := pow_le_pow_left₀ (by norm_num : (0:ℝ)≤2879/2880) h 64
  calc
    _≤(2879/2880 : ℝ)^64 := by norm_num
    _≤_ := hp
    _=_ := by rw [←Real.exp_nat_mul]; norm_num

#print axioms shift_xor
#print axioms transform_norm
#print axioms transform_purity
#print axioms leading
#print axioms concentration
#print axioms exp_floor
end YM.CenterWalsh
end
