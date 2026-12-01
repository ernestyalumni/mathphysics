import Compression
import Mathlib.Analysis.SpecialFunctions.Log.Basic

set_option autoImplicit false
set_option format.width 200
noncomputable section
namespace YM.Independent.EndpointCompression
open Finset Matrix
open scoped BigOperators
variable {I J : Type*} [Fintype I] [Fintype J]

theorem exponential_average {T : Type*} [Fintype T] (w h : T → ℝ) (pos : ∀ t,0≤w t)
    (Z : ℝ) (mass : ∑ t,w t=Z) (zp : 0<Z) :
    Z*Real.exp (-(∑ t,w t*h t)/Z) ≤ ∑ t,w t*Real.exp (-h t) := by
  let v := (∑ t,w t*h t)/Z
  have mean : Z*v=∑ t,w t*h t := by dsimp [v]; field_simp
  have zero : (∑ t,w t*(v-h t))=0 := by
    simp only [mul_sub,Finset.sum_sub_distrib,←Finset.sum_mul,mass,mean,sub_self]
  have lower (t : T) : w t*((1+(v-h t))*Real.exp (-v))≤w t*Real.exp (-h t) := by
    apply mul_le_mul_of_nonneg_left _ (pos t)
    calc
      _ ≤ Real.exp (v-h t)*Real.exp (-v) := mul_le_mul_of_nonneg_right
        (by linarith [Real.add_one_le_exp (v-h t)]) (Real.exp_pos _).le
      _ = _ := by rw [←Real.exp_add]; congr 1; ring
  have summed := Finset.sum_le_sum (s:=Finset.univ) (fun t _ => lower t)
  simp only [←mul_assoc,←Finset.sum_mul,mul_add,mul_one,Finset.sum_add_distrib,mass,zero,add_zero] at summed
  simpa only [neg_div,v] using summed

abbrev CycleIndex (I J : Type*) := (I × J) × (I × J)
def cycle (M : Matrix I J ℝ) (z : CycleIndex I J) :=
  M z.1.1 z.1.2*M z.2.1 z.1.2*M z.2.1 z.2.2*M z.1.1 z.2.2
def localLoss (D : Matrix I J ℝ) (z : CycleIndex I J) :=
  (D z.1.1 z.1.2+D z.2.1 z.1.2+D z.2.1 z.2.2+D z.1.1 z.2.2)/2

theorem cycle_sum (M : Matrix I J ℝ) : ∑ z,cycle M z=purity M := by
  rw [gram_purity]
  simp only [sizeSq,Matrix.mul_apply,transpose_apply,sq,Finset.sum_mul,Finset.mul_sum,cycle,Fintype.sum_prod_type]
  apply Finset.sum_congr rfl
  intro i _
  rw [Finset.sum_comm]
  apply Finset.sum_congr rfl
  intro k _
  apply Finset.sum_congr rfl
  intro j _
  apply Finset.sum_congr rfl
  intro l _
  ring

def rowSwap : CycleIndex I J ≃ CycleIndex I J :=
  ⟨fun z => ((z.2.1,z.1.2),(z.1.1,z.2.2)),fun z => ((z.2.1,z.1.2),(z.1.1,z.2.2)),fun _ => rfl,fun _ => rfl⟩
def colSwap : CycleIndex I J ≃ CycleIndex I J :=
  ⟨fun z => ((z.1.1,z.2.2),(z.2.1,z.1.2)),fun z => ((z.1.1,z.2.2),(z.2.1,z.1.2)),fun _ => rfl,fun _ => rfl⟩

theorem four_margins (M D : Matrix I J ℝ) :
    (∑ z,cycle M z*localLoss D z)=2*(∑ z,cycle M z*D z.1.1 z.1.2) := by
  let f := fun z : CycleIndex I J => cycle M z*D z.1.1 z.1.2
  let r : CycleIndex I J ≃ _ := rowSwap
  let c : CycleIndex I J ≃ _ := colSwap
  have id (z : CycleIndex I J) : cycle M z*localLoss D z=(f z+f (r z)+f ((r.trans c) z)+f (c z))/2 := by
    dsimp [r,c,f,rowSwap,colSwap,cycle,localLoss]
    ring
  simp_rw [id]
  rw [←Finset.sum_div]
  simp only [Finset.sum_add_distrib,Equiv.sum_comp]
  change ((∑ z,f z)+(∑ z,f z)+(∑ z,f z)+(∑ z,f z))/2 = 2*(∑ z,f z)
  ring

theorem weighted_certificate (M B D : Matrix I J ℝ) (nn : ∀ i j,0≤M i j)
    (entry : ∀ i j,M i j*Real.exp (-D i j/2)≤B i j) (zp : 0<purity M) :
    purity M*Real.exp (-(2*(∑ z,cycle M z*D z.1.1 z.1.2))/purity M) ≤ purity B := by
  have cp : ∀ z,0≤cycle M z := by intro z; exact mul_nonneg (mul_nonneg (mul_nonneg (nn _ _) (nn _ _)) (nn _ _)) (nn _ _)
  let H : Matrix I J ℝ := fun i j => M i j*Real.exp (-D i j/2)
  have hn (i j) : 0≤H i j := mul_nonneg (nn i j) (Real.exp_pos _).le
  have small (z : CycleIndex I J) : cycle H z≤cycle B z := by
    unfold cycle
    have bn (i j) : 0≤B i j := (hn i j).trans (entry i j)
    exact mul_le_mul (mul_le_mul (mul_le_mul (entry _ _) (entry _ _) (hn _ _) (bn _ _)) (entry _ _) (hn _ _) (mul_nonneg (bn _ _) (bn _ _))) (entry _ _) (hn _ _) (mul_nonneg (mul_nonneg (bn _ _) (bn _ _)) (bn _ _))
  have exp (z : CycleIndex I J) : cycle H z = cycle M z*Real.exp (-localLoss D z) := by
    dsimp [H,cycle,localLoss]
    rw [show -((D z.1.1 z.1.2+D z.2.1 z.1.2+D z.2.1 z.2.2+D z.1.1 z.2.2)/2) =
      -D z.1.1 z.1.2/2 + -D z.2.1 z.1.2/2 + -D z.2.1 z.2.2/2 + -D z.1.1 z.2.2/2 by ring]
    simp only [Real.exp_add]
    ring
  have jensen := exponential_average (cycle M) (localLoss D) cp (purity M) (cycle_sum M) zp
  rw [four_margins] at jensen
  apply jensen.trans
  rw [←cycle_sum B]
  exact Finset.sum_le_sum fun z _ => exp z ▸ small z

#print axioms exponential_average
#print axioms cycle_sum
#print axioms four_margins
#print axioms weighted_certificate
end YM.Independent.EndpointCompression
end
