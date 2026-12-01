import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.Tactic

set_option autoImplicit false
set_option format.width 200
noncomputable section
namespace YM.Independent.EndpointCompression
open Matrix Finset
open scoped BigOperators Matrix
variable {I J X Y : Type*} [Fintype I] [Fintype J] [Fintype X] [Fintype Y]

def sizeSq (A : Matrix X Y ℝ) := ∑ i,∑ j,A i j^2
def purity (A : Matrix X Y ℝ) := ((A*A.transpose)*(A*A.transpose)).trace

theorem size_transpose (A : Matrix X Y ℝ) : sizeSq A.transpose=sizeSq A := Finset.sum_comm

theorem gram_purity (A : Matrix X Y ℝ) : purity A=sizeSq (A*A.transpose) := by
  let K := A*A.transpose
  have sym : K.transpose=K := by simp [K]
  change (K*K).trace=_
  simp only [Matrix.trace,Matrix.diag_apply,Matrix.mul_apply,sizeSq]
  apply Finset.sum_congr rfl
  intro i _
  apply Finset.sum_congr rfl
  intro j _
  have e : K j i=K i j := congrFun (congrFun sym i) j
  change K i j*K j i=(K i j)^2
  rw [e,sq]

theorem purity_transpose (A : Matrix X Y ℝ) : purity A.transpose=purity A := by
  simp only [purity,transpose_transpose,Matrix.mul_assoc]
  rw [Matrix.trace_mul_comm A.transpose]
  simp only [Matrix.mul_assoc]

theorem row_bessel [DecidableEq I] (E : Matrix I X ℝ) (orth : E*E.transpose=1) (v : X → ℝ) :
    ∑ i,(E.mulVec v i)^2 ≤ ∑ x,v x^2 := by
  let b := E.mulVec v
  let u := E.transpose.mulVec b
  have adj (a : X → ℝ) (c : I → ℝ) : a ⬝ᵥ E.transpose.mulVec c=E.mulVec a ⬝ᵥ c := by
    rw [Matrix.dotProduct_mulVec,Matrix.vecMul_transpose]
  have eu : E.mulVec u=b := by dsimp only [u]; rw [mulVec_mulVec,orth,one_mulVec]
  have vu : v ⬝ᵥ u=b ⬝ᵥ b := adj v b
  have uv : u ⬝ᵥ v=b ⬝ᵥ b := (dotProduct_comm ..).trans vu
  have uu : u ⬝ᵥ u=b ⬝ᵥ b := (adj u b).trans (congrArg (fun w => w ⬝ᵥ b) eu)
  have nonneg : 0≤(v-u) ⬝ᵥ (v-u) := Finset.sum_nonneg fun i _ => mul_self_nonneg _
  rw [sub_dotProduct,dotProduct_sub,dotProduct_sub,uu,uv,vu] at nonneg
  change (∑ i,b i^2) ≤ _
  simp only [sq]
  change b ⬝ᵥ b ≤ v ⬝ᵥ v
  linarith

theorem row_size [DecidableEq I] (E : Matrix I X ℝ) (orth : E*E.transpose=1) (A : Matrix X Y ℝ) :
    sizeSq (E*A)≤sizeSq A := by
  unfold sizeSq
  rw [Finset.sum_comm,Finset.sum_comm (f:=fun x y => A x y^2)]
  exact Finset.sum_le_sum fun j _ => row_bessel E orth (fun i => A i j)

theorem row_purity [DecidableEq I] (E : Matrix I X ℝ) (orth : E*E.transpose=1) (A : Matrix X Y ℝ) :
    purity (E*A)≤purity A := by
  rw [gram_purity,gram_purity,transpose_mul]
  let K := A*A.transpose
  have e : E*A*(A.transpose*E.transpose)=E*(K*E.transpose) := by simp only [K,Matrix.mul_assoc]
  rw [e]
  apply (row_size E orth (K*E.transpose)).trans
  rw [←size_transpose (K*E.transpose),transpose_mul,transpose_transpose]
  exact (row_size E orth K.transpose).trans_eq (size_transpose K)

theorem compression_lower [DecidableEq I] [DecidableEq J] (E : Matrix I X ℝ) (F : Matrix J Y ℝ)
    (e : E*E.transpose=1) (f : F*F.transpose=1) (A : Matrix X Y ℝ) :
    purity (E*A*F.transpose)≤purity A := by
  rw [←purity_transpose (E*A*F.transpose),transpose_mul,transpose_transpose]
  exact ((row_purity F f (E*A).transpose).trans_eq (purity_transpose (E*A))).trans (row_purity E e A)

#print axioms size_transpose
#print axioms gram_purity
#print axioms purity_transpose
#print axioms row_bessel
#print axioms row_size
#print axioms row_purity
#print axioms compression_lower
end YM.Independent.EndpointCompression
end
