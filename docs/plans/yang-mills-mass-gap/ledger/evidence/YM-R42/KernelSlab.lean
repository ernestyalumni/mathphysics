import Portable
import Scale

set_option autoImplicit false
set_option format.width 200
noncomputable section
namespace YM.Independent.FiniteTransfer
open Matrix Unitary
open scoped BigOperators ComplexOrder ComplexConjugate
variable {m : ℕ}
abbrev Idx (m : ℕ) := Fin (m+1)

/-- The finite slab variance bound on actual matrix traces, in a chosen
normalized eigenbasis. The ground label can be chosen independently of the
number and ordering of excited modes. -/
theorem trace_slab_bound (U : unitary (Mat (Idx m))) (w : Idx m → ℝ)
    (hw : ∀ i, 0≤w i) (one : w 0=1) (D : Mat (Idx m)) (d b r : ℕ) (hr : r≤2*b) :
    let T := conjStarAlgAut ℂ (Mat (Idx m)) U
    let K := T (diagHeat w)
    let A := T D
    let P := 2*(d+b)
    let u := ∑ i : Fin m, (w i.succ)^P
    let Z := 1+u
    let F := (K^(d+2*b)*A).trace/(K^P).trace
    let J := (K^r*A*K^(2*b-r)*A.conjTranspose).trace.re
    Z*‖F-D 0 0‖^2 ≤ u*(J-Z*‖F‖^2) := by
  intro T K A P u Z F J
  have tr (t : ℕ) : (K^t).trace= ((∑ i, w i^t:ℝ):ℂ) := by
    change (T (diagHeat w)^t).trace=_
    rw [←map_pow,trace_change]
    simp [diagHeat,diagonal_pow,Complex.ofReal_sum]
  have mass : (K^P).trace=(Z:ℂ) := by
    rw [tr,Fin.sum_univ_succ,one,one_pow]
  have first : F=(∑ i, (w i^(d+2*b):ℝ) • D i i)/(Z:ℂ) := by
    dsimp only [F]
    rw [mass]
    congr 1
    change (T (diagHeat w)^(d+2*b)*T D).trace=_
    rw [←map_pow,←map_mul,trace_change,diag_first]
    simp only [Complex.real_smul,Complex.ofReal_pow]
  have second : J=∑ i,∑ j, w i^r*w j^(2*b-r)*‖D i j‖^2 := by
    dsimp only [J]
    change (T (diagHeat w)^r * T D * T (diagHeat w)^(2*b-r) * star (T D)).trace.re=_
    rw [←map_star,←map_pow,←map_pow,←map_mul,←map_mul,←map_mul,trace_change]
    rw [show ((diagHeat w)^r * D * (diagHeat w)^(2*b-r) * star D).trace=_ from diag_reflected w D r (2*b-r)]
    exact Complex.ofReal_re _
  rw [first,second]
  exact YMFormal.finite_thermal_slab w hw one D d b r hr

#print axioms trace_slab_bound
end YM.Independent.FiniteTransfer
end
