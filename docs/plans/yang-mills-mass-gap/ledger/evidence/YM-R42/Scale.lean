import TraceWords

set_option autoImplicit false
set_option format.width 200
noncomputable section
namespace YM.Independent.FiniteTransfer
open Matrix Unitary
open scoped BigOperators ComplexOrder ComplexConjugate
variable {ι : Type*} [Fintype ι] [DecidableEq ι]

theorem scale_compound (c : ℝ) (D K E : Mat ι) (d t e : ℕ) :
    (((c:ℂ)^d) • D).conjTranspose * (((c:ℂ) • K)^t) * (((c:ℂ)^e) • E) =
      ((c:ℂ)^(d+t+e)) • (D.conjTranspose*K^t*E) := by
  simp only [conjTranspose_smul,star_pow,Complex.star_def,Complex.conj_ofReal,smul_pow,
    smul_mul_assoc,mul_smul_comm,smul_smul,pow_add,mul_assoc]
  congr 1
  ring

omit [DecidableEq ι] in
private lemma trace_scale_cancel (c : ℝ) (hc : c≠0) (A B : Mat ι) (P : ℕ) :
    (((c:ℂ)^P) • A).trace / (((c:ℂ)^P) • B).trace = A.trace/B.trace := by
  have h : ((c:ℂ)^P) ≠ 0 := pow_ne_zero _ (Complex.ofReal_ne_zero.mpr hc)
  rw [trace_smul,trace_smul]
  change ((c:ℂ)^P*A.trace)/((c:ℂ)^P*B.trace)=_
  exact mul_div_mul_left _ _ h

theorem scale_first (c : ℝ) (hc : c≠0) (K D : Mat ι) (d t : ℕ) :
    ((((c:ℂ) • K)^t) * (((c:ℂ)^d) • D)).trace / ((((c:ℂ) • K)^(t+d)).trace) =
    (K^t*D).trace / (K^(t+d)).trace := by
  have scaled : (((c:ℂ) • K)^t) * (((c:ℂ)^d) • D) = (c:ℂ)^(t+d) • (K^t*D) := by
    simp only [smul_pow,smul_mul_assoc,mul_smul_comm,smul_smul,pow_add]
    congr 1
    ring
  rw [scaled,smul_pow]
  exact trace_scale_cancel c hc (K^t*D) (K^(t+d)) (t+d)

theorem scale_reflected (c : ℝ) (hc : c≠0) (K D : Mat ι) (d r h : ℕ) :
    ((((c:ℂ) • K)^r) * (((c:ℂ)^d) • D) * (((c:ℂ) • K)^h) * (((c:ℂ)^d) • D).conjTranspose).trace /
      ((((c:ℂ) • K)^(r+d+h+d)).trace) =
    (K^r*D*K^h*D.conjTranspose).trace/(K^(r+d+h+d)).trace := by
  have scaled : (((c:ℂ) • K)^r) * (((c:ℂ)^d) • D) * (((c:ℂ) • K)^h) * (((c:ℂ)^d) • D).conjTranspose =
      (c:ℂ)^(r+d+h+d) • (K^r*D*K^h*D.conjTranspose) := by
    simp only [conjTranspose_smul,star_pow,Complex.star_def,Complex.conj_ofReal,smul_pow,
      smul_mul_assoc,mul_smul_comm,smul_smul,pow_add]
    congr 1
    ring
  rw [scaled,smul_pow]
  exact trace_scale_cancel c hc (K^r*D*K^h*D.conjTranspose) (K^(r+d+h+d)) (r+d+h+d)

#print axioms scale_compound
#print axioms scale_first
#print axioms scale_reflected
end YM.Independent.FiniteTransfer
end
