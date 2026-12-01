import FiniteMargin

set_option autoImplicit false
set_option format.width 200
noncomputable section
namespace YM.Independent.FiniteTransfer
open Matrix Unitary Finset
open scoped BigOperators ComplexOrder
variable {ι : Type*} [Fintype ι] [DecidableEq ι]

def openMoment (K J : Mat ι) (s : ℕ) : ℝ := (J*K^s).trace.re

theorem positive_boundary_spectrum (K J : Mat ι) (p : K.PosSemidef) (h : J.PosSemidef) :
    ∃ w v : ι → ℝ, (∀ i,0≤w i) ∧ (∀ i,0≤v i) ∧
      (∀ s, openMoment K J s=∑ i,v i*w i^s) ∧ (∀ n : ℕ,(K^n).trace.re=∑ i,w i^n) := by
  obtain ⟨U,w,nn,eq⟩ := spectral_basis K p
  let T := conjStarAlgAut ℂ (Mat ι) U
  let A := T.symm J
  have coord : J=T A := (T.apply_symm_apply _).symm
  have pos : A.PosSemidef := h.conjTranspose_mul_mul_same (U:Mat ι)
  refine ⟨w,fun i => (A i i).re,nn,fun i => (Complex.nonneg_iff.mp (pos.diag_nonneg (i:=i))).1,?_,?_⟩
  · intro s
    rw [openMoment,trace_mul_comm J,eq,coord,←map_pow,←map_mul,trace_change,diag_first,Complex.re_sum]
    apply Finset.sum_congr rfl
    intro i _
    rw [←Complex.ofReal_pow,Complex.re_ofReal_mul,mul_comm]
  · intro n
    rw [eq,normalized_spectral_trace,Complex.ofReal_re]

theorem open_rayleigh (K J : Mat ι) (p : K.PosSemidef) (h : J.PosSemidef) (s n : ℕ) :
    (openMoment K J (s+n))^2 ≤ (openMoment K J s)^2*(K^(2*n)).trace.re := by
  obtain ⟨w,v,wn,vn,op,period⟩ := positive_boundary_spectrum K J p h
  rw [op,op,period]
  let b := fun i => v i*w i^s
  let Z := ∑ i,w i^(2*n)
  have zpos : 0≤Z := sum_nonneg fun i _ => pow_nonneg (wn i) _
  have non (i) : 0≤b i := mul_nonneg (vn i) (pow_nonneg (wn i) _)
  have gate (i : ι) : w i^n≤Real.sqrt Z := by
    apply Real.le_sqrt_of_sq_le
    have single := single_le_sum (fun j _ => pow_nonneg (wn j) (2*n)) (mem_univ i)
    simpa [Z,two_mul,pow_add,sq] using single
  have cmp := sum_le_sum (s:=Finset.univ) (fun i _ => mul_le_mul_of_nonneg_left (gate i) (non i))
  rw [←sum_mul] at cmp
  have sk : (∑ i,v i*w i^(s+n))=∑ i,b i*w i^n := by simp only [b,pow_add,mul_assoc]
  rw [sk]
  have sqb := pow_le_pow_left₀ (sum_nonneg fun i _ => mul_nonneg (non i) (pow_nonneg (wn i) n)) cmp 2
  simpa only [mul_pow,Real.sq_sqrt zpos] using sqb

theorem open_filter_monotone (K J : Mat ι) (p : K.PosSemidef) (h : J.PosSemidef) (s n k : ℕ) :
    openMoment K J (s+n)*openMoment K J (s+k) ≤ openMoment K J (s+n+k)*openMoment K J s := by
  obtain ⟨w,v,wn,vn,op,_⟩ := positive_boundary_spectrum K J p h
  let b := fun i => v i*w i^s
  have non (i) : 0≤b i := mul_nonneg (vn i) (pow_nonneg (wn i) _)
  have pair (i j : ι) : 0≤ b i*b j*((w i^n-w j^n)*(w i^k-w j^k)) := by
    apply mul_nonneg (mul_nonneg (non i) (non j))
    rcases le_total (w i) (w j) with lo|lo
    · exact mul_nonneg_of_nonpos_of_nonpos (sub_nonpos.mpr (pow_le_pow_left₀ (wn i) lo _))
        (sub_nonpos.mpr (pow_le_pow_left₀ (wn i) lo _))
    · exact mul_nonneg (sub_nonneg.mpr (pow_le_pow_left₀ (wn j) lo _))
        (sub_nonneg.mpr (pow_le_pow_left₀ (wn j) lo _))
  have d := sum_nonneg (s:=Finset.univ) fun i _ => sum_nonneg (s:=Finset.univ) fun j _ => pair i j
  let A := fun i => b i*w i^n*w i^k
  let B := fun i => b i*w i^n
  let C := fun i => b i*w i^k
  have expand (i j : ι) : b i*b j*((w i^n-w j^n)*(w i^k-w j^k)) =
      A i*b j+b i*A j-B i*C j-C i*B j := by dsimp [A,B,C]; ring
  simp_rw [expand] at d
  simp only [sum_sub_distrib,sum_add_distrib,←Finset.mul_sum,←Finset.sum_mul] at d
  have form (j : ℕ) : openMoment K J (s+j)=∑ i,b i*w i^j := by rw [op]; simp [b,pow_add,mul_assoc]
  rw [Nat.add_assoc,form,form,form,op]
  simp only [pow_add,←mul_assoc]
  change (∑ i,B i)*(∑ i,C i) ≤ (∑ i,A i)*(∑ i,b i)
  nlinarith

#print axioms positive_boundary_spectrum
#print axioms open_rayleigh
#print axioms open_filter_monotone
end YM.Independent.FiniteTransfer
end
