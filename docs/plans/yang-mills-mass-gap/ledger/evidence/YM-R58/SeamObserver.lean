import Mathlib

set_option autoImplicit false
noncomputable section
namespace YM.OpenSeam
open Matrix Finset
open scoped BigOperators Matrix
variable {ι : Type*} [Fintype ι] [DecidableEq ι]

def opened (K : Matrix ι ι ℝ) (u : ι → ℝ) (s : ℕ) := u ⬝ᵥ ((K^s) *ᵥ u)

def oldJoin (K : Matrix ι ι ℝ) (u : ι → ℝ) (s m : ℕ) (x y z : ι) :=
  (u ᵥ* (K^s)) x*u x*((K^m) y z*K z y)

def newJoin (K : Matrix ι ι ℝ) (u : ι → ℝ) (s m : ℕ) (x y z : ι) :=
  (u ᵥ* (K^s)) x*(K x y*((K^m) y z*u z))

theorem old_join_sum (K : Matrix ι ι ℝ) (u : ι → ℝ) (s m : ℕ) :
    (∑ x,∑ y,∑ z,oldJoin K u s m x y z)=opened K u s*(K^(m+1)).trace := by
  unfold oldJoin opened
  rw [dotProduct_mulVec,pow_succ,Matrix.trace]
  simp only [Matrix.diag_apply,Matrix.mul_apply,dotProduct]
  rw [Finset.sum_mul]
  simp only [Finset.mul_sum]

theorem new_join_sum (K : Matrix ι ι ℝ) (u : ι → ℝ) (s m : ℕ) :
    (∑ x,∑ y,∑ z,newJoin K u s m x y z)=opened K u (s+(m+1)) := by
  have power : K^(s+(m+1))=(K^s)*(K*K^m) := by rw [pow_add,pow_succ']
  unfold opened
  rw [power,←mulVec_mulVec,←mulVec_mulVec,dotProduct_mulVec]
  simp only [dotProduct,mulVec,Finset.mul_sum,newJoin]

def signedLabel (a b : ℝ) := (b-a)/(a+b)
def switchProb (a b : ℝ) := 2*a*b/(a+b)^2

theorem local_signed (a b : ℝ) (ha : 0≤a) (hb : 0≤b) :
    (a+b)*signedLabel a b=b-a := by
  by_cases zero : a+b=0
  · have az : a=0 := by linarith
    have bz : b=0 := by linarith
    simp [az,bz]
  · unfold signedLabel; field_simp

omit [DecidableEq ι] in
theorem signed_mean (a b : ι → ℝ) (ha : ∀ i,0≤a i) (hb : ∀ i,0≤b i) :
    (∑ i,(a i+b i)*signedLabel (a i) (b i))=(∑ i,b i)-(∑ i,a i) := by
  simp only [local_signed _ _ (ha _) (hb _),Finset.sum_sub_distrib]

theorem signed_threshold {A B c : ℝ} (ap : 0<A) (bp : 0<B) (cp : 0<c) :
    c≤B/A ↔ (c-1)/(c+1) ≤ signedLabel A B := by
  unfold signedLabel
  rw [le_div_iff₀ ap,div_le_div_iff₀ (by linarith) (by linarith)]
  constructor <;> intro h <;> nlinarith

theorem switch_identity {a b : ℝ} (h : 0<a+b) :
    2*switchProb a b=1-(signedLabel a b)^2 := by
  unfold switchProb signedLabel
  field_simp [h.ne']; ring

theorem switch_overlap {a b : ℝ} (ha : 0≤a) (hb : 0≤b) :
    (a+b)*switchProb a b≤Real.sqrt a*Real.sqrt b := by
  by_cases zero : a+b=0
  · have az : a=0 := by linarith
    have bz : b=0 := by linarith
    simp [az,bz]
  have hp : 0<a+b := lt_of_le_of_ne (add_nonneg ha hb) (Ne.symm zero)
  unfold switchProb
  rw [show (a+b)*(2*a*b/(a+b)^2)=2*a*b/(a+b) by field_simp,div_le_iff₀ hp]
  have x := Real.sq_sqrt ha
  have y := Real.sq_sqrt hb
  have w := mul_nonneg (mul_nonneg (Real.sqrt_nonneg a) (Real.sqrt_nonneg b)) (sq_nonneg (Real.sqrt a-Real.sqrt b))
  calc
    2*a*b=2*(Real.sqrt a)^2*(Real.sqrt b)^2 := by rw [x,y]
    _≤Real.sqrt a*Real.sqrt b*((Real.sqrt a)^2+(Real.sqrt b)^2) := by nlinarith only [w]
    _=_ := by rw [x,y]

#print axioms old_join_sum
#print axioms new_join_sum
#print axioms local_signed
#print axioms signed_mean
#print axioms signed_threshold
#print axioms switch_identity
#print axioms switch_overlap
end YM.OpenSeam
end
