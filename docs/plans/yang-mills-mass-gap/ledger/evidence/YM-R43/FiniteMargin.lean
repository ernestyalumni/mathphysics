import TopBasis

set_option autoImplicit false
set_option format.width 200
noncomputable section
namespace YM.Independent.FiniteTransfer
open Matrix Unitary Finset
open scoped BigOperators ComplexOrder
variable {ι : Type*} [Fintype ι] [DecidableEq ι]

def oddsTail (w : ι → ℝ) (o : ι) (b : ℕ) := ∑ i ∈ univ.erase o, w i^b

theorem split_top (w : ι → ℝ) (o : ι) (hw : w o=1) (b : ℕ) :
    (∑ i, w i^b)=1+oddsTail w o b := by
  rw [← Finset.sum_erase_add _ _ (Finset.mem_univ o),hw,one_pow,add_comm]
  rfl

theorem finite_margin (w : ι → ℝ) (o : ι) (one : w o=1) (range : ∀ i, 0≤w i ∧ w i≤1)
    (j n : ℕ)
    (margin : (∑ i, w i^(2^j*n))^2/(∑ i, w i^(2*(2^j*n))) - 1 ≤
      3*((44/45:ℝ)^(2^j)/44)) :
    (∀ i, i≠o → w i^n ≤ 44/45) ∧
      oddsTail w o (2*(2^j*n)) ≤ (3*((44/45:ℝ)^(2^j)/44))^2 := by
  let b := 2^j*n
  let S := oddsTail w o b
  let J := oddsTail w o (2*b)
  let a := 3*((44/45:ℝ)^(2^j)/44)
  have sp : 0≤S := sum_nonneg fun i _ => pow_nonneg (range i).1 _
  have jp : 0≤J := sum_nonneg fun i _ => pow_nonneg (range i).1 _
  have leS : J ≤ S := by
    apply sum_le_sum
    intro i _
    rw [show 2*b=b+b by omega,pow_add]
    exact mul_le_of_le_one_right (pow_nonneg (range i).1 _) (pow_le_one₀ (range i).1 (range i).2)
  have sqS : J ≤ S^2 := by
    dsimp [J,S,oddsTail]
    simp only [Nat.mul_comm 2 b,pow_mul]
    exact sum_sq_le_sq_sum_of_nonneg (fun i _ => pow_nonneg (range i).1 b)
  rw [split_top w o one,split_top w o one] at margin
  change (1+S)^2/(1+J)-1 ≤ a at margin
  have zpos : 0<1+J := by linarith
  have lo : 1+S ≤ (1+S)^2/(1+J) := by
    apply (le_div_iff₀ zpos).mpr
    nlinarith [mul_nonneg (by linarith : 0≤1+S) (sub_nonneg.mpr leS)]
  have small : S≤a := by linarith
  constructor
  · intro i ne
    have term : w i^b ≤ S := single_le_sum (fun u _ => pow_nonneg (range u).1 _) (mem_erase.mpr ⟨ne,mem_univ i⟩)
    have powq : w i^b ≤ (44/45:ℝ)^(2^j) := by
      have h := term.trans small
      dsimp [a] at h
      nlinarith [pow_nonneg (by norm_num : 0≤(44/45:ℝ)) (2^j)]
    apply le_of_pow_le_pow_left₀ (show 2^j ≠ 0 by positivity) (by norm_num : 0≤(44/45:ℝ))
    simpa only [←pow_mul,Nat.mul_comm n (2^j),b] using powq
  · exact sqS.trans (pow_le_pow_left₀ sp small 2)

theorem normalize_half_ratio (K : Mat ι) (c : ℝ) (hc : c≠0) (b : ℕ) :
    (((((c:ℂ) • K)^b).trace)^2 / ((((c:ℂ) • K)^(2*b)).trace)) =
      ((K^b).trace)^2/(K^(2*b)).trace := by
  have h : ((c:ℂ)^b)^2 ≠ 0 := pow_ne_zero _ (pow_ne_zero _ (Complex.ofReal_ne_zero.mpr hc))
  simp only [smul_pow,trace_smul,smul_eq_mul,mul_pow,Nat.mul_comm 2 b,pow_mul]
  exact mul_div_mul_left _ _ h

theorem normalized_spectral_trace (U : unitary (Mat ι)) (w : ι → ℝ) (b : ℕ) :
    ((conjStarAlgAut ℂ _ U (diagHeat w))^b).trace = ((∑ i,w i^b:ℝ):ℂ) := by
  rw [←map_pow, trace_change]
  simp [diagHeat,diagonal_pow,Complex.ofReal_sum]

#print axioms split_top
#print axioms finite_margin
#print axioms normalize_half_ratio
#print axioms normalized_spectral_trace
end YM.Independent.FiniteTransfer
end
