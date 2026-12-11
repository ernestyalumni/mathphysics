import Mathlib

/-! Normalized finite transfer eigenvalues on a native period of arbitrary integer length.
The distinguished top index is retained in the full trace; only the tail erases it. -/

set_option autoImplicit false

noncomputable section
namespace YMA07
open Finset
open scoped BigOperators

def alpha : ℝ := 44 / 45
def z (j : ℕ) : ℝ := alpha ^ (2 ^ j)

theorem z_pos (j : ℕ) : 0 < z j := by
  unfold z alpha
  positivity

theorem z_le_one (j : ℕ) : z j ≤ 1 :=
  pow_le_one₀ (by norm_num [alpha] : 0 ≤ alpha) (by norm_num [alpha] : alpha ≤ 1)

variable {ι : Type*} [Fintype ι] [DecidableEq ι]

def tail (w : ι → ℝ) (o : ι) (n : ℕ) : ℝ := ∑ i ∈ univ.erase o, w i ^ n

theorem split_top (w : ι → ℝ) (o : ι) (h : w o = 1) (n : ℕ) :
    (∑ i, w i ^ n) = 1 + tail w o n := by
  rw [← sum_erase_add _ _ (mem_univ o), h, one_pow, add_comm]
  rfl

/-- A positive finite matrix expressed in normalized spectral coordinates.
The ratio is at m and 2m; the tail is at the independent integer N. -/
theorem native_margin (w : ι → ℝ) (o : ι) (one : w o = 1)
    (range : ∀ i, 0 ≤ w i ∧ w i ≤ 1) (j b N : ℕ)
    (period : 2 * (2^j*b) ≤ N)
    (ratio : (∑ i, w i ^ (2^j*b)) ^ 2 / (∑ i, w i ^ (2*(2^j*b))) - 1 < 3 * z j / 4) :
    (∀ i, i ≠ o → w i ^ b ≤ alpha) ∧ tail w o N < 9 * (z j)^2 / 16 := by
  let m := 2^j*b
  let S := tail w o m
  let J := tail w o (2*m)
  have s0 : 0 ≤ S := sum_nonneg fun i _ => pow_nonneg (range i).1 _
  have j0 : 0 ≤ J := sum_nonneg fun i _ => pow_nonneg (range i).1 _
  have js : J ≤ S := by
    exact sum_le_sum fun i _ => pow_le_pow_of_le_one (range i).1 (range i).2 (by omega : m ≤ 2*m)
  have jsq : J ≤ S^2 := by
    dsimp only [J,S,tail]
    simp only [Nat.mul_comm 2 m, pow_mul]
    exact sum_sq_le_sq_sum_of_nonneg (fun i _ => pow_nonneg (range i).1 m)
  rw [split_top w o one, split_top w o one] at ratio
  change (1+S)^2/(1+J)-1 < 3*z j/4 at ratio
  have lower : 1+S ≤ (1+S)^2/(1+J) := by
    apply (le_div_iff₀ (by linarith : 0 < 1+J)).mpr
    nlinarith [mul_nonneg (by linarith : 0 ≤ 1+S) (sub_nonneg.mpr js)]
  have small : S < 3*z j/4 := by linarith
  constructor
  · intro i hi
    have member : i ∈ univ.erase o := mem_erase.mpr ⟨hi,mem_univ i⟩
    have term : w i^m ≤ S := single_le_sum (fun i _ => pow_nonneg (range i).1 _) member
    have scaled : w i^m ≤ z j := by linarith [z_pos j]
    apply le_of_pow_le_pow_left₀ (show 2^j ≠ 0 by positivity) (by norm_num [alpha] : 0 ≤ alpha)
    simpa only [←pow_mul, Nat.mul_comm b (2^j), m, z] using scaled
  · have jt : tail w o N ≤ J := sum_le_sum fun i _ =>
      pow_le_pow_of_le_one (range i).1 (range i).2 period
    apply lt_of_le_of_lt (jt.trans jsq)
    nlinarith [mul_pos (sub_pos.mpr small) (by linarith [z_pos j] : 0 < 3*z j/4 + S)]

#print axioms native_margin
end YMA07
end
