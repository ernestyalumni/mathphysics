import Mathlib

set_option autoImplicit false

open scoped BigOperators
open Finset

namespace YMFormal

/-- Scalar fourth-trace lower score from first and second block moments. -/
noncomputable def collisionScore (a b : ℝ) : ℝ := b ^ 2 - (a ^ 2 - b) ^ 2 / 2

theorem collisionScore_add_le {a b c d : ℝ}
    (ha : 0 ≤ a) (hb : 0 ≤ b) (hc : 0 ≤ c)
    (hba : b ≤ a ^ 2) (hdc : d ≤ c ^ 2) :
    collisionScore (a + c) (b + d) ≤
      collisionScore a b + collisionScore c d := by
  have hprod : b * d ≤ a ^ 2 * c ^ 2 := by
    calc
      b * d = d * b := mul_comm b d
      _ ≤ c ^ 2 * a ^ 2 := mul_le_mul hdc hba hb (sq_nonneg c)
      _ = a ^ 2 * c ^ 2 := mul_comm _ _
  have hab : 0 ≤ a ^ 2 - b := sub_nonneg.mpr hba
  have hcd : 0 ≤ c ^ 2 - d := sub_nonneg.mpr hdc
  have h₁ : 0 ≤ 2 * a * c * ((a ^ 2 - b) + (c ^ 2 - d)) := by positivity
  have h₂ := mul_nonneg hab hcd
  have h₃ : 0 ≤ 2 * (a ^ 2 * c ^ 2 - b * d) := by linarith
  calc
    collisionScore (a + c) (b + d)
        ≤ collisionScore (a + c) (b + d) +
          (2 * (a ^ 2 * c ^ 2 - b * d) +
            2 * a * c * ((a ^ 2 - b) + (c ^ 2 - d)) +
            (a ^ 2 - b) * (c ^ 2 - d)) := by linarith
    _ = collisionScore a b + collisionScore c d := by
      unfold collisionScore
      ring

/-- The second-moment bound is preserved by adding nonnegative blocks. -/
theorem sum_second_le_first_sq (a b : ℕ → ℝ)
    (ha : ∀ i, 0 ≤ a i) (hb : ∀ i, b i ≤ (a i) ^ 2) (n : ℕ) :
    (∑ i ∈ range n, b i) ≤ (∑ i ∈ range n, a i) ^ 2 := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [sum_range_succ, sum_range_succ]
    have hcross : 0 ≤ (∑ i ∈ range n, a i) * a n :=
      mul_nonneg (Finset.sum_nonneg fun i _ => ha i) (ha n)
    nlinarith [hb n]

theorem finite_collision_refinement (a b : ℕ → ℝ)
    (ha : ∀ i, 0 ≤ a i) (hb : ∀ i, 0 ≤ b i)
    (hba : ∀ i, b i ≤ (a i) ^ 2) (n : ℕ) :
    collisionScore (∑ i ∈ range n, a i) (∑ i ∈ range n, b i) ≤
      ∑ i ∈ range n, collisionScore (a i) (b i) := by
  induction n with
  | zero => simp [collisionScore]
  | succ n ih =>
    rw [sum_range_succ, sum_range_succ, sum_range_succ]
    have hsumA : 0 ≤ ∑ i ∈ range n, a i := Finset.sum_nonneg fun i _ => ha i
    have hsumB : 0 ≤ ∑ i ∈ range n, b i := Finset.sum_nonneg fun i _ => hb i
    exact (collisionScore_add_le hsumA hsumB (ha n)
      (sum_second_le_first_sq a b ha hba n) (hba n)).trans
      (add_le_add ih le_rfl)

/-- An upper bound on normalized collision gives an upper bound on purity. -/
theorem purity_backward_upper {p u : ℝ}
    (hp : 0 < p) (hp_one : p ≤ 1) (hu : u ≤ 1)
    (hc : 1 - (1 / p - 1) ^ 2 / 2 ≤ u) :
    p ≤ 1 / (1 + Real.sqrt (2 * (1 - u))) := by
  have hinv : 0 ≤ 1 / p - 1 := by
    apply sub_nonneg.mpr
    exact (le_div_iff₀ hp).2 (by simpa using hp_one)
  have hs : (Real.sqrt (2 * (1 - u))) ^ 2 = 2 * (1 - u) :=
    Real.sq_sqrt (by linarith)
  have hs_le : Real.sqrt (2 * (1 - u)) ≤ 1 / p - 1 := by
    by_contra! h
    have hpos : 0 < Real.sqrt (2 * (1 - u)) - (1 / p - 1) := sub_pos.mpr h
    have hsum : 0 < Real.sqrt (2 * (1 - u)) + (1 / p - 1) := by linarith
    nlinarith [mul_pos hpos hsum]
  rw [le_div_iff₀ (by positivity : 0 < 1 + Real.sqrt (2 * (1 - u)))]
  have hbound : 1 + Real.sqrt (2 * (1 - u)) ≤ 1 / p := by linarith
  have hcancel : p * (1 / p) = 1 := by field_simp
  exact (mul_le_mul_of_nonneg_left hbound hp.le).trans_eq hcancel

/-- A bounded fourth block moment lifts to the normalized full collision. -/
theorem normalized_collision_from_blocks (a b c : ℕ → ℝ)
    (ha : ∀ i, 0 ≤ a i) (hb : ∀ i, 0 ≤ b i)
    (hba : ∀ i, b i ≤ (a i) ^ 2) (hbc : ∀ i, collisionScore (a i) (b i) ≤ c i)
    (n : ℕ) (hpos : 0 < ∑ i ∈ range n, b i) :
    1 - (((∑ i ∈ range n, a i) ^ 2) / (∑ i ∈ range n, b i) - 1) ^ 2 / 2 ≤
      (∑ i ∈ range n, c i) / (∑ i ∈ range n, b i) ^ 2 := by
  let A := ∑ i ∈ range n, a i
  let B := ∑ i ∈ range n, b i
  change 1 - (A ^ 2 / B - 1) ^ 2 / 2 ≤ (∑ i ∈ range n, c i) / B ^ 2
  have hne : B ≠ 0 := ne_of_gt hpos
  rw [show 1 - (A ^ 2 / B - 1) ^ 2 / 2 = collisionScore A B / B ^ 2 by
    unfold collisionScore
    field_simp]
  exact div_le_div_of_nonneg_right ((finite_collision_refinement a b ha hb hba n).trans
    (Finset.sum_le_sum fun i _ => hbc i)) (sq_nonneg B)

example : (4 / 5 : ℝ) = 1 / (1 + Real.sqrt (2 * (1 - 31 / 32))) := by
  have hs : Real.sqrt (2 * (1 - 31 / 32)) = (1 / 4 : ℝ) := by
    rw [show (2 * (1 - 31 / 32) : ℝ) = (1 / 4 : ℝ) ^ 2 by norm_num,
      Real.sqrt_sq (by norm_num : (0 : ℝ) ≤ 1 / 4)]
  rw [hs]
  norm_num

#print axioms collisionScore_add_le
#print axioms finite_collision_refinement
#print axioms purity_backward_upper
#print axioms normalized_collision_from_blocks

end YMFormal
