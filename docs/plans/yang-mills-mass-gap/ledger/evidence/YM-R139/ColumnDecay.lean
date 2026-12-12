import SupportHeat

/-! The leading column cancels in each adjacent difference. No mean occurs. -/
set_option autoImplicit false
set_option maxHeartbeats 2500000
noncomputable section
namespace YMR139
open Matrix Unitary Finset YM.Independent.FiniteTransfer YMR134S
open scoped BigOperators ComplexOrder Classical

variable {s : ℕ}

/-- One finite ground column at shift 2jm. -/
def column (w : Fin s → ℝ) (o : Fin s) (D : MatrixAt s) (m j : ℕ) : ℝ :=
  (groundPair w o (2 * (j * m)) D D).re

theorem column_sum (w : Fin s → ℝ) (o : Fin s) (D : MatrixAt s) (m j : ℕ) :
    column w o D m j =
    ∑ i, ((w i ^ m)^2)^j * ‖D i o‖^2 := by
  rw [column, ground_column]
  apply Finset.sum_congr rfl
  intro i _
  rw [show 2 * (j * m) = (m * 2) * j by ring, pow_mul, pow_mul]

theorem column_step {m j : ℕ} {q : ℝ} (w : Fin s → ℝ) (o : Fin s)
    (D : MatrixAt s) (ho : w o = 1) (hw : ∀ i, 0 ≤ w i)
    (hw1 : ∀ i, w i ≤ 1) (gate : ∀ i, i ≠ o → w i ^ m ≤ q) :
    column w o D m (j+1) - column w o D m (j+2) ≤
      q^2 * (column w o D m j - column w o D m (j+1)) := by
  simp only [column_sum, ← Finset.sum_sub_distrib, Finset.mul_sum]
  refine Finset.sum_le_sum fun i _ => ?_
  by_cases e : i = o
  · subst i
    simp [ho]
  let x := (w i ^ m)^2
  have hx : x ≤ q^2 := pow_le_pow_left₀ (pow_nonneg (hw i) m) (gate i e) 2
  have hx0 : 0 ≤ x := sq_nonneg _
  have hx1 : x ≤ 1 := pow_le_one₀ (pow_nonneg (hw i) m) (pow_le_one₀ (hw i) (hw1 i))
  have a := mul_nonneg
    (mul_nonneg (sub_nonneg.mpr hx) (sub_nonneg.mpr hx1))
    (mul_nonneg (pow_nonneg hx0 j) (sq_nonneg ‖D i o‖))
  change x^(j+1)*_ - x^(j+2)*_ ≤ q^2 * (x^j*_ - x^(j+1)*_)
  rw [pow_succ x (j+1), pow_succ x j]
  linarith only [a]

/-- A scalar inequality sufficient for the raw decay estimate. -/
theorem iterate_differences (C : ℕ → ℝ) (q : ℝ)
    (step : ∀ j, C (j+1) - C (j+2) ≤ q^2 * (C j - C (j+1))) (j : ℕ) :
    C j - C (j+1) ≤ (C 0 - C 1) * (q^2)^j := by
  induction j with
  | zero => simp
  | succ j ih =>
    apply (step j).trans
    have h := mul_le_mul_of_nonneg_left ih (sq_nonneg q)
    rw [pow_succ]
    exact h.trans_eq (by ring)

#print axioms column_sum
#print axioms column_step
#print axioms iterate_differences
end YMR139
end
