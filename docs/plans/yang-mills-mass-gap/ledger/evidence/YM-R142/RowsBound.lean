import SupportBand

/-! An upper bound for a delayed autocorrelation difference. Only
second moments occur. The exterior thermal spectrum is left intact. -/
set_option autoImplicit false
set_option maxHeartbeats 2000000
noncomputable section
namespace YMR142
open Matrix Unitary Finset YM.Independent.FiniteTransfer YMR134S
open scoped BigOperators ComplexOrder Classical

variable {s m j t u h k b : ℕ} {q : ℝ}

/-- The first exponent belongs to the interior row, the second
to the exterior column. -/
def mass (w : Fin s → ℝ) (D : MatrixAt s) (t h : ℕ) : ℝ :=
  ∑ i, ∑ l, w i ^ t * w l ^ h * ‖D i l‖^2

def part (w : Fin s → ℝ) (n : ℕ) := ∑ i, w i ^ n

theorem mass_nn (w : Fin s → ℝ) (D : MatrixAt s) (hw : ∀ i, 0 ≤ w i) :
    0 ≤ mass w D t h :=
  Finset.sum_nonneg fun i _ => Finset.sum_nonneg fun l _ =>
    mul_nonneg (mul_nonneg (pow_nonneg (hw i) _) (pow_nonneg (hw l) _)) (sq_nonneg _)

theorem part_one (w : Fin s → ℝ) (o : Fin s) (ho : w o = 1) (hw : ∀ i, 0 ≤ w i)
    (n : ℕ) : 1 ≤ part w n := by
  rw [part, split_top w o ho]
  exact le_add_of_nonneg_right (Finset.sum_nonneg fun i _ => pow_nonneg (hw i) _)

/-- The later delay can be any one that fits into the longer torus.
No comparison of individual eigenvalue ratios, even at a zero power. -/
theorem rows_bound (w : Fin s → ℝ) (o : Fin s) (D : MatrixAt s)
    (ho : w o = 1) (hw : ∀ i, 0 ≤ w i) (hi : ∀ i, w i ≤ 1)
    (gate : ∀ i, i ≠ o → w i ^ m ≤ q) (t0 : t = 2*(j*m))
    (short : b ≤ h) (later : k ≤ h) :
    mass w D t h - mass w D u k ≤ (q^2)^j * mass w D 0 b := by
  simp only [mass, ← Finset.sum_sub_distrib, Finset.mul_sum, pow_zero, one_mul]
  refine Finset.sum_le_sum fun i _ => Finset.sum_le_sum fun l _ => ?_
  by_cases e : i = o
  · subst i
    simp only [ho, one_pow, one_mul]
    have less : w l ^ h ≤ w l ^ k := pow_le_pow_of_le_one (hw l) (hi l) later
    exact (sub_nonpos.mpr (mul_le_mul_of_nonneg_right less (sq_nonneg _))).trans
      (mul_nonneg (pow_nonneg (sq_nonneg _) _)
        (mul_nonneg (pow_nonneg (hw l) _) (sq_nonneg _)))
  have bound : w i ^ t ≤ (q^2)^j := by
    rw [t0, show 2*(j*m) = (m*2)*j by ring, pow_mul, pow_mul]
    exact pow_le_pow_left₀ (sq_nonneg _)
      (pow_le_pow_left₀ (pow_nonneg (hw i) m) (gate i e) 2) j
  have less : w l ^ h ≤ w l ^ b := pow_le_pow_of_le_one (hw l) (hi l) short
  apply (sub_le_self _ (mul_nonneg
    (mul_nonneg (pow_nonneg (hw i) _) (pow_nonneg (hw l) _)) (sq_nonneg _))).trans
  rw [← mul_assoc ((q^2)^j)]
  exact mul_le_mul_of_nonneg_right
    (mul_le_mul bound less (pow_nonneg (hw l) _) (pow_nonneg (sq_nonneg _) _)) (sq_nonneg _)

#print axioms mass_nn
#print axioms part_one
#print axioms rows_bound
end YMR142
end
