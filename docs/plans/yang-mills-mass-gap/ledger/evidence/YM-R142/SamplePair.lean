import ScaledPair

/-! A finite sample, two delayed pairs, one tight pair on half the time period. -/
set_option autoImplicit false
set_option maxHeartbeats 2000000
noncomputable section
namespace YMR142
open Matrix Unitary YM.Independent.FiniteTransfer YMR134S
open scoped BigOperators ComplexOrder Classical

variable {s m n j d t u : ℕ} {q z : ℝ} {K : MatrixAt s}

def rest (n d t : ℕ) : ℕ := 2*n - (d+t+d)

structure Room (m n j d t u : ℕ) : Prop where
  time : t = 2*(j*m)
  later : t ≤ u
  fit : d+u+d ≤ 2*n
  short : d+d ≤ n
  early : t ≤ n

/-- The tail component of Margin is unused. In particular there is
no second multiplication by a small tail or any fourth-word cost. -/
theorem sample_pair (A : MatrixAt s) (room : Room m n j d t u)
    (edge : YMR134.Margin K m (2*n) q z) :
    ratio K A n t (rest n d t) - ratio K A n u (rest n d u) ≤
      (q^2)^j * budget K A n (n-(d+d)) := by
  obtain ⟨time,later,fit,short,early⟩ := room
  obtain ⟨U,w,o,R,rp,ho,hw,hK,gate,_⟩ := edge
  have nn (i) := (hw i).1
  have dd (i) := (hw i).2
  have nz : R⁻¹ ≠ 0 := inv_ne_zero rp.ne'
  change ((R⁻¹ : ℝ) : ℂ) • K = conjStarAlgAut ℂ _ U (diagHeat w) at hK
  let D := coordinate U R⁻¹ d A
  have ok := rows_bound (u := u) (k := rest n d u) (b := n-(d+d))
    (h := rest n d t) w o D ho nn dd gate time
    (by unfold rest; omega) (by unfold rest; omega)
  have p := part_one w o ho nn n
  have p2 := (show (0:ℝ) ≤ 1 by norm_num).trans (part_one w o ho nn (2*n))
  have mass_le : mass w D 0 (n-(d+d)) ≤ mass w D 0 (n-(d+d)) * part w n :=
    le_mul_of_one_le_right (mass_nn w D nn) p
  rw [ratio_eq U R⁻¹ w hK nz A d n t _ (by unfold rest; omega),
    ratio_eq U R⁻¹ w hK nz A d n u _ (by unfold rest; omega),
    budget_eq U R⁻¹ w hK nz A d n _ (by omega), ← sub_div, ← mul_div_assoc]
  exact div_le_div_of_nonneg_right
    (ok.trans (mul_le_mul_of_nonneg_left mass_le (pow_nonneg (sq_nonneg _) _))) p2

#print axioms sample_pair
end YMR142
end
