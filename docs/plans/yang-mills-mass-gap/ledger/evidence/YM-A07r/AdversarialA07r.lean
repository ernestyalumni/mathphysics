import Mathlib

/-! YM-A07r adversarial controls (Claude, December 12, 2026). Standalone: the two
definitions below are copied verbatim from YM-A07 NativeMargin.lean. -/
set_option autoImplicit false
noncomputable section
namespace YMA07r

def alpha : ℝ := 44 / 45
def z (j : ℕ) : ℝ := alpha ^ (2 ^ j)

/-- Positivity is used. For the signed two-level spectrum (1, -99/100), with j = 0,
b = 1 and N = 2m = 2, the trace-ratio hypothesis of `native_margin` holds, while the
tail conclusion fails and the second level is outside [0,1]. A Hermitian transfer
matrix that is not positive semidefinite would satisfy the same trace data. -/
theorem signed_level_breaks_margin :
    let a := (-(99/100) : ℝ)
    (1 + a^(2^0*1))^2/(1 + a^(2*(2^0*1))) - 1 < 3 * z 0 / 4 ∧
    ¬ (a^2 < 9 * (z 0)^2 / 16) ∧ a < 0 := by
  norm_num [z, alpha]

/-- The threshold 1/45 is used. At kappa = 1/44 the first step of the mixed-box
induction, 2A + (29/50)A^2 <= (2013/1000)A with A = kappa, fails. -/
theorem first_coefficient_fails_at_one_44 :
    let κ := (1/44 : ℝ)
    (2013/1000) * κ < 2 * κ + 29/50 * κ^2 := by
  norm_num

/-- ... and holds at kappa = 1/45, the value used by YM-A07. -/
theorem first_coefficient_holds_at_one_45 :
    let κ := (1/45 : ℝ)
    2 * κ + 29/50 * κ^2 ≤ (2013/1000) * κ := by
  norm_num

#print axioms signed_level_breaks_margin
#print axioms first_coefficient_fails_at_one_44
#print axioms first_coefficient_holds_at_one_45
end YMA07r
