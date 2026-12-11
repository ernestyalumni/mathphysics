import NativeMargin

/-! A positive two-level diagnostic for an incorrectly strengthened row statement.
Take a diagonal spectrum (1,49/50), b=64, j=1, and any N at least 256.
These are exact rational inequalities. -/
namespace YMA07

theorem stronger_margin_fails :
    let a := (49/50:ℝ)
    (1+a^(2^1*64))^2/(1+a^(2*(2^1*64)))-1 < 3*z 1/4 ∧
    a^64 ≤ alpha ∧ alpha^64 < a^64 := by
  norm_num [z,alpha]

#print axioms stronger_margin_fails
end YMA07
