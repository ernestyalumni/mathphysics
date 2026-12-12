import Gram

/-!
Average the pointwise rank inequality by a tangent to the square.
The positive part is necessary before using an upper bound on displacement.
-/
set_option autoImplicit false
set_option maxHeartbeats 1000000
noncomputable section
namespace YMR143

open Filter Matrix MeasureTheory
open scoped Classical BigOperators Topology Matrix.Norms.Frobenius ComplexConjugate

variable {α ι : Type*} [Fintype α] [Fintype ι]
variable {Ω : Type*} [MeasurableSpace Ω] {P : Measure Ω} [IsProbabilityMeasure P]
  {A B : Ω → Matrix α ι ℂ} {a : ℝ}


private theorem tangent {k R r q : ℝ} (h : (k-r/2)^2 ≤ q) :
    R^2 + R*(2*k-2*R-r) ≤ q := by
  have p := sq_nonneg (k-r/2-R)
  linarith only [h,p]

theorem integrated_overlap
    (du : ∀ u i, gram (A u) i i = 1) (dv : ∀ u i, gram (B u) i i = 1)
    (hd : Integrable (fun u => norm2 (A u-B u)) P)
    (ho : Integrable (fun u => overlap (A u) (B u)) P)
    (cost : (∫ u, norm2 (A u-B u) ∂P) ≤ 2*(Fintype.card ι : ℝ)*a) :
    ((Fintype.card ι : ℝ)*max 0 (1-a))^2 ≤
      (Fintype.card α : ℝ)*(∫ u, overlap (A u) (B u) ∂P) := by
  let k : ℝ := Fintype.card ι
  let n : ℝ := Fintype.card α
  by_cases pos : 0 ≤ 1-a
  · rw [max_eq_right pos]
    let R := k*(1-a)
    have rn : 0 ≤ R := mul_nonneg (Nat.cast_nonneg _) pos
    let c := 2*k-2*R
    have fit : (∫ u, norm2 (A u-B u) ∂P) ≤ c :=
      cost.trans_eq (by unfold c R k; ring)
    have hi : Integrable (fun u => c - norm2 (A u-B u)) P :=
      (integrable_const _).sub hd
    have h : (∫ u, R^2 + R*(c - norm2 (A u-B u)) ∂P) ≤
        ∫ u, n * overlap (A u) (B u) ∂P := by
      apply integral_mono ((integrable_const _).add (hi.const_mul R)) (ho.const_mul n)
      intro u
      exact tangent (R := R) (aligned_bound _ _ (du u) (dv u))
    rw [integral_add (integrable_const _) (hi.const_mul R),integral_const_mul,
      integral_const_mul,integral_sub (integrable_const _) hd,integral_const,
      integral_const,probReal_univ,one_smul,one_smul] at h
    exact (le_add_of_nonneg_right (mul_nonneg rn (sub_nonneg.mpr fit))).trans h
  · rw [max_eq_left (le_of_not_ge pos),mul_zero,zero_pow (by decide : 2 ≠ 0)]
    exact mul_nonneg (Nat.cast_nonneg _) (integral_nonneg fun u => overlap_nn _ _)

theorem ratio_rule {n k Y X I a : ℝ} (hn : 0 < n) (hk : 0 < k) (hp : 0 < Y)
    (high : Y*I ≤ k*X^2) (low : (k*max 0 (1-a))^2 ≤ n*I) :
    k/n * (max 0 (1-a))^2 ≤ X^2/Y := by
  rw [div_mul_eq_mul_div,div_le_div_iff₀ hn hp]
  apply le_of_mul_le_mul_left _ hk
  calc
    _ = Y * (k * max 0 (1-a))^2 := by ring
    _ ≤ Y * (n*I) := mul_le_mul_of_nonneg_left low hp.le
    _ = n * (Y*I) := by ring
    _ ≤ n * (k*X^2) := mul_le_mul_of_nonneg_left high hn.le
    _ = _ := by ring

#print axioms integrated_overlap
#print axioms ratio_rule
end YMR143
end
