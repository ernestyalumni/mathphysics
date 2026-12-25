import Mathlib.Analysis.Normed.Operator.Compact.FredholmAlternative
import OpGap
/-!
# YM-R110yg, part 3: the spectrum of a compact operator with a Hilbert basis of eigenvectors

Hilbert space only.  `T` is compact and symmetric with a Hilbert basis `b` of eigenvectors, `T (b j) = lam j • b j`, and
`0 ≤ lam j ≤ r` for all `j ≠ top`.  Then every point of the spectrum of `T` is `lam top` or lies in `[0, r]` (`spectrum_subset`).

The proof uses the Fredholm alternative of Mathlib: a point `μ ≠ 0` of the spectrum of a compact operator is an eigenvalue.  An
eigenvector has a coefficient that is not zero, and then `μ` is the eigenvalue of this basis vector.
-/
set_option autoImplicit false
noncomputable section
namespace YMR110x
open scoped InnerProductSpace

variable {E : Type} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [CompleteSpace E] {ι : Type} (b : HilbertBasis ι ℝ E)
  {T : E →L[ℝ] E} {lam : ι → ℝ}

/-- **The spectrum**: the largest eigenvalue, and nothing else above the bound `r` of the other eigenvalues. -/
theorem spectrum_subset (hc : IsCompactOperator T) (hs : ∀ f g : E, ⟪T f, g⟫_ℝ = ⟪f, T g⟫_ℝ) (hb : ∀ j, T (b j) = lam j • b j)
    {top : ι} {r : ℝ} (h0 : ∀ j, 0 ≤ lam j) (hr : 0 ≤ r) (hg : ∀ j, j ≠ top → lam j ≤ r) :
    spectrum ℝ T ⊆ insert (lam top) (Set.Icc 0 r) := by
  intro μ hμ
  by_cases hμ0 : μ = 0
  · rw [hμ0]
    exact Set.mem_insert_of_mem _ ⟨le_rfl, hr⟩
  · rcases hc.hasEigenvalue_or_mem_resolventSet hμ0 with h | h
    · obtain ⟨f, hf⟩ := h.exists_hasEigenvector
      have hf1 : T f = μ • f := hf.apply_eq_smul
      have hf2 : f ≠ 0 := hf.2
      obtain ⟨j, hj⟩ : ∃ j, ⟪b j, f⟫_ℝ ≠ 0 := by
        by_contra hall
        push Not at hall
        exact hf2 (eq_zero_of_coef b hall)
      have h1 := coef_T b hs hb f j
      rw [hf1, real_inner_smul_right] at h1
      have h2 : μ = lam j := mul_right_cancel₀ hj h1
      rw [h2]
      by_cases hjt : j = top
      · rw [hjt]
        exact Set.mem_insert _ _
      · exact Set.mem_insert_of_mem _ ⟨h0 j, hg j hjt⟩
    · exact absurd h hμ
end YMR110x
#print axioms YMR110x.spectrum_subset
