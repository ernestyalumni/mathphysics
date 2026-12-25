import Mathlib.Analysis.InnerProductSpace.l2Space
import Mathlib.Tactic
/-!
# YM-R110yg, part 2: an operator with a Hilbert basis of eigenvectors and a gap

Hilbert space only, no measure and no lattice.  `T` is a continuous linear operator on a real Hilbert space `E`, symmetric, with a Hilbert
basis `b` of eigenvectors: `T (b j) = lam j • b j`.

* `coef_T`: the coefficients of `T f` are `lam j` times those of `f`;  `parseval`;  `eq_zero_of_coef`: a vector without coefficients is 0.
* `pos_of_basis`: if all `lam j ≥ 0`, then `⟪f, T f⟫ ≥ 0`.
* **`gap_norm`**: if `0 ≤ lam j ≤ r` for all `j ≠ top`, then `‖T f‖ ≤ r ‖f‖` for every `f` that is orthogonal to `b top`.
* **`simple_top`**: if `lam j < lam top` for all `j ≠ top`, every `f` with `T f = lam top • f` is a multiple of `b top`.
-/
set_option autoImplicit false
noncomputable section
namespace YMR110x
open scoped InnerProductSpace

variable {E : Type} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [CompleteSpace E] {ι : Type} (b : HilbertBasis ι ℝ E)
  {T : E →L[ℝ] E} {lam : ι → ℝ}

/-- The coefficients of `T f`. -/
theorem coef_T (hs : ∀ f g : E, ⟪T f, g⟫_ℝ = ⟪f, T g⟫_ℝ) (hb : ∀ j, T (b j) = lam j • b j) (f : E) (j : ι) :
    ⟪b j, T f⟫_ℝ = lam j * ⟪b j, f⟫_ℝ :=
  calc ⟪b j, T f⟫_ℝ = ⟪T (b j), f⟫_ℝ := (hs (b j) f).symm
    _ = lam j * ⟪b j, f⟫_ℝ := by rw [hb, real_inner_smul_left]

/-- The sum of the squares of the coefficients. -/
theorem parseval (f : E) : HasSum (fun j => ⟪b j, f⟫_ℝ ^ 2) (‖f‖ ^ 2) := by
  have h := b.hasSum_inner_mul_inner f f
  rw [real_inner_self_eq_norm_sq] at h
  have e : (fun j => ⟪f, b j⟫_ℝ * ⟪b j, f⟫_ℝ) = fun j => ⟪b j, f⟫_ℝ ^ 2 := funext fun j => by
    have e1 : ⟪f, b j⟫_ℝ = ⟪b j, f⟫_ℝ := real_inner_comm _ _
    rw [e1, sq]
  rw [e] at h
  exact h

/-- A vector all of whose coefficients vanish is zero. -/
theorem eq_zero_of_coef {f : E} (h : ∀ j, ⟪b j, f⟫_ℝ = 0) : f = 0 := by
  have h1 := parseval b f
  have e : (fun j => ⟪b j, f⟫_ℝ ^ 2) = fun _ => (0:ℝ) := funext fun j => by rw [h j]; norm_num
  rw [e] at h1
  have h2 : ‖f‖ ^ 2 = 0 := h1.unique hasSum_zero
  exact norm_eq_zero.1 ((pow_eq_zero_iff two_ne_zero).1 h2)

/-- The quadratic form of `T` is not negative if the eigenvalues are not. -/
theorem pos_of_basis (hs : ∀ f g : E, ⟪T f, g⟫_ℝ = ⟪f, T g⟫_ℝ) (hb : ∀ j, T (b j) = lam j • b j) (h0 : ∀ j, 0 ≤ lam j) (f : E) :
    0 ≤ ⟪f, T f⟫_ℝ := by
  have h := b.hasSum_inner_mul_inner f (T f)
  refine HasSum.nonneg (fun j => ?_) h
  show 0 ≤ ⟪f, b j⟫_ℝ * ⟪b j, T f⟫_ℝ
  have e1 : ⟪f, b j⟫_ℝ = ⟪b j, f⟫_ℝ := real_inner_comm _ _
  rw [coef_T b hs hb, e1]
  nlinarith [mul_nonneg (h0 j) (mul_self_nonneg ⟪b j, f⟫_ℝ)]

/-- **The gap as a bound for the norm**: on the orthogonal complement of `b top` the operator is at most the bound `r` of the other
eigenvalues. -/
theorem gap_norm (hs : ∀ f g : E, ⟪T f, g⟫_ℝ = ⟪f, T g⟫_ℝ) (hb : ∀ j, T (b j) = lam j • b j) {top : ι} {r : ℝ} (h0 : ∀ j, 0 ≤ lam j)
    (hr : 0 ≤ r) (hg : ∀ j, j ≠ top → lam j ≤ r) {f : E} (hf : ⟪b top, f⟫_ℝ = 0) : ‖T f‖ ≤ r * ‖f‖ := by
  have h1 := parseval b (T f)
  have h2 := (parseval b f).mul_left (r ^ 2)
  have h3 : ‖T f‖ ^ 2 ≤ r ^ 2 * ‖f‖ ^ 2 := by
    refine hasSum_le (fun j => ?_) h1 h2
    show ⟪b j, T f⟫_ℝ ^ 2 ≤ r ^ 2 * ⟪b j, f⟫_ℝ ^ 2
    rw [coef_T b hs hb, mul_pow]
    by_cases hj : j = top
    · rw [hj, hf]; norm_num
    · exact mul_le_mul_of_nonneg_right (pow_le_pow_left₀ (h0 j) (hg j hj) 2) (sq_nonneg _)
  by_contra hc
  have hc' : r * ‖f‖ < ‖T f‖ := lt_of_not_ge hc
  have h4 := mul_self_lt_mul_self (mul_nonneg hr (norm_nonneg f)) hc'
  nlinarith [h3, h4]

/-- **A largest eigenvalue that is strictly above all others is simple.** -/
theorem simple_top (hs : ∀ f g : E, ⟪T f, g⟫_ℝ = ⟪f, T g⟫_ℝ) (hb : ∀ j, T (b j) = lam j • b j) {top : ι}
    (hg : ∀ j, j ≠ top → lam j < lam top) {f : E} (hf : T f = lam top • f) : f = ⟪b top, f⟫_ℝ • b top := by
  have key : ∀ j, j ≠ top → ⟪b j, f⟫_ℝ = 0 := by
    intro j hj
    have h1 := coef_T b hs hb f j
    rw [hf, real_inner_smul_right] at h1
    have h3 : (lam top - lam j) * ⟪b j, f⟫_ℝ = 0 := by rw [sub_mul]; linarith
    rcases mul_eq_zero.1 h3 with h4 | h4
    · exact absurd h4 (sub_pos.2 (hg j hj)).ne'
    · exact h4
  have hz : f - ⟪b top, f⟫_ℝ • b top = 0 := by
    refine eq_zero_of_coef b fun j => ?_
    rw [inner_sub_right, real_inner_smul_right]
    by_cases hj : j = top
    · rw [hj, real_inner_self_eq_norm_sq, b.orthonormal.1 top]; ring
    · have ho : ⟪b j, b top⟫_ℝ = 0 := b.orthonormal.2 hj
      rw [key j hj, ho]; ring
  exact sub_eq_zero.1 hz
end YMR110x
#print axioms YMR110x.pos_of_basis
#print axioms YMR110x.gap_norm
#print axioms YMR110x.simple_top
