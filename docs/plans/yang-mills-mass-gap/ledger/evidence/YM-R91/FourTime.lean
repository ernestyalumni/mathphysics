import Mathlib.Analysis.InnerProductSpace.StarOrder
import Mathlib.Topology.DenseEmbedding
import Mathlib.Tactic.FunProp
import Mathlib.Tactic.Ring

open Set
open scoped InnerProductSpace

namespace YMFourTime

/-- The signed cubic kills the whole fixed space of the heat step. -/
def gapPolynomial (q x : ℝ) : ℝ := (q - x) * (1 - x)^2

theorem stencil_identity (q x : ℝ) :
    gapPolynomial q x = q - (2*q+1)*x + (q+2)*x^2 - x^3 := by
  unfold gapPolynomial
  ring

theorem scalar_sign (q x : ℝ) :
    0 ≤ gapPolynomial q x ↔ x ≤ q ∨ x = 1 := by
  by_cases h : x = 1
  · simp [h, gapPolynomial]
  · have hsq : 0 < (1-x)^2 := sq_pos_of_ne_zero (sub_ne_zero.mpr (Ne.symm h))
    simpa [gapPolynomial, h, sub_nonneg] using
      (mul_nonneg_iff_of_pos_right hsq (b := q-x))

theorem tilted_scalar_sign (q x : ℝ) (s : ℕ) (hq : 0 ≤ q) (hx : 0 ≤ x) :
    0 ≤ x^s * gapPolynomial q x ↔ x ≤ q ∨ x = 1 := by
  rcases eq_or_lt_of_le hx with h | h
  · subst x
    constructor
    · exact fun _ => Or.inl hq
    · intro _
      exact mul_nonneg (pow_nonneg (le_refl 0) _) ((scalar_sign q 0).mpr (Or.inl hq))
  · rw [mul_nonneg_iff_of_pos_left (pow_pos h s)]
    exact scalar_sign q x

/-- For a bounded self-adjoint time step on a complex Hilbert space, the Loewner
inequality is equivalent to spectral exclusion above q except at the fixed point. -/
theorem spectrum_criterion {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℂ E]
    [CompleteSpace E] (X : E →L[ℂ] E) (hX : IsSelfAdjoint X) (q : ℝ) :
    0 ≤ cfc (gapPolynomial q) X ↔
      ∀ x ∈ spectrum ℝ X, x ≤ q ∨ x = 1 := by
  have hc : Continuous (gapPolynomial q) := by unfold gapPolynomial; fun_prop
  rw [cfc_nonneg_iff (gapPolynomial q) X hc.continuousOn hX]
  exact forall₂_congr fun x _ => scalar_sign q x

theorem tilted_spectrum_criterion {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℂ E]
    [CompleteSpace E] (X : E →L[ℂ] E) (hX : IsSelfAdjoint X) (q : ℝ) (s : ℕ)
    (hq : 0 ≤ q) (hx : ∀ x ∈ spectrum ℝ X, 0 ≤ x) :
    0 ≤ cfc (fun x : ℝ => x^s * gapPolynomial q x) X ↔
      ∀ x ∈ spectrum ℝ X, x ≤ q ∨ x = 1 := by
  have hc : Continuous (fun x : ℝ => x^s * gapPolynomial q x) := by
    unfold gapPolynomial
    fun_prop
  rw [cfc_nonneg_iff _ X hc.continuousOn hX]
  exact forall₂_congr fun x h => tilted_scalar_sign q x s hq (hx x h)

theorem operator_stencil {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℂ E]
    [CompleteSpace E] (X : E →L[ℂ] E) (hX : IsSelfAdjoint X) (q : ℝ) :
    cfc (gapPolynomial q) X =
      algebraMap ℝ (E →L[ℂ] E) q - (2*q+1) • X + (q+2) • X^2 - X^3 := by
  calc
    cfc (gapPolynomial q) X =
        cfc (fun x : ℝ => q - (2*q+1)*x + (q+2)*x^2 - x^3) X :=
      cfc_congr fun x _ => stencil_identity q x
    _ = _ := by
      rw [cfc_sub (fun x : ℝ => q-(2*q+1)*x+(q+2)*x^2) (fun x : ℝ => x^3) X,
          cfc_add (a := X) (fun x : ℝ => q-(2*q+1)*x) (fun x : ℝ => (q+2)*x^2),
          cfc_sub (fun _ : ℝ => q) (fun x : ℝ => (2*q+1)*x) X,
          cfc_const q X hX, cfc_const_mul_id (2*q+1) X hX,
          cfc_const_mul (q+2) (fun x : ℝ => x^2) X, cfc_pow_id X 2 hX,
          cfc_pow_id X 3 hX]

/-- Dense quadratic-form tests suffice. The indexing family can consist of
all finite complex combinations of common smeared words. -/
theorem dense_criterion {E I : Type*} [NormedAddCommGroup E] [InnerProductSpace ℂ E]
    [CompleteSpace E] (X : E →L[ℂ] E) (hX : IsSelfAdjoint X) (q : ℝ)
    (word : I → E) (hd : DenseRange word)
    (ht : ∀ i, 0 ≤ Complex.re (inner ℂ ((cfc (gapPolynomial q) X) (word i)) (word i))) :
    ∀ x ∈ spectrum ℝ X, x ≤ q ∨ x = 1 := by
  apply (spectrum_criterion X hX q).mp
  apply (ContinuousLinearMap.nonneg_iff_isPositive _).mpr
  apply ContinuousLinearMap.isPositive_def'.mpr
  refine ⟨cfc_predicate (gapPolynomial q) X, ?_⟩
  intro y
  change 0 ≤ Complex.re (inner ℂ ((cfc (gapPolynomial q) X) y) y)
  refine hd.induction_on y ?_ ht
  apply isClosed_le continuous_const
  exact Complex.continuous_re.comp ((cfc (gapPolynomial q) X).continuous.inner continuous_id)

/-- Scalar backward contribution from a thermal trace with at least three
steps left before the wrap, written with exponents k,k+1,k+2,k+3. -/
theorem reverse_identity (q x : ℝ) (k : ℕ) :
    q*x^(k+3) - (2*q+1)*x^(k+2) + (q+2)*x^(k+1) - x^k =
      -x^k * (1-q*x) * (1-x)^2 := by
  simp only [pow_add]
  ring

theorem reverse_nonpos (q x : ℝ) (k : ℕ) (hqx : q*x ≤ 1) (hx : 0 ≤ x) :
    q*x^(k+3) - (2*q+1)*x^(k+2) + (q+2)*x^(k+1) - x^k ≤ 0 := by
  rw [reverse_identity]
  exact mul_nonpos_of_nonpos_of_nonneg
    (mul_nonpos_of_nonpos_of_nonneg (neg_nonpos.mpr (pow_nonneg hx k)) (sub_nonneg.mpr hqx))
    (sq_nonneg _)

/-- One step of the backward propagation of a relative certificate for a
positive log-convex difference sequence. -/
theorem previous_ratio {a b c q : ℝ} (ha : 0 ≤ a) (hb : 0 < b)
    (hlog : b^2 ≤ a*c) (hlate : c ≤ q*b) : b ≤ q*a := by
  apply (mul_le_mul_iff_left₀ hb).mp
  calc
    b*b = b^2 := by ring
    _ ≤ a*c := hlog
    _ ≤ a*(q*b) := mul_le_mul_of_nonneg_left hlate ha
    _ = q*a*b := by ring

#print axioms stencil_identity
#print axioms scalar_sign
#print axioms tilted_scalar_sign
#print axioms spectrum_criterion
#print axioms tilted_spectrum_criterion
#print axioms operator_stencil
#print axioms dense_criterion
#print axioms reverse_identity
#print axioms reverse_nonpos
#print axioms previous_ratio
end YMFourTime
