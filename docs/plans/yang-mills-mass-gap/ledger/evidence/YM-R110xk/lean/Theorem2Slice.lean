import Decay0
/-!
# YM-R110x: Theorem 1 gives the decay of correlations of the functions of one time slice

`OnePage.theorem2slice_of : Theorem1 → Theorem2slice`.  With the data of the small-torus theorem, on every one of its
lattices and every circle `y ≥ 6 l`: the expectations (in the sum of the two classes of twist of the long plane) of bounded
measurable functions of the links of one time slice converge for `x → ∞`, the limits do not change under translations in
the time, and the correlation of two such functions at the distance `t` in the time is at most the product of their bounds
times `exp (-1.3 t / l)`.

So this statement has the same status as `Theorem1` itself: it is a Lean theorem as soon as `Theorem1` is.
-/
set_option autoImplicit false
noncomputable section
namespace OnePage
open MeasureTheory Filter Topology

theorem theorem2slice_of (h : Theorem1) : Theorem2slice := by
  obtain ⟨C, q, H⟩ := h
  refine ⟨C, q, fun β₀ => ?_⟩
  obtain ⟨b, P, d, β, h1, h2, h3, h4, h5, h6, h7, h8, h9⟩ := H (max β₀ 0)
  have hb : 0 ≤ b := (le_max_right _ _).trans h1
  have hP : P ≠ 0 := by
    rintro rfl
    have : (0 : ℝ) < 100 * (Real.log b ^ 2 + 1) := by positivity
    simp only [Nat.cast_zero] at h2
    linarith
  have hd : ∀ N, d N ≠ 0 := fun N => (Nat.lt_of_lt_of_le (pow_pos (by norm_num : 0 < 3) N) (h5 N)).ne'
  refine ⟨b, P, d, β, (le_max_left _ _).trans h1, h2, h3, h4, h5, h6, h7, h8, fun N y hy => ⟨fun ε hε => h9 N ε hε y hy, ?_⟩⟩
  have hl : P * d N ≠ 0 := Nat.mul_ne_zero hP (hd N)
  have hlpos : (0 : ℝ) < ((P * d N : ℕ) : ℝ) := Nat.cast_pos.2 (Nat.pos_of_ne_zero hl)
  have hy0 : y ≠ 0 := by
    have := Nat.pos_of_ne_zero hl
    omega
  have hβ : 0 ≤ β N := by
    have h10 : (1 : ℝ) ≤ (d N : ℝ) := Nat.one_le_cast.2 (Nat.pos_of_ne_zero (hd N))
    have h11 := Real.log_nonneg h10
    have h12 := h7 N
    have h13 : 0 ≤ (b + 13 * Real.log (d N)) / 36 := by positivity
    linarith
  refine decays_zero (P * d N) y (β N) _ hl hy0 hβ (Real.exp_pos _).le ?_ ((h9 N 1 (Or.inl rfl) y hy).2)
  have h14 : (0 : ℝ) < 13 / 10 / ((P * d N : ℕ) : ℝ) := by positivity
  have h15 : -(13 / 10) / ((P * d N : ℕ) : ℝ) < 0 := by rw [neg_div]; linarith
  calc Real.exp (-(13 / 10) / ((P * d N : ℕ) : ℝ)) < Real.exp 0 := Real.exp_lt_exp.2 h15
    _ = 1 := Real.exp_zero

end OnePage
#print axioms OnePage.theorem2slice_of
