import TensionPage
/-!
# YM-R110yb: the definition of the string tension is not empty

`TensionBox l β σ` (`TensionPage.lean`) says that the spectra exist and that the energy of the flux is `σ y` up to a small error.  Here it is
checked from the page alone, without any other file, that the definition determines the number:

* `tensionBox_unique`: `TensionBox l β σ` and `TensionBox l β σ'` with `l ≥ 1` give `σ = σ'`;
* `tensionBox_lim`: `σ` is the limit of `ΔE(y) / y`, for every choice of the readings.

So `TensionBox` is not true for a trivial reason, and the bounds `s / l² ≤ σ ≤ 1 / (2000 l²)` in `TheoremStringTension` are bounds for one
well-defined number.
-/
set_option autoImplicit false
noncomputable section
namespace OnePage
open Filter Topology

/-- The error of `TensionBox`, divided by `y`, is at most `(11/8) / y`. -/
theorem tensionBox_quot {l y : ℕ} {β σ : ℝ} (hl : 1 ≤ l) (h : TensionBox l β σ) (hy : 6 * l ≤ y) {ι₀ ι₁ : Type} {a₀ : ι₀ → ℝ} {t₀ : ι₀}
    {a₁ : ι₁ → ℝ} {t₁ : ι₁} (r0 : Reads (Abox l 1 β) y a₀ t₀) (r1 : Reads (Abox l (-1) β) y a₁ t₁) :
    |Real.log (a₀ t₀ / a₁ t₁) / y - σ| ≤ 11 / 8 / y := by
  have hy1 : (1:ℝ) ≤ y := by exact_mod_cast (show 1 ≤ y by omega)
  have hy0 : (0:ℝ) < y := by linarith
  have h2 := (h y hy).2 ι₀ ι₁ a₀ t₀ a₁ t₁ r0 r1
  have h3 : Real.exp (-((y : ℝ) / l)) ≤ 1 := Real.exp_le_one_iff.2 (neg_nonpos.2 (div_nonneg hy0.le (Nat.cast_nonneg _)))
  have e : Real.log (a₀ t₀ / a₁ t₁) / y - σ = (Real.log (a₀ t₀ / a₁ t₁) - σ * y) / y := by field_simp
  rw [e, abs_div, abs_of_pos hy0]
  refine div_le_div_of_nonneg_right (h2.trans ?_) hy0.le
  rw [div_le_iff₀ hy0]
  nlinarith

/-- **The string tension is one number.** -/
theorem tensionBox_unique {l : ℕ} {β σ σ' : ℝ} (hl : 1 ≤ l) (h : TensionBox l β σ) (h' : TensionBox l β σ') : σ = σ' := by
  have key : ∀ y : ℕ, 6 * l ≤ y → |σ - σ'| ≤ 11 / 4 / y := fun y hy => by
    obtain ⟨ι₀, a₀, t₀, r0⟩ := (h y hy).1 1 (Or.inl rfl)
    obtain ⟨ι₁, a₁, t₁, r1⟩ := (h y hy).1 (-1) (Or.inr rfl)
    have h1 := abs_le.1 (tensionBox_quot hl h hy r0 r1)
    have h2 := abs_le.1 (tensionBox_quot hl h' hy r0 r1)
    have e : (11 / 4 / y : ℝ) = 11 / 8 / y + 11 / 8 / y := by ring
    rw [e, abs_le]
    exact ⟨by linarith [h1.1, h1.2, h2.1, h2.2], by linarith [h1.1, h1.2, h2.1, h2.2]⟩
  have lim : Tendsto (fun y : ℕ => (11 / 4 / y : ℝ)) atTop (𝓝 0) := tendsto_const_div_atTop_nhds_zero_nat _
  have h0 : |σ - σ'| ≤ 0 := ge_of_tendsto lim ((eventually_ge_atTop (6 * l)).mono fun y hy => key y hy)
  exact sub_eq_zero.1 (abs_eq_zero.1 (le_antisymm h0 (abs_nonneg _)))

/-- **The string tension is the limit of the energy per length.** -/
theorem tensionBox_lim {l : ℕ} {β σ : ℝ} (hl : 1 ≤ l) (h : TensionBox l β σ) (E : ℕ → ℝ)
    (hE : ∀ y : ℕ, 6 * l ≤ y → ∃ (ι₀ ι₁ : Type) (a₀ : ι₀ → ℝ) (t₀ : ι₀) (a₁ : ι₁ → ℝ) (t₁ : ι₁),
      Reads (Abox l 1 β) y a₀ t₀ ∧ Reads (Abox l (-1) β) y a₁ t₁ ∧ E y = Real.log (a₀ t₀ / a₁ t₁)) :
    Tendsto (fun y : ℕ => E y / y) atTop (𝓝 σ) := by
  have lim : Tendsto (fun y : ℕ => (11 / 8 / y : ℝ)) atTop (𝓝 0) := tendsto_const_div_atTop_nhds_zero_nat _
  refine tendsto_iff_norm_sub_tendsto_zero.2 (squeeze_zero' (Eventually.of_forall fun _ => norm_nonneg _)
    ((eventually_ge_atTop (6 * l)).mono fun y hy => ?_) lim)
  obtain ⟨ι₀, ι₁, a₀, t₀, a₁, t₁, r0, r1, e⟩ := hE y hy
  rw [Real.norm_eq_abs, e]
  exact tensionBox_quot hl h hy r0 r1

end OnePage
#print axioms OnePage.tensionBox_unique
#print axioms OnePage.tensionBox_lim
