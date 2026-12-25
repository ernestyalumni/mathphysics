import InfiniteJoin
import InfiniteExample
/-! My own check of YM-R110xn: the main theorem in elementary terms, for functions of one link. -/
set_option autoImplicit false
noncomputable section
open MeasureTheory

/-- SU(2) lattice gauge theory on `ℤ² × (ZMod l)²` with a twist, at weak coupling: a translation invariant probability measure on
fields on `ℤ⁴`, and two functions of one link each, `r` steps apart in the direction 0, are correlated by at most
`exp (-1.3 r / l)`. -/
theorem xn_plain : ∃ b₁ : ℝ, ∀ b : ℝ, b₁ ≤ b → ∀ l : ℕ, 100 * (Real.log b ^ 2 + 1) ≤ (l:ℝ) → (l:ℝ) ≤ 300 * Real.log b ^ 2 →
    ∃ μ : Measure ((Fin 4 → ℤ) × Fin 4 → Matrix.specialUnitaryGroup (Fin 2) ℂ), IsProbabilityMeasure μ ∧
      ∀ (f g : Matrix.specialUnitaryGroup (Fin 2) ℂ → ℝ), Measurable f → Measurable g → (∀ u, |f u| ≤ 1) → (∀ u, |g u| ≤ 1) →
        ∀ r : ℕ, |∫ U, f (U (![0, 0, 0, 0], 1)) * g (U (![(r : ℤ), 0, 0, 0], 1)) ∂μ -
          (∫ U, f (U (![0, 0, 0, 0], 1)) ∂μ) * ∫ U, g (U (![0, 0, 0, 0], 1)) ∂μ| ≤ Real.exp (-(13/10) * r / l) := by
  obtain ⟨b₁, h⟩ := OnePage.weak_plane 300 2
  refine ⟨b₁, fun b hb l h1 h2 => ?_⟩
  obtain ⟨μ, hμ, hD⟩ := h b hb l h1 h2
  refine ⟨μ, hμ.prob, fun f g hf hg bf bg r => ?_⟩
  have hq : ((![0, 0, 0, 0], 1) : (Fin 4 → ℤ) × Fin 4) ∈ OnePage.rect 0 1 := by
    refine ⟨?_, ?_, ?_, ?_⟩ <;> simp
  have h3 := hD 0 0 1 (fun U => f (U (![0, 0, 0, 0], 1))) (fun U => g (U (![0, 0, 0, 0], 1))) 1 1
    (hf.comp (measurable_pi_apply _)) (hg.comp (measurable_pi_apply _)) (fun _ => bf _) (fun _ => bg _)
    (OnePage.link_on f hq) (OnePage.link_on g hq) (r : ℤ) 0 r (Or.inl ⟨le_rfl, by simp⟩)
  have e : ∀ U : OnePage.ZField, OnePage.move (r : ℤ) 0 U (![0, 0, 0, 0], 1) = U (![(r : ℤ), 0, 0, 0], 1) := by
    intro U
    unfold OnePage.move
    congr 2
    funext i
    fin_cases i <;> simp
  simp only [e, one_mul] at h3
  exact h3

#print axioms xn_plain
#print axioms OnePage.box_plane
#print axioms OnePage.weak_plane
#print axioms OnePage.exists_plane
#print axioms OnePage.theorem3
#print axioms OnePage.theorem3_of_history
#print axioms OnePage.theorem1_of_box
#print axioms OnePage.PlaneState.unique
#print axioms OnePage.PlaneState.periodic
#check @OnePage.box_plane
#check @OnePage.theorem3_of_history
#print OnePage.state
#print OnePage.OneBox
