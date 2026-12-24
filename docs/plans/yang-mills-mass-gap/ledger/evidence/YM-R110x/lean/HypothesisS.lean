import ShortHistory
import TubeGroup
/-!
# YM-R110x: hypothesis (S) for the two groups of the note

`tube_history`: the group of Theorem 8 (36 copies of SU(2)).  `seed_history`: the group of Theorem 9 (16 copies).
Order of the choices: first the kernel, the stages, the first stage, the exponents, the block factors, `C` and `q`;
then an arbitrary lower bound `β₀` for the bar; then the history.
-/
set_option autoImplicit false
noncomputable section
namespace YM.PhysicalNext.Repeat.Legato
open RG

/-- Hypothesis (S) of the note YM-R110x for a group `G`. -/
def HypothesisS (G : Gauge) : Prop :=
  ∃ K : KernelChoices, K.penalty = 3 ∧ K.frame_cut ≤ 1/5 ∧ K.predictor_cut ≤ 1 ∧
    ∃ (stage : ℕ → Stage) (first : ℕ) (θ : ℕ → ℝ) (factor : ℕ → Side) (C : ℝ) (q : ℕ), 0 ≤ C ∧
      ∀ β₀ : ℝ, ∃ A : History G, A.Selected ∧
        A.levels.clock.kernel = K ∧ A.levels.clock.stage = stage ∧
        A.levels.clock.J 0 = first ∧ A.levels.clock.J 1 = first ∧
        A.levels.clock.theta = θ ∧ A.levels.clock.factor = factor ∧
        β₀ ≤ A.levels.clock.bar ∧
        (∀ k, (A.S.period k).val = (A.S.period 0).val + 4*k) ∧
        ((A.S.period 0).val : ℝ) ≤ C * Real.log A.levels.clock.bar ^ q

theorem hypothesisS {G : Gauge} (hG : G.Simple) : HypothesisS G := by
  obtain ⟨K, h1, h2, h3, h4⟩ := small_kernel G 3 (by norm_num)
  exact ⟨K, h1, h2, h3, short_history hG h4⟩

theorem tube_history : HypothesisS Gauge.tubeGroup := hypothesisS Gauge.tubeGroup_simple

theorem seed_history : HypothesisS Gauge.seedGroup := hypothesisS Gauge.seedGroup_simple

end YM.PhysicalNext.Repeat.Legato
#print axioms YM.PhysicalNext.Repeat.Legato.tube_history
#print axioms YM.PhysicalNext.Repeat.Legato.seed_history
