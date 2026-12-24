import Ratios
/-!
# YM-R110x: what Section 6 has to deliver, as one statement

`CoarseAll`: for given constants of the first stage (`clip`, `σ`, `c`, `θ₀`) and a given bound `C (log b)^q` for the period
there is a coupling `β₁` such that every selected history of `sheetGroup` with these constants, with `b ≥ β₁` and with
such a period satisfies the estimates `Coarse` on its coarsest lattice, for every depth `N`.

This file contains only the definition, so that the proof (Section 6 of the text) and the assembly (`Main.lean`) can both
import it.
-/
set_option autoImplicit false
noncomputable section
namespace YM.Sheets
open MeasureTheory Set Lattice Wilson Sectors RG

/-- The estimates on the coarsest lattice, uniformly in the depth, for all large couplings. -/
def CoarseAll : Prop := ∀ (clip : Clip) (σ c θ₀ C : ℝ) (q : ℕ), 0 < σ → 0 < c → 0 < θ₀ → θ₀ ≤ 1/4 → clip.direct ≤ 1 →
  ∃ β₁ : ℝ, ∀ A : History sheetGroup, A.Selected → (A.levels.params 0).clip = clip → (A.levels.params 0).width = σ →
    (A.levels.params 0).paths = c → A.levels.clock.theta (A.levels.clock.J 0) = θ₀ → β₁ ≤ A.levels.clock.bar →
    ∀ p : ℕ, ((A.S.period p).val : ℝ) ≤ C * Real.log A.levels.clock.bar ^ q → ∀ N : ℕ, Coarse A N p

end YM.Sheets
