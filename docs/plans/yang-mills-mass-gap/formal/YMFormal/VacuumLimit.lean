import Mathlib

namespace YMFormal
open Filter

/-- A gap estimate centered on the actual finite vacuum expectation survives a
limit of the corresponding moments. The decay factor and the one-point
expectation may both vary along the filter. Apply twice for ordered limits. -/
theorem centered_vacuum_moment_limit {ι : Type*} {F : Filter ι} [F.NeBot]
    (C : ι → ℕ → ℝ) (m : ℕ → ℝ) (b : ι → ℂ) (B : ℂ) (r : ι → ℝ) (q : ℝ)
    (hm : ∀ k, Tendsto (fun i => C i k) F (nhds (m k)))
    (hb : Tendsto b F (nhds B)) (hr : Tendsto r F (nhds q))
    (finiteGap : ∀ k, ∀ᶠ i in F, 0 ≤ C i k - ‖b i‖ ^ 2 ∧
        C i k - ‖b i‖ ^ 2 ≤ (r i)^k * (C i 0 - ‖b i‖ ^ 2)) :
    ∀ k, 0 ≤ m k - ‖B‖ ^ 2 ∧ m k - ‖B‖ ^ 2 ≤ q^k * (m 0 - ‖B‖ ^ 2) := by
  intro k
  have centered (j : ℕ) := (hm j).sub (hb.norm.pow 2)
  exact ⟨ge_of_tendsto (centered k) ((finiteGap k).mono fun _ h => h.1),
    le_of_tendsto_of_tendsto (centered k) ((hr.pow k).mul (centered 0))
      ((finiteGap k).mono fun _ h => h.2)⟩

end YMFormal
