import UnitControls
import SupportHeat

/-!
Contraction for a fixed family of bounded single-step insertions.
Restrict to nonnegative couplings using the seed itself. No global
coupling sign hypothesis and no fourth-moment convergence are needed.
-/
set_option autoImplicit false
set_option maxHeartbeats 650000
noncomputable section
namespace YMR134B

open Filter Matrix MeasureTheory YM YM.Lattice YM.GraphWilson YM.TimeKernel YMR134S
open scoped Topology BigOperators Classical ComplexOrder Matrix.Norms.Frobenius

variable {Γ ι : Type*} {F : Filter Γ} {H : Gauge} {β : Γ → ℝ} {m n : Γ → ℕ}
  {f : (r : Γ) → ι → SiteFunction H (n r)} {B : ι → ℝ}
  {μ : ι → ℂ} {G : ι → ι → Bool → ℂ}

theorem bounded_heat [Fintype ι] (scale : SeparatedScales F m n)
    (seed : RawSeed F H β m) (nn : ∀ i, 0 ≤ B i)
    (bounded : ∀ i, ∀ᶠ r in F, ∀ X, ‖(f r i).value X‖ ≤ B i)
    (data : FirstPair F β m n f μ G) : Centered μ G (99/100) := by
  let E := F ⊓ principal {r | 0 ≤ β r}
  have sub : E ≤ F := inf_le_left
  have bp : ∀ᶠ r in E, 0 ≤ β r := by
    unfold E
    rw [eventually_inf_principal]
    exact Eventually.of_forall fun r hr => hr
  have good : RawSeed E H β m := by
    unfold RawSeed E
    intro bad
    exact seed ((eventually_inf_principal.mp bad).mono fun r hr hg => hr hg.1 hg)
  have scale' : SeparatedScales E m n := ⟨scale.1.mono_left sub, scale.2.mono_left sub⟩
  exact raw_graph_heat scale' good
    (joint_bounded scale' bp nn (fun i => (bounded i).filter_mono sub) (data.finer sub))

theorem bounded_support_heat (scale : SeparatedScales F m n) (seed : RawSeed F H β m)
    (nn : ∀ i, 0 ≤ B i)
    (bounded : ∀ i, ∀ᶠ r in F, ∀ X, ‖(f r i).value X‖ ≤ B i)
    (data : FirstPair F β m n f μ G) (c : ι →₀ ℂ) :
    (sourceHeat G c true).re - ‖sourceVac μ c‖^2 ≤
      (99/100:ℝ)^2 * ((sourceHeat G c false).re - ‖sourceVac μ c‖^2) := by
  have bound := bounded_heat scale seed (B := fun i : c.support => B i.val)
    (fun i => nn i.val) (fun i => bounded i.val)
    (data.restrict fun i : c.support => i.val) (fun i : c.support => c i.val)
  dsimp only at bound
  rwa [support_heat,support_heat,support_vac] at bound

#print axioms bounded_heat
#print axioms bounded_support_heat
end YMR134B
end
