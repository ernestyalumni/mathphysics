import RawWilson
import HaarData

/-!
The source inequality on a common returning filter. The only seed concerns
the exact rectangular partition functions. All remaining source inputs
are normalized, exact finite-dimensional Haar integrals.
-/
set_option autoImplicit false
set_option maxHeartbeats 1500000
noncomputable section
namespace YMR134S

open Filter YM YM.GraphWilson
open scoped Topology BigOperators Classical

variable {Γ ι : Type*} [Fintype ι] {F : Filter Γ} {H : Gauge}
  {β : Γ → ℝ} {n M P : Γ → ℕ} {a k L : ℕ} {d : ℝ} {μ : ι → ℂ}
  {G : ι → ι → Bool → ℂ} {J : ι → ι → Bool → ℝ}

theorem closed_wilson_heat (hd : 0 < d) (cap : d ≤ 1/18)
    (hL : 0 < L) (hk : a < k) (hM : Tendsto M F atTop) (hP : Tendsto P F atTop)
    (period : ∀ᶠ r in F, 2 * n r = P r * M r)
    (seed : WilsonSeed F H β (fun r => L*M r) d)
    (data : HaarData F H β n M P a k L μ G J) :
    Centered μ G (17*d) :=
  graph_wilson_heat hd cap
    (separated_returning hL hM hP (Eventually.of_forall fun _ => rfl) period) seed
    (joint_of_haar (fits_eventually hk hM hP period) data)

theorem closed_wilson_heat_wide (hd : 0 < d) (cap : d ≤ 1/17)
    (hL : 0 < L) (hk : a < k) (hM : Tendsto M F atTop) (hP : Tendsto P F atTop)
    (period : ∀ᶠ r in F, 2 * n r = P r * M r)
    (seed : WilsonSeed F H β (fun r => L*M r) d)
    (data : HaarData F H β n M P a k L μ G J) :
    Centered μ G (1699/100*d) :=
  graph_wilson_heat_wide hd cap
    (separated_returning hL hM hP (Eventually.of_forall fun _ => rfl) period) seed
    (joint_of_haar (fits_eventually hk hM hP period) data)

/-- The rational 6 percent strip excess gives a 99/100 gate at the
elementary length L, hence its square at the shift 2L. -/
theorem returning_wilson_heat (hL : 0 < L) (hk : a < k)
    (hM : Tendsto M F atTop) (hP : Tendsto P F atTop)
    (period : ∀ᶠ r in F, 2 * n r = P r * M r)
    (seed : RawSeed F H β (fun r => L*M r))
    (data : HaarData F H β n M P a k L μ G J) :
    Centered μ G (99/100) :=
  raw_graph_heat (separated_returning hL hM hP (Eventually.of_forall fun _ => rfl) period) seed
    (joint_of_haar (fits_eventually hk hM hP period) data)

#print axioms closed_wilson_heat
#print axioms closed_wilson_heat_wide
#print axioms returning_wilson_heat
end YMR134S
end
