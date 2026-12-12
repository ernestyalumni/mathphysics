import WilsonRows

/-!
A rational input and output for the wide calibration. The strip and
full box have the same coupling. This is an implication with a strict
Taylor margin and no numerical approximation.
-/
set_option autoImplicit false
set_option maxHeartbeats 1500000
noncomputable section
namespace YMR134S

open Filter YM YM.GraphWilson
open scoped Topology BigOperators Classical

variable {Γ ι : Type*} {F : Filter Γ} {H : Gauge} {β : Γ → ℝ}
  {m n : Γ → ℕ} {μ : ι → ℂ} {G : ι → ι → Bool → ℂ} {J : ι → ι → Bool → ℝ}

/-- The short strip has aspect ratio 1 by 2 by 2 by 2. -/
def RawSeed (F : Filter Γ) (H : Gauge) (β : Γ → ℝ) (m : Γ → ℕ) : Prop :=
  ∃ᶠ r in F, 0 ≤ β r ∧
    50 * YMR134.wilson H (β r) (m r) (2*m r) (2*m r) (2*m r) ^ 2 ≤
    53 * YMR134.wilson H (β r) (2*m r) (2*m r) (2*m r) (2*m r)

theorem rational_exponential : 53 / 50 < Real.exp (99 / 1699) := by
  apply lt_of_lt_of_le _ (Real.sum_le_exp_of_nonneg (x := 99/1699) (by positivity) 4)
  norm_num [Finset.sum_range_succ, Nat.factorial]

theorem rational_strip {X Y : ℝ} (hx : 0 < X) (hy : 0 < Y)
    (raw : 50 * X^2 ≤ 53 * Y) : 2 * Real.log X - Real.log Y < 99/1699 := by
  have ratio : X^2/Y ≤ 53/50 := (div_le_iff₀ hy).mpr (by linarith)
  have small := (Real.log_lt_iff_lt_exp (by positivity : 0 < X^2/Y)).mpr
    (ratio.trans_lt rational_exponential)
  rw [Real.log_div (by positivity) hy.ne', Real.log_pow] at small
  simpa using small

theorem seed_of_raw (scale : Tendsto m F atTop) (raw : RawSeed F H β m) :
    WilsonSeed F H β m (99/1699) := by
  refine (raw.and_eventually (scale.eventually (eventually_gt_atTop 0))).mono ?_
  rintro r ⟨⟨hb,bound⟩,hr⟩
  have ht : 0 < 2*m r := by omega
  have pos := YMR134.wilson_positive H (β r)
  exact ⟨hb,(rational_strip (pos _ _ _ _ hr ht ht ht) (pos _ _ _ _ ht ht ht ht) bound).le⟩

theorem raw_graph_heat [Fintype ι] (scale : SeparatedScales F m n)
    (raw : RawSeed F H β m) (joint : Joint (graphFamily H β m n) F μ G J) :
    Centered μ G (99/100) := by
  have result := graph_wilson_heat_wide (by norm_num) (by norm_num) scale
    (seed_of_raw scale.1 raw) joint
  rwa [show (1699/100:ℝ)*(99/1699) = 99/100 by norm_num] at result

theorem raw_sampled_heat [Fintype ι] (Q : WilsonSamples H β n) (scale : SeparatedScales F m n)
    (raw : RawSeed F H β m) (joint : Joint (sampled H β m n Q) F μ G J) :
    Centered μ G (99/100) := by
  have result := sampled_wilson_heat_wide Q (by norm_num) (by norm_num) scale
    (seed_of_raw scale.1 raw) joint
  rwa [show (1699/100:ℝ)*(99/1699) = 99/100 by norm_num] at result

#print axioms rational_exponential
#print axioms rational_strip
#print axioms seed_of_raw
#print axioms raw_graph_heat
#print axioms raw_sampled_heat
end YMR134S
end
