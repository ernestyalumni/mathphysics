import ReturningScale
import Realization

/-!
Ordinary Wilson partition values supply the spectral hypothesis. First
allow any positive sampling with the common trace limits. Then specialize
to the actual graph quadrature without assuming nonnegative coupling
outside the frequent set.
-/
set_option autoImplicit false
set_option maxHeartbeats 1500000
noncomputable section
namespace YMR134S

open Filter YM YM.GraphWilson
open scoped Topology BigOperators Classical

variable {Γ ι : Type*}

/-- A single set of good regulators on the given filter. -/
def WilsonSeed (F : Filter Γ) (H : Gauge) (β : Γ → ℝ) (m : Γ → ℕ) (d : ℝ) : Prop :=
  ∃ᶠ r in F, 0 ≤ β r ∧ YMR134.kappa H (β r) (m r) ≤ d

abbrev transverse (n : ℕ) := YMR134.spatial (2*n) (2*n) (2*n)

abbrev WilsonSamples (H : Gauge) (β : Γ → ℝ) (n : Γ → ℕ) :=
  ∀ r, YMR134.Samples (YMR134.axis (YMR134.wilson H (β r)) (2*n r) (2*n r) (2*n r))

def sampled (H : Gauge) (β : Γ → ℝ) (m n : Γ → ℕ) (Q : WilsonSamples H β n) :
    SamplesAt Γ where
  m := m
  n := n
  size r := (Q r).size
  K r := (Q r).K

def graphFamily (H : Gauge) (β : Γ → ℝ) (m n : Γ → ℕ) : SamplesAt Γ where
  m := m
  n := n
  size r j := (graphQuad (transverse (n r)) H j).size
  K r j := graphSample (transverse (n r)) H (β r) j

variable {F : Filter Γ} {m n M P : Γ → ℕ} {H : Gauge} {β : Γ → ℝ} {d : ℝ}
  {μ : ι → ℂ} {G : ι → ι → Bool → ℂ} {J : ι → ι → Bool → ℝ}

theorem frequent_wilson_sampled (Q : WilsonSamples H β n) (hd : 0 < d) (cap : d ≤ 1/18)
    (scale : SeparatedScales F m n) (seed : WilsonSeed F H β m d) :
    FrequentMargin (sampled H β m n Q) F (17*d) := by
  refine frequent_of_seed (base := 128) (by positivity) (by linarith) scale seed ?_
  intro r hrs hm hn
  exact YMR134.wilson_margin H hrs.1 hm hn hd cap hrs.2 (Q r)

theorem frequent_wilson (hd : 0 < d) (cap : d ≤ 1/18)
    (scale : SeparatedScales F m n) (seed : WilsonSeed F H β m d) :
    FrequentMargin (graphFamily H β m n) F (17*d) := by
  refine frequent_of_seed (base := 128) (by positivity) (by linarith) scale seed ?_
  intro r hrs hm hn
  exact YMR134.wilson_graph_margin H hrs.1 hm hn hd cap hrs.2

theorem sampled_wilson_heat [Fintype ι] (Q : WilsonSamples H β n)
    (hd : 0 < d) (cap : d ≤ 1/18)
    (scale : SeparatedScales F m n) (seed : WilsonSeed F H β m d)
    (joint : Joint (sampled H β m n Q) F μ G J) : Centered μ G (17*d) :=
  centered_of_margin (frequent_wilson_sampled Q hd cap scale seed) joint

theorem graph_wilson_heat [Fintype ι] (hd : 0 < d) (cap : d ≤ 1/18)
    (scale : SeparatedScales F m n) (seed : WilsonSeed F H β m d)
    (joint : Joint (graphFamily H β m n) F μ G J) : Centered μ G (17*d) :=
  centered_of_margin (frequent_wilson hd cap scale seed) joint

#print axioms frequent_wilson_sampled
#print axioms frequent_wilson
#print axioms sampled_wilson_heat
#print axioms graph_wilson_heat

theorem frequent_wilson_sampled_wide (Q : WilsonSamples H β n) (hd : 0 < d) (cap : d ≤ 1/17)
    (scale : SeparatedScales F m n) (seed : WilsonSeed F H β m d) :
    FrequentMargin (sampled H β m n Q) F (1699/100*d) := by
  refine frequent_of_seed (base := 512) (by positivity) (by linarith) scale seed ?_
  intro r hrs hm hn
  exact YMR134.wilson_margin_wide H hrs.1 hm hn hd cap hrs.2 (Q r)

theorem frequent_wilson_wide (hd : 0 < d) (cap : d ≤ 1/17)
    (scale : SeparatedScales F m n) (seed : WilsonSeed F H β m d) :
    FrequentMargin (graphFamily H β m n) F (1699/100*d) := by
  refine frequent_of_seed (base := 512) (by positivity) (by linarith) scale seed ?_
  intro r hrs hm hn
  exact YMR134.wilson_graph_margin_wide H hrs.1 hm hn hd cap hrs.2

theorem sampled_wilson_heat_wide [Fintype ι] (Q : WilsonSamples H β n)
    (hd : 0 < d) (cap : d ≤ 1/17)
    (scale : SeparatedScales F m n) (seed : WilsonSeed F H β m d)
    (joint : Joint (sampled H β m n Q) F μ G J) : Centered μ G (1699/100*d) :=
  centered_of_margin (frequent_wilson_sampled_wide Q hd cap scale seed) joint

theorem graph_wilson_heat_wide [Fintype ι] (hd : 0 < d) (cap : d ≤ 1/17)
    (scale : SeparatedScales F m n) (seed : WilsonSeed F H β m d)
    (joint : Joint (graphFamily H β m n) F μ G J) : Centered μ G (1699/100*d) :=
  centered_of_margin (frequent_wilson_wide hd cap scale seed) joint

#print axioms frequent_wilson_sampled_wide
#print axioms frequent_wilson_wide
#print axioms sampled_wilson_heat_wide
#print axioms graph_wilson_heat_wide
end YMR134S
end
