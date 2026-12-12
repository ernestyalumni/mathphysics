import CutMean
import UnitCollapse

/-!
As β tends to infinity, the mean of the normalized real trace of an
elementary spatial plaquette tends to one, uniformly in the native box
size. Both pair limits are one, so all centered forms vanish for these
unsmeared traces without further rescaling.
-/
set_option autoImplicit false
set_option maxHeartbeats 1800000
noncomputable section
namespace YMR134B

open Set Function Filter Matrix MeasureTheory YM YM.Lattice YM.Slice YM.GraphWilson YM.TimeKernel YMR134S
open scoped Topology BigOperators Classical ComplexOrder Matrix.Norms.Frobenius

namespace Cold
variable {Γ ι : Type*} {F : Filter Γ} {β : Γ → ℝ} {m n : Γ → ℕ} {H : Gauge}
  {μ : ι → ℂ} {G : ι → ι → Bool → ℂ}

/-- A position and orientation may be chosen separately at every regulator.
No strip assumption or volume growth condition is needed. -/
theorem first_one (H : Gauge) (cold : Tendsto β F atTop) (hn : ∀ᶠ r in F, 0 < n r)
    (p : (r : Γ) → Square (transverse (n r))) :
    Tendsto (fun r => unitMean (β r) ((p r).plaquette H)) F (𝓝 1) := by
  apply Metric.tendsto_nhds.mpr
  intro ε he
  let δ := ε/32
  have hp : 0 < δ := by unfold δ; positivity
  filter_upwards [hn,cold.eventually (eventually_gt_atTop 0),
    cold.eventually (eventually_gt_atTop (cost H δ / (ε/2)))] with r pos hb hi
  have tiny : cost H δ / β r < ε/2 := by
    apply (div_lt_iff₀ hb).mpr
    rw [mul_comm]
    exact (div_lt_iff₀ (half_pos he)).mp hi
  rw [dist_eq_norm,norm_sub_rev]
  exact (unit_bound H pos (p r) hp hb).trans_lt (by unfold δ at *; linarith only [tiny])

theorem pair_one (H : Gauge) (cold : Tendsto β F atTop)
    (room : ∀ᶠ r in F, Room (m r) (n r))
    (p q : (r : Γ) → Square (transverse (n r))) (z : Bool) :
    Tendsto (fun r => unitPair (β r) (m r) ((p r).plaquette H) ((q r).plaquette H) z)
      F (𝓝 1) := by
  have hn := room.mono fun _ h => h.pos
  have hp := Metric.tendsto_nhds.mp (first_one H cold hn p)
  have hq := Metric.tendsto_nhds.mp (first_one H cold hn q)
  apply Metric.tendsto_nhds.mpr
  intro ε he
  filter_upwards [room, cold.eventually (eventually_ge_atTop 0), hp (ε/2) (half_pos he),
    hq (ε/2) (half_pos he)] with r hr hb small left
  rw [dist_eq_norm,norm_sub_rev] at small left ⊢
  exact (plaquette_distance hr hb (p r) (q r) z).trans_lt
    ((add_lt_add small left).trans_eq (add_halves ε))

theorem actual_limits (H : Gauge) (cold : Tendsto β F atTop) (scale : SeparatedScales F m n)
    (p : (r : Γ) → ι → Square (transverse (n r))) :
    FirstPair F β m n (fun r i => (p r i).plaquette H) (fun _ => 1) (fun _ _ _ => 1) := by
  have room := scales_fit scale
  exact ⟨fun i => first_one H cold (room.mono fun _ h => h.pos) (fun r => p r i),
    fun i j z => pair_one H cold room (fun r => p r i) (fun r => p r j) z⟩

theorem forced_trivial [F.NeBot] (cold : Tendsto β F atTop) (scale : SeparatedScales F m n)
    (p : (r : Γ) → ι → Square (transverse (n r)))
    (data : FirstPair F β m n (fun r i => (p r i).plaquette H) μ G) :
    (∀ i, μ i = 1) ∧ (∀ i j z, G i j z = 1) ∧
    ∀ c : ι →₀ ℂ, ∀ z, (sourceHeat G c z).re - ‖sourceVac μ c‖^2 = 0 := by
  have actual := actual_limits H cold scale p
  have one (i) : μ i = 1 := tendsto_nhds_unique (data.first i) (actual.first i)
  have two (i j z) : G i j z = 1 := tendsto_nhds_unique (data.pair i j z) (actual.pair i j z)
  exact ⟨one,two,centered_zero one two⟩

theorem no_plaquette_signal {U : Ultrafilter Γ} (cold : Tendsto β F atTop)
    (scale : SeparatedScales F m n) (p : (r : Γ) → ι → Square (transverse (n r)))
    (w : Cluster F β m n (fun r i => (p r i).plaquette H) (fun _ => 1) U μ G) :
    ∀ c : ι →₀ ℂ, ∀ z, (sourceHeat G c z).re - ‖sourceVac μ c‖^2 = 0 :=
  (forced_trivial (cold.mono_left w.refines)
    ⟨scale.1.mono_left w.refines,scale.2.mono_left w.refines⟩ p w.limits).2.2

#print axioms first_one
#print axioms pair_one
#print axioms actual_limits
#print axioms forced_trivial
#print axioms no_plaquette_signal
end Cold
end YMR134B
end
