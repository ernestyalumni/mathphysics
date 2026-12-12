import ProbabilityPairs
import BoundedCluster

/-!
Even an exact source contraction can be vacuous on a class of
observables whose first moments approach one. For normalized real
plaquettes the two marginals give an explicit check at both shifts.
-/
set_option autoImplicit false
set_option maxHeartbeats 650000
noncomputable section
namespace YMR134B

open Filter Matrix MeasureTheory YM YM.Lattice YM.GraphWilson YM.TimeKernel YMR134S
open scoped Topology BigOperators Classical ComplexOrder Matrix.Norms.Frobenius

variable {Γ ι : Type*} {F : Filter Γ} {H : Gauge}

theorem price_positive {I : Type*} [LinearOrder I] {d : I → Side}
    (p : Square d) (X : Spatial d → H.El) :
    0 ≤ 1 - (p.plaquette H).value X := by
  change 0 ≤ (1:ℂ) - ((1 - H.price (loop X p.x p.i p.j) : ℝ) : ℂ)
  rw [Complex.ofReal_sub, Complex.ofReal_one, sub_sub_cancel]
  exact Complex.nonneg_iff.mpr ⟨(H.price_range _).1,rfl⟩

theorem plaquette_distance {β : ℝ} {m n : ℕ} (room : Room m n) (bp : 0 ≤ β)
    (p q : Square (transverse n)) (z : Bool) :
    ‖1 - unitPair β m (p.plaquette H) (q.plaquette H) z‖ ≤
      ‖1 - unitMean β (p.plaquette H)‖ + ‖1 - unitMean β (q.plaquette H)‖ := by
  have hp := room.diagonal_mean β (p.plaquette H)
  have hq := room.diagonal_mean β (q.plaquette H)
  have ht := room.diagonal_pair β bp (p.plaquette H) (q.plaquette H) z
  have hn := room.pos
  have shift : delay m z ≤ 2*n := by have := room.duration z; unfold span at this; omega
  have den := (graph_trace_limit (transverse n) H β (2*n) (by omega)).eventually
    (isOpen_ne.mem_nhds (part_ne H β hn))
  have one : Tendsto (fun _ : ℕ => (1:ℂ)) atTop (𝓝 1) := tendsto_const_nhds
  apply le_of_tendsto_of_tendsto (one.sub ht).norm ((one.sub hp).norm.add (one.sub hq).norm)
  filter_upwards [den] with j hj
  exact pair_distance _ (graph_entries (transverse n) H β j) shift hj _ _
    (fun i => p.bounded H _) (fun i => price_positive p _) (fun i => price_positive q _)

variable {β : Γ → ℝ} {m n : Γ → ℕ} {μ : ι → ℂ} {G : ι → ι → Bool → ℂ}

theorem unit_collapse [F.NeBot] (scale : SeparatedScales F m n)
    (bp : ∀ᶠ r in F, 0 ≤ β r)
    (p : (r : Γ) → ι → Square (transverse (n r)))
    (data : FirstPair F β m n (fun r i => (p r i).plaquette H) μ G)
    (vac : ∀ i, μ i = 1) (i l : ι) (z : Bool) : G i l z = 1 := by
  have one : Tendsto (fun _ : Γ => (1:ℂ)) F (𝓝 1) := tendsto_const_nhds
  have lim : ‖1 - G i l z‖ ≤ ‖1 - μ i‖ + ‖1 - μ l‖ := by
    apply le_of_tendsto_of_tendsto (one.sub (data.pair i l z)).norm
      ((one.sub (data.first i)).norm.add (one.sub (data.first l)).norm)
    filter_upwards [scales_fit scale,bp] with r hr hb
    exact plaquette_distance hr hb (p r i) (p r l) z
  rw [vac i,vac l,sub_self,norm_zero,add_zero] at lim
  exact (sub_eq_zero.mp (norm_le_zero_iff.mp lim)).symm

theorem centered_zero (vac : ∀ i, μ i = 1) (pair : ∀ i j z, G i j z = 1)
    (c : ι →₀ ℂ) (z : Bool) :
    (sourceHeat G c z).re - ‖sourceVac μ c‖^2 = 0 := by
  have eq : sourceHeat G c z = star (sourceVac μ c) * sourceVac μ c := by
    simp only [sourceHeat, sourceVac, Finsupp.sum, pair, vac, mul_one, star_sum,
      Finset.sum_mul, Finset.mul_sum]
    rw [Finset.sum_comm]
  rw [eq, mul_comm, Complex.star_def, Complex.mul_conj, Complex.ofReal_re, Complex.sq_norm, sub_self]

theorem cluster_trivial {U : Ultrafilter Γ} (scale : SeparatedScales F m n)
    (p : (r : Γ) → ι → Square (transverse (n r)))
    (w : Cluster F β m n (fun r i => (p r i).plaquette H) (fun _ => 1) U μ G)
    (vac : ∀ i, μ i = 1) (c : ι →₀ ℂ) (z : Bool) :
    (sourceHeat G c z).re - ‖sourceVac μ c‖^2 = 0 := by
  have step : SeparatedScales (U : Filter Γ) m n :=
    ⟨scale.1.mono_left w.refines, scale.2.mono_left w.refines⟩
  exact centered_zero vac
    (unit_collapse step (w.strip.mono fun _ h => h.1) p w.limits vac) c z

#print axioms price_positive
#print axioms plaquette_distance
#print axioms unit_collapse
#print axioms centered_zero
#print axioms cluster_trivial
end YMR134B
end
