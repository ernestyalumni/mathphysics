import UnitSlice
import RawWilson

/-!
A regulator family fixes every observable before specifying a tolerance
or finite support. Only first and second integral limits are assumed.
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

/-- Pointwise regulator limits of exact Haar integral words. The kernels
come from one given family of continuous functions on the slice. -/
structure FirstPair (F : Filter Γ) (β : Γ → ℝ) (m n : Γ → ℕ)
    (f : (r : Γ) → ι → SiteFunction H (n r))
    (μ : ι → ℂ) (G : ι → ι → Bool → ℂ) : Prop where
  first : ∀ i, Tendsto (fun r => unitMean (β r) (f r i)) F (𝓝 (μ i))
  pair : ∀ i j z, Tendsto (fun r => unitPair (β r) (m r) (f r i) (f r j) z)
    F (𝓝 (G i j z))

theorem FirstPair.restrict {α : Type*} (data : FirstPair F β m n f μ G) (p : α → ι) :
    FirstPair F β m n (fun r i => f r (p i)) (fun i => μ (p i)) (fun i j => G (p i) (p j)) :=
  ⟨fun i => data.first (p i), fun i j z => data.pair (p i) (p j) z⟩

theorem FirstPair.finer {E : Filter Γ} (data : FirstPair F β m n f μ G) (he : E ≤ F) :
    FirstPair E β m n f μ G :=
  ⟨fun i => (data.first i).mono_left he, fun i j z => (data.pair i j z).mono_left he⟩

private theorem consistent {x y z : ℂ} {ε : ℝ} (hx : dist x y < ε/2) (hy : dist y z < ε/2) :
    dist x z < ε :=
  (dist_triangle _ _ _).trans_lt ((add_lt_add hx hy).trans_eq (add_halves ε))

theorem joint_bounded [Fintype ι] (scale : SeparatedScales F m n)
    (bp : ∀ᶠ r in F, 0 ≤ β r) (nn : ∀ i, 0 ≤ B i)
    (bounded : ∀ i, ∀ᶠ r in F, ∀ X, ‖(f r i).value X‖ ≤ B i)
    (data : FirstPair F β m n f μ G) :
    Joint (graphFamily H β m n) F μ G (fun i j _ => B i^2 * B j^2) := by
  intro ε hp _
  have h := half_pos hp
  have o := Filter.eventually_all.mpr fun i => (Metric.tendsto_nhds.mp (data.first i)) (ε/2) h
  have p := Filter.eventually_all.mpr fun i => Filter.eventually_all.mpr fun j =>
    Filter.eventually_all.mpr fun z => (Metric.tendsto_nhds.mp (data.pair i j z)) (ε/2) h
  filter_upwards [scales_fit scale,bp,Filter.eventually_all.mpr bounded,o,p] with r hr hβ b one two
  have u := Filter.eventually_all.mpr fun i =>
    (Metric.tendsto_nhds.mp (hr.one_limit (β r) (f r) i)) (ε/2) h
  have v := Filter.eventually_all.mpr fun i => Filter.eventually_all.mpr fun j =>
    Filter.eventually_all.mpr fun z =>
      (Metric.tendsto_nhds.mp (hr.pair_limit (β r) (f r) i j z)) (ε/2) h
  apply Eventually.frequently
  filter_upwards [u,v] with j a c
  refine ⟨hr.slabs (β r) (f r) j, ?_, ?_, ?_⟩
  · exact fun i => consistent (a i) (one i)
  · exact fun i l z => consistent (c i l z) (two i l z)
  · exact fun i l z => (Complex.re_le_norm _).trans (hr.mesh_fourth (β r) (f r) hβ nn b i l z j)

#print axioms FirstPair.restrict
#print axioms FirstPair.finer
#print axioms joint_bounded
end YMR134B
end
