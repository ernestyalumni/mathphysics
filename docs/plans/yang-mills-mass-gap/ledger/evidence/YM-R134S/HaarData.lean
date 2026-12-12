import ClosedOrders

/-!
Conditions on exact Wilson integrals. Fourth words need only an eventual
upper bound on their real parts. Quadratures are eliminated by a common
finite intersection at each fixed regulator.
-/
set_option autoImplicit false
set_option maxHeartbeats 750000
noncomputable section
namespace YMR134S

open Filter Matrix YM YM.GraphWilson YM.TimeKernel
open scoped Topology BigOperators Classical Matrix.Norms.Frobenius ComplexOrder

variable {Γ ι : Type*} {F : Filter Γ} {H : Gauge} {β : Γ → ℝ}
  {n M P : Γ → ℕ} {a k L : ℕ} {μ : ι → ℂ} {G : ι → ι → Bool → ℂ}
  {J : ι → ι → Bool → ℝ}

/-- A single set of actual pulse kernels suffices for the list at any
requested accuracy. The upper bounds J are fixed before the accuracy. -/
def HaarData (F : Filter Γ) (H : Gauge) (β : Γ → ℝ) (n M P : Γ → ℕ)
    (a k L : ℕ) (μ : ι → ℂ) (G : ι → ι → Bool → ℂ) (J : ι → ι → Bool → ℝ) : Prop :=
  ∀ ε : ℝ, 0 < ε → ∀ᶠ r in F, ∃ A : ι → Pulse H (n r),
    (∀ i, dist (firstWord (β r) a (M r) (A i)) (μ i) < ε) ∧
    (∀ i j z, dist (pairWord (β r) a L (M r) (A i) (A j) z) (G i j z) < ε) ∧
    ∀ i j z, (fourthWord (β r) a k L (M r) (P r) (A i) (A j) z).re ≤ J i j z

variable [Fintype ι]

theorem haar_of_limits (A : (r : Γ) → ι → Pulse H (n r))
    (one : ∀ i, Tendsto (fun r => firstWord (β r) a (M r) (A r i)) F (𝓝 (μ i)))
    (two : ∀ i j z, Tendsto (fun r => pairWord (β r) a L (M r) (A r i) (A r j) z)
      F (𝓝 (G i j z)))
    (four : ∀ i j z, ∀ᶠ r in F,
      (fourthWord (β r) a k L (M r) (P r) (A r i) (A r j) z).re ≤ J i j z) :
    HaarData F H β n M P a k L μ G J := by
  intro ε hp
  have o := Filter.eventually_all.mpr fun i => (Metric.tendsto_nhds.mp (one i)) ε hp
  have p := Filter.eventually_all.mpr fun i => Filter.eventually_all.mpr fun j =>
    Filter.eventually_all.mpr fun z => (Metric.tendsto_nhds.mp (two i j z)) ε hp
  have f := Filter.eventually_all.mpr fun i => Filter.eventually_all.mpr fun j =>
    Filter.eventually_all.mpr fun z => four i j z
  filter_upwards [o,p,f] with r u v w
  exact ⟨A r,u,v,w⟩

private theorem half_close {x y z : ℂ} {ε : ℝ} (hx : dist x y < ε/2) (hy : dist y z < ε/2) :
    dist x z < ε :=
  (dist_triangle _ _ _).trans_lt ((add_lt_add hx hy).trans_eq (add_halves ε))

theorem joint_of_haar (fit : ∀ᶠ r in F, Fits a k L (M r) (P r) (n r))
    (data : HaarData F H β n M P a k L μ G J) :
    Joint (graphFamily H β (fun r => L*M r) n) F μ G (fun i j z => J i j z + 1) := by
  intro ε hp _
  have h := half_pos hp
  filter_upwards [fit, data (ε/2) h] with r hr obs
  obtain ⟨A,one,two,four⟩ := obs
  have o := Filter.eventually_all.mpr fun i =>
    (Metric.tendsto_nhds.mp (hr.first_limit (β r) A i)) (ε/2) h
  have p := Filter.eventually_all.mpr fun i => Filter.eventually_all.mpr fun l =>
    Filter.eventually_all.mpr fun z =>
      (Metric.tendsto_nhds.mp (hr.pair_limit (β r) A i l z)) (ε/2) h
  have f := Filter.eventually_all.mpr fun i => Filter.eventually_all.mpr fun l =>
    Filter.eventually_all.mpr fun z =>
      (Complex.continuous_re.continuousAt.tendsto.comp (hr.fourth_limit (β r) A i l z)).eventually
        (gt_mem_nhds ((four i l z).trans_lt (lt_add_one _)))
  apply Eventually.frequently
  filter_upwards [o,p,f] with j u v w
  refine ⟨hr.slabs (fun i => tag j (A i)), ?_, ?_, ?_⟩
  · exact fun i => half_close (u i) (one i)
  · exact fun i l z => half_close (v i l z) (two i l z)
  · exact fun i l z => (w i l z).le

#print axioms haar_of_limits
#print axioms joint_of_haar
end YMR134S
end
