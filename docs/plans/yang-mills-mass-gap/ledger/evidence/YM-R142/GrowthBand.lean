import SparseBand

/-! Conditional spectral support for supplied finite positive measures.
No physical word, energy operator, character law or reconstruction
is constructed by these declarations. -/
set_option autoImplicit false
set_option maxHeartbeats 2200000
noncomputable section
namespace YMR142
open Filter Set MeasureTheory Measure YM YMR134S YMR139
open scoped NNReal Topology

variable {Γ I : Type*} {F : Filter Γ} {H : Gauge} {β : Γ → ℝ}
    {n M : Γ → ℕ} {L : ℕ}
    [TopologicalSpace I] [MeasurableSpace I] [BorelSpace I]

theorem every_step (hM : Tendsto (fun r => L*M r) F atTop)
    (side : ∀ᶠ r in F, L*M r ≤ n r)
    (seed : RawSeed F H β (fun r => L*M r))
    (μ : Measure I) [IsFiniteMeasure μ] [μ.IsOpenPosMeasure]
    (D : ℕ → I → ℝ) (cont : ∀ j, Continuous (D j)) (hi : ∀ j, Integrable (D j) μ)
    (hp : ∀ j i, 0 ≤ D j i) (lc : ∀ j i, D (j+1) i ^ 2 ≤ D j i * D (j+2) i)
    (data : SparseCost F H β n M L (fun j => ∫ i, D j i ∂μ)) :
    ∀ j i, D (j+1) i ≤ rate * D j i :=
  every_ratio μ D cont hi hp lc _ (∫ i,D 0 i ∂μ) (sq_nonneg _)
    (upper_decay (fun j => integral_nonneg (hp j)) (convex_mean μ D hi hp lc)
      (sparse_upper hM side seed data))

theorem second_moment_band (hL : 0 < L) (hM : Tendsto (fun r => L*M r) F atTop)
    (side : ∀ᶠ r in F, L*M r ≤ n r)
    (seed : RawSeed F H β (fun r => L*M r))
    (μ : Measure I) [IsFiniteMeasure μ] [μ.IsOpenPosMeasure]
    (σ : I → Measure ℝ≥0) [∀ i, IsFiniteMeasure (σ i)]
    (cont : ∀ j, Continuous (fun i => diff (σ i) (2*L) j))
    (hi : ∀ j, Integrable (fun i => diff (σ i) (2*L) j) μ)
    (data : SparseCost F H β n M L (fun j => ∫ i, diff (σ i) (2*L) j ∂μ))
    (b : ℝ≥0) (hb : (99/100:ℝ)^2 < Real.exp (-(2*L:ℝ) * b)) :
    ∀ i, σ i (Ioc 0 b) = 0 := by
  have ht : (0:ℝ) < 2*L := by positivity
  have step := every_step hM side seed μ
    (fun j i => diff (σ i) (2*L) j) cont hi
    (fun j _ => integral_nonneg (weight_nn ht j)) (fun j i => diff_convex (σ i) ht j) data
  exact fun i => exclude_interval (σ i) ht (sq_nonneg _) (fun j => step j i) b hb

#print axioms every_step
#print axioms second_moment_band
end YMR142
end
