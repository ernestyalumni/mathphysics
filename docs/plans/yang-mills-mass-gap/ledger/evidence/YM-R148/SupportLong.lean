import Perturb

/-! Sparse support test using only the full time period of the
observables. The unmarked seed retains its own two periods. -/
set_option autoImplicit false
set_option maxHeartbeats 2400000
noncomputable section
namespace YMR148
open Filter Set MeasureTheory Measure YM YMR134S YMR139 YMR142 YMR147
open scoped NNReal Topology

variable {Γ I : Type*} {F : Filter Γ} {H : Gauge} {β : Γ → ℝ}
    {n m M : Γ → ℕ} {L j : ℕ} {x y : ℝ}
    {f : (r : Γ) → Test H (n r)} {X : ℕ → ℝ}

theorem bracket_limits
    (a : Tendsto (fun r => increment (β r) (f r) (m r) j) F (𝓝 x))
    (b : Tendsto (fun r => increment (β r) (f r) (m r) (j+1)) F (𝓝 y)) :
    Bracket F β n m f j x y := by
  intro e hp
  filter_upwards [a.eventually (gt_mem_nhds (show x < x+e by linarith)),
    b.eventually (lt_mem_nhds (show y-e < y by linarith))] with r low high
  exact ⟨low.le,high.le⟩

theorem sparse_upper (scale : SeparatedScales F m n) (seed : RawSeed F H β m)
    (ui : SmallTails F β n f)
    (data : ∃ᶠ j in atTop, Bracket F β n m f j (X j) (X (j+1)))
    (nn : ∀ j, 0 ≤ X j) (lc : ∀ j, X (j+1)^2 ≤ X j*X (j+2)) (j : ℕ) :
    X j ≤ X 0 * ((99/100:ℝ)^2)^j := by
  have step := ratio_of_frequent (q := (99/100:ℝ)^2) (by positivity) nn lc
    (data.mono fun _ hm => remove_cut scale seed f ui hm)
  induction j with
  | zero => simp
  | succ j ih =>
    apply (step j).trans
    have h := mul_le_mul_of_nonneg_left ih (sq_nonneg (99/100:ℝ))
    rw [pow_succ]
    exact h.trans_eq (by ring)

variable [TopologicalSpace I] [MeasurableSpace I] [BorelSpace I]

def avg (μ : Measure I) (σ : I → Measure ℝ≥0) (L j : ℕ) :=
  ∫ i, diff (σ i) (2*L) j ∂μ

theorem long_band (hL : 0 < L)
    (scale : SeparatedScales F (fun r => L*M r) n)
    (seed : RawSeed F H β (fun r => L*M r))
    (μ : Measure I) [IsFiniteMeasure μ] [μ.IsOpenPosMeasure]
    (σ : I → Measure ℝ≥0) [∀ i, IsFiniteMeasure (σ i)]
    (cont : ∀ j, Continuous (fun i => diff (σ i) (2*L) j))
    (hi : ∀ j, Integrable (fun i => diff (σ i) (2*L) j) μ)
    (f : (r : Γ) → Test H (n r)) (ui : SmallTails F β n f)
    (data : ∃ᶠ j in atTop, Bracket F β n (fun r => L*M r) f j
      (avg μ σ L j) (avg μ σ L (j+1)))
    (b : ℝ≥0) (hb : (99/100:ℝ)^2 < Real.exp (-(2*L:ℝ) * b)) :
    ∀ i, σ i (Ioc 0 b) = 0 := by
  have ht : (0:ℝ) < 2*L := by positivity
  let D := fun (j : ℕ) i => diff (σ i) (2*L) j
  have pos : ∀ j i, 0 ≤ D j i := fun j _ => integral_nonneg (weight_nn ht j)
  have lc : ∀ j i, D (j+1) i ^ 2 ≤ D j i * D (j+2) i :=
    fun j i => diff_convex (σ i) ht j
  have up := sparse_upper (X := avg μ σ L) scale seed ui data
    (fun j => integral_nonneg (pos j)) (convex_mean μ D hi pos lc)
  have step := every_ratio μ D cont hi pos lc _ (avg μ σ L 0) (by positivity) up
  exact fun i => exclude_interval (σ i) ht (sq_nonneg _) (fun j => step j i) b hb

#print axioms bracket_limits
#print axioms sparse_upper
#print axioms long_band
end YMR148
end
