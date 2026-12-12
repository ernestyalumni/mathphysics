import HaarTails

/-! Correlation tests for one supplied measure or a family under
word-dependent averaging laws. No continuum identification is assumed. -/
set_option autoImplicit false
set_option maxHeartbeats 2600000
noncomputable section
namespace YMR148
open Filter Set MeasureTheory Measure YM YMR134S YMR139 YMR147
open scoped NNReal Topology

variable {Γ I W : Type*} {F : Filter Γ} {H : Gauge} {β : Γ → ℝ}
    {n M P : Γ → ℕ} {L : ℕ}

theorem one_measure (hL : 0 < L)
    (scale : SeparatedScales F (fun r => L*M r) n)
    (seed : RawSeed F H β (fun r => L*M r))
    (σ : Measure ℝ≥0) [IsFiniteMeasure σ]
    (f : (r : Γ) → Test H (n r)) (ui : SmallTails F β n f)
    (data : ∃ᶠ j in atTop, Bracket F β n (fun r => L*M r) f j
      (diff σ (2*L) j) (diff σ (2*L) (j+1)))
    (b : ℝ≥0) (hb : (99/100:ℝ)^2 < Real.exp (-(2*L:ℝ) * b)) :
    σ (Ioc 0 b) = 0 := by
  have ht : (0:ℝ) < 2*L := by positivity
  have step := ratio_of_frequent (A := diff σ (2*L)) (q := (99/100:ℝ)^2)
    (by positivity) (fun j => integral_nonneg (weight_nn ht j)) (diff_convex σ ht)
    (data.mono fun _ h => remove_cut scale seed f ui h)
  exact exclude_interval σ ht (sq_nonneg _) step b hb

variable [TopologicalSpace I] [MeasurableSpace I] [BorelSpace I]

theorem long_words (hL : 0 < L) (hM : Tendsto M F atTop) (hP : Tendsto P F atTop)
    (period : ∀ᶠ r in F, 2*n r = P r * M r)
    (hb : ∀ᶠ r in F, 0 ≤ β r) (seed : RawSeed F H β (fun r => L*M r))
    (μ : W → Measure I) [∀ w, IsFiniteMeasure (μ w)] [∀ w, (μ w).IsOpenPosMeasure]
    (σ : W → I → Measure ℝ≥0) [∀ w i, IsFiniteMeasure (σ w i)]
    (cont : ∀ w j, Continuous (fun i => diff (σ w i) (2*L) j))
    (hi : ∀ w j, Integrable (fun i => diff (σ w i) (2*L) j) (μ w))
    (f : W → (r : Γ) → Test H (n r))
    (approx : ∀ w, Approximable F β n (f w))
    (late : ∀ w, ∃ᶠ j in atTop,
      Tendsto (fun r => increment (β r) (f w r) (L*M r) j) F
        (𝓝 (avg (μ w) (σ w) L j)) ∧
      Tendsto (fun r => increment (β r) (f w r) (L*M r) (j+1)) F
        (𝓝 (avg (μ w) (σ w) L (j+1))))
    (b : ℝ≥0) (hx : (99/100:ℝ)^2 < Real.exp (-(2*L:ℝ) * b)) :
    ∀ w i, σ w i (Ioc 0 b) = 0 := by
  have scale : SeparatedScales F (fun r => L*M r) n :=
    separated_returning hL hM hP (Eventually.of_forall fun _ => rfl) period
  have hn : ∀ᶠ r in F, 0 < n r :=
    (scales_fit scale 0).mono fun _ h => lt_of_lt_of_le (by decide : 0 < 2) h.1
  intro w
  exact long_band hL scale seed (μ w) (σ w) (cont w) (hi w) (f w)
    (small_of_approx hb hn (approx w))
    ((late w).mono fun _ p => bracket_limits p.1 p.2) b hx

#print axioms one_measure
#print axioms long_words
end YMR148
end
