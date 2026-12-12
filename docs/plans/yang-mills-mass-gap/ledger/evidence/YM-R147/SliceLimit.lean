import FixedWord

/-! Conditional interval exclusion for fixed slice tests. No physical
interpretation of a test or of the input measures is automatic. -/
set_option autoImplicit false
set_option maxHeartbeats 2500000
noncomputable section
namespace YMR147
open Filter Set MeasureTheory Measure YM YMR134S YMR139 YMR142
open scoped NNReal Topology

variable {Γ I W : Type*} {F : Filter Γ} {H : Gauge} {β : Γ → ℝ}
    {n M P : Γ → ℕ} {L : ℕ} {B : ℝ}
    [TopologicalSpace I] [MeasurableSpace I] [BorelSpace I]

theorem fixed_band (hL : 0 < L) (scale : SeparatedScales F (fun r => L*M r) n)
    (hb : ∀ᶠ r in F, 0 ≤ β r) (seed : RawSeed F H β (fun r => L*M r))
    (μ : Measure I) [IsFiniteMeasure μ] [μ.IsOpenPosMeasure]
    (σ : I → Measure ℝ≥0) [∀ i, IsFiniteMeasure (σ i)]
    (cont : ∀ j, Continuous (fun i => diff (σ i) (2*L) j))
    (hi : ∀ j, Integrable (fun i => diff (σ i) (2*L) j) μ)
    (f : (r : Γ) → Test H (n r)) (bp : 0 ≤ B)
    (data : Fixed F β n M L f (fun j => ∫ i, diff (σ i) (2*L) j ∂μ) B)
    (x : ℝ≥0) (hx : (99/100:ℝ)^2 < Real.exp (-(2*L:ℝ) * x)) :
    ∀ i, σ i (Ioc 0 x) = 0 :=
  ordinary_band hL scale.1 ((eventual_room scale 1).mono fun _ h => h.2)
    seed μ σ cont hi bp (fixed_ordinary scale hb data) x hx

/-- Each word may have its own test family, uniform second-moment
allowance and arbitrarily late set. The input time calibration is
2n = P M, with one step of size 1/M, and the claimed lag is 2L.
No relation between beta and M beyond the displayed assumptions. -/
theorem all_words (hL : 0 < L) (hM : Tendsto M F atTop) (hP : Tendsto P F atTop)
    (period : ∀ᶠ r in F, 2*n r = P r*M r)
    (cold : Tendsto β F atTop) (seed : RawSeed F H β (fun r => L*M r))
    (μ : Measure I) [IsFiniteMeasure μ] [μ.IsOpenPosMeasure]
    (σ : W → I → Measure ℝ≥0) [∀ w i, IsFiniteMeasure (σ w i)]
    (cont : ∀ w j, Continuous (fun i => diff (σ w i) (2*L) j))
    (hi : ∀ w j, Integrable (fun i => diff (σ w i) (2*L) j) μ)
    (f : W → (r : Γ) → Test H (n r)) (B : W → ℝ) (bp : ∀ w, 0 ≤ B w)
    (moment : ∀ w, ∀ᶠ r in F, second (β r) (f w r) ≤ B w)
    (late : ∀ w, ∃ᶠ j in atTop, Tendsto (fun r => jump (β r) (f w r) (L*M r) j)
      F (𝓝 (∫ i, diff (σ w i) (2*L) j ∂μ)))
    (x : ℝ≥0) (hx : (99/100:ℝ)^2 < Real.exp (-(2*L:ℝ) * x)) :
    ∀ w i, σ w i (Ioc 0 x) = 0 := by
  have scale : SeparatedScales F (fun r => L*M r) n :=
    separated_returning hL hM hP (Eventually.of_forall fun _ => rfl) period
  intro w
  exact fixed_band hL scale (cold.eventually (eventually_ge_atTop 0))
    seed μ (σ w) (cont w) (hi w) (f w) (bp w)
    (fixed_of_tendsto (moment w) (late w)) x hx

#print axioms fixed_band
#print axioms all_words
end YMR147
end
