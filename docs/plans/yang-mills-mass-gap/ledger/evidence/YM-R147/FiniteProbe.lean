import ReturnData

/-! State the comparison entirely in terms of explicit Wilson integrals.
Default values outside the fit range do not enter the limiting tests. -/
set_option autoImplicit false
set_option maxHeartbeats 2400000
noncomputable section
namespace YMR147
open Filter Set MeasureTheory Measure YM YMR134S YMR139 YMR142
open scoped NNReal Topology

def meanSquare {H : Gauge} {n : ℕ} (β : ℝ) (f : Test H n) : ℝ :=
  if h : 0 < n then meanOn H β n n (fun X =>
    star (f.f (X ⟨0,h⟩)) * f.f (X ⟨0,h⟩)) else 0

def atLag {H : Gauge} {n : ℕ} (β : ℝ) (f : Test H n) (t : ℕ) : ℝ :=
  if h : 1+t+1 ≤ 2*n then meanOn H β n (2*n) (fun X =>
    star (f.f (X ⟨1,by omega⟩)) * f.f (X ⟨t+1,by omega⟩)) else 0

def increment {H : Gauge} {n : ℕ} (β : ℝ) (f : Test H n) (m j : ℕ) : ℝ :=
  atLag β f (2*(j*m)) - atLag β f (2*((j+1)*m))

variable {Γ I W : Type*} {F : Filter Γ} {H : Gauge} {β : Γ → ℝ}
    {n M P : Γ → ℕ} {L : ℕ}
    [TopologicalSpace I] [MeasurableSpace I] [BorelSpace I]

theorem increment_eq {n t : ℕ} {b : ℝ} (hb : 0 ≤ b) (f : Test H n)
    (h : 1+t+1 ≤ 2*n) : atLag b f t = longPair b (f.mark b) 1 t := by
  rw [atLag,dite_eq_left h,pair_integral f hb h]

theorem from_integrals (hL : 0 < L) (hM : Tendsto M F atTop) (hP : Tendsto P F atTop)
    (period : ∀ᶠ r in F, 2*n r = P r*M r)
    (cold : Tendsto β F atTop) (seed : RawSeed F H β (fun r => L*M r))
    (μ : Measure I) [IsFiniteMeasure μ] [μ.IsOpenPosMeasure]
    (σ : W → I → Measure ℝ≥0) [∀ w i, IsFiniteMeasure (σ w i)]
    (cont : ∀ w j, Continuous (fun i => diff (σ w i) (2*L) j))
    (hi : ∀ w j, Integrable (fun i => diff (σ w i) (2*L) j) μ)
    (f : W → (r : Γ) → Test H (n r)) (B : W → ℝ) (bp : ∀ w, 0 ≤ B w)
    (moment : ∀ w, ∀ᶠ r in F, meanSquare (β r) (f w r) ≤ B w)
    (late : ∀ w, ∃ᶠ j in atTop, Tendsto (fun r => increment (β r) (f w r) (L*M r) j)
      F (𝓝 (∫ i, diff (σ w i) (2*L) j ∂μ)))
    (x : ℝ≥0) (hx : (99/100:ℝ)^2 < Real.exp (-(2*L:ℝ) * x)) :
    ∀ w i, σ w i (Ioc 0 x) = 0 := by
  have scale : SeparatedScales F (fun r => L*M r) n :=
    separated_returning hL hM hP (Eventually.of_forall fun _ => rfl) period
  apply all_words hL hM hP period cold seed μ σ cont hi f B bp _ _ x hx
  · intro w
    filter_upwards [scales_fit scale 0,moment w] with r g bound
    have hn : 0 < n r := by have := g.1; omega
    rw [second_integral _ _ hn]
    rwa [meanSquare,dite_eq_left hn] at bound
  · intro w
    refine (late w).mono ?_
    intro j ok
    apply ok.congr'
    filter_upwards [scales_fit scale j,cold.eventually (eventually_ge_atTop 0)] with r g hb
    have a := g.2.later
    have b := g.2.fit
    rw [increment,increment_eq hb _ (by omega),increment_eq hb _ b]
    rfl

#print axioms increment_eq
#print axioms from_integrals
end YMR147
end
