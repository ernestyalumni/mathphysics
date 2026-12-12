import FiniteProbe

/-! Explicit unmarked normalization and a one-sided, per-word
version of the short-torus test. No cold-coupling limit is needed. -/
set_option autoImplicit false
set_option maxHeartbeats 3000000
noncomputable section
namespace YMR148
open Filter Set MeasureTheory Measure YM YM.GraphWilson YMR134S YMR139 YMR142 YMR147
open scoped NNReal Topology

variable {Γ I : Type*} {F : Filter Γ} {H : Gauge} {β : Γ → ℝ}
    {n m M : Γ → ℕ} {L : ℕ} {B : ℝ}

theorem meanOn_one (H : Gauge) (b : ℝ) {n T : ℕ} (hn : 0 < n) (ht : 0 < T) :
    meanOn H b n T (fun _ => 1) = 1 := by
  have ne : graphPart (G := H) (transverse n) b T ≠ 0 := by
    rw [box_complex H b n T ht]
    exact Complex.ofReal_ne_zero.mpr (box_pos H b hn ht).ne'
  unfold meanOn
  simp only [one_mul]
  change (graphPart (G := H) (transverse n) b T /
    graphPart (G := H) (transverse n) b T).re = 1
  rw [div_self ne,Complex.one_re]

def z (H : Gauge) (b : ℝ) (n t : ℕ) :=
  (graphPart (G := H) (transverse n) b t).re

theorem seed_iff (hm : Tendsto m F atTop) :
    RawSeed F H β m ↔ ∃ᶠ r in F, 0 ≤ β r ∧
      50 * z H (β r) (m r) (m r)^2 ≤ 53 * z H (β r) (m r) (2*m r) := by
  have eq (r) (h : 0 < m r) :
      z H (β r) (m r) (m r) = box H (β r) (m r) (m r) ∧
      z H (β r) (m r) (2*m r) = box H (β r) (m r) (2*m r) := by
    simp only [z,box_complex H (β r) (m r) (m r) h,
      box_complex H (β r) (m r) (2*m r) (by omega),Complex.ofReal_re,and_self]
  have big := hm.eventually (eventually_gt_atTop 0)
  constructor
  · intro a
    refine (a.and_eventually big).mono ?_
    rintro r ⟨w,h⟩
    rw [(eq r h).1,(eq r h).2]
    exact w
  · intro a
    refine (a.and_eventually big).mono ?_
    rintro r ⟨w,h⟩
    rw [(eq r h).1,(eq r h).2] at w
    exact w

variable [TopologicalSpace I] [MeasurableSpace I] [BorelSpace I]

theorem from_integrals_bracket (hL : 0 < L)
    (scale : SeparatedScales F (fun r => L*M r) n)
    (hb : ∀ᶠ r in F, 0 ≤ β r) (seed : RawSeed F H β (fun r => L*M r))
    (μ : Measure I) [IsFiniteMeasure μ] [μ.IsOpenPosMeasure]
    (σ : I → Measure ℝ≥0) [∀ i, IsFiniteMeasure (σ i)]
    (cont : ∀ j, Continuous (fun i => diff (σ i) (2*L) j))
    (hi : ∀ j, Integrable (fun i => diff (σ i) (2*L) j) μ)
    (f : (r : Γ) → Test H (n r)) (bp : 0 ≤ B)
    (moment : ∀ᶠ r in F, meanSquare (β r) (f r) ≤ B)
    (late : ∃ᶠ j in atTop, ∀ e : ℝ, 0 < e → ∀ᶠ r in F,
      (∫ i, diff (σ i) (2*L) j ∂μ) ≤ increment (β r) (f r) (L*M r) j + e)
    (x : ℝ≥0) (hx : (99/100:ℝ)^2 < Real.exp (-(2*L:ℝ) * x)) :
    ∀ i, σ i (Ioc 0 x) = 0 := by
  apply fixed_band hL scale hb seed μ σ cont hi f bp _ x hx
  constructor
  · filter_upwards [scales_fit scale 0,moment] with r g bound
    have hn : 0 < n r := by have := g.1; omega
    rw [second_integral _ _ hn]
    rwa [meanSquare,dite_eq_left hn] at bound
  · refine late.mono ?_
    intro j w e hp
    filter_upwards [scales_fit scale j,hb,w e hp] with r g h a
    have u := g.2.later
    have v := g.2.fit
    rw [increment,increment_eq h _ (by omega),increment_eq h _ v] at a
    exact a

#print axioms YMR147.closed_eval
#print axioms meanOn_one
#print axioms seed_iff
#print axioms from_integrals_bracket
end YMR148
end
