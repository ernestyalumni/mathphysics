import GrowthBand

/-! Use the normalized tight pair on the short torus. Only the seed
regulators need to obey the resulting unmarked ratio bound. -/
set_option autoImplicit false
set_option maxHeartbeats 2700000
noncomputable section
namespace YMR142
open Filter Set MeasureTheory Measure YM YM.GraphWilson YM.TimeKernel YMR134S YMR139
open scoped NNReal Topology Classical

variable {H : Gauge} {n m j : ℕ} {b B : ℝ}

def box (H : Gauge) (b : ℝ) (n t : ℕ) := YMR134.wilson H b t (2*n) (2*n) (2*n)

def normalized (b : ℝ) (A : Pulse H n) (d : ℕ) : ℝ :=
  (closed (linksLaw (transverse n) H)
    ((twoOrder b 0 (n-(d+d)) A A).map SlicePulse.kernel) /
    graphPart (G := H) (transverse n) b n).re

theorem box_complex (H : Gauge) (b : ℝ) (n t : ℕ) (ht : 0 < t) :
    graphPart (G := H) (transverse n) b t = (box H b n t : ℂ) := by
  rw [box, YMR134.wilson_time H b _ _ _ _ ht]
  simp only [transverse, graphPart, integral_complex_ofReal, Complex.ofReal_re]

theorem box_pos (H : Gauge) (b : ℝ) {n t : ℕ} (hn : 0 < n) (ht : 0 < t) :
    0 < box H b n t :=
  YMR134.wilson_positive H b _ _ _ _ ht (by omega) (by omega) (by omega)

theorem budget_factor (hn : 0 < n) (b : ℝ) (A : Pulse H n) (d : ℕ) :
    shortCost b A d = normalized b A d * (box H b n n ^ 2 / box H b n (2*n)) := by
  have x := box_pos H b hn hn
  have y := box_pos H b hn (show 0 < 2*n by omega)
  rw [shortCost, normalized, closedRatio, box_complex H b n n hn,
    box_complex H b n (2*n) (by omega)]
  rw [Complex.mul_re, Complex.ofReal_re, Complex.ofReal_im, mul_zero, sub_zero,
    Complex.div_ofReal_re, Complex.div_ofReal_re]
  field_simp

theorem normalized_cost (hb : 0 ≤ b) (hm : 512 ≤ m) (hn : m ≤ n)
    (cap : YMR134.kappa H b m ≤ 99/1699) (A : Pulse H n) (d : ℕ)
    (bp : 0 ≤ B) (w : normalized b A d ≤ B) : shortCost b A d ≤ 16/15 * B := by
  have p := YMR134.wilson_ratio_wide H hb hm hn (by norm_num) (by norm_num) cap
  rw [show (1699/100:ℝ)*(99/1699) = 99/100 by norm_num] at p
  have u : (99/100:ℝ) ^ ((n:ℝ)/m) ≤ 1 :=
    Real.rpow_le_one (by norm_num) (by norm_num) (by positivity)
  have top : box H b n n ^ 2 / box H b n (2*n) ≤ 16/15 := by
    unfold box
    linarith only [p,u]
  have bot : 0 ≤ box H b n n ^ 2 / box H b n (2*n) :=
    div_nonneg (sq_nonneg _) (box_pos H b (by omega) (by omega)).le
  rw [budget_factor (by omega), mul_comm (16/15:ℝ)]
  exact mul_le_mul w top bot bp

variable {Γ I : Type*} {F : Filter Γ} {β : Γ → ℝ} {n' M : Γ → ℕ} {L : ℕ}
    {X : ℕ → ℝ}

def Ordinary (F : Filter Γ) (H : Gauge) (β : Γ → ℝ) (N M : Γ → ℕ)
    (L : ℕ) (X : ℕ → ℝ) (B : ℝ) : Prop :=
  ∃ᶠ k in atTop, ∀ e : ℝ, 0 < e → ∀ᶠ r in F, ∃ (d : ℕ) (A : Pulse H (N r)),
    let m := L*M r
    let t := 2*(k*m)
    let u := 2*((k+1)*m)
    Room m (N r) k d t u ∧
    X k ≤ longPair (β r) A d t - longPair (β r) A d u + e ∧
    normalized (β r) A d ≤ B

theorem ordinary_upper (hM : Tendsto (fun r => L*M r) F atTop)
    (side : ∀ᶠ r in F, L*M r ≤ n' r) (seed : RawSeed F H β (fun r => L*M r))
    (bp : 0 ≤ B) (data : Ordinary F H β n' M L X B) : Upper X := by
  intro p hp
  have rp := (show (0:ℝ) < rate by unfold rate; norm_num).trans hp
  refine ⟨16/15 * B + 1,data.mono ?_⟩
  intro k ok
  obtain ⟨r,⟨hb,cap⟩,hm,hn,d,A,hpair⟩ := ((seed_of_raw hM seed).and_eventually
    ((hM.eventually (eventually_ge_atTop 512)).and
      (side.and (ok (p^k) (pow_pos rp k))))).exists
  dsimp only at hpair
  have w : Witness H (β r) (L*M r) (n' r) k (X k) (16/15 * B) (p^k) :=
    ⟨d,A,hpair.1,hpair.2.1,normalized_cost hb hm hn cap A d bp hpair.2.2⟩
  have win := one_box hb hm hn cap w
  have hh := mul_le_mul_of_nonneg_right (pow_le_pow_left₀
    (show 0 ≤ rate from sq_nonneg _) hp.le k) (show 0 ≤ 16/15 * B by positivity)
  linarith only [win,hh]

variable [TopologicalSpace I] [MeasurableSpace I] [BorelSpace I]

/-- A common short-period second moment on arbitrarily late pairs.
Only the word being tested has to use this B. -/
theorem ordinary_band (hL : 0 < L) (hM : Tendsto (fun r => L*M r) F atTop)
    (side : ∀ᶠ r in F, L*M r ≤ n' r) (seed : RawSeed F H β (fun r => L*M r))
    (μ : Measure I) [IsFiniteMeasure μ] [μ.IsOpenPosMeasure]
    (σ : I → Measure ℝ≥0) [∀ i, IsFiniteMeasure (σ i)]
    (cont : ∀ j, Continuous (fun i => diff (σ i) (2*L) j))
    (hi : ∀ j, Integrable (fun i => diff (σ i) (2*L) j) μ)
    (bp : 0 ≤ B)
    (data : Ordinary F H β n' M L (fun j => ∫ i, diff (σ i) (2*L) j ∂μ) B)
    (x : ℝ≥0) (hx : (99/100:ℝ)^2 < Real.exp (-(2*L:ℝ) * x)) :
    ∀ i, σ i (Ioc 0 x) = 0 := by
  have ht : (0:ℝ) < 2*L := by positivity
  let D := fun (j : ℕ) i => diff (σ i) (2*L) j
  have pos : ∀ j i, 0 ≤ D j i := fun j _ => integral_nonneg (weight_nn ht j)
  have lc : ∀ j i, D (j+1) i ^ 2 ≤ D j i * D (j+2) i :=
    fun j i => diff_convex (σ i) ht j
  have up := ordinary_upper hM side seed bp data
  have step := every_ratio μ D cont hi pos lc rate _ (sq_nonneg _)
    (upper_decay (fun j => integral_nonneg (pos j)) (convex_mean μ D hi pos lc) up)
  exact fun i => exclude_interval (σ i) ht (sq_nonneg _) (fun j => step j i) x hx

#print axioms ordinary_upper
#print axioms ordinary_band
#print axioms box_complex
#print axioms box_pos
#print axioms budget_factor
#print axioms normalized_cost
end YMR142
end
