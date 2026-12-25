import RareExplore
/-!
# YM-GLUE8L: the one-box criterion with rare bad boundary values, the proof

* `cov_bound`: from the exploration that starts at `A` to the covariance of a function of the cells in `A` and a function of the cells in `A'`.
* `const_exists`: the constants exist if `a δ < 1`.
* `decays_of_const`: the criterion for all constants that satisfy the conditions `Const`, with explicit `z` and `ρ`.
* **`rare_criterion : RareCriterion`**.
-/
set_option autoImplicit false
set_option linter.unusedSectionVars false
noncomputable section
open MeasureTheory Finset Function
open scoped ENNReal

namespace Rare

variable {V : Type} [Fintype V] [DecidableEq V] {D : Cells V} {X : V → Type} [∀ v, MeasurableSpace (X v)]

/-- From a bound for the conditional means to the covariance, for functions with values in `[0, 1]`. -/
theorem Field.cov_of_cond (F : Field D X) {A : Finset V} {f g Φ : (∀ v, X v) → ℝ≥0∞} (hf : Measurable f) (hg : Measurable g)
    (hf1 : ∀ x, f x ≤ 1) (hfA : ∀ x y, (∀ v ∈ A, x v = y v) → f x = f y) (hΦ : Measurable Φ) {W τ : ℝ≥0∞}
    (hτ : ∫⁻ x, Φ x ∂F.law ≤ τ) (H : ∀ x x', F.cond Aᶜ g x ≤ F.cond Aᶜ g x' + W + Φ x + Φ x') :
    ∫⁻ x, f x * g x ∂F.law ≤ (∫⁻ x, f x ∂F.law) * (∫⁻ x, g x ∂F.law) + (W + 2 * τ) ∧
      (∫⁻ x, f x ∂F.law) * (∫⁻ x, g x ∂F.law) ≤ ∫⁻ x, f x * g x ∂F.law + (W + 2 * τ) := by
  obtain ⟨G, hG⟩ : ∃ G, G = F.cond Aᶜ g := ⟨_, rfl⟩
  have mG : Measurable G := by rw [hG]; exact F.cond_meas hg
  have fA : Free Aᶜ f := fun x y h => hfA x y fun v hv => h v fun hh => (mem_compl.1 hh) hv
  have eG : ∫⁻ x, G x ∂F.law = ∫⁻ x, g x ∂F.law := by rw [hG]; exact F.law_cond _ hg
  have eF : ∫⁻ x, f x * g x ∂F.law = ∫⁻ x, f x * G x ∂F.law := by
    have mfg : Measurable fun x => f x * g x := hf.mul hg
    rw [← F.law_cond Aᶜ mfg]
    refine lintegral_congr fun x => ?_
    rw [hG]
    exact F.cond_mul fA hg x
  rw [← hG] at H
  obtain ⟨g0, hg0⟩ : ∃ g0, g0 = ∫⁻ x, g x ∂F.law := ⟨_, rfl⟩
  have up : ∀ x, G x ≤ g0 + W + Φ x + τ := fun x => by
    calc G x = ∫⁻ _, G x ∂F.law := by rw [lintegral_const, measure_univ, mul_one]
      _ ≤ ∫⁻ x', ((G x' + (W + Φ x)) + Φ x') ∂F.law := lintegral_mono fun x' => (H x x').trans_eq (by ring)
      _ = g0 + (W + Φ x) + ∫⁻ x', Φ x' ∂F.law := by
          rw [lintegral_add_right _ hΦ, lintegral_add_right _ measurable_const, eG, lintegral_const, measure_univ, mul_one, hg0]
      _ ≤ g0 + (W + Φ x) + τ := add_le_add le_rfl hτ
      _ = _ := by ring
  have low : ∀ x, g0 ≤ G x + W + Φ x + τ := fun x => by
    calc g0 = ∫⁻ x', G x' ∂F.law := by rw [eG, hg0]
      _ ≤ ∫⁻ x', ((G x + W + Φ x) + Φ x') ∂F.law := lintegral_mono fun x' => (H x' x).trans_eq (by ring)
      _ = (G x + W + Φ x) + ∫⁻ x', Φ x' ∂F.law := by rw [lintegral_add_right _ hΦ, lintegral_const, measure_univ, mul_one]
      _ ≤ _ := add_le_add le_rfl hτ
  rw [eF, ← hg0]
  have hW : ∀ u : (∀ v, X v) → ℝ≥0∞, Measurable u →
      ∫⁻ x, (u x + (W + τ) + Φ x) ∂F.law ≤ ∫⁻ x, u x ∂F.law + (W + 2 * τ) := fun u hu => by
    rw [lintegral_add_right _ hΦ, lintegral_add_right _ measurable_const, lintegral_const, measure_univ, mul_one]
    calc ∫⁻ x, u x ∂F.law + (W + τ) + ∫⁻ x, Φ x ∂F.law ≤ ∫⁻ x, u x ∂F.law + (W + τ) + τ := add_le_add le_rfl hτ
      _ = _ := by ring
  constructor
  · calc ∫⁻ x, f x * G x ∂F.law ≤ ∫⁻ x, (f x * g0 + (W + τ) + Φ x) ∂F.law := by
          refine lintegral_mono fun x => ?_
          calc f x * G x ≤ f x * (g0 + W + Φ x + τ) := mul_le_mul' le_rfl (up x)
            _ = f x * g0 + f x * (W + Φ x + τ) := by ring
            _ ≤ f x * g0 + 1 * (W + Φ x + τ) := add_le_add le_rfl (mul_le_mul' (hf1 x) le_rfl)
            _ = _ := by ring
      _ ≤ ∫⁻ x, f x * g0 ∂F.law + (W + 2 * τ) := hW _ (hf.mul_const _)
      _ = _ := by rw [lintegral_mul_const _ hf]
  · calc (∫⁻ x, f x ∂F.law) * g0 = ∫⁻ x, f x * g0 ∂F.law := by rw [lintegral_mul_const _ hf]
      _ ≤ ∫⁻ x, (f x * G x + (W + τ) + Φ x) ∂F.law := by
          refine lintegral_mono fun x => ?_
          calc f x * g0 ≤ f x * (G x + W + Φ x + τ) := mul_le_mul' le_rfl (low x)
            _ = f x * G x + f x * (W + Φ x + τ) := by ring
            _ ≤ f x * G x + 1 * (W + Φ x + τ) := add_le_add le_rfl (mul_le_mul' (hf1 x) le_rfl)
            _ = _ := by ring
      _ ≤ _ := hW _ (hf.mul mG)

/-- The same for real functions with values in `[-1, 1]`. -/
theorem cov_real {Ω : Type} [MeasurableSpace Ω] {P : Measure Ω} [IsProbabilityMeasure P] {f g : Ω → ℝ} (hf : Measurable f) (hg : Measurable g)
    (hf1 : ∀ x, |f x| ≤ 1) (hg1 : ∀ x, |g x| ≤ 1) {E : ℝ} (hE : 0 ≤ E)
    (h1 : ∫⁻ x, ENNReal.ofReal ((f x + 1) / 2) * ENNReal.ofReal ((g x + 1) / 2) ∂P ≤
      (∫⁻ x, ENNReal.ofReal ((f x + 1) / 2) ∂P) * (∫⁻ x, ENNReal.ofReal ((g x + 1) / 2) ∂P) + ENNReal.ofReal E)
    (h2 : (∫⁻ x, ENNReal.ofReal ((f x + 1) / 2) ∂P) * (∫⁻ x, ENNReal.ofReal ((g x + 1) / 2) ∂P) ≤
      ∫⁻ x, ENNReal.ofReal ((f x + 1) / 2) * ENNReal.ofReal ((g x + 1) / 2) ∂P + ENNReal.ofReal E) :
    |∫ x, f x * g x ∂P - (∫ x, f x ∂P) * ∫ x, g x ∂P| ≤ 4 * E := by
  have bd : ∀ {u : Ω → ℝ} {c : ℝ}, Measurable u → (∀ x, |u x| ≤ c) → Integrable u P := fun {u c} hu hc =>
    Integrable.of_bound hu.aestronglyMeasurable c (Filter.Eventually.of_forall fun x => by rw [Real.norm_eq_abs]; exact hc x)
  have i1 : Integrable f P := bd hf hf1
  have i2 : Integrable g P := bd hg hg1
  have i3 : Integrable (fun x => f x * g x) P := bd (hf.mul hg) fun x => by
    rw [abs_mul]
    exact mul_le_one₀ (hf1 x) (abs_nonneg _) (hg1 x)
  have f0 : ∀ x, 0 ≤ (f x + 1) / 2 := fun x => by linarith [(abs_le.1 (hf1 x)).1]
  have g0 : ∀ x, 0 ≤ (g x + 1) / 2 := fun x => by linarith [(abs_le.1 (hg1 x)).1]
  have conv : ∀ {u : Ω → ℝ}, Integrable u P → (∀ x, 0 ≤ u x) → ∫⁻ x, ENNReal.ofReal (u x) ∂P = ENNReal.ofReal (∫ x, u x ∂P) :=
    fun {u} hu h0 => (ofReal_integral_eq_lintegral_ofReal hu (Filter.Eventually.of_forall h0)).symm
  have j1 : Integrable (fun x => (f x + 1) / 2) P := (i1.add (integrable_const 1)).div_const 2
  have j2 : Integrable (fun x => (g x + 1) / 2) P := (i2.add (integrable_const 1)).div_const 2
  have j3 : Integrable (fun x => (f x + 1) / 2 * ((g x + 1) / 2)) P := by
    refine ((((i3.add i1).add i2).add (integrable_const 1)).div_const 4).congr (Filter.Eventually.of_forall fun x => ?_)
    simp only [Pi.add_apply]
    ring
  have e1 : ∫ x, (f x + 1) / 2 ∂P = (∫ x, f x ∂P + 1) / 2 := by
    rw [integral_div, integral_add i1 (integrable_const 1), integral_const, probReal_univ, one_smul]
  have e2 : ∫ x, (g x + 1) / 2 ∂P = (∫ x, g x ∂P + 1) / 2 := by
    rw [integral_div, integral_add i2 (integrable_const 1), integral_const, probReal_univ, one_smul]
  have e3 : ∫ x, (f x + 1) / 2 * ((g x + 1) / 2) ∂P = (∫ x, f x * g x ∂P + ∫ x, f x ∂P + ∫ x, g x ∂P + 1) / 4 := by
    have : ∀ x, (f x + 1) / 2 * ((g x + 1) / 2) = (((f x * g x + f x) + g x) + 1) / 4 := fun x => by ring
    simp only [this]
    have i4 : Integrable (fun x => f x * g x + f x) P := i3.add i1
    have i5 : Integrable (fun x => f x * g x + f x + g x) P := i4.add i2
    rw [integral_div, integral_add i5 (integrable_const 1), integral_add i4 i2, integral_add i3 i1, integral_const, probReal_univ, one_smul]
  have p1 : 0 ≤ ∫ x, (f x + 1) / 2 ∂P := integral_nonneg f0
  have p2 : 0 ≤ ∫ x, (g x + 1) / 2 ∂P := integral_nonneg g0
  have p3 : 0 ≤ ∫ x, (f x + 1) / 2 * ((g x + 1) / 2) ∂P := integral_nonneg fun x => mul_nonneg (f0 x) (g0 x)
  have e4 : ∫⁻ x, ENNReal.ofReal ((f x + 1) / 2) * ENNReal.ofReal ((g x + 1) / 2) ∂P =
      ENNReal.ofReal (∫ x, (f x + 1) / 2 * ((g x + 1) / 2) ∂P) := by
    rw [← conv j3 fun x => mul_nonneg (f0 x) (g0 x)]
    exact lintegral_congr fun x => (ENNReal.ofReal_mul (f0 x)).symm
  rw [e4, conv j1 f0, conv j2 g0, ← ENNReal.ofReal_mul p1, ← ENNReal.ofReal_add (mul_nonneg p1 p2) hE,
    ENNReal.ofReal_le_ofReal_iff (add_nonneg (mul_nonneg p1 p2) hE), e1, e2, e3] at h1
  rw [e4, conv j1 f0, conv j2 g0, ← ENNReal.ofReal_mul p1, ← ENNReal.ofReal_add p3 hE,
    ENNReal.ofReal_le_ofReal_iff (add_nonneg p3 hE), e1, e2, e3] at h2
  rw [abs_le]
  constructor <;> linarith

/-- **The criterion with explicit constants.**  `y`, `w`, `p` are the weights of the count of regions. -/
theorem decays_of_const {F : Field D X} {good : V → Finset V → Set (∀ v, X v)} {δ t l v r y w p : ℝ} {a b b₄ n₀ : ℕ}
    (K : Const a b δ t l v r n₀) (hδ : 0 ≤ δ) (ha : ∀ v, (D.shell v 2).card ≤ a) (hb : ∀ v, (D.ball v 2).card ≤ b)
    (hb₄ : ∀ v, (D.ball v 4).card ≤ b₄) (hy : 0 ≤ y) (hy1 : y ≤ 1) (hw : 1 ≤ w) (hp0 : 0 ≤ p) (hp1 : p ≤ 1) (hwp : 1 + 2 * p ≤ w)
    (hyw : y * w ^ b ≤ p) (hC : Criterion F good (ENNReal.ofReal δ) (ENNReal.ofReal ((y / 4) ^ (n₀ * b₄))))
    {A A' : Finset V} {M : ℕ} {f g : (∀ v, X v) → ℝ} (hf : Measurable f) (hg : Measurable g) (hf1 : ∀ x, |f x| ≤ 1) (hg1 : ∀ x, |g x| ≤ 1)
    (hfA : ∀ x y, (∀ v ∈ A, x v = y v) → f x = f y) (hgA : ∀ x y, (∀ v ∈ A', x v = y v) → g x = g y)
    (far : ∀ u ∈ A, ∀ w ∈ A', 2 * M ≤ D.d u w) :
    |∫ x, f x * g x ∂F.law - (∫ x, f x ∂F.law) * ∫ x, g x ∂F.law| ≤ 4 * (t ^ A.card * r⁻¹ ^ M + 2 * (1 / 2) ^ M) := by
  have r0 : 0 < r := by linarith [K.r1]
  have t0 : 0 < t := by linarith [K.t1]
  have v0 := K.v0
  have mf : Measurable fun x => ENNReal.ofReal ((f x + 1) / 2) := ((hf.add_const 1).div_const 2).ennreal_ofReal
  have mg : Measurable fun x => ENNReal.ofReal ((g x + 1) / 2) := ((hg.add_const 1).div_const 2).ennreal_ofReal
  have le1 : ∀ {s : ℝ}, |s| ≤ 1 → ENNReal.ofReal ((s + 1) / 2) ≤ 1 := fun {s} hs =>
    ENNReal.ofReal_le_one.2 (by linarith [(abs_le.1 hs).2])
  -- the exploration from `A`
  obtain ⟨R, hR, H⟩ := explore K hδ hC ha hb hy hw hp0 hp1 hwp hyw mg (fun x => le1 (hg1 x)) (A := A) (A' := A')
    (fun x x' h => by rw [hgA x x' h]) far (c := r⁻¹ ^ M) (by positivity)
    (by rw [← mul_pow, inv_mul_cancel₀ r0.ne', one_pow]) Aᶜ A disjoint_compl_right
    (fun v hv => ⟨v, by simpa using hv, by rw [D.self]; omega⟩) (fun u hu => ⟨u, hu, by rw [D.self]; omega⟩)
  have hR1 : ∑ J ∈ R, y ^ J.card ≤ 1 := by
    have h1 : 0 ≤ ∑ J ∈ R, y ^ J.card := Finset.sum_nonneg fun J _ => pow_nonneg hy _
    calc ∑ J ∈ R, y ^ J.card ≤ (∑ J ∈ R, y ^ J.card) * w ^ Aᶜᶜ.card := le_mul_of_one_le_right h1 (one_le_pow₀ hw)
      _ ≤ p ^ A.card := hR
      _ ≤ 1 := pow_le_one₀ hp0 hp1
  obtain ⟨W, hW⟩ : ∃ W, W = t ^ A.card * r⁻¹ ^ M := ⟨_, rfl⟩
  have W0 : 0 ≤ W := by rw [hW]; positivity
  have H' : ∀ x x', F.cond Aᶜ (fun x => ENNReal.ofReal ((g x + 1) / 2)) x ≤ F.cond Aᶜ (fun x => ENNReal.ofReal ((g x + 1) / 2)) x'
      + ENNReal.ofReal W + F.cond Aᶜ (tally D good R M n₀) x + F.cond Aᶜ (tally D good R M n₀) x' := fun x x' => by
    refine (H x x' fun v h1 h2 => absurd (mem_compl.2 h2) h1).trans ?_
    gcongr
    rw [hW]
    unfold pot
    have h1 : v ^ (tried D Aᶜ A).card ≤ 1 := pow_le_one₀ v0.le K.v1
    have h2 : ∀ k : ℕ, (1 / 2 : ℝ) ^ k ≤ 1 := fun k => pow_le_one₀ (by norm_num) (by norm_num)
    calc r⁻¹ ^ M * t ^ A.card * v ^ (tried D Aᶜ A).card * (1 / 2) ^ (seen D good Aᶜ A x).card * (1 / 2) ^ (seen D good Aᶜ A x').card
        ≤ r⁻¹ ^ M * t ^ A.card * 1 * 1 * 1 := by gcongr <;> first | exact h1 | exact h2 _
      _ = _ := by ring
  have mT : Measurable (tally D good R M n₀) := hC.tally_meas _ _ _
  have hτ : ∫⁻ x, F.cond Aᶜ (tally D good R M n₀) x ∂F.law ≤ ENNReal.ofReal ((1 / 2) ^ M) := by
    rw [F.law_cond _ mT]
    exact hC.tally_mean hy hy1 hb₄ hR1
  obtain ⟨c1, c2⟩ := F.cov_of_cond mf mg (fun x => le1 (hf1 x)) (fun x x' h => by rw [hfA x x' h]) (F.cond_meas mT) hτ H'
  have e : ENNReal.ofReal W + 2 * ENNReal.ofReal ((1 / 2) ^ M) = ENNReal.ofReal (W + 2 * (1 / 2) ^ M) := by
    rw [ENNReal.ofReal_add W0 (by positivity), ENNReal.ofReal_mul (by norm_num)]
    norm_num
  rw [e] at c1 c2
  rw [← hW]
  exact cov_real hf hg hf1 hg1 (by positivity) c1 c2

/-- **The constants exist**, if `a δ < 1`. -/
theorem const_exists (a b : ℕ) {δ : ℝ} (hδ : 0 ≤ δ) (h : a * δ < 1) :
    ∃ (t l v r : ℝ) (n₀ : ℕ), Const a b δ t l v r n₀ ∧ t ≤ 2 ∧ 1 < r := by
  have a0 : (0 : ℝ) ≤ a := Nat.cast_nonneg a
  have b0 : (0 : ℝ) ≤ b := Nat.cast_nonneg b
  have aδ : 0 ≤ a * δ := mul_nonneg a0 hδ
  obtain ⟨s, hs⟩ : ∃ s, s = 1 - a * δ := ⟨_, rfl⟩
  have s0 : 0 < s := by linarith
  have s1 : s ≤ 1 := by linarith
  obtain ⟨l, hl⟩ : ∃ l, l = s / (4 * (a + 1)) := ⟨_, rfl⟩
  have l0 : 0 < l := by rw [hl]; positivity
  have hl4 : l * (4 * (a + 1)) = s := by rw [hl]; field_simp
  have l1 : l ≤ 1 := by nlinarith
  obtain ⟨u, hu⟩ : ∃ u, u = l / (2 * (b + 1)) := ⟨_, rfl⟩
  have u0 : 0 < u := by rw [hu]; positivity
  have hu2 : u * (2 * (b + 1)) = l := by rw [hu]; field_simp
  have ul : u ≤ l := by nlinarith
  have bu : b * u ≤ l / 2 := by nlinarith
  have l4 : l ≤ s / 4 := by nlinarith
  have al : a * (2 * l) ≤ s / 2 := by nlinarith
  obtain ⟨d, hd⟩ : ∃ d, d = δ + 2 * l := ⟨_, rfl⟩
  have d0 : 0 ≤ d := by rw [hd]; positivity
  obtain ⟨κ, hκ⟩ : ∃ κ, κ = a * d := ⟨_, rfl⟩
  have κ0 : 0 ≤ κ := by rw [hκ]; positivity
  have κ1 : κ ≤ 1 - s / 2 := by rw [hκ, hd, mul_add]; linarith
  have ud : 0 ≤ u * d := by positivity
  -- the growth
  have g1 : 1 < (1 + u) * (1 + u * d)⁻¹ ^ a := by
    have e1 : (1 + u * d) ^ a ≤ Real.exp (κ * u) :=
      calc (1 + u * d) ^ a ≤ Real.exp (u * d) ^ a := pow_le_pow_left₀ (by linarith) (by linarith [Real.add_one_le_exp (u * d)]) a
        _ = Real.exp (κ * u) := by rw [← Real.exp_nat_mul, hκ]; congr 1; ring
    have e2 : 1 - κ * u ≤ Real.exp (-(κ * u)) := Real.one_sub_le_exp_neg _
    have e3 : Real.exp (-(κ * u)) ≤ (1 + u * d)⁻¹ ^ a := by
      rw [Real.exp_neg, inv_pow]
      exact inv_anti₀ (by positivity) e1
    have e4 : κ * u ≤ u := by nlinarith
    calc (1 : ℝ) < (1 + u) * (1 - κ * u) := by nlinarith
      _ ≤ (1 + u) * (1 + u * d)⁻¹ ^ a := mul_le_mul_of_nonneg_left (e2.trans e3) (by linarith)
  obtain ⟨r, hr⟩ : ∃ r, r = Real.sqrt ((1 + u) * (1 + u * d)⁻¹ ^ a) := ⟨_, rfl⟩
  have r1 : 1 < r := by rw [hr, Real.lt_sqrt (by norm_num)]; linarith
  obtain ⟨n₀, hn⟩ := pow_unbounded_of_one_lt (4 : ℝ) r1
  refine ⟨1 + u, l, (1 + u * d)⁻¹, r, n₀, ⟨by linarith, l0.le, l1, by positivity, inv_le_one_of_one_le₀ (by linarith), r1.le, ?_, ?_, ?_, hn.le⟩,
    by linarith, r1⟩
  · calc (1 + u) ^ b * (1 - l / 2) ≤ Real.exp u ^ b * Real.exp (-(l / 2)) :=
          mul_le_mul (pow_le_pow_left₀ (by linarith) (by linarith [Real.add_one_le_exp u]) b) (Real.one_sub_le_exp_neg _) (by linarith) (by positivity)
      _ = Real.exp (b * u - l / 2) := by rw [← Real.exp_nat_mul, ← Real.exp_add]; congr 1
      _ ≤ 1 := Real.exp_le_one_iff.2 (by linarith)
  · rw [add_sub_cancel_left, ← hd]
    exact (inv_mul_cancel₀ (by positivity)).le
  · rw [hr, Real.sq_sqrt (by positivity)]

/-- **The one-box criterion with rare bad boundary values.** -/
theorem rare_criterion : RareCriterion := by
  intro a b δ hδ haδ
  obtain ⟨t, l, v, r, n₀, K, t2, r1⟩ := const_exists a b hδ haδ
  have r0 : 0 < r := by linarith
  have t0 : 0 < t := by linarith [K.t1]
  refine ⟨((1 / 2) ^ (b + 1) / 4) ^ (n₀ * b), max r⁻¹ (1 / 2), by positivity, lt_max_of_lt_right (by norm_num),
    max_lt (inv_lt_one_of_one_lt₀ r1) (by norm_num), ?_⟩
  intro V _ _ D X _ F good ha hb hC A A' M f g hf hg hf1 hg1 hfA hgA far
  have hb2 : ∀ v, (D.ball v 2).card ≤ b := fun v =>
    (card_le_card fun u hu => mem_ball.2 ((mem_ball.1 hu).trans (by norm_num))).trans (hb v)
  have h1 := decays_of_const (y := (1 / 2) ^ (b + 1)) (w := 2) (p := 1 / 2) K hδ ha hb2 hb (by positivity) (pow_le_one₀ (by norm_num) (by norm_num))
    (by norm_num) (by norm_num) (by norm_num) (by norm_num)
    (by rw [pow_succ, mul_right_comm, ← mul_pow]; norm_num) hC hf hg hf1 hg1 hfA hgA far
  refine h1.trans ?_
  obtain ⟨ρ, hρ⟩ : ∃ ρ, ρ = max r⁻¹ (1 / 2 : ℝ) := ⟨_, rfl⟩
  rw [← hρ]
  have ρ0 : 0 ≤ ρ := by rw [hρ]; exact le_max_of_le_right (by norm_num)
  have h2 : r⁻¹ ^ M ≤ ρ ^ M := pow_le_pow_left₀ (by positivity) (by rw [hρ]; exact le_max_left _ _) M
  have h3 : (1 / 2 : ℝ) ^ M ≤ ρ ^ M := pow_le_pow_left₀ (by norm_num) (by rw [hρ]; exact le_max_right _ _) M
  have h4 : t ^ A.card ≤ 2 ^ A.card := pow_le_pow_left₀ t0.le t2 _
  have h5 : (1 : ℝ) ≤ 2 ^ A.card := one_le_pow₀ (by norm_num)
  have h6 : t ^ A.card * r⁻¹ ^ M ≤ 2 ^ A.card * ρ ^ M := mul_le_mul h4 h2 (by positivity) (by positivity)
  have h7 : (1 / 2 : ℝ) ^ M ≤ 2 ^ A.card * ρ ^ M := h3.trans (le_mul_of_one_le_left (by positivity) h5)
  calc 4 * (t ^ A.card * r⁻¹ ^ M + 2 * (1 / 2) ^ M) ≤ 4 * (2 ^ A.card * ρ ^ M + 2 * (2 ^ A.card * ρ ^ M)) := by linarith
    _ = 12 * 2 ^ A.card * ρ ^ M := by ring

end Rare
#print axioms Rare.rare_criterion
