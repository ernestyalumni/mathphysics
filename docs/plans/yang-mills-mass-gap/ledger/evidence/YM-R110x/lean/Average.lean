import Orbit
/-!
# YM-R110x, for Section 6: the average over the gauge group

`ht r β E`: the Gaussian weight `exp (-β |D* y|²)` for a field `E` near 1 with the coordinates `y`, and 0 for the other
fields.  `avg r β V`: the sum over the flat fields `V₀` and the mean over the gauge transformations `τ` of the weight of
`V^τ V₀⁻¹`.

* `avg_unfold`: for a gauge invariant function `Ψ`, `∫ Ψ avg = ∑_s ∫ Ψ(E V₀) ht E dE`;
* `chart_le`, `chart_ge`: integrals over the fields near 1 in coordinates (from `chart_integral`);
* `signs_sum`: the constant central transformations give the factor `2 ^ (number of boxes)`.
-/
set_option autoImplicit false
set_option maxHeartbeats 400000
noncomputable section
namespace YMR110x
open MeasureTheory Set
open scoped BigOperators

/-- The Haar measure of SU(2) in the coordinates `gn` near 1 has the density `c0 / (1 + |y|²)²`. -/
def HaarChart (c0 : ℝ) : Prop := 0 < c0 ∧ ∀ (ι : Type) [Fintype ι] (F : (ι → SU2) → ℝ) (r : ℝ), Measurable F →
  ∫ V in small ι r, F V ∂(Measure.pi fun _ : ι => haar) = ∫ y in {y : ι × Fin 3 → ℝ | ∀ j, |y j| ≤ r},
    (∏ i, c0 / (1 + sq2 fun a => y (i, a)) ^ 2) * F fun i => nn fun a => y (i, a)

theorem haarChart : ∃ c0 : ℝ, HaarChart c0 := by
  obtain ⟨c0, h0, h⟩ := chart_integral
  exact ⟨c0, h0, fun ι _ F r hF => h ι F hF r⟩

/-- The cube of side `2 r`. -/
def cube (κ : Type) (r : ℝ) : Set (κ → ℝ) := {y | ∀ j, |y j| ≤ r}

theorem cube_meas {κ : Type} [Fintype κ] (r : ℝ) : MeasurableSet (cube κ r) := by
  have : cube κ r = ⋂ i, {x | |x i| ≤ r} := by ext; simp [cube]
  rw [this]
  exact MeasurableSet.iInter fun i => (isClosed_le (continuous_abs.comp (continuous_apply i)) continuous_const).measurableSet

theorem small_meas {ι : Type} [Fintype ι] (r : ℝ) : MeasurableSet (small ι r) := by
  have : small ι r = ⋂ i, ({V | 0 < a0 (V i)} ∩ ⋂ a, {V | |gn (V i) a| ≤ r}) := by ext; simp [small]
  rw [this]
  refine MeasurableSet.iInter fun i => MeasurableSet.inter ?_ (MeasurableSet.iInter fun a => ?_)
  · exact (isOpen_lt continuous_const (continuous_a0.comp (continuous_apply i))).measurableSet
  · have h : Measurable fun V : ι → SU2 => |gn (V i) a| :=
      ((measurable_pi_apply a).comp (gn_meas.comp (measurable_pi_apply i))).norm
    exact measurableSet_le h measurable_const

/-- The field with the coordinates `y`. -/
def ex' {ι : Type} (y : ι × Fin 3 → ℝ) : ι → SU2 := fun i => nn fun a => y (i, a)

theorem ex'_meas {ι : Type} [Fintype ι] : Measurable (ex' (ι := ι)) := by
  refine measurable_pi_lambda _ fun i => nn_cont.measurable.comp (measurable_pi_lambda _ fun a => measurable_pi_apply _)
theorem ex'_small {ι : Type} {r : ℝ} {y : ι × Fin 3 → ℝ} (h : y ∈ cube _ r) : ex' y ∈ small ι r := fun i =>
  ⟨re_nn_pos _, fun a => by unfold ex'; rw [gn_nn]; exact h (i, a)⟩
theorem gn_ex' {ι : Type} (y : ι × Fin 3 → ℝ) (i : ι) (a : Fin 3) : gn (ex' y i) a = y (i, a) := by unfold ex'; rw [gn_nn]

section ChartBounds
variable {c0 : ℝ} (hch : HaarChart c0) {ι : Type} [Fintype ι] {F : (ι → SU2) → ℝ} {G : (ι × Fin 3 → ℝ) → ℝ} {r M : ℝ}
include hch

theorem chart_le (hF : Measurable F) (hF0 : ∀ V, 0 ≤ F V) (hG : Integrable G) (hG0 : ∀ y, 0 ≤ G y)
    (hFG : ∀ y ∈ cube _ r, F (ex' y) ≤ G y) :
    ∫ V in small ι r, F V ∂(Measure.pi fun _ : ι => haar) ≤ c0 ^ Fintype.card ι * ∫ y, G y := by
  have hc := hch.1
  rw [hch.2 ι F r hF, ← integral_const_mul]
  have hw : ∀ y : ι × Fin 3 → ℝ, 0 ≤ ∏ i, c0 / (1 + sq2 fun a => y (i, a)) ^ 2 ∧
      ∏ i, c0 / (1 + sq2 fun a => y (i, a)) ^ 2 ≤ c0 ^ Fintype.card ι := fun y => by
    refine ⟨Finset.prod_nonneg fun i _ => by positivity, ?_⟩
    have : ∏ _i : ι, c0 = c0 ^ Fintype.card ι := by rw [Finset.prod_const, Finset.card_univ]
    rw [← this]
    refine Finset.prod_le_prod (fun i _ => by positivity) fun i _ => div_le_self hc.le ?_
    have := sq2_nonneg fun a => y (i, a)
    exact one_le_pow₀ (by linarith)
  have hwm : Measurable fun y : ι × Fin 3 → ℝ => ∏ i, c0 / (1 + sq2 fun a => y (i, a)) ^ 2 := by
    refine Finset.measurable_prod _ fun i _ => ?_
    have : Continuous fun y : ι × Fin 3 → ℝ => 1 + sq2 fun a => y (i, a) := by
      refine continuous_const.add (sq2_cont.comp ?_); fun_prop
    exact measurable_const.div (this.measurable.pow_const 2)
  have hi : IntegrableOn (fun y => (∏ i, c0 / (1 + sq2 fun a => y (i, a)) ^ 2) * F (ex' y)) (cube (ι × Fin 3) r) := by
    refine Integrable.mono' ((hG.const_mul (c0 ^ Fintype.card ι)).integrableOn (s := cube (ι × Fin 3) r))
      (hwm.mul (hF.comp ex'_meas)).aestronglyMeasurable ?_
    refine (ae_restrict_iff' (cube_meas r)).2 (Filter.Eventually.of_forall fun y hy => ?_)
    rw [Real.norm_eq_abs, abs_of_nonneg (mul_nonneg (hw y).1 (hF0 _))]
    exact mul_le_mul (hw y).2 (hFG y hy) (hF0 _) (by positivity)
  calc ∫ y in cube (ι × Fin 3) r, (∏ i, c0 / (1 + sq2 fun a => y (i, a)) ^ 2) * F (ex' y)
      ≤ ∫ y in cube (ι × Fin 3) r, c0 ^ Fintype.card ι * G y :=
        setIntegral_mono_on hi (hG.const_mul _).integrableOn (cube_meas r) fun y hy =>
          mul_le_mul (hw y).2 (hFG y hy) (hF0 _) (by positivity)
    _ ≤ _ := setIntegral_le_integral (hG.const_mul _) (Filter.Eventually.of_forall fun y => mul_nonneg (by positivity) (hG0 y))

theorem chart_ge (hF : Measurable F) (hF0 : ∀ V, 0 ≤ F V) (hFM : ∀ V, F V ≤ M) (hG : Integrable G) (hG0 : ∀ y, 0 ≤ G y)
    (hGF : ∀ y ∈ cube _ r, G y ≤ F (ex' y)) :
    (c0 / (1 + 3 * r ^ 2) ^ 2) ^ Fintype.card ι * ∫ y in cube (ι × Fin 3) r, G y ≤
      ∫ V in small ι r, F V ∂(Measure.pi fun _ : ι => haar) := by
  have hc := hch.1
  rw [hch.2 ι F r hF, ← integral_const_mul]
  have hM : 0 ≤ M := (hF0 (fun _ => 1)).trans (hFM _)
  have hw : ∀ y : ι × Fin 3 → ℝ, 0 ≤ ∏ i, c0 / (1 + sq2 fun a => y (i, a)) ^ 2 ∧
      ∏ i, c0 / (1 + sq2 fun a => y (i, a)) ^ 2 ≤ c0 ^ Fintype.card ι := fun y => by
    refine ⟨Finset.prod_nonneg fun i _ => by positivity, ?_⟩
    have : ∏ _i : ι, c0 = c0 ^ Fintype.card ι := by rw [Finset.prod_const, Finset.card_univ]
    rw [← this]
    refine Finset.prod_le_prod (fun i _ => by positivity) fun i _ => div_le_self hc.le ?_
    have := sq2_nonneg fun a => y (i, a)
    exact one_le_pow₀ (by linarith)
  have hw2 : ∀ y ∈ cube (ι × Fin 3) r, (c0 / (1 + 3 * r ^ 2) ^ 2) ^ Fintype.card ι ≤ ∏ i, c0 / (1 + sq2 fun a => y (i, a)) ^ 2 := by
    intro y hy
    have : ∏ _i : ι, c0 / (1 + 3 * r ^ 2) ^ 2 = (c0 / (1 + 3 * r ^ 2) ^ 2) ^ Fintype.card ι := by rw [Finset.prod_const, Finset.card_univ]
    rw [← this]
    refine Finset.prod_le_prod (fun i _ => by positivity) fun i _ => ?_
    have h1 := sq2_nonneg fun a => y (i, a)
    have h2 := sq2_le (v := fun a => y (i, a)) fun a => hy (i, a)
    simp only [Fintype.card_fin, Nat.cast_ofNat] at h2
    refine div_le_div_of_nonneg_left hc.le (by positivity) ?_
    exact pow_le_pow_left₀ (by positivity) (by linarith) 2
  have hwm : Measurable fun y : ι × Fin 3 → ℝ => ∏ i, c0 / (1 + sq2 fun a => y (i, a)) ^ 2 := by
    refine Finset.measurable_prod _ fun i _ => ?_
    have : Continuous fun y : ι × Fin 3 → ℝ => 1 + sq2 fun a => y (i, a) := by
      refine continuous_const.add (sq2_cont.comp ?_); fun_prop
    exact measurable_const.div (this.measurable.pow_const 2)
  have hfin : volume (cube (ι × Fin 3) r) < ⊤ := by
    have h : cube (ι × Fin 3) r ⊆ Metric.closedBall 0 |r| := fun y hy => by
      rw [mem_closedBall_zero_iff, pi_norm_le_iff_of_nonneg (abs_nonneg r)]
      exact fun j => by rw [Real.norm_eq_abs]; exact (hy j).trans (le_abs_self r)
    exact (measure_mono h).trans_lt measure_closedBall_lt_top
  have hi : IntegrableOn (fun y => (∏ i, c0 / (1 + sq2 fun a => y (i, a)) ^ 2) * F (ex' y)) (cube (ι × Fin 3) r) := by
    refine Measure.integrableOn_of_bounded (M := c0 ^ Fintype.card ι * M) hfin.ne (hwm.mul (hF.comp ex'_meas)).aestronglyMeasurable
      (Filter.Eventually.of_forall fun y => ?_)
    rw [Real.norm_eq_abs, abs_of_nonneg (mul_nonneg (hw y).1 (hF0 _))]
    exact mul_le_mul (hw y).2 (hFM _) (hF0 _) (by positivity)
  exact setIntegral_mono_on (hG.const_mul _).integrableOn hi (cube_meas r) fun y hy =>
    mul_le_mul (hw2 y hy) (hGF y hy) (hG0 y) (hw y).1
end ChartBounds

/-! ### Haar measure on fields -/
instance : haar.IsMulRightInvariant := by
  refine ⟨fun g => ?_⟩
  haveI hp : IsProbabilityMeasure (haar.map (· * g)) := Measure.isProbabilityMeasure_map (measurable_mul_const g).aemeasurable
  haveI hinv : (haar.map (· * g)).IsMulLeftInvariant := by
    refine ⟨fun h => ?_⟩
    rw [Measure.map_map (measurable_const_mul h) (measurable_mul_const g)]
    have e1 : (h * ·) ∘ (· * g) = (· * g) ∘ fun x : SU2 => h * x := by funext x; simp [mul_assoc]
    rw [e1, ← Measure.map_map (measurable_mul_const g) (measurable_const_mul h), map_mul_left_eq_self]
  have a1 := Measure.haarMeasure_unique (haar.map (· * g)) ⊤
  rw [show ((⊤ : TopologicalSpace.PositiveCompacts SU2) : Set SU2) = univ from rfl, measure_univ, one_smul] at a1
  rw [a1]; rfl

/-- The Haar measure on the fields over a finite set. -/
abbrev hm (ι : Type) [Fintype ι] : Measure (ι → SU2) := Measure.pi fun _ : ι => haar

instance {ι : Type} [Fintype ι] : (hm ι).IsMulRightInvariant := by
  refine ⟨fun g => ?_⟩
  exact (measurePreserving_pi (fun _ : ι => haar) (fun _ : ι => haar) fun i => measurePreserving_mul_right haar (g i)).map_eq

section Avg
variable {P : Type} {L : Fin 4 → ℕ} [Fintype P] [∀ i, NeZero (L i)]

theorem gV_int (F : Fd P L → ℝ) (τ : Vx P L → SU2) : ∫ V, F (gV τ V) ∂hm (Lk P L) = ∫ V, F V ∂hm (Lk P L) := by
  let A : Fd P L := fun i => τ i.1
  let B : Fd P L := fun i => (τ (i.1.1, i.1.2 + e i.2))⁻¹
  have h1 := integral_mul_left_eq_self (μ := hm (Lk P L)) (fun V : Fd P L => F (V * B)) A
  have h2 := integral_mul_right_eq_self (μ := hm (Lk P L)) F B
  exact h1.trans h2

omit [Fintype P] [∀ i, NeZero (L i)] in
theorem gV_cont : Continuous fun p : (Vx P L → SU2) × Fd P L => gV p.1 p.2 := by
  refine continuous_pi fun i => ?_
  exact ((((continuous_apply i.1).comp continuous_fst).mul ((continuous_apply i).comp continuous_snd))).mul
    ((continuous_apply _).comp continuous_fst).inv

/-- The field relative to a flat field. -/
def dE (s : P → Fin 2 → Bool) (V : Fd P L) : Fd P L := V * (flatF s)⁻¹

omit [Fintype P] [∀ i, NeZero (L i)] in
theorem mulF_dE (s : P → Fin 2 → Bool) (V : Fd P L) : mulF (dE s V) (flatF s) = V := by
  funext i
  change V i * (flatF s i)⁻¹ * flatF s i = V i
  rw [inv_mul_cancel_right]
omit [Fintype P] [∀ i, NeZero (L i)] in
theorem dE_mulF (s : P → Fin 2 → Bool) (E : Fd P L) : dE s (mulF E (flatF s)) = E := by
  funext i
  change E i * flatF s i * (flatF s i)⁻¹ = E i
  rw [mul_inv_cancel_right]
omit [Fintype P] [∀ i, NeZero (L i)] in
theorem dE_gE (s : P → Fin 2 → Bool) (τ : Vx P L → SU2) (E : Fd P L) : dE s (gV τ (mulF E (flatF s))) = gE s τ E := by
  rw [gV_mulF, dE_mulF]
omit [Fintype P] [∀ i, NeZero (L i)] in
theorem dE_cont (s : P → Fin 2 → Bool) : Continuous (dE (L := L) s) := continuous_mul_const _

/-- The weight. -/
def ht (r β : ℝ) (E : Fd P L) : ℝ := (small (Lk P L) r).indicator (fun E => Real.exp (-β * sq2 (dst (co E)))) E

omit [Fintype P] [∀ i, NeZero (L i)] in
theorem co_meas : Measurable (co (P := P) (L := L)) :=
  measurable_pi_lambda _ fun i => (measurable_pi_apply i.2).comp (gn_meas.comp (measurable_pi_apply i.1))
theorem ht_meas (r β : ℝ) : Measurable (ht (P := P) (L := L) r β) := by
  refine Measurable.indicator ?_ (small_meas r)
  have h : Continuous fun y : Gf P L ℝ => Real.exp (-β * sq2 (dst y)) :=
    Real.continuous_exp.comp (continuous_const.mul (sq2_cont.comp (T_cont dst)))
  exact h.measurable.comp co_meas
theorem ht_nonneg (r β : ℝ) (E : Fd P L) : 0 ≤ ht r β E := indicator_nonneg (fun _ _ => (Real.exp_pos _).le) _
theorem ht_le (r : ℝ) {β : ℝ} (hβ : 0 ≤ β) (E : Fd P L) : ht r β E ≤ 1 := by
  unfold ht
  refine indicator_le' (fun E _ => ?_) (fun _ _ => zero_le_one) E
  exact Real.exp_le_one_iff.2 (by nlinarith [sq2_nonneg (dst (co E))])
theorem ht_of {r β : ℝ} {E : Fd P L} (h : E ∈ small (Lk P L) r) : ht r β E = Real.exp (-β * sq2 (dst (co E))) := indicator_of_mem h _
theorem ht_not {r β : ℝ} {E : Fd P L} (h : E ∉ small (Lk P L) r) : ht r β E = 0 := indicator_of_notMem h _

variable [DecidableEq P]

/-- The sum over the flat fields and the mean over the gauge transformations. -/
def avg (r β : ℝ) (V : Fd P L) : ℝ := ∑ s : P → Fin 2 → Bool, ∫ τ, ht r β (dE s (gV τ V)) ∂hm (Vx P L)

omit [DecidableEq P] in
theorem ht_gV_meas (r β : ℝ) (s : P → Fin 2 → Bool) :
    Measurable fun p : (Vx P L → SU2) × Fd P L => ht r β (dE s (gV p.1 p.2)) :=
  (ht_meas r β).comp ((dE_cont s).comp gV_cont).measurable

/-- **The average against a gauge invariant function.** -/
theorem avg_unfold (r : ℝ) {β : ℝ} (hβ : 0 ≤ β) {Ψ : Fd P L → ℝ} (hΨ : Measurable Ψ) {M : ℝ} (hM : ∀ V, |Ψ V| ≤ M)
    (hg : ∀ τ V, Ψ (gV τ V) = Ψ V) : ∫ V, Ψ V * avg r β V ∂hm (Lk P L) =
      ∑ s : P → Fin 2 → Bool, ∫ E, Ψ (mulF E (flatF s)) * ht r β E ∂hm (Lk P L) := by
  have hM0 : 0 ≤ M := (abs_nonneg _).trans (hM fun _ => 1)
  have hint : ∀ s : P → Fin 2 → Bool, Integrable (fun p : (Vx P L → SU2) × Fd P L => Ψ p.2 * ht r β (dE s (gV p.1 p.2)))
      ((hm (Vx P L)).prod (hm (Lk P L))) := fun s => by
    refine Integrable.of_bound ((hΨ.comp measurable_snd).mul (ht_gV_meas r β s)).aestronglyMeasurable M
      (Filter.Eventually.of_forall fun p => ?_)
    rw [Real.norm_eq_abs, abs_mul, abs_of_nonneg (ht_nonneg _ _ _)]
    exact (mul_le_mul (hM _) (ht_le r hβ _) (ht_nonneg _ _ _) hM0).trans (mul_one M).le
  unfold avg
  simp only [Finset.mul_sum, ← integral_const_mul]
  rw [integral_finsetSum _ fun s _ => (hint s).integral_prod_right]
  refine Finset.sum_congr rfl fun s _ => ?_
  rw [← integral_integral_swap (hint s)]
  have h1 : ∀ τ : Vx P L → SU2, ∫ V, Ψ V * ht r β (dE s (gV τ V)) ∂hm (Lk P L) = ∫ E, Ψ (mulF E (flatF s)) * ht r β E ∂hm (Lk P L) := by
    intro τ
    have h2 := gV_int (fun V => Ψ V * ht r β (dE s V)) τ
    simp only [hg] at h2
    rw [h2]
    have h3 := integral_mul_right_eq_self (μ := hm (Lk P L)) (fun V => Ψ V * ht r β (dE s V)) (flatF s)
    rw [← h3]
    refine integral_congr_ae (Filter.Eventually.of_forall fun E => ?_)
    change Ψ (mulF E (flatF s)) * ht r β (dE s (mulF E (flatF s))) = _
    rw [dE_mulF]
  simp only [h1]
  rw [integral_const, probReal_univ, one_smul]

theorem avg_gV (r β : ℝ) (g : Vx P L → SU2) (V : Fd P L) : avg r β (gV g V) = avg r β V := by
  unfold avg
  refine Finset.sum_congr rfl fun s _ => ?_
  have h := integral_mul_right_eq_self (μ := hm (Vx P L)) (fun τ => ht r β (dE s (gV τ V))) g
  rw [← h]
  refine integral_congr_ae (Filter.Eventually.of_forall fun τ => ?_)
  have e1 : gV τ (gV g V) = gV (τ * g) V := by
    funext i
    change τ i.1 * (g i.1 * V i * (g (i.1.1, i.1.2 + e i.2))⁻¹) * (τ (i.1.1, i.1.2 + e i.2))⁻¹ =
      τ i.1 * g i.1 * V i * (τ (i.1.1, i.1.2 + e i.2) * g (i.1.1, i.1.2 + e i.2))⁻¹
    group
  change ht r β (dE s (gV τ (gV g V))) = ht r β (dE s (gV (τ * g) V))
  rw [e1]

/-- **The constant central transformations.** -/
theorem signs_sum (h : (Vx P L → SU2) → ℝ) (r : ℝ) :
    ∑ σ : P → Bool, ∫ τ, (small (Vx P L) r).indicator h (sgnV σ * τ) ∂hm (Vx P L) =
      2 ^ Fintype.card P * ∫ τ in small (Vx P L) r, h τ ∂hm (Vx P L) := by
  have h1 : ∀ σ : P → Bool, ∫ τ, (small (Vx P L) r).indicator h (sgnV σ * τ) ∂hm (Vx P L) = ∫ τ in small (Vx P L) r, h τ ∂hm (Vx P L) := by
    intro σ
    rw [integral_mul_left_eq_self (μ := hm (Vx P L)) (fun τ => (small (Vx P L) r).indicator h τ) (sgnV σ),
      integral_indicator (small_meas r)]
  simp only [h1]
  rw [Finset.sum_const, Finset.card_univ, Fintype.card_fun, Fintype.card_bool, nsmul_eq_mul]
  push_cast; rfl
end Avg
end YMR110x
#print axioms YMR110x.chart_le
#print axioms YMR110x.chart_ge
#print axioms YMR110x.avg_unfold
#print axioms YMR110x.signs_sum
