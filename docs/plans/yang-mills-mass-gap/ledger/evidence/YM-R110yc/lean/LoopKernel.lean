import LoopForm
/-!
# YM-R110yc: the transfer matrix with a pair of static charges

`M` are the sides of a time slice.  The charges sit at the places `s₀`, `s₁` of the slice.

* `qk β s₀ s₁`: the kernel `8 * wt V * wt W * ∫ exp (-β dis V (g W)) D (g s₀) (g s₁) i j dg` on `Space M × Idx`;
* `avD_gact`: a gauge transformation `h` of the first slice goes into the matrix;
* **`qk_good`**: the kernel is symmetric and of positive type, with the bound 8.  No new estimate is needed: the average over the gauge group
  does it, as for the kernel without charges (`Slices.ker_pos`);
* `fl2`, `qk_flip`: the center symmetry of the slice.
-/
set_option autoImplicit false
set_option maxHeartbeats 1600000
noncomputable section
namespace YMR110x.Loop
open MeasureTheory Filter Topology Set YMR110x YMR110x.Win
open scoped BigOperators ENNReal

/-! ### The matrix as a function of the group elements and of the indices -/

theorem DD_eq (a b a' b' : SU2) (i j : Idx) : ∑ k, D a b k i * D a' b' k j = D (a⁻¹ * a') (b⁻¹ * b') i j := by
  rw [← D_mul]
  exact Finset.sum_congr rfl fun k _ => by rw [D_inv]

/-! ### An average over a group is of positive type -/

section Avg
variable {Ω Γ : Type} [MeasurableSpace Ω] [MeasurableSpace Γ] {μ : Measure Ω} {γ : Measure Γ} [IsProbabilityMeasure μ]
  [IsProbabilityMeasure γ]

/-- The abstract form of the positivity: `f k i g` are the matrix elements of the charges, `E` the weight of a step between two slices that
are transformed by `g` and `g'`, and `k` the average. -/
theorem pos_avg {α : Type} [Fintype α] {f : Idx → Idx → Γ → ℝ} (mf : ∀ k i, Measurable (f k i)) (bf : ∀ k i g, |f k i g| ≤ 1)
    {w : Ω → ℝ} (mw : Measurable w) (bw : ∀ u, |w u| ≤ 1) {y : α → Ω × Γ → ℝ} (my : ∀ a, StronglyMeasurable (y a)) {B : ℝ}
    (hy : ∀ a x, |y a x| ≤ B) {E : Ω × Γ → Ω × Γ → ℝ} (mE : StronglyMeasurable (Function.uncurry E)) (bE : ∀ x x', |E x x'| ≤ 1)
    {c₀ : ℝ} (hc₀ : 0 ≤ c₀) (hE : ∀ x x', E x x' = c₀ * Real.exp (∑ a, y a x * y a x')) {k : Ω × Idx → Ω × Idx → ℝ}
    (hk : ∀ (p q : Ω × Idx) (h : Γ),
      (∫ g, (∑ i, f i p.2 h * f i q.2 g) * E (p.1, h) (q.1, g) ∂γ) * (w p.1 * w q.1) = 1/8 * k p q)
    (F : Ω × Idx → ℝ) (hF : Integrable F (μ.prod un)) : 0 ≤ ∫ p, ∫ q, F p * k p q * F q ∂(μ.prod un) ∂(μ.prod un) := by
  let φ (j : Idx) (x : (Ω × Idx) × Γ) : ℝ := f j x.1.2 x.2 * (F x.1 * w x.1.1)
  have mD : ∀ j, StronglyMeasurable fun x : (Ω × Idx) × Γ => f j x.1.2 x.2 := fun j => by
    have h1 : Measurable fun r : Idx × Γ => f j r.1 r.2 := measurable_from_prod_countable_right fun i => mf j i
    exact (h1.comp ((measurable_snd.comp measurable_fst).prodMk measurable_snd)).stronglyMeasurable
  have hF' : Integrable (fun x : (Ω × Idx) × Γ => F x.1) ((μ.prod un).prod γ) := hF.comp_fst γ
  have mw' : StronglyMeasurable fun x : (Ω × Idx) × Γ => w x.1.1 := (mw.comp (measurable_fst.comp measurable_fst)).stronglyMeasurable
  have hφ : ∀ j, Integrable (φ j) ((μ.prod un).prod γ) := by
    intro j
    refine Integrable.mono' hF'.norm ((mD j).aestronglyMeasurable.mul (hF'.aestronglyMeasurable.mul mw'.aestronglyMeasurable))
      (Eventually.of_forall fun x => ?_)
    change ‖f j x.1.2 x.2 * (F x.1 * w x.1.1)‖ ≤ ‖F x.1‖
    rw [norm_mul, norm_mul]
    calc _ ≤ 1 * (‖F x.1‖ * 1) := mul_le_mul (bf _ _ _) (mul_le_mul_of_nonneg_left (bw _) (norm_nonneg _))
          (mul_nonneg (norm_nonneg _) (abs_nonneg _)) zero_le_one
      _ = ‖F x.1‖ := by ring
  let Y (a : α) (x : (Ω × Idx) × Γ) : ℝ := y a (x.1.1, x.2)
  let G (x x' : (Ω × Idx) × Γ) : ℝ := E (x.1.1, x.2) (x'.1.1, x'.2)
  have mπ : Measurable fun x : (Ω × Idx) × Γ => (x.1.1, x.2) := (measurable_fst.comp measurable_fst).prodMk measurable_snd
  have mY : ∀ a, StronglyMeasurable (Y a) := fun a => (my a).comp_measurable mπ
  have mG : StronglyMeasurable (Function.uncurry G) :=
    mE.comp_measurable ((mπ.comp measurable_fst).prodMk (mπ.comp measurable_snd))
  have hint : ∀ j, Integrable (fun z : ((Ω × Idx) × Γ) × ((Ω × Idx) × Γ) => φ j z.1 * φ j z.2 * G z.1 z.2)
      (((μ.prod un).prod γ).prod ((μ.prod un).prod γ)) := by
    intro j
    refine Integrable.mono' ((hφ j).mul_prod (hφ j)).norm
      (((hφ j).mul_prod (hφ j)).aestronglyMeasurable.mul mG.aestronglyMeasurable) (Eventually.of_forall fun z => ?_)
    rw [norm_mul]
    exact mul_le_of_le_one_right (norm_nonneg _) (bE _ _)
  have pos : ∀ j, 0 ≤ ∫ z : ((Ω × Idx) × Γ) × ((Ω × Idx) × Γ), φ j z.1 * φ j z.2 * G z.1 z.2
      ∂(((μ.prod un).prod γ).prod ((μ.prod un).prod γ)) := by
    intro j
    have h2 : ∀ z : ((Ω × Idx) × Γ) × ((Ω × Idx) × Γ), φ j z.1 * φ j z.2 * G z.1 z.2 =
        c₀ * (φ j z.1 * φ j z.2 * Real.exp (∑ a, Y a z.1 * Y a z.2)) := fun z => by
      change φ j z.1 * φ j z.2 * E _ _ = _
      rw [hE]; ring
    rw [integral_congr_ae (Eventually.of_forall h2), integral_const_mul]
    exact mul_nonneg hc₀ (exp_pos_type Y mY (fun a x => hy a _) (hφ j))
  -- the integral over the second point, summed over the index
  have h3 : ∀ x : (Ω × Idx) × Γ, ∫ x', ∑ j, φ j x * φ j x' * G x x' ∂((μ.prod un).prod γ) =
      ∫ q, 1/8 * (F x.1 * k x.1 q * F q) ∂(μ.prod un) := by
    intro x
    have i1 : Integrable (fun x' : (Ω × Idx) × Γ => ∑ j, φ j x * φ j x' * G x x') ((μ.prod un).prod γ) := by
      refine integrable_finsetSum _ fun j _ => ?_
      have mx : StronglyMeasurable fun x' => G x x' := mG.comp_measurable (measurable_const.prodMk measurable_id)
      refine Integrable.mono' ((hφ j).const_mul (φ j x)).norm (((hφ j).const_mul (φ j x)).aestronglyMeasurable.mul
        mx.aestronglyMeasurable) (Eventually.of_forall fun x' => ?_)
      rw [norm_mul]
      exact mul_le_of_le_one_right (norm_nonneg _) (bE _ _)
    rw [integral_prod _ i1]
    refine integral_congr_ae (Eventually.of_forall fun q => ?_)
    have e1 : ∀ g : Γ, ∑ j, φ j x * φ j (q, g) * G x (q, g) = F x.1 * F q * (w x.1.1 * w q.1) *
        ((∑ i, f i x.1.2 x.2 * f i q.2 g) * E (x.1.1, x.2) (q.1, g)) := fun g => by
      rw [Finset.sum_mul, Finset.mul_sum]
      refine Finset.sum_congr rfl fun j _ => ?_
      change f j x.1.2 x.2 * (F x.1 * w x.1.1) * (f j q.2 g * (F q * w q.1)) * E (x.1.1, x.2) (q.1, g) = _
      ring
    change ∫ g, ∑ j, φ j x * φ j (q, g) * G x (q, g) ∂γ = 1/8 * (F x.1 * k x.1 q * F q)
    simp only [e1]
    rw [integral_const_mul]
    linear_combination F x.1 * F q * hk x.1 q x.2
  have h1 : 0 ≤ ∫ z : ((Ω × Idx) × Γ) × ((Ω × Idx) × Γ), ∑ j, φ j z.1 * φ j z.2 * G z.1 z.2
      ∂(((μ.prod un).prod γ).prod ((μ.prod un).prod γ)) := by
    rw [integral_finsetSum _ fun j _ => hint j]
    exact Finset.sum_nonneg fun j _ => pos j
  rw [integral_prod _ (integrable_finsetSum _ fun j _ => hint j)] at h1
  have h4 : ∫ x : (Ω × Idx) × Γ, ∫ x', ∑ j, φ j x * φ j x' * G x x' ∂((μ.prod un).prod γ) ∂((μ.prod un).prod γ) =
      1/8 * ∫ p, ∫ q, F p * k p q * F q ∂(μ.prod un) ∂(μ.prod un) := by
    simp only [h3]
    rw [integral_fun_fst (μ := μ.prod un) (ν := γ) (f := fun p => ∫ q, 1/8 * (F p * k p q * F q) ∂(μ.prod un))]
    simp only [integral_const_mul]
    simp
  have h5 : 0 ≤ 1/8 * ∫ p, ∫ q, F p * k p q * F q ∂(μ.prod un) ∂(μ.prod un) := by
    rw [← h4]; exact h1
  linarith
end Avg

/-! ### The kernel on the lattice -/

section Lattice
variable {M : Fin 3 → ℕ} [∀ i, NeZero (M i)] {β : ℝ} {s₀ s₁ : Slice M}

/-- The kernel of the transfer matrix with static charges at the places `s₀` and `s₁`. -/
def qk (β : ℝ) (s₀ s₁ : Slice M) : Space M × Idx → Space M × Idx → ℝ :=
  qker (tmm M) (stepw β) (fun g => g s₀) fun g => g s₁

/-- The average over the links between two slices, with the matrix of the charges. -/
def avD (β : ℝ) (s₀ s₁ : Slice M) (V W : Space M) (i j : Idx) : ℝ :=
  ∫ g, D (g s₀) (g s₁) i j * Real.exp (-β * dis V (gact g W)) ∂tmm M

theorem qk_eq (p q : Space M × Idx) : qk β s₀ s₁ p q = 8 * (wt β p.1 * wt β q.1 * avD β s₀ s₁ p.1 q.1 p.2 q.2) := by
  unfold avD
  rw [← integral_const_mul]
  change 8 * ∫ g, wt β p.1 * wt β q.1 * Real.exp (-β * dis p.1 (gact g q.1)) * D (g s₀) (g s₁) p.2 q.2 ∂tmm M = _
  refine congrArg (fun z : ℝ => 8 * z) (integral_congr_ae (Eventually.of_forall fun g => ?_))
  change wt β p.1 * wt β q.1 * Real.exp (-β * dis p.1 (gact g q.1)) * D (g s₀) (g s₁) p.2 q.2 =
    wt β p.1 * wt β q.1 * (D (g s₀) (g s₁) p.2 q.2 * Real.exp (-β * dis p.1 (gact g q.1)))
  ring

/-- A gauge transformation of the first slice goes into the matrix. -/
theorem avD_gact (V W : Space M) (h : Tim M) (i j : Idx) :
    ∫ g, D ((h s₀)⁻¹ * g s₀) ((h s₁)⁻¹ * g s₁) i j * Real.exp (-β * dis (gact h V) (gact g W)) ∂tmm M = avD β s₀ s₁ V W i j := by
  unfold avD
  rw [← integral_mul_left_eq_self (μ := tmm M)
    (fun g => D ((h s₀)⁻¹ * g s₀) ((h s₁)⁻¹ * g s₁) i j * Real.exp (-β * dis (gact h V) (gact g W))) h]
  refine integral_congr_ae (Eventually.of_forall fun g => ?_)
  change D ((h s₀)⁻¹ * (h s₀ * g s₀)) ((h s₁)⁻¹ * (h s₁ * g s₁)) i j * Real.exp (-β * dis (gact h V) (gact (h * g) W)) =
    D (g s₀) (g s₁) i j * Real.exp (-β * dis V (gact g W))
  rw [← gact_mul, dis_gact, inv_mul_cancel_left, inv_mul_cancel_left]

theorem avD_symm (hβ : 0 ≤ β) (V W : Space M) (i j : Idx) : avD β s₀ s₁ V W i j = avD β s₀ s₁ W V j i := by
  have h1 : avD β s₀ s₁ V W i j =
      ∫ h, ∫ g, D ((h s₀)⁻¹ * g s₀) ((h s₁)⁻¹ * g s₁) i j * Real.exp (-β * dis (gact h V) (gact g W)) ∂tmm M ∂tmm M := by
    simp only [avD_gact]; simp
  have h2 : avD β s₀ s₁ W V j i =
      ∫ g, ∫ h, D ((g s₀)⁻¹ * h s₀) ((g s₁)⁻¹ * h s₁) j i * Real.exp (-β * dis (gact g W) (gact h V)) ∂tmm M ∂tmm M := by
    simp only [avD_gact]; simp
  rw [h1, h2, integral_integral_swap (f := fun h g =>
    D ((h s₀)⁻¹ * g s₀) ((h s₁)⁻¹ * g s₁) i j * Real.exp (-β * dis (gact h V) (gact g W)))]
  · refine integral_congr_ae (Eventually.of_forall fun g => integral_congr_ae (Eventually.of_forall fun h => ?_))
    change D ((h s₀)⁻¹ * g s₀) ((h s₁)⁻¹ * g s₁) i j * Real.exp (-β * dis (gact h V) (gact g W)) =
      D ((g s₀)⁻¹ * h s₀) ((g s₁)⁻¹ * h s₁) j i * Real.exp (-β * dis (gact g W) (gact h V))
    rw [dis_symm (gact h V), ← D_inv ((g s₀)⁻¹ * h s₀) ((g s₁)⁻¹ * h s₁) i j, mul_inv_rev, mul_inv_rev, inv_inv, inv_inv]
  · have f0 : ∀ s : Slice M, Continuous fun r : Tim M × Tim M => r.1 s := fun s => (continuous_apply s).comp continuous_fst
    have f1 : ∀ s : Slice M, Continuous fun r : Tim M × Tim M => r.2 s := fun s => (continuous_apply s).comp continuous_snd
    have f2 : Continuous fun r : Tim M × Tim M => (((r.1 s₀)⁻¹ * r.2 s₀, (r.1 s₁)⁻¹ * r.2 s₁) : SU2 × SU2) :=
      ((f0 s₀).inv.mul (f1 s₀)).prodMk ((f0 s₁).inv.mul (f1 s₁))
    have f3 : Continuous fun r : Tim M × Tim M => D ((r.1 s₀)⁻¹ * r.2 s₀) ((r.1 s₁)⁻¹ * r.2 s₁) i j := (D_cont i j).comp f2
    have f4 : Continuous fun r : Tim M × Tim M => Real.exp (-β * dis (gact r.1 V) (gact r.2 W)) :=
      exp_dis_cont (gact_cont continuous_fst continuous_const) (gact_cont continuous_snd continuous_const)
    refine prob_integrable (f3.mul f4).stronglyMeasurable (c := 1) fun r => ?_
    change |D _ _ i j * Real.exp (-β * dis (gact r.1 V) (gact r.2 W))| ≤ 1
    rw [abs_mul]
    calc _ ≤ 1 * 1 := mul_le_mul (D_le _ _ _ _) (exp_dis_le hβ _ _) (abs_nonneg _) zero_le_one
      _ = 1 := one_mul 1

omit [∀ i, NeZero (M i)] in
theorem coo_le (i : (Slice M × Fin 3) × Fin 2 × Fin 2 × Bool) (V : Space M) : |coo β i V| ≤ Real.sqrt (β/2) := by
  unfold coo
  rw [abs_mul, abs_of_nonneg (Real.sqrt_nonneg _)]
  refine mul_le_of_le_one_right (Real.sqrt_nonneg _) ?_
  split_ifs
  · exact (entry_le _ _ _).1
  · exact (entry_le _ _ _).2

theorem avD_sum (p q : Space M × Idx) (h : Tim M) :
    (∫ g, (∑ i, D (h s₀) (h s₁) i p.2 * D (g s₀) (g s₁) i q.2) * Real.exp (-β * dis (gact h p.1) (gact g q.1)) ∂tmm M) *
      (wt β p.1 * wt β q.1) = 1/8 * qk β s₀ s₁ p q := by
  have e : ∀ g : Tim M, (∑ i, D (h s₀) (h s₁) i p.2 * D (g s₀) (g s₁) i q.2) * Real.exp (-β * dis (gact h p.1) (gact g q.1)) =
      D ((h s₀)⁻¹ * g s₀) ((h s₁)⁻¹ * g s₁) p.2 q.2 * Real.exp (-β * dis (gact h p.1) (gact g q.1)) := fun g => by rw [DD_eq]
  rw [integral_congr_ae (Eventually.of_forall e), avD_gact, qk_eq]
  ring

/-- **The kernel with charges is of positive type.** -/
theorem qk_pos (hβ : 0 ≤ β) (F : Space M × Idx → ℝ) (hF : Integrable F ((spm M).prod un)) :
    0 ≤ ∫ p, ∫ q, F p * qk β s₀ s₁ p q * F q ∂((spm M).prod un) ∂((spm M).prod un) := by
  have c1 : ∀ i, Continuous fun x : Space M × Tim M => coo β i (gact x.2 x.1) := fun i =>
    (coo_cont i).comp (gact_cont continuous_snd continuous_fst)
  have c2 : Continuous fun z : (Space M × Tim M) × (Space M × Tim M) => Real.exp (-β * dis (gact z.1.2 z.1.1) (gact z.2.2 z.2.1)) :=
    exp_dis_cont (gact_cont (continuous_snd.comp continuous_fst) (continuous_fst.comp continuous_fst))
      (gact_cont (continuous_snd.comp continuous_snd) (continuous_fst.comp continuous_snd))
  have m1 : ∀ k i, Measurable fun g : Tim M => D (g s₀) (g s₁) k i := fun k i => by
    have h1 : Continuous fun g : Tim M => ((g s₀, g s₁) : SU2 × SU2) := (continuous_apply s₀).prodMk (continuous_apply s₁)
    exact ((D_cont k i).comp h1).measurable
  exact pos_avg (μ := spm M) (γ := tmm M) (f := fun k i g => D (g s₀) (g s₁) k i) (w := wt β)
    (y := fun i x => coo β i (gact x.2 x.1)) (B := Real.sqrt (β/2))
    (E := fun x x' => Real.exp (-β * dis (gact x.2 x.1) (gact x'.2 x'.1)))
    (c₀ := Real.exp (-β * Fintype.card (Slice M × Fin 3))) (k := qk β s₀ s₁) m1 (fun _ _ _ => D_le _ _ _ _) wt_cont.measurable
    (fun u => by rw [abs_of_pos (wt_pos u)]; exact wt_le hβ u) (fun i => (c1 i).stronglyMeasurable) (fun i x => coo_le i _)
    c2.stronglyMeasurable (fun _ _ => exp_dis_le hβ _ _) (Real.exp_pos _).le (fun _ _ => exp_dis_coo hβ _ _) avD_sum F hF

/-- **The transfer matrix with static charges is a good kernel.** -/
theorem qk_good (hβ : 0 ≤ β) : GoodKernel ((spm M).prod un) (qk (M := M) β s₀ s₁) 8 where
  meas := qker_meas (stepw_good hβ) (measurable_pi_apply s₀) (measurable_pi_apply s₁)
  bound p q := by
    have h := qker_bound (γ := tmm M) (e₀ := fun g : Tim M => g s₀) (e₁ := fun g : Tim M => g s₁) (stepw_good (M := M) hβ).bound p q
    rwa [mul_one] at h
  symm p q := by rw [qk_eq, qk_eq, avD_symm hβ]; ring
  pos := qk_pos hβ

/-- The center symmetry of the slice. -/
def fl2 (p : Space M × Idx) : Space M × Idx := (flip p.1, p.2)

theorem fl2_mp : MeasurePreserving (fl2 (M := M)) ((spm M).prod un) ((spm M).prod un) := flip_mp.prod (MeasurePreserving.id un)

omit [∀ i, NeZero (M i)] in
theorem fl2_fl2 (p : Space M × Idx) : fl2 (fl2 p) = p := Prod.ext (flip_flip p.1) rfl

theorem qk_flip (p q : Space M × Idx) : qk β s₀ s₁ (fl2 p) (fl2 q) = qk β s₀ s₁ p q := by
  change 8 * ∫ g, stepw β (flip p.1, g) (flip q.1) * D (g s₀) (g s₁) p.2 q.2 ∂tmm M =
    8 * ∫ g, stepw β (p.1, g) q.1 * D (g s₀) (g s₁) p.2 q.2 ∂tmm M
  simp only [stepw_flip]

instance : MeasurableSpace.CountablyGenerated (Space M × Idx) := inferInstance
end Lattice
end YMR110x.Loop
#print axioms YMR110x.Loop.qk_good
