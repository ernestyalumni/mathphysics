import TraceFormula
import Mathlib.Analysis.Normed.Algebra.Exponential
import Mathlib.Analysis.SpecialFunctions.Exponential
/-!
# YM-R110x: three lemmas about bounded kernels

* `chain`: the integral over all chains `V 0, ..., V m` of a product of kernels is an iterated operator.
* `half_good`, `loop_half`: if a kernel has a symmetry `τ` with `τ² = 1`, its two parts `(K(u,v) ± K(u,τ v))/2` are good kernels
  too, and the closed chains of a part are half the sum (difference) of the closed chains without and with `τ`.
* `exp_pos_type`: the kernel `exp (∑ i, y i a * y i b)` is of positive type.
-/
set_option autoImplicit false
noncomputable section
namespace YMR110x
open MeasureTheory Filter Topology Set
open scoped BigOperators

variable {Ω : Type} [MeasurableSpace Ω] {μ : Measure Ω} [IsProbabilityMeasure μ] {K : Ω → Ω → ℝ} {C : ℝ}

/-! ### Chains -/

omit [IsProbabilityMeasure μ] in
theorem op_smul (c : ℝ) (f : Ω → ℝ) : op μ K (fun v => c * f v) = fun u => c * op μ K f u := by
  funext u
  unfold op
  rw [← integral_const_mul]
  exact integral_congr_ae (Eventually.of_forall fun v => by change K u v * (c * f v) = c * (K u v * f v); ring)

omit [IsProbabilityMeasure μ] in
theorem iter_smul (m : ℕ) (c : ℝ) (f : Ω → ℝ) : (op μ K)^[m] (fun v => c * f v) = fun u => c * (op μ K)^[m] f u := by
  induction m generalizing f with
  | zero => rfl
  | succ m ih => rw [Function.iterate_succ_apply, op_smul, ih, Function.iterate_succ_apply]

theorem chain (hK : StronglyMeasurable (Function.uncurry K)) (hC : ∀ u v, |K u v| ≤ C) (m : ℕ) :
    ∀ F : Ω → Ω → ℝ, StronglyMeasurable (Function.uncurry F) → (∃ c, ∀ u v, |F u v| ≤ c) →
      ∫ V : Fin (m+1) → Ω, (∏ t : Fin m, K (V t.castSucc) (V t.succ)) * F (V 0) (V (Fin.last m))
        ∂(Measure.pi fun _ => μ) = ∫ u, (op μ K)^[m] (F u) u ∂μ := by
  haveI : Nonempty Ω := nonempty_of_isProbabilityMeasure μ
  have hC0 : 0 ≤ C := (abs_nonneg _).trans (hC (Classical.arbitrary Ω) (Classical.arbitrary Ω))
  induction m with
  | zero =>
    intro F _ _
    have h := (measurePreserving_funUnique μ (Fin 1)).integral_comp' (fun u => F u u)
    rw [Function.iterate_zero]
    refine Eq.trans ?_ h
    refine integral_congr_ae (Eventually.of_forall fun V => ?_)
    change (∏ t : Fin 0, K (V t.castSucc) (V t.succ)) * F (V 0) (V (Fin.last 0)) = F (V 0) (V 0)
    rw [Fin.prod_univ_zero, one_mul]; rfl
  | succ m ih =>
    rintro F hF ⟨c, hc⟩
    have hc0 : 0 ≤ c := (abs_nonneg _).trans (hc (Classical.arbitrary Ω) (Classical.arbitrary Ω))
    let G (p : Ω × (Fin (m+1) → Ω)) : ℝ :=
      (∏ t : Fin m, K (p.2 t.castSucc) (p.2 t.succ)) * (K p.1 (p.2 0) * F p.1 (p.2 (Fin.last m)))
    have hGm : StronglyMeasurable G := by
      refine StronglyMeasurable.mul ?_ (StronglyMeasurable.mul ?_ ?_)
      · refine Finset.stronglyMeasurable_fun_prod _ fun t _ => ?_
        have h1 : Measurable fun p : Ω × (Fin (m+1) → Ω) => (p.2 t.castSucc, p.2 t.succ) := by fun_prop
        exact hK.comp_measurable h1
      · have h1 : Measurable fun p : Ω × (Fin (m+1) → Ω) => (p.1, p.2 0) := by fun_prop
        exact hK.comp_measurable h1
      · have h1 : Measurable fun p : Ω × (Fin (m+1) → Ω) => (p.1, p.2 (Fin.last m)) := by fun_prop
        exact hF.comp_measurable h1
    have hGb : ∀ p, |G p| ≤ C^m * (C * c) := by
      intro p
      change |(∏ t : Fin m, K (p.2 t.castSucc) (p.2 t.succ)) * (K p.1 (p.2 0) * F p.1 (p.2 (Fin.last m)))| ≤ _
      rw [abs_mul, abs_mul, Finset.abs_prod]
      refine mul_le_mul ?_ (mul_le_mul (hC _ _) (hc _ _) (abs_nonneg _) hC0) (by positivity) (by positivity)
      calc ∏ t : Fin m, |K (p.2 t.castSucc) (p.2 t.succ)| ≤ ∏ _t : Fin m, C :=
            Finset.prod_le_prod (fun _ _ => abs_nonneg _) fun _ _ => hC _ _
        _ = C^m := by simp
    have hmp := measurePreserving_piFinSuccAbove (fun _ : Fin (m+2) => μ) 0
    have e1 : ∀ V : Fin (m+2) → Ω, (∏ t : Fin (m+1), K (V t.castSucc) (V t.succ)) * F (V 0) (V (Fin.last (m+1))) =
        G (MeasurableEquiv.piFinSuccAbove (fun _ : Fin (m+2) => Ω) 0 V) := by
      intro V
      rw [Fin.prod_univ_succ]
      change _ = (∏ t : Fin m, K (V t.castSucc.succ) (V t.succ.succ)) * (K (V 0) (V (Fin.succ 0)) * F (V 0) (V (Fin.last m).succ))
      simp only [Fin.succ_castSucc, Fin.castSucc_zero, Fin.succ_last]
      ring
    simp only [e1]
    rw [hmp.integral_comp' G, integral_prod _ (prob_integrable hGm hGb)]
    refine integral_congr_ae (Eventually.of_forall fun u => ?_)
    change ∫ V : Fin (m+1) → Ω, (∏ t : Fin m, K (V t.castSucc) (V t.succ)) * (K u (V 0) * F u (V (Fin.last m)))
      ∂(Measure.pi fun _ => μ) = _
    rw [ih (fun a b => K u a * F u b)
      ((hK.comp_measurable (measurable_const.prodMk measurable_fst)).mul
        (hF.comp_measurable (measurable_const.prodMk measurable_snd)))
      ⟨C * c, fun a b => by rw [abs_mul]; exact mul_le_mul (hC _ _) (hc _ _) (abs_nonneg _) hC0⟩]
    change _ = (op μ K)^[m+1] (F u) u
    rw [Function.iterate_succ_apply']
    change _ = ∫ a, K u a * (op μ K)^[m] (F u) a ∂μ
    refine integral_congr_ae (Eventually.of_forall fun a => ?_)
    change (op μ K)^[m] (fun b => K u a * F u b) a = K u a * (op μ K)^[m] (F u) a
    rw [iter_smul]

/-! ### The two parts of a kernel with a symmetry -/

/-- Bounded measurable functions. -/
def BM (f : Ω → ℝ) : Prop := StronglyMeasurable f ∧ ∃ c, ∀ u, |f u| ≤ c

theorem BM.integrable {f : Ω → ℝ} (h : BM f) : Integrable f μ := prob_integrable h.1 h.2.choose_spec

omit [IsProbabilityMeasure μ] in
theorem GoodKernel.section_int (h : GoodKernel μ K C) {f : Ω → ℝ} (hf : Integrable f μ) (u : Ω) :
    Integrable (fun v => K u v * f v) μ := by
  refine Integrable.mono' (hf.norm.const_mul C)
    ((h.meas.comp_measurable measurable_prodMk_left).aestronglyMeasurable.mul hf.aestronglyMeasurable)
    (Eventually.of_forall fun v => ?_)
  change ‖K u v * f v‖ ≤ _
  rw [norm_mul]; exact mul_le_mul_of_nonneg_right (h.bound u v) (norm_nonneg _)

theorem GoodKernel.op_BM (h : GoodKernel μ K C) {f : Ω → ℝ} (hf : BM f) : BM (op μ K f) := by
  obtain ⟨hm, c, hc⟩ := hf
  constructor
  · have h1 : StronglyMeasurable (Function.uncurry fun (u v : Ω) => K u v * f v) :=
      h.meas.mul (hm.comp_measurable measurable_snd)
    exact h1.integral_prod_right (ν := μ)
  · refine ⟨C * c, fun u => abs_integral_le fun v => ?_⟩
    rw [abs_mul]
    exact mul_le_mul (h.bound u v) (hc v) (abs_nonneg _) ((abs_nonneg _).trans (h.bound u v))

omit [IsProbabilityMeasure μ] in
theorem GoodKernel.op_add (h : GoodKernel μ K C) {f g : Ω → ℝ} (hf : Integrable f μ) (hg : Integrable g μ) (a b : ℝ) :
    op μ K (fun v => a * f v + b * g v) = fun u => a * op μ K f u + b * op μ K g u := by
  funext u
  unfold op
  rw [← integral_const_mul, ← integral_const_mul, ← integral_add ((h.section_int hf u).const_mul a) ((h.section_int hg u).const_mul b)]
  exact integral_congr_ae (Eventually.of_forall fun v => by
    change K u v * (a * f v + b * g v) = a * (K u v * f v) + b * (K u v * g v); ring)

theorem GoodKernel.iter_add (h : GoodKernel μ K C) (m : ℕ) (a b : ℝ) : ∀ {f g : Ω → ℝ}, BM f → BM g →
    (op μ K)^[m] (fun v => a * f v + b * g v) = fun u => a * (op μ K)^[m] f u + b * (op μ K)^[m] g u := by
  induction m with
  | zero => intro f g _ _; rfl
  | succ m ih =>
    intro f g hf hg
    simp only [Function.iterate_succ_apply]
    rw [h.op_add hf.integrable hg.integrable, ih (h.op_BM hf) (h.op_BM hg)]

section Parity
variable {τ : Ω → Ω}

/-- The two parts of a kernel; `s = 1` or `s = -1`. -/
def half (K : Ω → Ω → ℝ) (τ : Ω → Ω) (s : ℝ) (u v : Ω) : ℝ := (K u v + s * K u (τ v)) / 2

omit [IsProbabilityMeasure μ] in
theorem int_flip (hτ : MeasurePreserving τ μ μ) (h2 : ∀ u, τ (τ u) = u) (g : Ω → ℝ) : ∫ v, g (τ v) ∂μ = ∫ v, g v ∂μ := by
  let e : Ω ≃ᵐ Ω := ⟨⟨τ, τ, h2, h2⟩, hτ.measurable, hτ.measurable⟩
  exact MeasurePreserving.integral_comp' (f := e) hτ g

variable {s : ℝ}

theorem half_good (h : GoodKernel μ K C) (hτ : MeasurePreserving τ μ μ) (h2 : ∀ u, τ (τ u) = u)
    (hK : ∀ u v, K (τ u) (τ v) = K u v) (hs : s = 1 ∨ s = -1) : GoodKernel μ (half K τ s) C := by
  have hK' : ∀ u v, K (τ u) v = K u (τ v) := fun u v => by rw [← hK u (τ v), h2]
  have hs2 : s * s = 1 := by rcases hs with rfl | rfl <;> norm_num
  refine ⟨?_, fun u v => ?_, fun u v => ?_, fun f hf => ?_⟩
  · have h1 : StronglyMeasurable (Function.uncurry fun u v => K u (τ v)) :=
      h.meas.comp_measurable (measurable_fst.prodMk (hτ.measurable.comp measurable_snd))
    have h3 := (h.meas.add (h1.const_mul s)).div (stronglyMeasurable_const (b := (2:ℝ)))
    exact h3
  · unfold half
    have h1 := abs_le.1 (h.bound u v)
    have h3 := abs_le.1 (h.bound u (τ v))
    rw [abs_le]
    rcases hs with rfl | rfl <;> constructor <;> linarith [h1.1, h1.2, h3.1, h3.2]
  · unfold half
    rw [h.symm u v, h.symm u (τ v), hK']
  · have hfτ : Integrable (fun v => f (τ v)) μ := hτ.integrable_comp_of_integrable hf
    -- the form in terms of the operator
    have hopI : ∀ g : Ω → ℝ, Integrable g μ → ∀ f' : Ω → ℝ, Integrable f' μ → Integrable (fun u => f' u * op μ K g u) μ := by
      intro g hg f' hf'
      have m1 : AEStronglyMeasurable (op μ K g) μ := by
        have h1 : AEStronglyMeasurable (Function.uncurry fun (u v : Ω) => K u v * g v) (μ.prod μ) :=
          h.meas.aestronglyMeasurable.mul hg.aestronglyMeasurable.comp_snd
        exact h1.integral_prod_right'
      refine Integrable.mono' (hf'.norm.mul_const (C * ∫ v, ‖g v‖ ∂μ)) (hf'.aestronglyMeasurable.mul m1)
        (Eventually.of_forall fun u => ?_)
      change ‖f' u * op μ K g u‖ ≤ _
      rw [norm_mul]
      refine mul_le_mul_of_nonneg_left ?_ (norm_nonneg _)
      unfold op
      rw [← integral_const_mul]
      refine norm_integral_le_of_norm_le (hg.norm.const_mul C) (Eventually.of_forall fun v => ?_)
      rw [norm_mul]; exact mul_le_mul_of_nonneg_right (h.bound u v) (norm_nonneg _)
    have hform : ∀ g f' : Ω → ℝ, ∫ u, ∫ v, f' u * K u v * g v ∂μ ∂μ = ∫ u, f' u * op μ K g u ∂μ := by
      intro g f'
      refine integral_congr_ae (Eventually.of_forall fun u => ?_)
      change ∫ v, f' u * K u v * g v ∂μ = f' u * op μ K g u
      unfold op
      rw [← integral_const_mul]
      exact integral_congr_ae (Eventually.of_forall fun v => by change f' u * K u v * g v = f' u * (K u v * g v); ring)
    have hflip : ∀ g : Ω → ℝ, ∀ u, op μ K g (τ u) = op μ K (fun v => g (τ v)) u := by
      intro g u
      unfold op
      rw [← int_flip hτ h2 fun v => K (τ u) v * g v]
      exact integral_congr_ae (Eventually.of_forall fun v => by
        change K (τ u) (τ v) * g (τ v) = K u v * g (τ v); rw [hK])
    let g (v : Ω) : ℝ := (1/2) * f v + (s/2) * f (τ v)
    have hg : Integrable g μ := (hf.const_mul _).add (hfτ.const_mul _)
    have h0 := h.pos g hg
    rw [hform] at h0
    have e1 : op μ K g = fun u => (1/2) * op μ K f u + (s/2) * op μ K (fun v => f (τ v)) u := h.op_add hf hfτ _ _
    set a := ∫ u, f u * op μ K f u ∂μ with ha
    set b := ∫ u, f u * op μ K (fun v => f (τ v)) u ∂μ with hb
    have e2 : ∫ u, f (τ u) * op μ K f u ∂μ = b := by
      rw [← int_flip hτ h2 fun u => f (τ u) * op μ K f u]
      refine integral_congr_ae (Eventually.of_forall fun u => ?_)
      change f (τ (τ u)) * op μ K f (τ u) = _
      rw [h2, hflip]
    have e3 : ∫ u, f (τ u) * op μ K (fun v => f (τ v)) u ∂μ = a := by
      rw [← int_flip hτ h2 fun u => f (τ u) * op μ K (fun v => f (τ v)) u]
      refine integral_congr_ae (Eventually.of_forall fun u => ?_)
      change f (τ (τ u)) * op μ K (fun v => f (τ v)) (τ u) = _
      rw [h2, hflip]
      simp only [h2]
    have e4 : ∫ u, g u * op μ K g u ∂μ = (a + s * b) / 2 := by
      have e5 : ∀ u, g u * op μ K g u = ((1/4) * (f u * op μ K f u) + (s/4) * (f u * op μ K (fun v => f (τ v)) u)) +
          ((s/4) * (f (τ u) * op μ K f u) + (1/4) * (f (τ u) * op μ K (fun v => f (τ v)) u)) := by
        intro u
        rw [e1]
        change ((1/2) * f u + (s/2) * f (τ u)) * ((1/2) * op μ K f u + (s/2) * op μ K (fun v => f (τ v)) u) = _
        linear_combination (1/4) * f (τ u) * op μ K (fun v => f (τ v)) u * hs2
      rw [integral_congr_ae (Eventually.of_forall e5), integral_add, integral_add, integral_add, integral_const_mul,
        integral_const_mul, integral_const_mul, integral_const_mul, e2, e3]
      · ring
      · exact (hopI _ hf _ hfτ).const_mul _
      · exact (hopI _ hfτ _ hfτ).const_mul _
      · exact (hopI _ hf _ hf).const_mul _
      · exact (hopI _ hfτ _ hf).const_mul _
      · exact ((hopI _ hf _ hf).const_mul _).add ((hopI _ hfτ _ hf).const_mul _)
      · exact ((hopI _ hf _ hfτ).const_mul _).add ((hopI _ hfτ _ hfτ).const_mul _)
    rw [e4] at h0
    convert h0 using 1
    have e6 : ∀ u, ∫ v, f u * half K τ s u v * f v ∂μ = (1/2) * (f u * op μ K f u) + (s/2) * (f u * op μ K (fun v => f (τ v)) u) := by
      intro u
      have e7 : op μ K (fun v => f (τ v)) u = ∫ v, K u (τ v) * f v ∂μ := by
        unfold op
        rw [← int_flip hτ h2 fun v => K u v * f (τ v)]
        exact integral_congr_ae (Eventually.of_forall fun v => by
          change K u (τ v) * f (τ (τ v)) = K u (τ v) * f v; rw [h2])
      have i1 := h.section_int hf u
      have i2 : Integrable (fun v => K u (τ v) * f v) μ := by
        have h5 := hτ.integrable_comp_of_integrable (h.section_int hfτ u)
        refine h5.congr (Eventually.of_forall fun v => ?_)
        change K u (τ v) * f (τ (τ v)) = _
        rw [h2]
      rw [e7]
      unfold op
      rw [← integral_const_mul, ← integral_const_mul, ← integral_const_mul, ← integral_const_mul,
        ← integral_add ((i1.const_mul _).const_mul _) ((i2.const_mul _).const_mul _)]
      refine integral_congr_ae (Eventually.of_forall fun v => ?_)
      change f u * ((K u v + s * K u (τ v)) / 2) * f v = 1/2 * (f u * (K u v * f v)) + s/2 * (f u * (K u (τ v) * f v))
      ring
    rw [integral_congr_ae (Eventually.of_forall e6), integral_add ((hopI _ hf _ hf).const_mul _) ((hopI _ hfτ _ hf).const_mul _),
      integral_const_mul, integral_const_mul]
    ring

theorem loop_half (h : GoodKernel μ K C) (hτ : MeasurePreserving τ μ μ) (h2 : ∀ u, τ (τ u) = u)
    (hK : ∀ u v, K (τ u) (τ v) = K u v) (hs : s = 1 ∨ s = -1) (n : ℕ) :
    loop μ (half K τ s) n = (loop μ K n + s * ∫ u, (op μ K)^[n+1] (fun w => K w (τ u)) u ∂μ) / 2 := by
  have hK' : ∀ u v, K (τ u) v = K u (τ v) := fun u v => by rw [← hK u (τ v), h2]
  have hs2 : s * s = 1 := by rcases hs with rfl | rfl <;> norm_num
  have hsec : ∀ u, BM fun w => K w u := fun u =>
    ⟨h.meas.comp_measurable measurable_prodMk_right, C, fun w => h.bound w u⟩
  -- on functions with the right symmetry both operators agree
  have one : ∀ f : Ω → ℝ, BM f → (∀ u, f (τ u) = s * f u) →
      op μ (half K τ s) f = op μ K f ∧ ∀ u, op μ K f (τ u) = s * op μ K f u := by
    intro f hf hfs
    have i1 := fun u => h.section_int (hf.integrable (μ := μ)) u
    have e1 : ∀ u, ∫ v, K u (τ v) * f v ∂μ = s * op μ K f u := by
      intro u
      unfold op
      rw [← int_flip hτ h2 fun v => K u (τ v) * f v, ← integral_const_mul]
      refine integral_congr_ae (Eventually.of_forall fun v => ?_)
      change K u (τ (τ v)) * f (τ v) = s * (K u v * f v)
      rw [h2, hfs]; ring
    have i2 : ∀ u, Integrable (fun v => K u (τ v) * f v) μ := by
      intro u
      have h5 := (hτ.integrable_comp_of_integrable (i1 u)).const_mul s
      refine h5.congr (Eventually.of_forall fun v => ?_)
      change s * (K u (τ v) * f (τ v)) = K u (τ v) * f v
      rw [hfs]; linear_combination K u (τ v) * f v * hs2
    constructor
    · funext u
      have e2 : op μ (half K τ s) f u = ∫ v, ((1/2) * (K u v * f v) + (s/2) * (K u (τ v) * f v)) ∂μ := by
        unfold op
        refine integral_congr_ae (Eventually.of_forall fun v => ?_)
        change (K u v + s * K u (τ v)) / 2 * f v = _
        ring
      rw [e2, integral_add ((i1 u).const_mul _) ((i2 u).const_mul _), integral_const_mul, integral_const_mul, e1]
      change 1/2 * op μ K f u + s/2 * (s * op μ K f u) = _
      linear_combination (1/2) * op μ K f u * hs2
    · intro u
      rw [← e1 u]
      unfold op
      exact integral_congr_ae (Eventually.of_forall fun v => by change K (τ u) v * f v = K u (τ v) * f v; rw [hK'])
  have many : ∀ (m : ℕ) (f : Ω → ℝ), BM f → (∀ u, f (τ u) = s * f u) →
      (op μ (half K τ s))^[m] f = (op μ K)^[m] f := by
    intro m
    induction m with
    | zero => intro f _ _; rfl
    | succ m ih =>
      intro f hf hfs
      obtain ⟨h3, h4⟩ := one f hf hfs
      rw [Function.iterate_succ_apply, Function.iterate_succ_apply, h3]
      exact ih _ (h.op_BM hf) h4
  have e1 : ∀ u, ((op μ (half K τ s))^[n+1] fun w => half K τ s w u) u =
      (1/2) * (op μ K)^[n+1] (fun w => K w u) u + (s/2) * (op μ K)^[n+1] (fun w => K w (τ u)) u := by
    intro u
    have e2 : (fun w => half K τ s w u) = fun w => (1/2) * K w u + (s/2) * K w (τ u) := by
      funext w; unfold half; ring
    have b1 : BM fun w => half K τ s w u := by
      have g := half_good h hτ h2 hK hs
      exact ⟨g.meas.comp_measurable measurable_prodMk_right, C, fun w => g.bound w u⟩
    rw [many (n+1) _ b1 fun w => ?_, e2, h.iter_add (n+1) _ _ (hsec u) (hsec (τ u))]
    unfold half
    rw [hK', hK' w (τ u), h2]
    linear_combination (-(1/2)) * K w (τ u) * hs2
  obtain ⟨m1, m2⟩ := iterate_kernel h (n+1)
  have i1 : Integrable (fun u => (op μ K)^[n+1] (fun w => K w u) u) μ :=
    prob_integrable (m1.comp_measurable (measurable_id.prodMk measurable_id)) fun u => m2 u u
  have i2 : Integrable (fun u => (op μ K)^[n+1] (fun w => K w (τ u)) u) μ :=
    prob_integrable (m1.comp_measurable (hτ.measurable.prodMk measurable_id)) fun u => m2 (τ u) u
  unfold loop
  rw [integral_congr_ae (Eventually.of_forall e1), integral_add (i1.const_mul _) (i2.const_mul _), integral_const_mul,
    integral_const_mul]
  ring
end Parity

/-! ### Exponential kernels -/

theorem exp_pos_type {α : Type} [Fintype α] (y : α → Ω → ℝ) (hy : ∀ i, StronglyMeasurable (y i)) {B : ℝ}
    (hB : ∀ i a, |y i a| ≤ B) {φ : Ω → ℝ} (hφ : Integrable φ μ) :
    0 ≤ ∫ p : Ω × Ω, φ p.1 * φ p.2 * Real.exp (∑ i, y i p.1 * y i p.2) ∂(μ.prod μ) := by
  let S (p : Ω × Ω) : ℝ := ∑ i, y i p.1 * y i p.2
  let M : ℝ := ∑ _i : α, B * B
  have hS : ∀ p, |S p| ≤ M := fun p => by
    refine (Finset.abs_sum_le_sum_abs _ _).trans (Finset.sum_le_sum fun i _ => ?_)
    rw [abs_mul]
    exact mul_le_mul (hB _ _) (hB _ _) (abs_nonneg _) ((abs_nonneg _).trans (hB i p.1))
  have hSm : StronglyMeasurable S := Finset.stronglyMeasurable_fun_sum _ fun i _ =>
    ((hy i).comp_measurable measurable_fst).mul ((hy i).comp_measurable measurable_snd)
  have hφ2 : Integrable (fun p : Ω × Ω => φ p.1 * φ p.2) (μ.prod μ) := hφ.mul_prod hφ
  let F (k : ℕ) (p : Ω × Ω) : ℝ := φ p.1 * φ p.2 * (S p ^ k / k.factorial)
  have hFb : ∀ k p, ‖F k p‖ ≤ ‖φ p.1 * φ p.2‖ * (M ^ k / k.factorial) := by
    intro k p
    change ‖φ p.1 * φ p.2 * (S p ^ k / k.factorial)‖ ≤ _
    rw [norm_mul]
    refine mul_le_mul_of_nonneg_left ?_ (norm_nonneg _)
    rw [Real.norm_eq_abs, abs_div, abs_pow, Nat.abs_cast]
    exact div_le_div_of_nonneg_right (pow_le_pow_left₀ (abs_nonneg _) (hS p) k) (Nat.cast_nonneg _)
  have hFi : ∀ k, Integrable (F k) (μ.prod μ) := fun k =>
    Integrable.mono' (hφ2.norm.mul_const _)
      (hφ2.aestronglyMeasurable.mul ((hSm.pow k).div stronglyMeasurable_const).aestronglyMeasurable)
      (Eventually.of_forall (hFb k))
  have hexp : ∀ x : ℝ, HasSum (fun k : ℕ => x ^ k / k.factorial) (Real.exp x) := fun x => by
    rw [Real.exp_eq_exp_ℝ]; exact NormedSpace.expSeries_div_hasSum_exp x
  have hsum : Summable fun k => ∫ p, ‖F k p‖ ∂(μ.prod μ) := by
    refine Summable.of_nonneg_of_le (fun k => integral_nonneg fun _ => norm_nonneg _) (fun k => ?_)
      ((hexp M).summable.mul_left (∫ p, ‖φ p.1 * φ p.2‖ ∂(μ.prod μ)))
    rw [← integral_mul_const]
    exact integral_mono (hFi k).norm (hφ2.norm.mul_const _) (hFb k)
  have h1 := hasSum_integral_of_summable_integral_norm hFi hsum
  have h2 : ∀ p, ∑' k, F k p = φ p.1 * φ p.2 * Real.exp (S p) := fun p => ((hexp (S p)).mul_left _).tsum_eq
  simp only [h2] at h1
  refine h1.nonneg fun k => ?_
  -- every power is a sum of squares
  have h3 : ∀ p, F k p = ∑ q : Fin k → α, (k.factorial : ℝ)⁻¹ *
      ((φ p.1 * ∏ i, y (q i) p.1) * (φ p.2 * ∏ i, y (q i) p.2)) := by
    intro p
    change φ p.1 * φ p.2 * ((∑ i, y i p.1 * y i p.2) ^ k / k.factorial) = _
    rw [Fintype.sum_pow, Finset.sum_div, Finset.mul_sum]
    refine Finset.sum_congr rfl fun q _ => ?_
    rw [Finset.prod_mul_distrib]; field_simp
  have h4 : ∀ q : Fin k → α, Integrable (fun a => φ a * ∏ i, y (q i) a) μ := by
    intro q
    refine Integrable.mono' (hφ.norm.mul_const (∏ _i : Fin k, B)) (hφ.aestronglyMeasurable.mul
      (Finset.stronglyMeasurable_fun_prod _ fun i _ => hy (q i)).aestronglyMeasurable) (Eventually.of_forall fun a => ?_)
    rw [norm_mul]
    refine mul_le_mul_of_nonneg_left ?_ (norm_nonneg _)
    rw [Real.norm_eq_abs, Finset.abs_prod]
    exact Finset.prod_le_prod (fun _ _ => abs_nonneg _) fun i _ => hB _ _
  rw [integral_congr_ae (Eventually.of_forall h3), integral_finsetSum _ fun q _ => ((h4 q).mul_prod (h4 q)).const_mul _]
  refine Finset.sum_nonneg fun q _ => ?_
  rw [integral_const_mul, integral_prod_mul (fun a => φ a * ∏ i, y (q i) a) fun a => φ a * ∏ i, y (q i) a]
  exact mul_nonneg (by positivity) (mul_self_nonneg _)
end YMR110x
#print axioms YMR110x.chain
#print axioms YMR110x.loop_half
#print axioms YMR110x.exp_pos_type
