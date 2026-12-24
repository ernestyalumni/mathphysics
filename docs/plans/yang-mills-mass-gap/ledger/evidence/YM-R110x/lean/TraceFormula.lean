import Mathlib.Analysis.InnerProductSpace.Spectrum
import Mathlib.Analysis.InnerProductSpace.l2Space
import Mathlib.MeasureTheory.Function.L2Space
import Mathlib.MeasureTheory.Measure.SeparableMeasure
import Mathlib.MeasureTheory.Integral.Prod
import Mathlib.MeasureTheory.Integral.DominatedConvergence
import Mathlib.Analysis.Normed.Operator.Compact.Basic
import Mathlib.Tactic
/-!
# YM-R110x: the trace formula for a bounded symmetric kernel of positive type

General measure theory, no lattice.  `μ` is a probability measure.

* `GoodKernel μ k C`: `k` is measurable, bounded by `C`, symmetric and of positive type.
* `op μ k f u = ∫ k u v * f v`;  `loop μ k n = ∫ u, (op^(n+1) k(·,u)) u`: the integral over closed chains of `n+2` kernels.
* `trace_formula`: there is a family of numbers `lam j ≥ 0` with summable squares such that, for every `n`, `loop μ k n` is the
  sum of `lam j ^ (n+2)`.  (They are the eigenvalues of the operator on `L²`.)

`compact_of_hs`, `eigenbasis`: an operator with a finite Hilbert-Schmidt norm is compact; a compact symmetric operator has
a Hilbert basis of eigenvectors.
-/
set_option autoImplicit false
noncomputable section
namespace YMR110x
open MeasureTheory Filter Topology Set
open scoped InnerProductSpace ENNReal

section HS
variable {E : Type} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [CompleteSpace E]

theorem compact_of_hs {ι : Type} (b : HilbertBasis ι ℝ E) (T : E →L[ℝ] E) (h : Summable fun j => ‖T (b j)‖^2) :
    IsCompactOperator T := by
  classical
  let r (j : ι) : E →L[ℝ] E := (ContinuousLinearMap.toSpanSingleton ℝ (T (b j))).comp (innerSL ℝ (b j))
  have hr : ∀ j x, r j x = ⟪b j, x⟫_ℝ • T (b j) := fun j x => by simp [r, ContinuousLinearMap.toSpanSingleton_apply]
  let F (s : Finset ι) : E →L[ℝ] E := ∑ j ∈ s, r j
  have hF : ∀ s x, F s x = ∑ j ∈ s, ⟪b j, x⟫_ℝ • T (b j) := fun s x => by
    simp only [F, sum_apply, hr]
  have hc : ∀ s, IsCompactOperator (F s) := by
    intro s
    induction s using Finset.induction_on with
    | empty =>
      have e : (F ∅ : E → E) = 0 := by funext x; simp [F]
      rw [e]; exact isCompactOperator_zero
    | insert j s hj ih =>
      have e : (F (insert j s) : E → E) = (r j : E → E) + (F s : E → E) := by
        funext x; simp only [F, Finset.sum_insert hj]; rfl
      rw [e]
      refine IsCompactOperator.add ?_ ih
      exact (isCompactOperator_of_locallyCompactSpace_rng (ContinuousLinearMap.toSpanSingleton ℝ (T (b j)))).comp_clm
        (innerSL ℝ (b j))
  have ht : Tendsto F atTop (𝓝 T) := by
    rw [Metric.tendsto_atTop]
    intro ε hε
    obtain ⟨s, hs⟩ := summable_iff_vanishing_norm.1 h ((ε/2)^2) (by positivity)
    refine ⟨s, fun t hst => ?_⟩
    rw [dist_eq_norm, ← norm_neg, neg_sub]
    refine lt_of_le_of_lt (ContinuousLinearMap.opNorm_le_bound _ (half_pos hε).le fun x => ?_) (half_lt_self hε)
    have h1 : HasSum (fun j => ⟪b j, x⟫_ℝ • T (b j)) (T x) := by
      have h2 := (b.hasSum_repr x).mapL T
      simpa only [map_smul, HilbertBasis.repr_apply_apply] using h2
    have h3 : Tendsto (fun u : Finset ι => ‖∑ j ∈ u, ⟪b j, x⟫_ℝ • T (b j) - F t x‖) atTop (𝓝 ‖T x - F t x‖) :=
      ((show Tendsto _ _ _ from h1).sub_const _).norm
    refine le_of_tendsto h3 (eventually_atTop.2 ⟨t, fun u hu => ?_⟩)
    have h4 : ∑ j ∈ u, ⟪b j, x⟫_ℝ • T (b j) - F t x = ∑ j ∈ u \ t, ⟪b j, x⟫_ℝ • T (b j) := by
      rw [hF, ← Finset.sum_sdiff hu, add_sub_cancel_right]
    rw [h4]
    calc ‖∑ j ∈ u \ t, ⟪b j, x⟫_ℝ • T (b j)‖ ≤ ∑ j ∈ u \ t, |⟪b j, x⟫_ℝ| * ‖T (b j)‖ := by
          refine (norm_sum_le _ _).trans (Finset.sum_le_sum fun j _ => ?_)
          rw [norm_smul, Real.norm_eq_abs]
      _ ≤ √(∑ j ∈ u \ t, |⟪b j, x⟫_ℝ|^2) * √(∑ j ∈ u \ t, ‖T (b j)‖^2) := Real.sum_mul_le_sqrt_mul_sqrt _ _ _
      _ ≤ ‖x‖ * (ε/2) := by
          refine mul_le_mul ?_ ?_ (Real.sqrt_nonneg _) (norm_nonneg _)
          · rw [← Real.sqrt_sq (norm_nonneg x)]
            apply Real.sqrt_le_sqrt
            exact b.orthonormal.sum_inner_products_le x (s := u \ t)
          · rw [← Real.sqrt_sq (half_pos hε).le]
            apply Real.sqrt_le_sqrt
            have h5 := hs (u \ t) (Finset.disjoint_of_subset_right hst Finset.sdiff_disjoint)
            rw [Real.norm_eq_abs, abs_of_nonneg (Finset.sum_nonneg fun _ _ => sq_nonneg _)] at h5
            exact h5.le
      _ = ε/2 * ‖x‖ := mul_comm _ _
  exact isCompactOperator_of_tendsto ht (Eventually.of_forall hc)

theorem eigenbasis (T : E →L[ℝ] E) (hT : IsCompactOperator T) (hs : (T : E →ₗ[ℝ] E).IsSymmetric) :
    ∃ (ι : Type) (b : HilbertBasis ι ℝ E) (lam : ι → ℝ), ∀ j, T (b j) = lam j • b j := by
  have hV := hs.orthogonalFamily_eigenspaces
  let V (m : ℝ) := Module.End.eigenspace (T : E →ₗ[ℝ] E) m
  have hcl : ∀ m, IsClosed (V m : Set E) := fun m => by
    have h1 : (V m : Set E) = {x | T x = m • x} := by
      ext x
      change x ∈ Module.End.eigenspace (T : E →ₗ[ℝ] E) m ↔ _
      rw [Module.End.mem_eigenspace_iff]; rfl
    rw [h1]; exact isClosed_eq T.continuous (continuous_const_smul m)
  haveI hco : ∀ m, CompleteSpace (V m) := fun m => (hcl m).completeSpace_coe
  have hex : ∀ m, ∃ (w : Set (V m)) (b : HilbertBasis w ℝ (V m)), ⇑b = ((↑) : w → V m) := fun m =>
    exists_hilbertBasis ℝ (V m)
  choose w bb hbb using hex
  let v : (Σ m, w m) → E := fun a => ((bb a.1 a.2 : V a.1) : E)
  have hv : Orthonormal ℝ v := hV.orthonormal_sigma_orthonormal fun m => (bb m).orthonormal
  have hbot : (Submodule.span ℝ (range v))ᗮ = ⊥ := by
    rw [eq_bot_iff, ← ContinuousLinearMap.orthogonalComplement_iSup_eigenspaces_eq_bot hT hs]
    intro x hx
    rw [Submodule.mem_orthogonal] at hx ⊢
    have key : ∀ m, ∀ y : V m, ⟪x, (y:E)⟫_ℝ = 0 := by
      intro m y
      have h1 := (bb m).hasSum_repr y
      have h2 := h1.mapL ((innerSL ℝ x).comp (V m).subtypeL)
      have h3 : ∀ i, ((innerSL ℝ x).comp (V m).subtypeL) ((bb m).repr y i • bb m i) = 0 := by
        intro i
        have h4 := hx (v ⟨m, i⟩) (Submodule.subset_span ⟨⟨m, i⟩, rfl⟩)
        rw [map_smul]
        have h5 : ((innerSL ℝ x).comp (V m).subtypeL) (bb m i) = 0 := by
          change ⟪x, v ⟨m, i⟩⟫_ℝ = 0
          rw [real_inner_comm]; exact h4
        rw [h5, smul_zero]
      simp only [h3] at h2
      exact (h2.unique hasSum_zero)
    intro u hu
    refine Submodule.iSup_induction _ (motive := fun u => ⟪u, x⟫_ℝ = 0) hu (fun m y hy => ?_) (inner_zero_left _)
      fun y z hy hz => ?_
    · rw [real_inner_comm]; exact key m ⟨y, hy⟩
    · rw [inner_add_left, hy, hz, add_zero]
  refine ⟨_, HilbertBasis.mkOfOrthogonalEqBot hv hbot, fun a => a.1, fun a => ?_⟩
  rw [HilbertBasis.coe_mkOfOrthogonalEqBot]
  exact Module.End.mem_eigenspace_iff.1 (bb a.1 a.2).2

omit [CompleteSpace E] in
theorem countable_basis [SecondCountableTopology E] {ι : Type} (b : HilbertBasis ι ℝ E) : Countable ι := by
  have h : (univ : Set ι).PairwiseDisjoint fun j => Metric.ball (b j) (1/2) := by
    intro i _ j _ hij
    refine Metric.ball_disjoint_ball ?_
    have h1 : ‖b i - b j‖^2 = 2 := by
      rw [norm_sub_sq_real, b.orthonormal.1 i, b.orthonormal.1 j, b.orthonormal.2 hij]; norm_num
    rw [dist_eq_norm]; nlinarith [norm_nonneg (b i - b j)]
  exact countable_univ_iff.1 (h.countable_of_isOpen (fun _ _ => Metric.isOpen_ball) fun _ _ =>
    Metric.nonempty_ball.2 (by norm_num))
end HS

/-! ### Kernels -/
variable {Ω : Type} [MeasurableSpace Ω]

/-- A bounded measurable symmetric kernel of positive type. -/
structure GoodKernel (μ : Measure Ω) (k : Ω → Ω → ℝ) (C : ℝ) : Prop where
  meas : StronglyMeasurable (Function.uncurry k)
  bound : ∀ u v, |k u v| ≤ C
  symm : ∀ u v, k u v = k v u
  pos : ∀ f : Ω → ℝ, Integrable f μ → 0 ≤ ∫ u, ∫ v, f u * k u v * f v ∂μ ∂μ

/-- The operator with the kernel `k`, on functions. -/
def op (μ : Measure Ω) (k : Ω → Ω → ℝ) (f : Ω → ℝ) (u : Ω) : ℝ := ∫ v, k u v * f v ∂μ

/-- The integral over closed chains of `n+2` kernels. -/
def loop (μ : Measure Ω) (k : Ω → Ω → ℝ) (n : ℕ) : ℝ := ∫ u, ((op μ k)^[n+1] fun w => k w u) u ∂μ

variable {μ : Measure Ω} [IsProbabilityMeasure μ] {k : Ω → Ω → ℝ} {C : ℝ}

theorem prob_integrable {f : Ω → ℝ} (hf : StronglyMeasurable f) {c : ℝ} (hb : ∀ u, |f u| ≤ c) : Integrable f μ :=
  (MemLp.of_bound hf.aestronglyMeasurable c (Eventually.of_forall hb) : MemLp f 1 μ).integrable le_rfl

theorem abs_integral_le {f : Ω → ℝ} {c : ℝ} (hb : ∀ u, |f u| ≤ c) : |∫ u, f u ∂μ| ≤ c := by
  have h := norm_integral_le_of_norm_le_const (μ := μ) (f := f) (C := c) (Eventually.of_forall hb)
  simpa using h

/-- The kernels of the powers. -/
theorem iterate_kernel (h : GoodKernel μ k C) (n : ℕ) :
    StronglyMeasurable (Function.uncurry fun u w => ((op μ k)^[n] fun w => k w u) w) ∧
      ∀ u w, |((op μ k)^[n] fun w => k w u) w| ≤ C^(n+1) := by
  induction n with
  | zero =>
    refine ⟨h.meas.comp_measurable measurable_swap, fun u w => ?_⟩
    simpa using h.bound w u
  | succ n ih =>
    have e : ∀ u w, ((op μ k)^[n+1] fun w => k w u) w = ∫ z, k w z * ((op μ k)^[n] fun w => k w u) z ∂μ := by
      intro u w
      rw [Function.iterate_succ', Function.comp]; rfl
    constructor
    · have h1 : StronglyMeasurable (Function.uncurry fun (p : Ω × Ω) (z : Ω) =>
          k p.2 z * ((op μ k)^[n] fun w => k w p.1) z) := by
        refine StronglyMeasurable.mul ?_ ?_
        · exact h.meas.comp_measurable ((measurable_snd.comp measurable_fst).prodMk measurable_snd)
        · exact ih.1.comp_measurable ((measurable_fst.comp measurable_fst).prodMk measurable_snd)
      have h2 := h1.integral_prod_right (ν := μ)
      convert h2 using 1
      funext p
      exact e p.1 p.2
    · intro u w
      rw [e]
      refine abs_integral_le fun z => ?_
      rw [abs_mul, pow_succ' C (n+1)]
      exact mul_le_mul (h.bound w z) (ih.2 u z) (abs_nonneg _) ((abs_nonneg _).trans (h.bound w z))

/-- **The trace formula.** -/
theorem trace_formula [MeasurableSpace.CountablyGenerated Ω] (h : GoodKernel μ k C) :
    ∃ (ι : Type) (lam : ι → ℝ), (∀ j, 0 ≤ lam j) ∧ (Summable fun j => lam j ^ 2) ∧
      ∀ n : ℕ, HasSum (fun j => lam j ^ (n+2)) (loop μ k n) := by
  haveI : Nonempty Ω := nonempty_of_isProbabilityMeasure μ
  have hC : 0 ≤ C := (abs_nonneg _).trans (h.bound (Classical.arbitrary Ω) (Classical.arbitrary Ω))
  -- the sections of bounded kernels as elements of L²
  have hmem : ∀ {g : Ω → Ω → ℝ} {c : ℝ}, StronglyMeasurable (Function.uncurry g) → (∀ u v, |g u v| ≤ c) →
      ∀ u, MemLp (g u) 2 μ := fun hg hc u =>
    MemLp.of_bound (hg.comp_measurable measurable_prodMk_left).aestronglyMeasurable _ (Eventually.of_forall (hc u))
  let H := Lp ℝ 2 μ
  let sec (u : Ω) : H := (hmem h.meas h.bound u).toLp (k u)
  have hsec : ∀ u, sec u =ᵐ[μ] k u := fun u => MemLp.coeFn_toLp _
  have hin : ∀ f g : H, ⟪f, g⟫_ℝ = ∫ v, f v * g v ∂μ := fun f g => by
    rw [L2.inner_def]
    exact integral_congr_ae (Eventually.of_forall fun v => by simp [mul_comm])
  have hsecN : ∀ u, ‖sec u‖ ≤ C := by
    intro u
    have h1 := Lp.norm_le_of_ae_bound (f := sec u) hC (by
      filter_upwards [hsec u] with v hv
      rw [hv]; exact h.bound u v)
    simpa [measureUnivNNReal] using h1
  -- the operator
  let ps (f : H) (u : Ω) : ℝ := ⟪sec u, f⟫_ℝ
  have hps : ∀ f u, ps f u = ∫ v, k u v * f v ∂μ := fun f u => by
    change ⟪sec u, f⟫_ℝ = _
    rw [hin]
    refine integral_congr_ae ?_
    filter_upwards [hsec u] with v hv
    rw [hv]
  have hpsm : ∀ f, StronglyMeasurable (ps f) := by
    intro f
    have h1 : StronglyMeasurable (Function.uncurry fun (u v : Ω) => k u v * f v) :=
      h.meas.mul ((Lp.stronglyMeasurable f).comp_measurable measurable_snd)
    have h2 := h1.integral_prod_right (ν := μ)
    convert h2 using 1
    funext u; exact hps f u
  have hpsb : ∀ f u, |ps f u| ≤ C * ‖f‖ := fun f u =>
    (abs_real_inner_le_norm _ _).trans (mul_le_mul_of_nonneg_right (hsecN u) (norm_nonneg _))
  have hpm : ∀ f, MemLp (ps f) 2 μ := fun f =>
    MemLp.of_bound (hpsm f).aestronglyMeasurable _ (Eventually.of_forall (hpsb f))
  let T₀ : H →ₗ[ℝ] H :=
    { toFun := fun f => (hpm f).toLp (ps f)
      map_add' := fun f g => by
        rw [← MemLp.toLp_add]
        exact MemLp.toLp_congr _ _ (Eventually.of_forall fun u => inner_add_right _ _ _)
      map_smul' := fun c f => by
        rw [RingHom.id_apply, ← MemLp.toLp_const_smul]
        exact MemLp.toLp_congr _ _ (Eventually.of_forall fun u => real_inner_smul_right _ _ _) }
  have hT₀ : ∀ f, T₀ f =ᵐ[μ] ps f := fun f => MemLp.coeFn_toLp (hpm f)
  let T : H →L[ℝ] H := T₀.mkContinuous C fun f => by
    have h1 := Lp.norm_le_of_ae_bound (f := T₀ f) (mul_nonneg hC (norm_nonneg f)) (by
      filter_upwards [hT₀ f] with v hv
      rw [hv]; exact hpsb f v)
    simpa [measureUnivNNReal] using h1
  have hT : ∀ f, T f =ᵐ[μ] ps f := hT₀
  have hTn : ∀ f, ‖T f‖ ≤ C * ‖f‖ := fun f =>
    (T.le_opNorm f).trans (mul_le_mul_of_nonneg_right (LinearMap.mkContinuous_norm_le _ hC _) (norm_nonneg _))
  have hnorm : ∀ f, ‖T f‖^2 = ∫ u, ps f u ^ 2 ∂μ := by
    intro f
    rw [← real_inner_self_eq_norm_sq, hin]
    refine integral_congr_ae ?_
    filter_upwards [hT f] with v hv
    rw [hv, sq]
  have hfi : ∀ f : H, Integrable f μ := fun f => (Lp.memLp f).integrable one_le_two
  have hsym : (T : H →ₗ[ℝ] H).IsSymmetric := by
    intro f g
    change ⟪T f, g⟫_ℝ = ⟪f, T g⟫_ℝ
    have e1 : ⟪T f, g⟫_ℝ = ∫ u, ∫ v, k u v * f v * g u ∂μ ∂μ := by
      rw [hin]
      refine integral_congr_ae ?_
      filter_upwards [hT f] with u hu
      rw [hu, hps, integral_mul_const]
    have e2 : ⟪f, T g⟫_ℝ = ∫ v, ∫ u, k u v * f v * g u ∂μ ∂μ := by
      rw [hin]
      refine integral_congr_ae ?_
      filter_upwards [hT g] with v hv
      rw [hv, hps, ← integral_const_mul]
      refine integral_congr_ae (Eventually.of_forall fun u => ?_)
      change f v * (k v u * g u) = k u v * f v * g u
      rw [h.symm v u]; ring
    rw [e1, e2]
    refine integral_integral_swap ?_
    refine Integrable.mono' (g := fun z : Ω × Ω => C * (‖g z.1‖ * ‖f z.2‖))
      (((hfi g).norm.mul_prod (hfi f).norm).const_mul C) ?_ (Eventually.of_forall fun z => ?_)
    · exact ((h.meas.mul ((Lp.stronglyMeasurable f).comp_measurable measurable_snd)).mul
        ((Lp.stronglyMeasurable g).comp_measurable measurable_fst)).aestronglyMeasurable
    · change ‖k z.1 z.2 * f z.2 * g z.1‖ ≤ _
      rw [norm_mul, norm_mul, mul_assoc, mul_comm ‖f z.2‖]
      exact mul_le_mul_of_nonneg_right (h.bound _ _) (by positivity)
  -- the Hilbert-Schmidt norm
  have hsq : ∀ f, Integrable (fun u => ps f u ^ 2) μ := fun f =>
    prob_integrable ((hpsm f).pow 2) (c := (C * ‖f‖)^2) fun u => by
      rw [abs_pow]; exact pow_le_pow_left₀ (abs_nonneg _) (hpsb f u) 2
  have hHS : ∀ {ι : Type} (b : HilbertBasis ι ℝ H), Summable fun j => ‖T (b j)‖^2 := by
    intro ι b
    refine summable_of_sum_le (c := C^2) (fun j => sq_nonneg _) fun s => ?_
    simp only [hnorm]
    rw [← integral_finsetSum _ fun j _ => hsq (b j)]
    have h1 : ∀ u, |∑ j ∈ s, ps (b j) u ^ 2| ≤ C^2 := by
      intro u
      rw [abs_of_nonneg (Finset.sum_nonneg fun _ _ => sq_nonneg _)]
      have h2 := b.orthonormal.sum_inner_products_le (sec u) (s := s)
      have h3 : ∑ j ∈ s, ps (b j) u ^ 2 = ∑ j ∈ s, ‖⟪b j, sec u⟫_ℝ‖^2 := by
        refine Finset.sum_congr rfl fun j _ => ?_
        change ⟪sec u, b j⟫_ℝ ^ 2 = _
        rw [real_inner_comm, Real.norm_eq_abs, sq_abs]
      rw [h3]
      exact h2.trans (pow_le_pow_left₀ (norm_nonneg _) (hsecN u) 2)
    exact (le_abs_self _).trans (abs_integral_le h1)
  obtain ⟨w, b₀, -⟩ := exists_hilbertBasis ℝ H
  have hcomp : IsCompactOperator T := compact_of_hs b₀ T (hHS b₀)
  obtain ⟨ι, b, lam, hb⟩ := eigenbasis T hcomp hsym
  haveI : Fact ((2:ℝ≥0∞) ≠ ∞) := ⟨by norm_num⟩
  haveI : SecondCountableTopology H := Lp.SecondCountableTopology
  haveI : Countable ι := countable_basis b
  have hlam : ∀ j, ‖T (b j)‖^2 = lam j ^ 2 := fun j => by
    rw [hb, norm_smul, b.orthonormal.1 j, mul_one, Real.norm_eq_abs, sq_abs]
  have hlC : ∀ j, |lam j| ≤ C := fun j => by
    have h1 := hTn (b j)
    rw [hb, norm_smul, b.orthonormal.1 j, mul_one, mul_one] at h1
    exact h1
  have hpos : ∀ j, 0 ≤ lam j := by
    intro j
    have h1 : lam j = ⟪b j, T (b j)⟫_ℝ := by
      rw [hb, real_inner_smul_right, real_inner_self_eq_norm_sq, b.orthonormal.1 j]; norm_num
    have h2 := h.pos (b j) (hfi (b j))
    rw [h1, hin]
    convert h2 using 1
    refine integral_congr_ae ?_
    filter_upwards [hT (b j)] with u hu
    rw [hu, hps, ← integral_const_mul]
    exact integral_congr_ae (Eventually.of_forall fun v => by simp only [mul_assoc])
  have hsum2 : Summable fun j => lam j ^ 2 := by
    simpa only [hlam] using hHS b
  have hae : ∀ j, ps (b j) =ᵐ[μ] fun u => lam j * b j u := by
    intro j
    have h1 : (T (b j) : H) =ᵐ[μ] fun u => lam j * b j u := by
      rw [hb]
      filter_upwards [Lp.coeFn_smul (lam j) (b j)] with u hu
      rw [hu]; rfl
    exact (hT (b j)).symm.trans h1
  refine ⟨ι, lam, hpos, hsum2, fun n => ?_⟩
  -- the coefficients of the kernels of the powers
  have hcoef : ∀ (n : ℕ) (j : ι) (u : Ω), ∫ z, b j z * ((op μ k)^[n] fun w => k w u) z ∂μ = lam j ^ n * ps (b j) u := by
    intro n j
    induction n with
    | zero =>
      intro u
      rw [pow_zero, one_mul, hps]
      refine integral_congr_ae (Eventually.of_forall fun z => ?_)
      change b j z * k z u = k u z * b j z
      rw [h.symm z u, mul_comm]
    | succ n ih =>
      intro u
      obtain ⟨m1, m2⟩ := iterate_kernel h n
      set P : Ω → ℝ := (op μ k)^[n] fun w => k w u with hP
      have mP : StronglyMeasurable P := m1.comp_measurable measurable_prodMk_left
      have bP : ∀ z, |P z| ≤ C^(n+1) := m2 u
      have e0 : ∀ z, ((op μ k)^[n+1] fun w => k w u) z = ∫ w, k z w * P w ∂μ := by
        intro z
        rw [Function.iterate_succ', Function.comp]; rfl
      calc ∫ z, b j z * ((op μ k)^[n+1] fun w => k w u) z ∂μ
          = ∫ z, ∫ w, b j z * (k z w * P w) ∂μ ∂μ := by
            refine integral_congr_ae (Eventually.of_forall fun z => ?_)
            change b j z * ((op μ k)^[n+1] fun w => k w u) z = ∫ w, b j z * (k z w * P w) ∂μ
            rw [e0, integral_const_mul]
        _ = ∫ w, ∫ z, b j z * (k z w * P w) ∂μ ∂μ := by
            refine integral_integral_swap ?_
            refine Integrable.mono' (g := fun z : Ω × Ω => ‖b j z.1‖ * (C * C^(n+1)))
              (((hfi (b j)).norm.comp_fst μ).mul_const _) ?_ (Eventually.of_forall fun z => ?_)
            · exact (((Lp.stronglyMeasurable (b j)).comp_measurable measurable_fst).mul
                (h.meas.mul (mP.comp_measurable measurable_snd))).aestronglyMeasurable
            · change ‖b j z.1 * (k z.1 z.2 * P z.2)‖ ≤ _
              rw [norm_mul, norm_mul]
              exact mul_le_mul_of_nonneg_left (mul_le_mul (h.bound _ _) (bP _) (abs_nonneg _) hC) (norm_nonneg _)
        _ = ∫ w, ps (b j) w * P w ∂μ := by
            refine integral_congr_ae (Eventually.of_forall fun w => ?_)
            change ∫ z, b j z * (k z w * P w) ∂μ = ps (b j) w * P w
            rw [hps, ← integral_mul_const]
            refine integral_congr_ae (Eventually.of_forall fun z => ?_)
            change b j z * (k z w * P w) = k w z * b j z * P w
            rw [h.symm z w]; ring
        _ = ∫ w, lam j * (b j w * P w) ∂μ := by
            refine integral_congr_ae ?_
            filter_upwards [hae j] with w hw
            rw [hw]; ring
        _ = _ := by rw [integral_const_mul, ih u, pow_succ]; ring
  -- the diagonal of the kernel of the power n+2
  obtain ⟨m1, m2⟩ := iterate_kernel h n
  have hdiag : ∀ u, HasSum (fun j => lam j ^ n * ps (b j) u ^ 2) (((op μ k)^[n+1] fun w => k w u) u) := by
    intro u
    let q : H := (hmem m1 m2 u).toLp _
    have hq : q =ᵐ[μ] (op μ k)^[n] fun w => k w u := MemLp.coeFn_toLp _
    have h1 := b.hasSum_inner_mul_inner (sec u) q
    have h2 : ⟪sec u, q⟫_ℝ = ((op μ k)^[n+1] fun w => k w u) u := by
      rw [hin, Function.iterate_succ', Function.comp]
      refine integral_congr_ae ?_
      filter_upwards [hsec u, hq] with v h3 h4
      rw [h3, h4]
    have h6 : (fun j => ⟪sec u, b j⟫_ℝ * ⟪b j, q⟫_ℝ) = fun j => lam j ^ n * ps (b j) u ^ 2 := by
      funext j
      have h5 : ⟪b j, q⟫_ℝ = lam j ^ n * ps (b j) u := by
        rw [hin, ← hcoef n j u]
        refine integral_congr_ae ?_
        filter_upwards [hq] with v h4
        rw [h4]
      rw [h5]
      change ps (b j) u * _ = _
      ring
    rw [h2, h6] at h1
    exact h1
  have hint : ∀ j, ∫ u, lam j ^ n * ps (b j) u ^ 2 ∂μ = lam j ^ (n+2) := fun j => by
    rw [integral_const_mul, ← hnorm, hlam, pow_add]
  have hF := hasSum_integral_of_summable_integral_norm (μ := μ) (F := fun j u => lam j ^ n * ps (b j) u ^ 2)
    (fun j => (hsq (b j)).const_mul _) (by
      have e1 : ∀ j, ∫ u, ‖lam j ^ n * ps (b j) u ^ 2‖ ∂μ = lam j ^ (n+2) := by
        intro j
        rw [← hint j]
        refine integral_congr_ae (Eventually.of_forall fun u => ?_)
        change ‖lam j ^ n * ps (b j) u ^ 2‖ = _
        rw [Real.norm_eq_abs, abs_of_nonneg (mul_nonneg (pow_nonneg (hpos j) n) (sq_nonneg _))]
      simp only [e1]
      refine Summable.of_nonneg_of_le (fun j => pow_nonneg (hpos j) _) (fun j => ?_) (hsum2.mul_left (C^n))
      rw [pow_add]
      exact mul_le_mul_of_nonneg_right (pow_le_pow_left₀ (hpos j) ((le_abs_self _).trans (hlC j)) n) (sq_nonneg _))
  simp only [hint] at hF
  have e : loop μ k n = ∫ u, ∑' j, lam j ^ n * ps (b j) u ^ 2 ∂μ :=
    integral_congr_ae (Eventually.of_forall fun u => (hdiag u).tsum_eq.symm)
  rw [e]
  exact hF
end YMR110x
#print axioms YMR110x.trace_formula
