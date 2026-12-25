import TraceFormula
/-!
# YM-R110yg, part 1: the operator of a bounded symmetric kernel of positive type

General measure theory, no lattice.  `μ` is a probability measure and `k` a kernel with `GoodKernel μ k C` (YM-R110x, `TraceFormula.lean`).

* `KernelOp μ k T`: `T` is a continuous linear operator on `L²(μ)` with `(T f) u = ∫ k u v * f v` for almost every `u`.  There is at most
  one such operator (`KernelOp.unique`).
* **`kernel_operator`**: there is one.  It is symmetric and compact, it has a Hilbert basis of eigenvectors with eigenvalues `lam j ≥ 0`,
  and the sums of the powers of the eigenvalues are the integrals over closed chains of kernels.

The proof of `kernel_operator` is the proof of `trace_formula`, line by line, with one line added and with a longer conclusion: that proof
builds the operator and the basis, and its statement does not mention them.
-/
set_option autoImplicit false
noncomputable section
namespace YMR110x
open MeasureTheory Filter Topology Set
open scoped InnerProductSpace ENNReal

variable {Ω : Type} [MeasurableSpace Ω] {μ : Measure Ω} {k : Ω → Ω → ℝ} {C : ℝ}

/-- `T` is the operator with the kernel `k` on the square integrable functions. -/
def KernelOp (μ : Measure Ω) (k : Ω → Ω → ℝ) (T : Lp ℝ 2 μ →L[ℝ] Lp ℝ 2 μ) : Prop :=
  ∀ f : Lp ℝ 2 μ, T f =ᵐ[μ] fun u => ∫ v, k u v * f v ∂μ

/-- There is at most one operator with a given kernel. -/
theorem KernelOp.unique {T T' : Lp ℝ 2 μ →L[ℝ] Lp ℝ 2 μ} (h : KernelOp μ k T) (h' : KernelOp μ k T') : T = T' :=
  ContinuousLinearMap.ext fun f => Lp.ext ((h f).trans (h' f).symm)

variable [IsProbabilityMeasure μ]

/-- **The operator of a good kernel.**  There is a continuous linear operator `T` on `L²(μ)` with `(T f) u = ∫ k u v * f v` for almost
every `u`.  It is symmetric and compact.  It has a Hilbert basis of eigenvectors with eigenvalues `lam j ≥ 0`, and for every `n` the
integral over closed chains of `n+2` kernels is the sum of the `lam j ^ (n+2)`.  (The proof is the proof of `trace_formula`, which states
only that such numbers exist.) -/
theorem kernel_operator [MeasurableSpace.CountablyGenerated Ω] (h : GoodKernel μ k C) :
    ∃ T : Lp ℝ 2 μ →L[ℝ] Lp ℝ 2 μ, KernelOp μ k T ∧ (∀ f g : Lp ℝ 2 μ, ⟪T f, g⟫_ℝ = ⟪f, T g⟫_ℝ) ∧ IsCompactOperator T ∧
      ∃ (ι : Type) (b : HilbertBasis ι ℝ (Lp ℝ 2 μ)) (lam : ι → ℝ), (∀ j, T (b j) = lam j • b j) ∧ (∀ j, 0 ≤ lam j) ∧
        (Summable fun j => lam j ^ 2) ∧ ∀ n : ℕ, HasSum (fun j => lam j ^ (n+2)) (loop μ k n) := by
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
  have hK : KernelOp μ k T := fun f => (hT f).trans (Eventually.of_forall fun u => hps f u)
  refine ⟨T, hK, fun f g => hsym f g, hcomp, ι, b, lam, hb, hpos, hsum2, fun n => ?_⟩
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
#print axioms YMR110x.KernelOp.unique
#print axioms YMR110x.kernel_operator
