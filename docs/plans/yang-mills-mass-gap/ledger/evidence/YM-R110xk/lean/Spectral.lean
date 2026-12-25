import Kernels
/-!
# YM-R110x: the operator of a good kernel on L², its eigenvectors, and what a gap gives

`TraceFormula.trace_formula` returns the eigenvalues of the operator of a bounded symmetric kernel of positive type.  Here
the operator itself and its eigenvectors are kept (the construction and the proof are those of `TraceFormula.lean`, with
the local definitions made global):

* `GoodKernel.sec h u`: the section `k u ·` as an element of `L²(μ)`;  `GoodKernel.opL h`: the operator on `L²(μ)`, with
  `(opL f) u = ⟪sec u, f⟫` almost everywhere (`opL_ae`); it is symmetric (`opL_symm`).
* `GoodKernel.eigen`: there are a Hilbert basis `b` of eigenvectors of `opL` and eigenvalues `lam j ≥ 0` with summable
  squares such that `loop μ k n` is the sum of `lam j ^ (n+2)`.  So this family is one of the families of `Criterion.Reads`.
* `contract_of_gap`, `pow_contract`: if all eigenvalues except `lam top` are at most `ρ * lam top`, then
  `‖T^n v‖ ≤ (ρ * lam top)^n * ‖v‖` for every `v` orthogonal to `b top`.
-/
set_option autoImplicit false
set_option maxHeartbeats 400000
noncomputable section
namespace YMR110x
open MeasureTheory Filter Topology Set
open scoped InnerProductSpace ENNReal

section Hilbert
variable {E : Type} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [CompleteSpace E]

omit [CompleteSpace E] in
/-- With a gap, a symmetric operator contracts the complement of the top eigenvector. -/
theorem contract_of_gap {ι : Type} (b : HilbertBasis ι ℝ E) (T : E →L[ℝ] E) (lam : ι → ℝ)
    (hb : ∀ j, T (b j) = lam j • b j) (hs : (T : E →ₗ[ℝ] E).IsSymmetric) (hpos : ∀ j, 0 ≤ lam j) (top : ι) {ρ : ℝ}
    (hρ : 0 ≤ ρ) (hg : ∀ j, j ≠ top → lam j ≤ ρ * lam top) (v : E) (hv : ⟪b top, v⟫_ℝ = 0) :
    ‖T v‖ ≤ ρ * lam top * ‖v‖ := by
  have hc : ∀ j, ⟪T v, b j⟫_ℝ = lam j * ⟪v, b j⟫_ℝ := by
    intro j
    have h1 : ⟪T v, b j⟫_ℝ = ⟪v, T (b j)⟫_ℝ := hs v (b j)
    rw [h1, hb, real_inner_smul_right]
  have h1 := b.hasSum_inner_mul_inner (T v) (T v)
  have h2 := (b.hasSum_inner_mul_inner v v).mul_left ((ρ * lam top)^2)
  have h3 : ∀ j, ⟪T v, b j⟫_ℝ * ⟪b j, T v⟫_ℝ ≤ (ρ * lam top)^2 * (⟪v, b j⟫_ℝ * ⟪b j, v⟫_ℝ) := by
    intro j
    rw [real_inner_comm (T v) (b j), hc, real_inner_comm v (b j)]
    by_cases hj : j = top
    · subst hj
      have hv' : ⟪v, b j⟫_ℝ = 0 := by rw [real_inner_comm]; exact hv
      rw [hv']; simp
    · have h4 : lam j ^ 2 ≤ (ρ * lam top)^2 := pow_le_pow_left₀ (hpos j) (hg j hj) 2
      have h5 : 0 ≤ ⟪v, b j⟫_ℝ ^ 2 := sq_nonneg _
      nlinarith [mul_le_mul_of_nonneg_right h4 h5]
  have h6 := hasSum_le h3 h1 h2
  rw [real_inner_self_eq_norm_sq, real_inner_self_eq_norm_sq] at h6
  have h7 : 0 ≤ ρ * lam top * ‖v‖ := mul_nonneg (mul_nonneg hρ (hpos top)) (norm_nonneg _)
  have h8 : ‖T v‖^2 ≤ (ρ * lam top * ‖v‖)^2 := by rw [mul_pow]; exact h6
  exact (abs_le_of_sq_le_sq' h8 h7).2

omit [CompleteSpace E] in
theorem pow_contract {ι : Type} (b : HilbertBasis ι ℝ E) (T : E →L[ℝ] E) (lam : ι → ℝ)
    (hb : ∀ j, T (b j) = lam j • b j) (hs : (T : E →ₗ[ℝ] E).IsSymmetric) (hpos : ∀ j, 0 ≤ lam j) (top : ι) {ρ : ℝ}
    (hρ : 0 ≤ ρ) (hg : ∀ j, j ≠ top → lam j ≤ ρ * lam top) (n : ℕ) (v : E) (hv : ⟪b top, v⟫_ℝ = 0) :
    ⟪b top, (T^n) v⟫_ℝ = 0 ∧ ‖(T^n) v‖ ≤ (ρ * lam top)^n * ‖v‖ := by
  induction n with
  | zero => simpa using hv
  | succ n ih =>
    have e : (T^(n+1)) v = T ((T^n) v) := by rw [pow_succ']; rfl
    rw [e]
    constructor
    · have h1 : ⟪b top, T ((T^n) v)⟫_ℝ = ⟪T (b top), (T^n) v⟫_ℝ := (hs (b top) ((T^n) v)).symm
      rw [h1, hb, real_inner_smul_left, ih.1, mul_zero]
    · have h2 := contract_of_gap b T lam hb hs hpos top hρ hg ((T^n) v) ih.1
      have h3 : 0 ≤ ρ * lam top := mul_nonneg hρ (hpos top)
      calc ‖T ((T^n) v)‖ ≤ ρ * lam top * ‖(T^n) v‖ := h2
        _ ≤ ρ * lam top * ((ρ * lam top)^n * ‖v‖) := mul_le_mul_of_nonneg_left ih.2 h3
        _ = (ρ * lam top)^(n+1) * ‖v‖ := by ring
end Hilbert

variable {Ω : Type} [MeasurableSpace Ω] {μ : Measure Ω} [IsProbabilityMeasure μ] {k : Ω → Ω → ℝ} {C : ℝ}

omit [IsProbabilityMeasure μ] in
theorem inner_L2 (f g : Lp ℝ 2 μ) : ⟪f, g⟫_ℝ = ∫ v, f v * g v ∂μ := by
  rw [L2.inner_def]
  exact integral_congr_ae (Eventually.of_forall fun v => by simp [mul_comm])

theorem L2_integrable (f : Lp ℝ 2 μ) : Integrable f μ := (Lp.memLp f).integrable one_le_two

namespace GoodKernel
variable (h : GoodKernel μ k C)
include h

theorem C_nonneg : 0 ≤ C := by
  haveI : Nonempty Ω := nonempty_of_isProbabilityMeasure μ
  exact (abs_nonneg _).trans (h.bound (Classical.arbitrary Ω) (Classical.arbitrary Ω))

theorem memLp_sec (u : Ω) : MemLp (k u) 2 μ :=
  MemLp.of_bound (h.meas.comp_measurable measurable_prodMk_left).aestronglyMeasurable C (Eventually.of_forall (h.bound u))

/-- The section of the kernel at `u`, as an element of `L²`. -/
def sec (u : Ω) : Lp ℝ 2 μ := (h.memLp_sec u).toLp (k u)

theorem sec_ae (u : Ω) : h.sec u =ᵐ[μ] k u := MemLp.coeFn_toLp _

theorem sec_norm (u : Ω) : ‖h.sec u‖ ≤ C := by
  have h1 := Lp.norm_le_of_ae_bound (f := h.sec u) h.C_nonneg (by
    filter_upwards [h.sec_ae u] with v hv
    rw [hv]; exact h.bound u v)
  simpa [measureUnivNNReal] using h1

theorem sec_inner (f : Lp ℝ 2 μ) (u : Ω) : ⟪h.sec u, f⟫_ℝ = ∫ v, k u v * f v ∂μ := by
  rw [inner_L2]
  refine integral_congr_ae ?_
  filter_upwards [h.sec_ae u] with v hv
  rw [hv]

theorem sec_inner_meas (f : Lp ℝ 2 μ) : StronglyMeasurable fun u => ⟪h.sec u, f⟫_ℝ := by
  have h1 : StronglyMeasurable (Function.uncurry fun (u v : Ω) => k u v * f v) :=
    h.meas.mul ((Lp.stronglyMeasurable f).comp_measurable measurable_snd)
  have h2 := h1.integral_prod_right (ν := μ)
  convert h2 using 1
  funext u; exact h.sec_inner f u

theorem sec_inner_bound (f : Lp ℝ 2 μ) (u : Ω) : |⟪h.sec u, f⟫_ℝ| ≤ C * ‖f‖ :=
  (abs_real_inner_le_norm _ _).trans (mul_le_mul_of_nonneg_right (h.sec_norm u) (norm_nonneg _))

theorem sec_inner_memLp (f : Lp ℝ 2 μ) : MemLp (fun u => ⟪h.sec u, f⟫_ℝ) 2 μ :=
  MemLp.of_bound (h.sec_inner_meas f).aestronglyMeasurable _ (Eventually.of_forall (h.sec_inner_bound f))

/-- The operator of the kernel as a linear map of `L²`. -/
def lin : Lp ℝ 2 μ →ₗ[ℝ] Lp ℝ 2 μ where
  toFun f := (h.sec_inner_memLp f).toLp fun u => ⟪h.sec u, f⟫_ℝ
  map_add' f g := by
    rw [← MemLp.toLp_add]
    exact MemLp.toLp_congr _ _ (Eventually.of_forall fun u => inner_add_right _ _ _)
  map_smul' c f := by
    rw [RingHom.id_apply, ← MemLp.toLp_const_smul]
    exact MemLp.toLp_congr _ _ (Eventually.of_forall fun u => real_inner_smul_right _ _ _)

theorem lin_ae (f : Lp ℝ 2 μ) : h.lin f =ᵐ[μ] fun u => ⟪h.sec u, f⟫_ℝ := MemLp.coeFn_toLp (h.sec_inner_memLp f)

/-- The operator of the kernel on `L²`. -/
def opL : Lp ℝ 2 μ →L[ℝ] Lp ℝ 2 μ := h.lin.mkContinuous C fun f => by
  have h1 := Lp.norm_le_of_ae_bound (f := h.lin f) (mul_nonneg h.C_nonneg (norm_nonneg f)) (by
    filter_upwards [h.lin_ae f] with v hv
    rw [hv]; exact h.sec_inner_bound f v)
  simpa [measureUnivNNReal] using h1

theorem opL_ae (f : Lp ℝ 2 μ) : h.opL f =ᵐ[μ] fun u => ⟪h.sec u, f⟫_ℝ := h.lin_ae f

theorem opL_norm_le (f : Lp ℝ 2 μ) : ‖h.opL f‖ ≤ C * ‖f‖ :=
  (h.opL.le_opNorm f).trans (mul_le_mul_of_nonneg_right (LinearMap.mkContinuous_norm_le _ h.C_nonneg _) (norm_nonneg _))

theorem opL_normsq (f : Lp ℝ 2 μ) : ‖h.opL f‖^2 = ∫ u, ⟪h.sec u, f⟫_ℝ ^ 2 ∂μ := by
  rw [← real_inner_self_eq_norm_sq, inner_L2]
  refine integral_congr_ae ?_
  filter_upwards [h.opL_ae f] with v hv
  rw [hv, sq]

theorem opL_symm : (h.opL : Lp ℝ 2 μ →ₗ[ℝ] Lp ℝ 2 μ).IsSymmetric := by
  intro f g
  change ⟪h.opL f, g⟫_ℝ = ⟪f, h.opL g⟫_ℝ
  have e1 : ⟪h.opL f, g⟫_ℝ = ∫ u, ∫ v, k u v * f v * g u ∂μ ∂μ := by
    rw [inner_L2]
    refine integral_congr_ae ?_
    filter_upwards [h.opL_ae f] with u hu
    rw [hu, h.sec_inner, integral_mul_const]
  have e2 : ⟪f, h.opL g⟫_ℝ = ∫ v, ∫ u, k u v * f v * g u ∂μ ∂μ := by
    rw [inner_L2]
    refine integral_congr_ae ?_
    filter_upwards [h.opL_ae g] with v hv
    rw [hv, h.sec_inner, ← integral_const_mul]
    refine integral_congr_ae (Eventually.of_forall fun u => ?_)
    change f v * (k v u * g u) = k u v * f v * g u
    rw [h.symm v u]; ring
  rw [e1, e2]
  refine integral_integral_swap ?_
  refine Integrable.mono' (g := fun z : Ω × Ω => C * (‖g z.1‖ * ‖f z.2‖))
    (((L2_integrable g).norm.mul_prod (L2_integrable f).norm).const_mul C) ?_ (Eventually.of_forall fun z => ?_)
  · exact ((h.meas.mul ((Lp.stronglyMeasurable f).comp_measurable measurable_snd)).mul
      ((Lp.stronglyMeasurable g).comp_measurable measurable_fst)).aestronglyMeasurable
  · change ‖k z.1 z.2 * f z.2 * g z.1‖ ≤ _
    rw [norm_mul, norm_mul, mul_assoc, mul_comm ‖f z.2‖]
    exact mul_le_mul_of_nonneg_right (h.bound _ _) (by positivity)

theorem sq_integrable (f : Lp ℝ 2 μ) : Integrable (fun u => ⟪h.sec u, f⟫_ℝ ^ 2) μ :=
  prob_integrable ((h.sec_inner_meas f).pow 2) (c := (C * ‖f‖)^2) fun u => by
    rw [abs_pow]; exact pow_le_pow_left₀ (abs_nonneg _) (h.sec_inner_bound f u) 2

theorem opL_hs {ι : Type} (b : HilbertBasis ι ℝ (Lp ℝ 2 μ)) : Summable fun j => ‖h.opL (b j)‖^2 := by
  refine summable_of_sum_le (c := C^2) (fun j => sq_nonneg _) fun s => ?_
  simp only [h.opL_normsq]
  rw [← integral_finsetSum _ fun j _ => h.sq_integrable (b j)]
  have h1 : ∀ u, |∑ j ∈ s, ⟪h.sec u, b j⟫_ℝ ^ 2| ≤ C^2 := by
    intro u
    rw [abs_of_nonneg (Finset.sum_nonneg fun _ _ => sq_nonneg _)]
    have h2 := b.orthonormal.sum_inner_products_le (h.sec u) (s := s)
    have h3 : ∑ j ∈ s, ⟪h.sec u, b j⟫_ℝ ^ 2 = ∑ j ∈ s, ‖⟪b j, h.sec u⟫_ℝ‖^2 := by
      refine Finset.sum_congr rfl fun j _ => ?_
      rw [real_inner_comm, Real.norm_eq_abs, sq_abs]
    rw [h3]
    exact h2.trans (pow_le_pow_left₀ (norm_nonneg _) (h.sec_norm u) 2)
  exact (le_abs_self _).trans (abs_integral_le h1)

theorem opL_compact : IsCompactOperator h.opL := by
  obtain ⟨w, b₀, -⟩ := exists_hilbertBasis ℝ (Lp ℝ 2 μ)
  exact compact_of_hs b₀ h.opL (h.opL_hs b₀)

/-- **The trace formula with the eigenvectors.** -/
theorem eigen [MeasurableSpace.CountablyGenerated Ω] :
    ∃ (ι : Type) (b : HilbertBasis ι ℝ (Lp ℝ 2 μ)) (lam : ι → ℝ), (∀ j, h.opL (b j) = lam j • b j) ∧
      (∀ j, 0 ≤ lam j) ∧ (Summable fun j => lam j ^ 2) ∧ ∀ n : ℕ, HasSum (fun j => lam j ^ (n+2)) (loop μ k n) := by
  have hC := h.C_nonneg
  obtain ⟨ι, b, lam, hb⟩ := eigenbasis h.opL h.opL_compact h.opL_symm
  haveI : Fact ((2:ℝ≥0∞) ≠ ∞) := ⟨by norm_num⟩
  haveI : SecondCountableTopology (Lp ℝ 2 μ) := Lp.SecondCountableTopology
  haveI : Countable ι := countable_basis b
  have hlam : ∀ j, ‖h.opL (b j)‖^2 = lam j ^ 2 := fun j => by
    rw [hb, norm_smul, b.orthonormal.1 j, mul_one, Real.norm_eq_abs, sq_abs]
  have hlC : ∀ j, |lam j| ≤ C := fun j => by
    have h1 := h.opL_norm_le (b j)
    rw [hb, norm_smul, b.orthonormal.1 j, mul_one, mul_one] at h1
    exact h1
  have hpos : ∀ j, 0 ≤ lam j := by
    intro j
    have h1 : lam j = ⟪b j, h.opL (b j)⟫_ℝ := by
      rw [hb, real_inner_smul_right, real_inner_self_eq_norm_sq, b.orthonormal.1 j]; norm_num
    have h2 := h.pos (b j) (L2_integrable (b j))
    rw [h1, inner_L2]
    convert h2 using 1
    refine integral_congr_ae ?_
    filter_upwards [h.opL_ae (b j)] with u hu
    rw [hu, h.sec_inner, ← integral_const_mul]
    exact integral_congr_ae (Eventually.of_forall fun v => by simp only [mul_assoc])
  have hsum2 : Summable fun j => lam j ^ 2 := by
    simpa only [hlam] using h.opL_hs b
  have hae : ∀ j, (fun u => ⟪h.sec u, b j⟫_ℝ) =ᵐ[μ] fun u => lam j * b j u := by
    intro j
    have h1 : (h.opL (b j) : Lp ℝ 2 μ) =ᵐ[μ] fun u => lam j * b j u := by
      rw [hb]
      filter_upwards [Lp.coeFn_smul (lam j) (b j)] with u hu
      rw [hu]; rfl
    exact (h.opL_ae (b j)).symm.trans h1
  refine ⟨ι, b, lam, hb, hpos, hsum2, fun n => ?_⟩
  -- the coefficients of the kernels of the powers
  have hcoef : ∀ (n : ℕ) (j : ι) (u : Ω),
      ∫ z, b j z * ((op μ k)^[n] fun w => k w u) z ∂μ = lam j ^ n * ⟪h.sec u, b j⟫_ℝ := by
    intro n j
    induction n with
    | zero =>
      intro u
      rw [pow_zero, one_mul, h.sec_inner]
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
              (((L2_integrable (b j)).norm.comp_fst μ).mul_const _) ?_ (Eventually.of_forall fun z => ?_)
            · exact (((Lp.stronglyMeasurable (b j)).comp_measurable measurable_fst).mul
                (h.meas.mul (mP.comp_measurable measurable_snd))).aestronglyMeasurable
            · change ‖b j z.1 * (k z.1 z.2 * P z.2)‖ ≤ _
              rw [norm_mul, norm_mul]
              exact mul_le_mul_of_nonneg_left (mul_le_mul (h.bound _ _) (bP _) (abs_nonneg _) hC) (norm_nonneg _)
        _ = ∫ w, ⟪h.sec w, b j⟫_ℝ * P w ∂μ := by
            refine integral_congr_ae (Eventually.of_forall fun w => ?_)
            change ∫ z, b j z * (k z w * P w) ∂μ = ⟪h.sec w, b j⟫_ℝ * P w
            rw [h.sec_inner, ← integral_mul_const]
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
  have hmem : ∀ u, MemLp ((op μ k)^[n] fun w => k w u) 2 μ := fun u =>
    MemLp.of_bound (m1.comp_measurable measurable_prodMk_left).aestronglyMeasurable _ (Eventually.of_forall (m2 u))
  have hdiag : ∀ u, HasSum (fun j => lam j ^ n * ⟪h.sec u, b j⟫_ℝ ^ 2) (((op μ k)^[n+1] fun w => k w u) u) := by
    intro u
    let q : Lp ℝ 2 μ := (hmem u).toLp _
    have hq : q =ᵐ[μ] (op μ k)^[n] fun w => k w u := MemLp.coeFn_toLp _
    have h1 := b.hasSum_inner_mul_inner (h.sec u) q
    have h2 : ⟪h.sec u, q⟫_ℝ = ((op μ k)^[n+1] fun w => k w u) u := by
      rw [inner_L2, Function.iterate_succ', Function.comp]
      refine integral_congr_ae ?_
      filter_upwards [h.sec_ae u, hq] with v h3 h4
      rw [h3, h4]
    have h6 : (fun j => ⟪h.sec u, b j⟫_ℝ * ⟪b j, q⟫_ℝ) = fun j => lam j ^ n * ⟪h.sec u, b j⟫_ℝ ^ 2 := by
      funext j
      have h5 : ⟪b j, q⟫_ℝ = lam j ^ n * ⟪h.sec u, b j⟫_ℝ := by
        rw [inner_L2, ← hcoef n j u]
        refine integral_congr_ae ?_
        filter_upwards [hq] with v h4
        rw [h4]
      rw [h5]
      ring
    rw [h2, h6] at h1
    exact h1
  have hint : ∀ j, ∫ u, lam j ^ n * ⟪h.sec u, b j⟫_ℝ ^ 2 ∂μ = lam j ^ (n+2) := fun j => by
    rw [integral_const_mul, ← h.opL_normsq, hlam, pow_add]
  have hF := hasSum_integral_of_summable_integral_norm (μ := μ) (F := fun j u => lam j ^ n * ⟪h.sec u, b j⟫_ℝ ^ 2)
    (fun j => (h.sq_integrable (b j)).const_mul _) (by
      have e1 : ∀ j, ∫ u, ‖lam j ^ n * ⟪h.sec u, b j⟫_ℝ ^ 2‖ ∂μ = lam j ^ (n+2) := by
        intro j
        rw [← hint j]
        refine integral_congr_ae (Eventually.of_forall fun u => ?_)
        change ‖lam j ^ n * ⟪h.sec u, b j⟫_ℝ ^ 2‖ = _
        rw [Real.norm_eq_abs, abs_of_nonneg (mul_nonneg (pow_nonneg (hpos j) n) (sq_nonneg _))]
      simp only [e1]
      refine Summable.of_nonneg_of_le (fun j => pow_nonneg (hpos j) _) (fun j => ?_) (hsum2.mul_left (C^n))
      rw [pow_add]
      exact mul_le_mul_of_nonneg_right (pow_le_pow_left₀ (hpos j) ((le_abs_self _).trans (hlC j)) n) (sq_nonneg _))
  simp only [hint] at hF
  have e : loop μ k n = ∫ u, ∑' j, lam j ^ n * ⟪h.sec u, b j⟫_ℝ ^ 2 ∂μ :=
    integral_congr_ae (Eventually.of_forall fun u => (hdiag u).tsum_eq.symm)
  rw [e]
  exact hF

end GoodKernel
end YMR110x
#print axioms YMR110x.GoodKernel.eigen
#print axioms YMR110x.pow_contract
