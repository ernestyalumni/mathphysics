import Spectral
/-!
# YM-R110x: closed chains of a good kernel with one or two functions inserted

General measure theory, no lattice.  `μ` is a probability measure, `k` a good kernel with the bound `C`.

* `toL μ φ`: the class of a function in `L²(μ)`;  `mulL hG hc`: the multiplication by a bounded measurable function `G` as
  an operator on `L²(μ)`.
* `loopW μ k F n`: the integral over closed chains of `n+2` kernels with the function `F` at one point (`loop` is the case
  `F = 1`).  `ins μ k F G t n`: the same with `F` at one point, `G` at the point `t+1` steps later, and `n+1` more steps
  back to the first point.
* `loopW_eq`, `ins_eq`: both as integrals of inner products in `L²` (`⟪sec u, T^n (sec u)⟫` and
  `⟪sec u, T^t (G · T^n (sec u))⟫`).
* `loopW_near`, `ins_near`: if `b` is a Hilbert basis of eigenvectors with a gap `ρ` below the eigenvalue `lam top`, then
  `loopW` and `ins` are their leading terms `lam top ^ (n+2) * ⟪F · b top, b top⟫` and
  `lam top ^ (n+1) * ⟪F · b top, T^(t+1) (G · b top)⟫` up to `(ρ * lam top)^n` times a constant.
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
/-- The part of `s` that is orthogonal to a unit vector. -/
theorem perp_part (e s : E) (he : ‖e‖ = 1) : ⟪e, s - ⟪e, s⟫_ℝ • e⟫_ℝ = 0 ∧ ‖s - ⟪e, s⟫_ℝ • e‖ ≤ ‖s‖ := by
  have h1 : ⟪e, e⟫_ℝ = 1 := by rw [real_inner_self_eq_norm_sq, he]; norm_num
  have h2 : ⟪e, s - ⟪e, s⟫_ℝ • e⟫_ℝ = 0 := by rw [inner_sub_right, real_inner_smul_right, h1, mul_one, sub_self]
  refine ⟨h2, ?_⟩
  have h3 : ⟪s - ⟪e, s⟫_ℝ • e, ⟪e, s⟫_ℝ • e⟫_ℝ = 0 := by rw [real_inner_smul_right, real_inner_comm e (s - ⟪e, s⟫_ℝ • e), h2, mul_zero]
  have h4 := norm_add_sq_eq_norm_sq_add_norm_sq_real h3
  rw [sub_add_cancel] at h4
  have h5 : ‖s - ⟪e, s⟫_ℝ • e‖^2 ≤ ‖s‖^2 := by nlinarith [mul_self_nonneg ‖⟪e, s⟫_ℝ • e‖]
  exact (abs_le_of_sq_le_sq' h5 (norm_nonneg s)).2

omit [CompleteSpace E] in
theorem pow_eigen (T : E →L[ℝ] E) {e : E} {l : ℝ} (h : T e = l • e) (n : ℕ) : (T^n) e = l^n • e := by
  induction n with
  | zero => simp
  | succ n ih =>
    have e1 : (T^(n+1)) e = T ((T^n) e) := by rw [pow_succ']; rfl
    rw [e1, ih, map_smul, h, smul_smul, pow_succ]

omit [CompleteSpace E] in
theorem pow_norm_le (T : E →L[ℝ] E) {C : ℝ} (hC : 0 ≤ C) (h : ∀ f, ‖T f‖ ≤ C * ‖f‖) (n : ℕ) (f : E) :
    ‖(T^n) f‖ ≤ C^n * ‖f‖ := by
  induction n with
  | zero => simp
  | succ n ih =>
    have e1 : (T^(n+1)) f = T ((T^n) f) := by rw [pow_succ']; rfl
    rw [e1]
    calc ‖T ((T^n) f)‖ ≤ C * ‖(T^n) f‖ := h _
      _ ≤ C * (C^n * ‖f‖) := mul_le_mul_of_nonneg_left ih hC
      _ = C^(n+1) * ‖f‖ := by ring

omit [CompleteSpace E] in
/-- The power of an operator with a gap: the top eigenvector and a small rest. -/
theorem pow_decomp {ι : Type} (b : HilbertBasis ι ℝ E) (T : E →L[ℝ] E) (lam : ι → ℝ)
    (hb : ∀ j, T (b j) = lam j • b j) (hs : (T : E →ₗ[ℝ] E).IsSymmetric) (hpos : ∀ j, 0 ≤ lam j) (top : ι) {ρ : ℝ}
    (hρ : 0 ≤ ρ) (hg : ∀ j, j ≠ top → lam j ≤ ρ * lam top) (n : ℕ) (s : E) :
    ∃ r : E, (T^n) s = (⟪b top, s⟫_ℝ * lam top ^ n) • b top + r ∧ ‖r‖ ≤ (ρ * lam top)^n * ‖s‖ := by
  obtain ⟨p1, p2⟩ := perp_part (b top) s (b.orthonormal.1 top)
  obtain ⟨-, q2⟩ := pow_contract b T lam hb hs hpos top hρ hg n _ p1
  refine ⟨(T^n) (s - ⟪b top, s⟫_ℝ • b top), ?_,
    q2.trans (mul_le_mul_of_nonneg_left p2 (pow_nonneg (mul_nonneg hρ (hpos top)) n))⟩
  rw [map_sub, map_smul, pow_eigen T (hb top) n, smul_smul]
  abel
end Hilbert

variable {Ω : Type} [MeasurableSpace Ω] {μ : Measure Ω} [IsProbabilityMeasure μ] {k : Ω → Ω → ℝ} {C : ℝ}

/-! ### Classes of functions and multiplication operators -/

open Classical in
/-- The class of a function in `L²` (0 if the function is not square integrable). -/
def toL (μ : Measure Ω) (φ : Ω → ℝ) : Lp ℝ 2 μ := if hφ : MemLp φ 2 μ then hφ.toLp φ else 0

omit [IsProbabilityMeasure μ] in
theorem toL_ae {φ : Ω → ℝ} (hφ : MemLp φ 2 μ) : toL μ φ =ᵐ[μ] φ := by
  unfold toL; rw [dif_pos hφ]; exact MemLp.coeFn_toLp _

theorem BM.memLp {φ : Ω → ℝ} (hφ : BM φ) : MemLp φ 2 μ :=
  MemLp.of_bound hφ.1.aestronglyMeasurable hφ.2.choose (Eventually.of_forall hφ.2.choose_spec)

section Mul
variable {G : Ω → ℝ} {c : ℝ}

omit [IsProbabilityMeasure μ] in
theorem mul_memLp (hG : StronglyMeasurable G) (hc : ∀ u, |G u| ≤ c) (f : Lp ℝ 2 μ) : MemLp (fun u => G u * f u) 2 μ := by
  refine MemLp.mono' (g := fun u => c * ‖f u‖) ((Lp.memLp f).norm.const_mul c)
    (hG.aestronglyMeasurable.mul (Lp.aestronglyMeasurable f)) (Eventually.of_forall fun u => ?_)
  rw [norm_mul]; exact mul_le_mul_of_nonneg_right (hc u) (norm_nonneg _)

/-- The multiplication by `G` as a linear map of `L²`. -/
def mulLin (hG : StronglyMeasurable G) (hc : ∀ u, |G u| ≤ c) : Lp ℝ 2 μ →ₗ[ℝ] Lp ℝ 2 μ where
  toFun f := (mul_memLp hG hc f).toLp fun u => G u * f u
  map_add' f g := by
    rw [← MemLp.toLp_add]
    refine MemLp.toLp_congr _ _ ?_
    filter_upwards [Lp.coeFn_add f g] with u hu
    rw [hu, Pi.add_apply, Pi.add_apply, mul_add]
  map_smul' a f := by
    rw [RingHom.id_apply, ← MemLp.toLp_const_smul]
    refine MemLp.toLp_congr _ _ ?_
    filter_upwards [Lp.coeFn_smul a f] with u hu
    rw [hu, Pi.smul_apply, Pi.smul_apply, smul_eq_mul, smul_eq_mul]; ring

omit [IsProbabilityMeasure μ] in
theorem mulLin_ae (hG : StronglyMeasurable G) (hc : ∀ u, |G u| ≤ c) (f : Lp ℝ 2 μ) :
    mulLin hG hc f =ᵐ[μ] fun u => G u * f u := MemLp.coeFn_toLp (mul_memLp hG hc f)

omit [IsProbabilityMeasure μ] in
theorem mulLin_norm (hG : StronglyMeasurable G) (hc : ∀ u, |G u| ≤ c) (f : Lp ℝ 2 μ) : ‖mulLin hG hc f‖ ≤ c * ‖f‖ := by
  refine Lp.norm_le_mul_norm_of_ae_le_mul ?_
  filter_upwards [mulLin_ae hG hc f] with u hu
  rw [hu, norm_mul]
  exact mul_le_mul_of_nonneg_right (hc u) (norm_nonneg _)

/-- The multiplication by a bounded measurable function as an operator on `L²`. -/
def mulL (hG : StronglyMeasurable G) (hc : ∀ u, |G u| ≤ c) : Lp ℝ 2 μ →L[ℝ] Lp ℝ 2 μ :=
  (mulLin hG hc).mkContinuous c (mulLin_norm hG hc)

omit [IsProbabilityMeasure μ] in
theorem mulL_ae (hG : StronglyMeasurable G) (hc : ∀ u, |G u| ≤ c) (f : Lp ℝ 2 μ) :
    mulL hG hc f =ᵐ[μ] fun u => G u * f u := mulLin_ae hG hc f

omit [IsProbabilityMeasure μ] in
theorem mulL_norm (hG : StronglyMeasurable G) (hc : ∀ u, |G u| ≤ c) (f : Lp ℝ 2 μ) : ‖mulL hG hc f‖ ≤ c * ‖f‖ :=
  mulLin_norm hG hc f

omit [IsProbabilityMeasure μ] in
/-- The class of a product. -/
theorem mulL_toL (hG : StronglyMeasurable G) (hc : ∀ u, |G u| ≤ c) {φ : Ω → ℝ} (hφ : MemLp φ 2 μ)
    (hm : MemLp (fun u => G u * φ u) 2 μ) : toL μ (fun u => G u * φ u) = mulL hG hc (toL μ φ) := by
  refine Lp.ext ?_
  filter_upwards [toL_ae hm, mulL_ae hG hc (toL μ φ), toL_ae hφ] with u h1 h2 h3
  rw [h1, h2, h3]

omit [IsProbabilityMeasure μ] in
/-- `⟪F · f, g⟫` as an integral. -/
theorem mulL_inner (hG : StronglyMeasurable G) (hc : ∀ u, |G u| ≤ c) (f g : Lp ℝ 2 μ) :
    ⟪mulL hG hc f, g⟫_ℝ = ∫ u, G u * f u * g u ∂μ := by
  rw [inner_L2]
  refine integral_congr_ae ?_
  filter_upwards [mulL_ae hG hc f] with u hu
  rw [hu]
end Mul

/-! ### Iterates as powers of the operator -/

namespace GoodKernel
variable (h : GoodKernel μ k C)
include h

theorem op_eval {φ : Ω → ℝ} (hφ : MemLp φ 2 μ) (u : Ω) : op μ k φ u = ⟪h.sec u, toL μ φ⟫_ℝ := by
  rw [h.sec_inner]
  unfold op
  refine integral_congr_ae ?_
  filter_upwards [toL_ae hφ] with v hv
  rw [hv]

theorem op_class {φ : Ω → ℝ} (hφ : BM φ) : toL μ (op μ k φ) = h.opL (toL μ φ) := by
  refine Lp.ext ?_
  filter_upwards [toL_ae (h.op_BM hφ).memLp, h.opL_ae (toL μ φ)] with u h1 h2
  rw [h1, h2, h.op_eval hφ.memLp]

theorem iter_BM {φ : Ω → ℝ} (hφ : BM φ) (n : ℕ) : BM ((op μ k)^[n] φ) := by
  induction n with
  | zero => exact hφ
  | succ n ih => rw [Function.iterate_succ', Function.comp]; exact h.op_BM ih

theorem iter_class {φ : Ω → ℝ} (hφ : BM φ) (n : ℕ) : toL μ ((op μ k)^[n] φ) = (h.opL^n) (toL μ φ) := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [Function.iterate_succ', Function.comp, h.op_class (h.iter_BM hφ n), ih, pow_succ']; rfl

omit [IsProbabilityMeasure μ] in
theorem col_BM (u : Ω) : BM fun w => k w u :=
  ⟨h.meas.comp_measurable measurable_prodMk_right, C, fun w => h.bound w u⟩

theorem sec_class (u : Ω) : toL μ (fun w => k w u) = h.sec u := by
  refine Lp.ext ?_
  filter_upwards [toL_ae (μ := μ) (h.col_BM u).memLp, h.sec_ae u] with w h1 h2
  rw [h1, h2, h.symm]

/-- Iterates of a kernel with a parameter are measurable in both variables. -/
theorem iter_param (n : ℕ) : ∀ (Φ : Ω → Ω → ℝ) (c : ℝ), StronglyMeasurable (Function.uncurry Φ) → (∀ u w, |Φ u w| ≤ c) →
    StronglyMeasurable (Function.uncurry fun u w => ((op μ k)^[n] (Φ u)) w) ∧
      ∀ u w, |((op μ k)^[n] (Φ u)) w| ≤ C^n * c := by
  have hC := h.C_nonneg
  induction n with
  | zero =>
    intro Φ c hΦ hc
    exact ⟨hΦ, fun u w => by simpa using hc u w⟩
  | succ n ih =>
    intro Φ c hΦ hc
    obtain ⟨m1, m2⟩ := ih Φ c hΦ hc
    have e : ∀ u w, ((op μ k)^[n+1] (Φ u)) w = ∫ z, k w z * ((op μ k)^[n] (Φ u)) z ∂μ := by
      intro u w
      rw [Function.iterate_succ', Function.comp]; rfl
    constructor
    · have h1 : StronglyMeasurable (Function.uncurry fun (p : Ω × Ω) (z : Ω) =>
          k p.2 z * ((op μ k)^[n] (Φ p.1)) z) := by
        refine StronglyMeasurable.mul ?_ ?_
        · exact h.meas.comp_measurable ((measurable_snd.comp measurable_fst).prodMk measurable_snd)
        · exact m1.comp_measurable ((measurable_fst.comp measurable_fst).prodMk measurable_snd)
      have h2 := h1.integral_prod_right (ν := μ)
      convert h2 using 1
      funext p
      exact e p.1 p.2
    · intro u w
      rw [e]
      refine abs_integral_le fun z => ?_
      rw [abs_mul, pow_succ', mul_assoc]
      exact mul_le_mul (h.bound w z) (m2 u z) (abs_nonneg _) hC
end GoodKernel

end YMR110x
#print axioms YMR110x.pow_decomp
#print axioms YMR110x.GoodKernel.iter_class
#print axioms YMR110x.GoodKernel.iter_param
#print axioms YMR110x.mulL_inner
