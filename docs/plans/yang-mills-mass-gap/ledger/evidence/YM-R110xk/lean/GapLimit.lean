import Insert
import Criterion
/-!
# YM-R110x: a gap of a good kernel gives the decay of correlations

General measure theory, no lattice.  `μ` is a probability measure, `k` a good kernel.

* `loopW μ k F n`: closed chains of `n+2` kernels with the function `F` at one point (`loop` is the case `F = 1`);
  `loopFG μ k F G t n`: closed chains with `F` at one point, `G` at the point `t+1` steps later, and `n+1` steps back.
* `loopW_near`, `loopFG_near`: with a Hilbert basis of eigenvectors and a gap `ρ` below the eigenvalue `lam top`, both are their
  leading terms up to a constant times `(ρ * lam top)^n`.
* `gap_cluster`: if every family of numbers whose power sums are the closed chains `loop μ k n` has the gap `ρ < 1`, then
  the ratios `loopW / loop` and `loopFG / loop` converge for `n → ∞`, the limit for one function does not depend on the place,
  and the limits satisfy `|c t - f * g| ≤ a * b * ρ ^ t`.
-/
set_option autoImplicit false
set_option maxHeartbeats 800000
noncomputable section
namespace YMR110x
open MeasureTheory Filter Topology Set
open scoped InnerProductSpace ENNReal

variable {Ω : Type} [MeasurableSpace Ω] {μ : Measure Ω} [IsProbabilityMeasure μ] {k : Ω → Ω → ℝ} {C : ℝ}

/-- Closed chains of `n+2` kernels with the function `F` at one point. -/
def loopW (μ : Measure Ω) (k : Ω → Ω → ℝ) (F : Ω → ℝ) (n : ℕ) : ℝ :=
  ∫ u, F u * ((op μ k)^[n+1] fun w => k w u) u ∂μ

/-- Closed chains with `F` at one point, `G` at the point `t+1` steps later, and `n+1` steps back. -/
def loopFG (μ : Measure Ω) (k : Ω → Ω → ℝ) (F G : Ω → ℝ) (t n : ℕ) : ℝ :=
  ∫ u, F u * ((op μ k)^[t+1] fun w => G w * ((op μ k)^[n] fun w' => k w' u) w) u ∂μ

omit [IsProbabilityMeasure μ] in
theorem loopW_one (n : ℕ) : loopW μ k (fun _ => 1) n = loop μ k n := by
  unfold loopW loop; simp only [one_mul]

theorem tendsto_of_near {x : ℕ → ℝ} {A K ρ : ℝ} (hρ0 : 0 ≤ ρ) (hρ1 : ρ < 1) (h : ∀ n, |x n - A| ≤ K * ρ^n) :
    Tendsto x atTop (𝓝 A) := by
  have h1 : Tendsto (fun n => K * ρ^n) atTop (𝓝 0) := by
    have h2 := (tendsto_pow_atTop_nhds_zero_of_lt_one hρ0 hρ1).const_mul K
    simpa using h2
  rw [tendsto_iff_norm_sub_tendsto_zero]
  exact squeeze_zero (fun n => norm_nonneg _) (fun n => by rw [Real.norm_eq_abs]; exact h n) h1

/-- Two sequences with the same geometric growth: the limit of the ratio. -/
theorem ratio_limit {N D : ℕ → ℝ} {l ρ A B K₁ K₂ : ℝ} (hl : 0 < l) (hρ0 : 0 ≤ ρ) (hρ1 : ρ < 1) (hB : B ≠ 0)
    (hN : ∀ n, |N n - l^n * A| ≤ K₁ * (ρ * l)^n) (hD : ∀ n, |D n - l^n * B| ≤ K₂ * (ρ * l)^n) :
    Tendsto (fun n => N n / D n) atTop (𝓝 (A / B)) := by
  have hln : ∀ n : ℕ, 0 < l^n := fun n => pow_pos hl n
  have key : ∀ {X : ℕ → ℝ} {Y K : ℝ}, (∀ n, |X n - l^n * Y| ≤ K * (ρ * l)^n) → Tendsto (fun n => X n / l^n) atTop (𝓝 Y) := by
    intro X Y K hX
    refine tendsto_of_near hρ0 hρ1 (K := K) fun n => ?_
    have e : X n / l^n - Y = (X n - l^n * Y) / l^n := by field_simp
    rw [e, abs_div, abs_of_pos (hln n), div_le_iff₀ (hln n)]
    calc |X n - l^n * Y| ≤ K * (ρ * l)^n := hX n
      _ = K * ρ^n * l^n := by rw [mul_pow]; ring
  have h3 := (key hN).div (key hD) hB
  refine h3.congr fun n => ?_
  change N n / l^n / (D n / l^n) = N n / D n
  field_simp

namespace GoodKernel
variable (h : GoodKernel μ k C)
include h

theorem diag_eq (u : Ω) (n : ℕ) : ((op μ k)^[n+1] fun w => k w u) u = ⟪h.sec u, (h.opL^n) (h.sec u)⟫_ℝ := by
  rw [Function.iterate_succ_apply', h.op_eval (h.iter_BM (h.col_BM u) n).memLp, h.iter_class (h.col_BM u) n, h.sec_class]

theorem loopFG_point {G : Ω → ℝ} {c : ℝ} (hG : StronglyMeasurable G) (hc : ∀ u, |G u| ≤ c) (u : Ω) (t n : ℕ) :
    ((op μ k)^[t+1] fun w => G w * ((op μ k)^[n] fun w' => k w' u) w) u =
      ⟪h.sec u, (h.opL^t) (mulL hG hc ((h.opL^n) (h.sec u)))⟫_ℝ := by
  have hφ := h.iter_BM (h.col_BM u) n
  have hψ : BM fun w => G w * ((op μ k)^[n] fun w' => k w' u) w :=
    ⟨hG.mul hφ.1, c * hφ.2.choose, fun w => by
      rw [abs_mul]
      exact mul_le_mul (hc w) (hφ.2.choose_spec w) (abs_nonneg _) ((abs_nonneg _).trans (hc w))⟩
  rw [Function.iterate_succ_apply', h.op_eval (h.iter_BM hψ t).memLp, h.iter_class hψ t,
    mulL_toL hG hc hφ.memLp hψ.memLp, h.iter_class (h.col_BM u) n, h.sec_class]

theorem eig_ae (f : Lp ℝ 2 μ) (l : ℝ) (hf : h.opL f = l • f) : (fun u => ⟪h.sec u, f⟫_ℝ) =ᵐ[μ] fun u => l * f u := by
  have h1 : (h.opL f : Lp ℝ 2 μ) =ᵐ[μ] fun u => l * f u := by
    rw [hf]
    filter_upwards [Lp.coeFn_smul l f] with u hu
    rw [hu]; rfl
  exact (h.opL_ae f).symm.trans h1

theorem diag_meas (n : ℕ) : StronglyMeasurable fun u => ((op μ k)^[n+1] fun w => k w u) u :=
  (iterate_kernel h (n+1)).1.comp_measurable (measurable_id.prodMk measurable_id)

theorem diag_bound (u : Ω) (n : ℕ) : |((op μ k)^[n+1] fun w => k w u) u| ≤ C^(n+2) := (iterate_kernel h (n+1)).2 u u

section Gap
variable {ι : Type} (b : HilbertBasis ι ℝ (Lp ℝ 2 μ)) (lam : ι → ℝ) (hb : ∀ j, h.opL (b j) = lam j • b j)
  (hpos : ∀ j, 0 ≤ lam j) (top : ι) {ρ : ℝ} (hρ : 0 ≤ ρ) (hg : ∀ j, j ≠ top → lam j ≤ ρ * lam top)
include hb hpos hρ hg

theorem diag_near (u : Ω) (n : ℕ) :
    |⟪h.sec u, (h.opL^n) (h.sec u)⟫_ℝ - lam top ^ n * ⟪h.sec u, b top⟫_ℝ ^ 2| ≤ C^2 * (ρ * lam top)^n := by
  obtain ⟨r, e, hr⟩ := pow_decomp b h.opL lam hb h.opL_symm hpos top hρ hg n (h.sec u)
  have hs : ⟪b top, h.sec u⟫_ℝ = ⟪h.sec u, b top⟫_ℝ := real_inner_comm _ _
  rw [e, inner_add_right, real_inner_smul_right, hs]
  have e2 : ⟪h.sec u, b top⟫_ℝ * lam top ^ n * ⟪h.sec u, b top⟫_ℝ + ⟪h.sec u, r⟫_ℝ -
      lam top ^ n * ⟪h.sec u, b top⟫_ℝ ^ 2 = ⟪h.sec u, r⟫_ℝ := by ring
  rw [e2]
  have h0 : 0 ≤ (ρ * lam top)^n := pow_nonneg (mul_nonneg hρ (hpos top)) n
  calc |⟪h.sec u, r⟫_ℝ| ≤ ‖h.sec u‖ * ‖r‖ := abs_real_inner_le_norm _ _
    _ ≤ C * ((ρ * lam top)^n * C) :=
        mul_le_mul (h.sec_norm u) (hr.trans (mul_le_mul_of_nonneg_left (h.sec_norm u) h0)) (norm_nonneg _) h.C_nonneg
    _ = C^2 * (ρ * lam top)^n := by ring

theorem loopW_near {F : Ω → ℝ} {a : ℝ} (hF : StronglyMeasurable F) (ha : ∀ u, |F u| ≤ a) (n : ℕ) :
    |loopW μ k F n - lam top ^ (n+2) * ⟪mulL hF ha (b top), b top⟫_ℝ| ≤ a * C^2 * (ρ * lam top)^n := by
  haveI : Nonempty Ω := nonempty_of_isProbabilityMeasure μ
  have ha0 : 0 ≤ a := (abs_nonneg _).trans (ha (Classical.arbitrary Ω))
  have hC := h.C_nonneg
  have h0 : 0 ≤ (ρ * lam top)^n := pow_nonneg (mul_nonneg hρ (hpos top)) n
  set s : Ω → ℝ := fun u => ⟪h.sec u, b top⟫_ℝ with hs
  have sm : StronglyMeasurable s := h.sec_inner_meas (b top)
  have sb : ∀ u, |s u| ≤ C := fun u => by
    have h1 := h.sec_inner_bound (b top) u
    rwa [b.orthonormal.1 top, mul_one] at h1
  let X : Ω → ℝ := fun u => F u * ((op μ k)^[n+1] fun w => k w u) u
  let Y : Ω → ℝ := fun u => F u * (lam top ^ n * s u ^ 2)
  have hX : Integrable X μ := prob_integrable (hF.mul (h.diag_meas n)) (c := a * C^(n+2)) fun u => by
    change |F u * _| ≤ _
    rw [abs_mul]; exact mul_le_mul (ha u) (h.diag_bound u n) (abs_nonneg _) ha0
  have hY : Integrable Y μ := prob_integrable (hF.mul ((sm.pow 2).const_mul _)) (c := a * (lam top ^ n * C^2)) fun u => by
    change |F u * (lam top ^ n * s u ^ 2)| ≤ _
    rw [abs_mul, abs_mul, abs_of_nonneg (pow_nonneg (hpos top) n), abs_pow]
    exact mul_le_mul (ha u) (mul_le_mul_of_nonneg_left (pow_le_pow_left₀ (abs_nonneg _) (sb u) 2)
      (pow_nonneg (hpos top) n)) (mul_nonneg (pow_nonneg (hpos top) n) (pow_nonneg (abs_nonneg _) 2)) ha0
  have hXY : ∀ u, |X u - Y u| ≤ a * C^2 * (ρ * lam top)^n := by
    intro u
    have e : X u - Y u = F u * (⟪h.sec u, (h.opL^n) (h.sec u)⟫_ℝ - lam top ^ n * ⟪h.sec u, b top⟫_ℝ ^ 2) := by
      change F u * _ - F u * (lam top ^ n * ⟪h.sec u, b top⟫_ℝ ^ 2) = _
      rw [h.diag_eq u n]; ring
    rw [e, abs_mul, mul_assoc]
    exact mul_le_mul (ha u) (h.diag_near b lam hb hpos top hρ hg u n) (abs_nonneg _) ha0
  have hYi : ∫ u, Y u ∂μ = lam top ^ (n+2) * ⟪mulL hF ha (b top), b top⟫_ℝ := by
    rw [mulL_inner, ← integral_const_mul]
    refine integral_congr_ae ?_
    filter_upwards [h.eig_ae (b top) (lam top) (hb top)] with u hu
    change F u * (lam top ^ n * ⟪h.sec u, b top⟫_ℝ ^ 2) = _
    rw [hu]; ring
  have e3 : loopW μ k F n - lam top ^ (n+2) * ⟪mulL hF ha (b top), b top⟫_ℝ = ∫ u, (X u - Y u) ∂μ := by
    rw [integral_sub hX hY, hYi]; rfl
  rw [e3]
  exact abs_integral_le hXY

theorem loopFG_near {F G : Ω → ℝ} {a c : ℝ} (hF : StronglyMeasurable F) (ha : ∀ u, |F u| ≤ a)
    (hG : StronglyMeasurable G) (hc : ∀ u, |G u| ≤ c) (t n : ℕ) :
    |loopFG μ k F G t n - lam top ^ (n+1) * ⟪mulL hF ha (b top), (h.opL^(t+1)) (mulL hG hc (b top))⟫_ℝ| ≤
      a * c * C^(t+2) * (ρ * lam top)^n := by
  haveI : Nonempty Ω := nonempty_of_isProbabilityMeasure μ
  have ha0 : 0 ≤ a := (abs_nonneg _).trans (ha (Classical.arbitrary Ω))
  have hc0 : 0 ≤ c := (abs_nonneg _).trans (hc (Classical.arbitrary Ω))
  have hC := h.C_nonneg
  have h0 : 0 ≤ (ρ * lam top)^n := pow_nonneg (mul_nonneg hρ (hpos top)) n
  set ψ : Lp ℝ 2 μ := (h.opL^t) (mulL hG hc (b top)) with hψ
  set s : Ω → ℝ := fun u => ⟪h.sec u, b top⟫_ℝ with hs
  set q : Ω → ℝ := fun u => ⟪h.sec u, ψ⟫_ℝ with hq
  have sm : StronglyMeasurable s := h.sec_inner_meas (b top)
  have qm : StronglyMeasurable q := h.sec_inner_meas ψ
  have sb : ∀ u, |s u| ≤ C := fun u => by
    have h1 := h.sec_inner_bound (b top) u
    rwa [b.orthonormal.1 top, mul_one] at h1
  have qb : ∀ u, |q u| ≤ C * ‖ψ‖ := h.sec_inner_bound ψ
  -- the function of `u` under the integral is measurable and bounded
  obtain ⟨m1, m2⟩ := h.iter_param n (fun u w => k w u) C (h.meas.comp_measurable measurable_swap) (fun u w => h.bound w u)
  obtain ⟨m3, m4⟩ := h.iter_param (t+1) (fun u w => G w * ((op μ k)^[n] fun w' => k w' u) w) (c * (C^n * C))
    ((hG.comp_measurable measurable_snd).mul m1) (fun u w => by
      rw [abs_mul]; exact mul_le_mul (hc w) (m2 u w) (abs_nonneg _) hc0)
  let A : Ω → ℝ := fun u => ((op μ k)^[t+1] fun w => G w * ((op μ k)^[n] fun w' => k w' u) w) u
  have Am : StronglyMeasurable A := m3.comp_measurable (measurable_id.prodMk measurable_id)
  have Ab : ∀ u, |A u| ≤ C^(t+1) * (c * (C^n * C)) := fun u => m4 u u
  let X : Ω → ℝ := fun u => F u * A u
  let Y : Ω → ℝ := fun u => F u * (s u * lam top ^ n * q u)
  have hX : Integrable X μ := prob_integrable (hF.mul Am) (c := a * (C^(t+1) * (c * (C^n * C)))) fun u => by
    change |F u * A u| ≤ _
    rw [abs_mul]; exact mul_le_mul (ha u) (Ab u) (abs_nonneg _) ha0
  have hY : Integrable Y μ := prob_integrable (hF.mul ((sm.mul_const _).mul qm))
      (c := a * (C * lam top ^ n * (C * ‖ψ‖))) fun u => by
    change |F u * (s u * lam top ^ n * q u)| ≤ _
    rw [abs_mul, abs_mul, abs_mul, abs_of_nonneg (pow_nonneg (hpos top) n)]
    exact mul_le_mul (ha u) (mul_le_mul (mul_le_mul_of_nonneg_right (sb u) (pow_nonneg (hpos top) n)) (qb u)
      (abs_nonneg _) (mul_nonneg hC (pow_nonneg (hpos top) n)))
      (mul_nonneg (mul_nonneg (abs_nonneg _) (pow_nonneg (hpos top) n)) (abs_nonneg _)) ha0
  have hXY : ∀ u, |X u - Y u| ≤ a * c * C^(t+2) * (ρ * lam top)^n := by
    intro u
    obtain ⟨r, e, hr⟩ := pow_decomp b h.opL lam hb h.opL_symm hpos top hρ hg n (h.sec u)
    have hsu : ⟪b top, h.sec u⟫_ℝ = s u := real_inner_comm _ _
    have e1 : A u = s u * lam top ^ n * q u + ⟪h.sec u, (h.opL^t) (mulL hG hc r)⟫_ℝ := by
      change ((op μ k)^[t+1] fun w => G w * ((op μ k)^[n] fun w' => k w' u) w) u = _
      rw [h.loopFG_point hG hc u t n, e, map_add, map_smul, map_add, map_smul, inner_add_right, real_inner_smul_right, hsu]
    have e2 : X u - Y u = F u * ⟪h.sec u, (h.opL^t) (mulL hG hc r)⟫_ℝ := by
      change F u * A u - F u * (s u * lam top ^ n * q u) = _
      rw [e1]; ring
    have h5 : ‖(h.opL^t) (mulL hG hc r)‖ ≤ C^t * (c * ((ρ * lam top)^n * C)) := by
      refine (pow_norm_le h.opL hC h.opL_norm_le t _).trans (mul_le_mul_of_nonneg_left ?_ (pow_nonneg hC t))
      refine (mulL_norm hG hc r).trans (mul_le_mul_of_nonneg_left ?_ hc0)
      exact hr.trans (mul_le_mul_of_nonneg_left (h.sec_norm u) h0)
    have h6 : |⟪h.sec u, (h.opL^t) (mulL hG hc r)⟫_ℝ| ≤ C * (C^t * (c * ((ρ * lam top)^n * C))) :=
      (abs_real_inner_le_norm _ _).trans (mul_le_mul (h.sec_norm u) h5 (norm_nonneg _) hC)
    rw [e2, abs_mul]
    calc |F u| * |⟪h.sec u, (h.opL^t) (mulL hG hc r)⟫_ℝ| ≤ a * (C * (C^t * (c * ((ρ * lam top)^n * C)))) :=
          mul_le_mul (ha u) h6 (abs_nonneg _) ha0
      _ = a * c * C^(t+2) * (ρ * lam top)^n := by ring
  have hYi : ∫ u, Y u ∂μ = lam top ^ (n+1) * ⟪mulL hF ha (b top), (h.opL^(t+1)) (mulL hG hc (b top))⟫_ℝ := by
    have e4 : (h.opL^(t+1)) (mulL hG hc (b top)) = h.opL ψ := by rw [pow_succ']; rfl
    rw [e4, mulL_inner, ← integral_const_mul]
    refine integral_congr_ae ?_
    filter_upwards [h.eig_ae (b top) (lam top) (hb top), h.opL_ae ψ] with u hu hv
    change F u * (⟪h.sec u, b top⟫_ℝ * lam top ^ n * ⟪h.sec u, ψ⟫_ℝ) = _
    rw [hu, hv]; ring
  have e3 : loopFG μ k F G t n - lam top ^ (n+1) * ⟪mulL hF ha (b top), (h.opL^(t+1)) (mulL hG hc (b top))⟫_ℝ =
      ∫ u, (X u - Y u) ∂μ := by
    rw [integral_sub hX hY, hYi]; rfl
  rw [e3]
  exact abs_integral_le hXY
end Gap
end GoodKernel

end YMR110x
#print axioms YMR110x.GoodKernel.loopW_near
#print axioms YMR110x.GoodKernel.loopFG_near
#print axioms YMR110x.ratio_limit
