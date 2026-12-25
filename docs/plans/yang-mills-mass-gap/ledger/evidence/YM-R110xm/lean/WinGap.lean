import WinPair
import GapCluster
/-!
# YM-R110x: a gap gives the decay of correlations of inserted operators (no lattice)

General measure theory.  `k ≥ 0` is a good kernel on a probability space, `τ` a map with `k (τ u) v = k u v`.  A function is
even if it does not change under `τ`.

* `Insertion μ k τ w a S`: `S` is a linear map of bounded measurable functions that preserves even functions and satisfies
  `|S φ| ≤ a * k^w |φ|` for even `φ`: an insertion of width `w` with the bound `a`.  Insertions can be composed (`comp`); the
  iterate `k^j` is an insertion of width `j` with the bound 1 (`iter_insertion`).
* `ins_limit`: with a gap `ρ < 1` below the eigenvalue `lam top`, the ratios
  `(∫ S (k^(n+1) k(·, u)) u du) / loop μ k (n + w)` converge to `(∫ ω * S ω) / lam top ^ w`; `ω` is the top eigenfunction.
* `ins_decay`: the limit for `S₁ ∘ k^j ∘ S₂` minus the product of the limits for `S₁` and `S₂` is at most `a * b * ρ ^ j`.
* `window_gap`: both together, from the hypothesis that every family whose power sums are the closed chains has the gap.
-/
set_option autoImplicit false
set_option maxHeartbeats 800000
noncomputable section
namespace YMR110x.Win
open MeasureTheory Filter Topology Set
open scoped InnerProductSpace ENNReal

section Hilbert
variable {E : Type} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

/-- The largest eigenvalue bounds the operator. -/
theorem norm_le_top {ι : Type} (b : HilbertBasis ι ℝ E) (T : E →L[ℝ] E) (lam : ι → ℝ) (hb : ∀ j, T (b j) = lam j • b j)
    (hs : (T : E →ₗ[ℝ] E).IsSymmetric) (hpos : ∀ j, 0 ≤ lam j) (top : ι) (htop : ∀ j, lam j ≤ lam top) (v : E) :
    ‖T v‖ ≤ lam top * ‖v‖ := by
  have hc : ∀ j, ⟪T v, b j⟫_ℝ = lam j * ⟪v, b j⟫_ℝ := by
    intro j
    have h1 : ⟪T v, b j⟫_ℝ = ⟪v, T (b j)⟫_ℝ := hs v (b j)
    rw [h1, hb, real_inner_smul_right]
  have h1 := b.hasSum_inner_mul_inner (T v) (T v)
  have h2 := (b.hasSum_inner_mul_inner v v).mul_left ((lam top)^2)
  have h3 : ∀ j, ⟪T v, b j⟫_ℝ * ⟪b j, T v⟫_ℝ ≤ (lam top)^2 * (⟪v, b j⟫_ℝ * ⟪b j, v⟫_ℝ) := by
    intro j
    rw [real_inner_comm (T v) (b j), hc, real_inner_comm v (b j)]
    have h4 : lam j ^ 2 ≤ (lam top)^2 := pow_le_pow_left₀ (hpos j) (htop j) 2
    have h5 : 0 ≤ ⟪v, b j⟫_ℝ ^ 2 := sq_nonneg _
    nlinarith [mul_le_mul_of_nonneg_right h4 h5]
  have h6 := hasSum_le h3 h1 h2
  rw [real_inner_self_eq_norm_sq, real_inner_self_eq_norm_sq] at h6
  have h7 : 0 ≤ lam top * ‖v‖ := mul_nonneg (hpos top) (norm_nonneg _)
  have h8 : ‖T v‖^2 ≤ (lam top * ‖v‖)^2 := by rw [mul_pow]; exact h6
  exact (abs_le_of_sq_le_sq' h8 h7).2
end Hilbert

variable {Ω : Type} [MeasurableSpace Ω] {μ : Measure Ω} {k : Ω → Ω → ℝ} {C : ℝ} {τ : Ω → Ω}

/-- An insertion of width `w` with the bound `a`. -/
structure Insertion (μ : Measure Ω) (k : Ω → Ω → ℝ) (τ : Ω → Ω) (w : ℕ) (a : ℝ) (S : (Ω → ℝ) → Ω → ℝ) : Prop where
  amp : 0 ≤ a
  bm : ∀ {φ : Ω → ℝ}, BM φ → BM (S φ)
  lin : ∀ {φ ψ : Ω → ℝ} (c d : ℝ), BM φ → BM ψ → S (fun v => c * φ v + d * ψ v) = fun v => c * S φ v + d * S ψ v
  even : ∀ {φ : Ω → ℝ}, BM φ → (∀ u, φ (τ u) = φ u) → ∀ u, S φ (τ u) = S φ u
  dom : ∀ {φ : Ω → ℝ}, BM φ → (∀ u, φ (τ u) = φ u) → ∀ u, |S φ u| ≤ a * (op μ k)^[w] (fun v => |φ v|) u
  par : ∀ (H : Ω → Ω → ℝ) (c : ℝ), StronglyMeasurable (Function.uncurry H) → (∀ u v, |H u v| ≤ c) →
    StronglyMeasurable (Function.uncurry fun u v => S (H u) v) ∧ ∃ c', ∀ u v, |S (H u) v| ≤ c'

variable [IsProbabilityMeasure μ]

theorem iter_abs (h : GoodKernel μ k C) (h0 : ∀ u v, 0 ≤ k u v) {φ ψ : Ω → ℝ} (hφ : BM φ) (hψ : BM ψ)
    (hle : ∀ u, |φ u| ≤ ψ u) (n : ℕ) : ∀ u, |(op μ k)^[n] φ u| ≤ (op μ k)^[n] ψ u := by
  induction n with
  | zero => exact hle
  | succ n ih =>
    intro u
    rw [Function.iterate_succ_apply', Function.iterate_succ_apply']
    have i1 := h.section_int ((h.iter_BM hφ n).integrable (μ := μ)) u
    have i2 := h.section_int ((h.iter_BM hψ n).integrable (μ := μ)) u
    refine (abs_integral_le_integral_abs).trans (integral_mono i1.abs i2 fun v => ?_)
    change |k u v * (op μ k)^[n] φ v| ≤ k u v * (op μ k)^[n] ψ v
    rw [abs_mul, abs_of_nonneg (h0 u v)]
    exact mul_le_mul_of_nonneg_left (ih v) (h0 u v)

omit [IsProbabilityMeasure μ] in
theorem smul_BM {φ : Ω → ℝ} (hφ : BM φ) (c : ℝ) : BM fun v => c * φ v :=
  ⟨hφ.1.const_mul c, |c| * hφ.2.choose, fun v => by
    rw [abs_mul]; exact mul_le_mul_of_nonneg_left (hφ.2.choose_spec v) (abs_nonneg _)⟩

omit [IsProbabilityMeasure μ] in
theorem lin_BM {φ ψ : Ω → ℝ} (hφ : BM φ) (hψ : BM ψ) (c d : ℝ) : BM fun v => c * φ v + d * ψ v :=
  ⟨(smul_BM hφ c).1.add (smul_BM hψ d).1, _, fun v =>
    (abs_add_le _ _).trans (add_le_add ((smul_BM hφ c).2.choose_spec v) ((smul_BM hψ d).2.choose_spec v))⟩

theorem Insertion.comp (h : GoodKernel μ k C) (h0 : ∀ u v, 0 ≤ k u v) {w w' : ℕ} {a a' : ℝ} {S S' : (Ω → ℝ) → Ω → ℝ}
    (hS : Insertion μ k τ w a S) (hS' : Insertion μ k τ w' a' S') :
    Insertion μ k τ (w + w') (a * a') fun φ => S (S' φ) where
  amp := mul_nonneg hS.amp hS'.amp
  bm hφ := hS.bm (hS'.bm hφ)
  lin c d hφ hψ := by
    rw [hS'.lin c d hφ hψ, hS.lin c d (hS'.bm hφ) (hS'.bm hψ)]
  even hφ he := hS.even (hS'.bm hφ) (hS'.even hφ he)
  dom {φ} hφ he u := by
    have h1 := hS.dom (hS'.bm hφ) (hS'.even hφ he) u
    have h2 := iter_abs h h0 (abs_BM (hS'.bm hφ)) (smul_BM (h.iter_BM (abs_BM hφ) w') a')
      (fun v => by rw [abs_abs]; exact hS'.dom hφ he v) w u
    have h3 : (op μ k)^[w] (fun v => |S' φ v|) u ≤ a' * (op μ k)^[w + w'] (fun v => |φ v|) u := by
      refine (le_abs_self _).trans (h2.trans (le_of_eq ?_))
      rw [iter_smul, Function.iterate_add_apply]
    calc |S (S' φ) u| ≤ a * (op μ k)^[w] (fun v => |S' φ v|) u := h1
      _ ≤ a * (a' * (op μ k)^[w + w'] (fun v => |φ v|) u) := mul_le_mul_of_nonneg_left h3 hS.amp
      _ = a * a' * (op μ k)^[w + w'] (fun v => |φ v|) u := by ring
  par H c hH hc := by
    obtain ⟨m1, c1, b1⟩ := hS'.par H c hH hc
    exact hS.par (fun u => S' (H u)) c1 m1 b1

omit [IsProbabilityMeasure μ] in
theorem iter_tau (hkτ : ∀ u v, k (τ u) v = k u v) (j : ℕ) (φ : Ω → ℝ) (u : Ω) :
    (op μ k)^[j+1] φ (τ u) = (op μ k)^[j+1] φ u := by
  rw [Function.iterate_succ_apply']
  exact integral_congr_ae (Eventually.of_forall fun v => congrArg (fun z => z * (op μ k)^[j] φ v) (hkτ u v))

theorem iter_insertion (h : GoodKernel μ k C) (h0 : ∀ u v, 0 ≤ k u v) (hkτ : ∀ u v, k (τ u) v = k u v) (j : ℕ) :
    Insertion μ k τ j 1 fun φ => (op μ k)^[j] φ where
  amp := zero_le_one
  bm hφ := h.iter_BM hφ j
  lin c d hφ hψ := h.iter_add j c d hφ hψ
  even {φ} _ he u := by
    cases j with
    | zero => exact he u
    | succ j => exact iter_tau hkτ j φ u
  dom {φ} hφ _ u := by rw [one_mul]; exact iter_abs h h0 hφ (abs_BM hφ) (fun v => le_rfl) j u
  par H c hH hc := ⟨(h.iter_param j H c hH hc).1, _, (h.iter_param j H c hH hc).2⟩

/-! ### Classes in `L²` -/

omit [IsProbabilityMeasure μ] in
theorem toL_lin {φ ψ : Ω → ℝ} (hφ : MemLp φ 2 μ) (hψ : MemLp ψ 2 μ) (c d : ℝ) :
    toL μ (fun v => c * φ v + d * ψ v) = c • toL μ φ + d • toL μ ψ := by
  have hm : MemLp (fun v => c * φ v + d * ψ v) 2 μ := (hφ.const_mul c).add (hψ.const_mul d)
  refine Lp.ext ?_
  filter_upwards [toL_ae hm, toL_ae hφ, toL_ae hψ, Lp.coeFn_add (c • toL μ φ) (d • toL μ ψ), Lp.coeFn_smul c (toL μ φ),
    Lp.coeFn_smul d (toL μ ψ)] with u h1 h2 h3 h4 h5 h6
  rw [h1, h4, Pi.add_apply, h5, h6, Pi.smul_apply, Pi.smul_apply, h2, h3, smul_eq_mul, smul_eq_mul]

theorem int_toL {φ ψ : Ω → ℝ} (hφ : BM φ) (hψ : BM ψ) : ∫ v, φ v * ψ v ∂μ = ⟪toL μ φ, toL μ ψ⟫_ℝ := by
  rw [inner_L2]
  refine integral_congr_ae ?_
  filter_upwards [toL_ae (μ := μ) hφ.memLp, toL_ae (μ := μ) hψ.memLp] with v h1 h2
  rw [h1, h2]

theorem toL_abs_le {φ : Ω → ℝ} (hφ : BM φ) : ‖toL μ fun v => |φ v|‖ ≤ ‖toL μ φ‖ := by
  refine Lp.norm_le_norm_of_ae_le ?_
  filter_upwards [toL_ae (μ := μ) hφ.memLp, toL_ae (μ := μ) (abs_BM hφ).memLp] with v h1 h2
  rw [h1, h2, Real.norm_eq_abs, Real.norm_eq_abs, abs_abs]

/-! ### The top eigenfunction -/

/-- The representative `l⁻¹ ∫ k(u, v) e(v) dv` of an eigenvector `e` with the eigenvalue `l`. -/
def topf (h : GoodKernel μ k C) (e : Lp ℝ 2 μ) (l : ℝ) (u : Ω) : ℝ := l⁻¹ * ⟪h.sec u, e⟫_ℝ

theorem topf_BM (h : GoodKernel μ k C) (e : Lp ℝ 2 μ) (l : ℝ) : BM (topf h e l) :=
  ⟨(h.sec_inner_meas e).const_mul _, |l⁻¹| * (C * ‖e‖), fun u => by
    unfold topf; rw [abs_mul]; exact mul_le_mul_of_nonneg_left (h.sec_inner_bound e u) (abs_nonneg _)⟩

theorem sec_even (h : GoodKernel μ k C) (hkτ : ∀ u v, k (τ u) v = k u v) (u : Ω) : h.sec (τ u) = h.sec u := by
  refine Lp.ext ?_
  filter_upwards [h.sec_ae (τ u), h.sec_ae u] with v h1 h2
  rw [h1, h2, hkτ]

theorem topf_class (h : GoodKernel μ k C) {e : Lp ℝ 2 μ} {l : ℝ} (hl : l ≠ 0) (he : h.opL e = l • e) :
    toL μ (topf h e l) = e := by
  refine Lp.ext ?_
  filter_upwards [toL_ae (μ := μ) (topf_BM h e l).memLp, h.eig_ae e l he] with u h1 h2
  rw [h1]
  change l⁻¹ * ⟪h.sec u, e⟫_ℝ = e u
  rw [show ⟪h.sec u, e⟫_ℝ = l * e u from h2, inv_mul_cancel_left₀ hl]

section Gap
variable (h : GoodKernel μ k C) (h0 : ∀ u v, 0 ≤ k u v) (hkτ : ∀ u v, k (τ u) v = k u v)
  {ι : Type} (b : HilbertBasis ι ℝ (Lp ℝ 2 μ)) (lam : ι → ℝ) (hb : ∀ j, h.opL (b j) = lam j • b j)
  (hpos : ∀ j, 0 ≤ lam j) (top : ι) (hl : 0 < lam top) (htop : ∀ j, lam j ≤ lam top) {ρ : ℝ} (hρ : 0 ≤ ρ) (hρ1 : ρ < 1)
  (hg : ∀ j, j ≠ top → lam j ≤ ρ * lam top)

include hb hpos hl hρ hg in
/-- The columns of the iterates are the top eigenfunction and a small rest, uniformly. -/
theorem col_near (u v : Ω) (n : ℕ) : |(op μ k)^[n+1] (fun v' => k v' u) v -
    lam top ^ (n+2) * (topf h (b top) (lam top) u * topf h (b top) (lam top) v)| ≤ C^2 * (ρ * lam top)^n := by
  have e0 : (op μ k)^[n+1] (fun v' => k v' u) v = ⟪h.sec v, (h.opL^n) (h.sec u)⟫_ℝ := by
    rw [Function.iterate_succ_apply', h.op_eval (h.iter_BM (h.col_BM u) n).memLp, h.iter_class (h.col_BM u) n, h.sec_class]
  obtain ⟨r, e, hr⟩ := pow_decomp b h.opL lam hb h.opL_symm hpos top hρ hg n (h.sec u)
  have hs : ⟪b top, h.sec u⟫_ℝ = ⟪h.sec u, b top⟫_ℝ := real_inner_comm _ _
  have t1 : ∀ z, ⟪h.sec z, b top⟫_ℝ = lam top * topf h (b top) (lam top) z := fun z => by
    unfold topf; rw [mul_inv_cancel_left₀ hl.ne']
  rw [e0, e, inner_add_right, real_inner_smul_right, hs, t1, t1]
  have e2 : lam top * topf h (b top) (lam top) u * lam top ^ n * (lam top * topf h (b top) (lam top) v) +
      ⟪h.sec v, r⟫_ℝ - lam top ^ (n+2) * (topf h (b top) (lam top) u * topf h (b top) (lam top) v) = ⟪h.sec v, r⟫_ℝ := by
    ring
  rw [e2]
  have h1 : 0 ≤ (ρ * lam top)^n := pow_nonneg (mul_nonneg hρ (hpos top)) n
  calc |⟪h.sec v, r⟫_ℝ| ≤ ‖h.sec v‖ * ‖r‖ := abs_real_inner_le_norm _ _
    _ ≤ C * ((ρ * lam top)^n * C) :=
        mul_le_mul (h.sec_norm v) (hr.trans (mul_le_mul_of_nonneg_left (h.sec_norm u) h1)) (norm_nonneg _) h.C_nonneg
    _ = C^2 * (ρ * lam top)^n := by ring

include hb hpos hρ hg in
theorem loop_near (n : ℕ) : |loop μ k n - lam top ^ n * lam top ^ 2| ≤ C^2 * (ρ * lam top)^n := by
  have m1 : StronglyMeasurable (fun _ : Ω => (1:ℝ)) := stronglyMeasurable_const
  have b1 : ∀ u : Ω, |(fun _ : Ω => (1:ℝ)) u| ≤ 1 := fun _ => by simp
  have hone : mulL m1 b1 (b top) = b top := by
    refine Lp.ext ?_
    filter_upwards [mulL_ae m1 b1 (b top)] with u hu
    rw [hu, one_mul]
  have hee : ⟪b top, b top⟫_ℝ = 1 := by rw [real_inner_self_eq_norm_sq, b.orthonormal.1 top]; norm_num
  have h1 := h.loopW_near b lam hb hpos top hρ hg m1 b1 n
  rw [loopW_one, hone, hee, mul_one, pow_add, one_mul] at h1
  exact h1

include hkτ hb hpos hl hρ hρ1 hg in
/-- The limit of the ratios for one insertion. -/
theorem ins_limit {W : ℕ} {a : ℝ} {S : (Ω → ℝ) → Ω → ℝ} (hS : Insertion μ k τ W a S) :
    Tendsto (fun n => (∫ u, S ((op μ k)^[n+1] fun v => k v u) u ∂μ) / loop μ k (n + W)) atTop
      (𝓝 ((∫ u, topf h (b top) (lam top) u * S (topf h (b top) (lam top)) u ∂μ) / lam top ^ W)) := by
  set ω : Ω → ℝ := topf h (b top) (lam top) with hωd
  have hω : BM ω := topf_BM h (b top) (lam top)
  have hωe : ∀ u, ω (τ u) = ω u := fun u => by rw [hωd]; unfold topf; rw [sec_even h hkτ]
  have hSω : BM (S ω) := hS.bm hω
  have hC := h.C_nonneg
  have hrl : 0 ≤ ρ * lam top := mul_nonneg hρ hl.le
  have hN : ∀ n, |(∫ u, S ((op μ k)^[n+1] fun v => k v u) u ∂μ) - lam top ^ n * (lam top ^ 2 * ∫ u, ω u * S ω u ∂μ)| ≤
      a * C^W * C^2 * (ρ * lam top)^n := by
    intro n
    let H : Ω → Ω → ℝ := fun u => (op μ k)^[n+1] fun v => k v u
    obtain ⟨mH, cH⟩ := h.iter_param (n+1) (fun u w => k w u) C (h.meas.comp_measurable measurable_swap)
      (fun u w => h.bound w u)
    obtain ⟨mS, cS, bS⟩ := hS.par H _ mH cH
    let X : Ω → ℝ := fun u => S (H u) u
    let Y : Ω → ℝ := fun u => lam top ^ (n+2) * (ω u * S ω u)
    have hX : Integrable X μ := prob_integrable (mS.comp_measurable (measurable_id.prodMk measurable_id)) fun u => bS u u
    have hY : Integrable Y μ := (hω.mul hSω).integrable.const_mul _
    have hXY : ∀ u, |X u - Y u| ≤ a * C^W * C^2 * (ρ * lam top)^n := by
      intro u
      have hHu : BM (H u) := h.iter_BM (h.col_BM u) (n+1)
      let R : Ω → ℝ := fun v => 1 * H u v + (-(lam top ^ (n+2) * ω u)) * ω v
      have hR : BM R := lin_BM hHu hω _ _
      have hRb : ∀ v, |R v| ≤ C^2 * (ρ * lam top)^n := by
        intro v
        have h1 := col_near h b lam hb hpos top hl hρ hg u v n
        have e : R v = (op μ k)^[n+1] (fun v' => k v' u) v - lam top ^ (n+2) * (ω u * ω v) := by
          change 1 * (op μ k)^[n+1] (fun v' => k v' u) v + (-(lam top ^ (n+2) * ω u)) * ω v = _
          ring
        rw [e]; exact h1
      have hRe : ∀ v, R (τ v) = R v := by
        intro v
        change 1 * (op μ k)^[n+1] (fun v' => k v' u) (τ v) + (-(lam top ^ (n+2) * ω u)) * ω (τ v) = _
        rw [iter_tau hkτ, hωe]
      have e1 : H u = fun v => (lam top ^ (n+2) * ω u) * ω v + 1 * R v := by
        funext v
        change H u v = (lam top ^ (n+2) * ω u) * ω v + 1 * (1 * H u v + (-(lam top ^ (n+2) * ω u)) * ω v)
        ring
      have e2 : X u = (lam top ^ (n+2) * ω u) * S ω u + 1 * S R u := by
        change S (H u) u = _
        rw [e1, hS.lin _ _ hω hR]
      have e3 : X u - Y u = S R u := by
        rw [e2]
        change (lam top ^ (n+2) * ω u) * S ω u + 1 * S R u - lam top ^ (n+2) * (ω u * S ω u) = S R u
        ring
      rw [e3]
      have d1 := hS.dom hR hRe u
      have d2 : (op μ k)^[W] (fun v => |R v|) u ≤ C^W * (C^2 * (ρ * lam top)^n) :=
        (le_abs_self _).trans ((h.iter_param W (fun _ v => |R v|) (C^2 * (ρ * lam top)^n)
          ((abs_BM hR).1.comp_measurable measurable_snd) (fun _ v => by rw [abs_abs]; exact hRb v)).2 u u)
      calc |S R u| ≤ a * (op μ k)^[W] (fun v => |R v|) u := d1
        _ ≤ a * (C^W * (C^2 * (ρ * lam top)^n)) := mul_le_mul_of_nonneg_left d2 hS.amp
        _ = a * C^W * C^2 * (ρ * lam top)^n := by ring
    have e4 : (∫ u, S ((op μ k)^[n+1] fun v => k v u) u ∂μ) - lam top ^ n * (lam top ^ 2 * ∫ u, ω u * S ω u ∂μ) =
        ∫ u, (X u - Y u) ∂μ := by
      rw [integral_sub hX hY]
      change _ = (∫ u, S ((op μ k)^[n+1] fun v => k v u) u ∂μ) - ∫ u, lam top ^ (n+2) * (ω u * S ω u) ∂μ
      rw [integral_const_mul]; ring
    rw [e4]
    exact abs_integral_le hXY
  have hD : ∀ n, |loop μ k (n + W) - lam top ^ n * lam top ^ (W+2)| ≤ C^2 * (ρ * lam top)^W * (ρ * lam top)^n := by
    intro n
    have h1 := loop_near h b lam hb hpos top hρ hg (n + W)
    have e1 : lam top ^ (n + W) * lam top ^ 2 = lam top ^ n * lam top ^ (W+2) := by ring
    have e2 : C^2 * (ρ * lam top)^(n + W) = C^2 * (ρ * lam top)^W * (ρ * lam top)^n := by ring
    rw [e1, e2] at h1
    exact h1
  have h2 := ratio_limit hl hρ hρ1 (pow_ne_zero (W+2) hl.ne') hN hD
  have e5 : lam top ^ 2 * (∫ u, ω u * S ω u ∂μ) / lam top ^ (W+2) = (∫ u, ω u * S ω u ∂μ) / lam top ^ W := by
    rw [pow_add, mul_comm (lam top ^ W), mul_div_mul_left _ _ (pow_ne_zero 2 hl.ne')]
  rwa [e5] at h2

include hb hl in
/-- The iterates of the kernel in front of an insertion do not change the limit. -/
theorem ins_iter (t : ℕ) {ψ : Ω → ℝ} (hψ : BM ψ) :
    ∫ u, topf h (b top) (lam top) u * (op μ k)^[t] ψ u ∂μ =
      lam top ^ t * ∫ u, topf h (b top) (lam top) u * ψ u ∂μ := by
  have hω := topf_BM h (b top) (lam top)
  rw [int_toL hω (h.iter_BM hψ t), int_toL hω hψ, h.iter_class hψ t, topf_class h hl.ne' (hb top),
    pow_symm_eigen h.opL h.opL_symm (hb top) t]

include h0 hkτ hb hpos hl htop hρ hg in
/-- The decay of the correlation of two insertions. -/
theorem ins_decay {w₁ w₂ : ℕ} {a a' : ℝ} {S₁ S₂ : (Ω → ℝ) → Ω → ℝ} (h₁ : Insertion μ k τ w₁ a S₁)
    (h₂ : Insertion μ k τ w₂ a' S₂) (j : ℕ) :
    |(∫ u, topf h (b top) (lam top) u * S₁ ((op μ k)^[j] (S₂ (topf h (b top) (lam top)))) u ∂μ) / lam top ^ (w₁ + (j + w₂)) -
      (∫ u, topf h (b top) (lam top) u * S₁ (topf h (b top) (lam top)) u ∂μ) / lam top ^ w₁ *
        ((∫ u, topf h (b top) (lam top) u * S₂ (topf h (b top) (lam top)) u ∂μ) / lam top ^ w₂)| ≤ a * a' * ρ ^ j := by
  set ω : Ω → ℝ := topf h (b top) (lam top) with hωd
  have hω : BM ω := topf_BM h (b top) (lam top)
  have hωe : ∀ u, ω (τ u) = ω u := fun u => by rw [hωd]; unfold topf; rw [sec_even h hkτ]
  have hωc : toL μ ω = b top := topf_class h hl.ne' (hb top)
  have he : ‖b top‖ = 1 := b.orthonormal.1 top
  have hL : ∀ (n : ℕ) (f : Lp ℝ 2 μ), ‖(h.opL^n) f‖ ≤ lam top ^ n * ‖f‖ :=
    pow_norm_le h.opL hl.le (norm_le_top b h.opL lam hb h.opL_symm hpos top htop)
  have habs : ‖toL μ fun v => |ω v|‖ ≤ 1 := by
    have h3 := toL_abs_le (μ := μ) hω
    rwa [hωc, he] at h3
  let ψ : Ω → ℝ := S₂ ω
  have hψ : BM ψ := h₂.bm hω
  have hψe : ∀ u, ψ (τ u) = ψ u := h₂.even hω hωe
  -- the norm of `S₂ ω`
  have hψn : ‖toL μ ψ‖ ≤ a' * lam top ^ w₂ := by
    have h3 : ‖toL μ ψ‖ ≤ a' * ‖toL μ ((op μ k)^[w₂] fun v => |ω v|)‖ := by
      refine Lp.norm_le_mul_norm_of_ae_le_mul ?_
      filter_upwards [toL_ae (μ := μ) hψ.memLp, toL_ae (μ := μ) (h.iter_BM (abs_BM hω) w₂).memLp] with v h4 h5
      rw [h4, h5, Real.norm_eq_abs, Real.norm_eq_abs]
      exact (h₂.dom hω hωe v).trans (mul_le_mul_of_nonneg_left (le_abs_self _) h₂.amp)
    rw [h.iter_class (abs_BM hω) w₂] at h3
    calc ‖toL μ ψ‖ ≤ a' * ‖(h.opL^w₂) (toL μ fun v => |ω v|)‖ := h3
      _ ≤ a' * (lam top ^ w₂ * 1) := mul_le_mul_of_nonneg_left ((hL w₂ _).trans
          (mul_le_mul_of_nonneg_left habs (pow_nonneg hl.le _))) h₂.amp
      _ = a' * lam top ^ w₂ := by ring
  set g : ℝ := (∫ u, ω u * ψ u ∂μ) / lam top ^ w₂ with hgd
  have hgi : ∫ u, ω u * ψ u ∂μ = ⟪b top, toL μ ψ⟫_ℝ := by rw [int_toL hω hψ, hωc]
  -- the rest
  let q : ℝ := (lam top ^ (j + w₂))⁻¹
  let r' : Ω → ℝ := fun v => q * (op μ k)^[j] ψ v + (-g) * ω v
  have hj := h.iter_BM hψ j
  have hr' : BM r' := lin_BM hj hω q (-g)
  have hr'e : ∀ v, r' (τ v) = r' v := by
    intro v
    change q * (op μ k)^[j] ψ (τ v) + (-g) * ω (τ v) = q * (op μ k)^[j] ψ v + (-g) * ω v
    rw [hωe, (iter_insertion h h0 hkτ j).even hψ hψe]
  have hrn : ‖toL μ r'‖ ≤ a' * ρ ^ j := by
    obtain ⟨r, e, hr⟩ := pow_decomp b h.opL lam hb h.opL_symm hpos top hρ hg j (toL μ ψ)
    have e1 : toL μ r' = q • r := by
      change toL μ (fun v => q * (op μ k)^[j] ψ v + (-g) * ω v) = _
      rw [toL_lin hj.memLp hω.memLp, h.iter_class hψ j, hωc, e, smul_add, smul_smul, add_right_comm, ← add_smul]
      have e2 : q * (⟪b top, toL μ ψ⟫_ℝ * lam top ^ j) + -g = 0 := by
        rw [hgd, hgi]
        change (lam top ^ (j + w₂))⁻¹ * (⟪b top, toL μ ψ⟫_ℝ * lam top ^ j) + -(⟪b top, toL μ ψ⟫_ℝ / lam top ^ w₂) = 0
        have h3 := pow_ne_zero j hl.ne'
        have h4 := pow_ne_zero w₂ hl.ne'
        rw [pow_add]
        field_simp
        ring
      rw [e2, zero_smul, zero_add]
    have hq : 0 < q := inv_pos.2 (pow_pos hl _)
    rw [e1, norm_smul, Real.norm_eq_abs, abs_of_pos hq]
    calc q * ‖r‖ ≤ q * ((ρ * lam top)^j * (a' * lam top ^ w₂)) :=
          mul_le_mul_of_nonneg_left (hr.trans (mul_le_mul_of_nonneg_left hψn
            (pow_nonneg (mul_nonneg hρ hl.le) j))) hq.le
      _ = a' * ρ ^ j := by
          change (lam top ^ (j + w₂))⁻¹ * ((ρ * lam top)^j * (a' * lam top ^ w₂)) = a' * ρ ^ j
          have h3 := pow_ne_zero j hl.ne'
          have h4 := pow_ne_zero w₂ hl.ne'
          rw [pow_add, mul_pow]
          field_simp
  -- the difference is one integral
  have hS1 : BM (S₁ r') := h₁.bm hr'
  have i1 : Integrable (fun u => ω u * S₁ ((op μ k)^[j] ψ) u) μ := (hω.mul (h₁.bm hj)).integrable
  have i2 : Integrable (fun u => ω u * S₁ ω u) μ := (hω.mul (h₁.bm hω)).integrable
  have e6 : ∫ u, ω u * S₁ r' u ∂μ = q * (∫ u, ω u * S₁ ((op μ k)^[j] ψ) u ∂μ) + (-g) * ∫ u, ω u * S₁ ω u ∂μ := by
    rw [← integral_const_mul, ← integral_const_mul, ← integral_add (i1.const_mul _) (i2.const_mul _)]
    refine integral_congr_ae (Eventually.of_forall fun u => ?_)
    change ω u * S₁ (fun v => q * (op μ k)^[j] ψ v + (-g) * ω v) u = _
    rw [h₁.lin q (-g) hj hω]; ring
  have e7 : (∫ u, ω u * S₁ ((op μ k)^[j] ψ) u ∂μ) / lam top ^ (w₁ + (j + w₂)) -
      (∫ u, ω u * S₁ ω u ∂μ) / lam top ^ w₁ * g = (∫ u, ω u * S₁ r' u ∂μ) / lam top ^ w₁ := by
    rw [e6]
    change _ = ((lam top ^ (j + w₂))⁻¹ * (∫ u, ω u * S₁ ((op μ k)^[j] ψ) u ∂μ) + (-g) * ∫ u, ω u * S₁ ω u ∂μ) / lam top ^ w₁
    rw [pow_add (lam top) w₁]
    have h3 := pow_ne_zero (j + w₂) hl.ne'
    have h4 := pow_ne_zero w₁ hl.ne'
    field_simp
    ring
  change |(∫ u, ω u * S₁ ((op μ k)^[j] ψ) u ∂μ) / lam top ^ (w₁ + (j + w₂)) - (∫ u, ω u * S₁ ω u ∂μ) / lam top ^ w₁ * g| ≤ _
  have hlw : 0 < lam top ^ w₁ := pow_pos hl w₁
  rw [e7, abs_div, abs_of_pos hlw, div_le_iff₀ hlw]
  -- Cauchy-Schwarz
  have hWr := h.iter_BM (abs_BM hr') w₁
  have i3 : Integrable (fun u => |ω u| * (a * (op μ k)^[w₁] (fun v => |r' v|) u)) μ :=
    ((abs_BM hω).mul (smul_BM hWr a)).integrable
  have s1 : |∫ u, ω u * S₁ r' u ∂μ| ≤ ∫ u, |ω u| * (a * (op μ k)^[w₁] (fun v => |r' v|) u) ∂μ := by
    refine (abs_integral_le_integral_abs).trans (integral_mono (hω.mul hS1).integrable.abs i3 fun u => ?_)
    change |ω u * S₁ r' u| ≤ _
    rw [abs_mul]
    exact mul_le_mul_of_nonneg_left (h₁.dom hr' hr'e u) (abs_nonneg _)
  have s2 : ∫ u, |ω u| * (a * (op μ k)^[w₁] (fun v => |r' v|) u) ∂μ =
      a * ⟪toL μ fun v => |ω v|, (h.opL^w₁) (toL μ fun v => |r' v|)⟫_ℝ := by
    rw [← h.iter_class (abs_BM hr') w₁, ← int_toL (abs_BM hω) hWr, ← integral_const_mul]
    exact integral_congr_ae (Eventually.of_forall fun u => by ring)
  have s3 : ⟪toL μ fun v => |ω v|, (h.opL^w₁) (toL μ fun v => |r' v|)⟫_ℝ ≤ lam top ^ w₁ * (a' * ρ ^ j) := by
    calc ⟪toL μ fun v => |ω v|, (h.opL^w₁) (toL μ fun v => |r' v|)⟫_ℝ
        ≤ ‖toL μ fun v => |ω v|‖ * ‖(h.opL^w₁) (toL μ fun v => |r' v|)‖ := real_inner_le_norm _ _
      _ ≤ 1 * (lam top ^ w₁ * (a' * ρ ^ j)) := mul_le_mul habs ((hL w₁ _).trans (mul_le_mul_of_nonneg_left
          ((toL_abs_le hr').trans hrn) (pow_nonneg hl.le _))) (norm_nonneg _) zero_le_one
      _ = lam top ^ w₁ * (a' * ρ ^ j) := one_mul _
  calc |∫ u, ω u * S₁ r' u ∂μ| ≤ a * ⟪toL μ fun v => |ω v|, (h.opL^w₁) (toL μ fun v => |r' v|)⟫_ℝ := s1.trans s2.le
    _ ≤ a * (lam top ^ w₁ * (a' * ρ ^ j)) := mul_le_mul_of_nonneg_left s3 h₁.amp
    _ = a * a' * ρ ^ j * lam top ^ w₁ := by ring
end Gap

/-- **A gap gives the decay of correlations of insertions.** -/
theorem window_gap [MeasurableSpace.CountablyGenerated Ω] (h : GoodKernel μ k C) (h0 : ∀ u v, 0 ≤ k u v)
    (hkτ : ∀ u v, k (τ u) v = k u v) {ρ : ℝ} (hρ0 : 0 ≤ ρ) (hρ1 : ρ < 1) (hne : loop μ k 0 ≠ 0)
    (hgap : ∀ (ι : Type) (lam : ι → ℝ) (top : ι), Spectrum lam top → (∀ n : ℕ, loop μ k n = ∑' j, lam j ^ (n+2)) →
      ∀ j, j ≠ top → lam j ≤ ρ * lam top)
    {w₁ w₂ : ℕ} {a a' : ℝ} {S₁ S₂ : (Ω → ℝ) → Ω → ℝ} (h₁ : Insertion μ k τ w₁ a S₁) (h₂ : Insertion μ k τ w₂ a' S₂) :
    ∃ (f g : ℝ) (cc : ℕ → ℝ),
      Tendsto (fun n => (∫ u, S₁ ((op μ k)^[n+1] fun v => k v u) u ∂μ) / loop μ k (n + w₁)) atTop (𝓝 f) ∧
      (∀ t : ℕ, Tendsto (fun n => (∫ u, (op μ k)^[t] (S₂ ((op μ k)^[n+1] fun v => k v u)) u ∂μ) / loop μ k (n + (t + w₂)))
        atTop (𝓝 g)) ∧
      (∀ j : ℕ, Tendsto (fun n => (∫ u, S₁ ((op μ k)^[j] (S₂ ((op μ k)^[n+1] fun v => k v u))) u ∂μ) /
        loop μ k (n + (w₁ + (j + w₂)))) atTop (𝓝 (cc j))) ∧
      ∀ j : ℕ, |cc j - f * g| ≤ a * a' * ρ ^ j := by
  obtain ⟨ι, b, lam, hb, hpos, hsum2, htr⟩ := h.eigen
  have hj0 : ∃ j0, lam j0 ≠ 0 := by
    by_contra hcon
    push Not at hcon
    refine hne ((htr 0).unique ?_)
    have e0 : (fun j => lam j ^ (0+2)) = fun _ => (0:ℝ) := funext fun j => by rw [hcon j]; norm_num
    rw [e0]; exact hasSum_zero
  obtain ⟨j0, hj0⟩ := hj0
  obtain ⟨top, hsp⟩ := top_exists' hpos hsum2 hj0
  have hg := hgap ι lam top hsp (fun n => (htr n).tsum_eq.symm)
  have hl : 0 < lam top := hsp.top_pos
  have hit := iter_insertion h h0 hkτ
  refine ⟨_, (∫ u, topf h (b top) (lam top) u * S₂ (topf h (b top) (lam top)) u ∂μ) / lam top ^ w₂,
    fun j => (∫ u, topf h (b top) (lam top) u * S₁ ((op μ k)^[j] (S₂ (topf h (b top) (lam top)))) u ∂μ) /
      lam top ^ (w₁ + (j + w₂)), ins_limit h hkτ b lam hb hpos top hl hρ0 hρ1 hg h₁, fun t => ?_, fun j => ?_,
    fun j => ins_decay h h0 hkτ b lam hb hpos top hl hsp.le_top hρ0 hg h₁ h₂ j⟩
  · have h3 := ins_limit h hkτ b lam hb hpos top hl hρ0 hρ1 hg ((hit t).comp h h0 h₂)
    have e : (∫ u, topf h (b top) (lam top) u * (op μ k)^[t] (S₂ (topf h (b top) (lam top))) u ∂μ) / lam top ^ (t + w₂) =
        (∫ u, topf h (b top) (lam top) u * S₂ (topf h (b top) (lam top)) u ∂μ) / lam top ^ w₂ := by
      rw [ins_iter h b lam hb top hl t (h₂.bm (topf_BM h (b top) (lam top))), pow_add,
        mul_div_mul_left _ _ (pow_ne_zero t hl.ne')]
    rwa [e] at h3
  · exact ins_limit h hkτ b lam hb hpos top hl hρ0 hρ1 hg (h₁.comp h h0 ((hit j).comp h h0 h₂))

end YMR110x.Win
#print axioms YMR110x.Win.ins_limit
#print axioms YMR110x.Win.ins_decay
#print axioms YMR110x.Win.window_gap
