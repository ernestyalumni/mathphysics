import GapLimit
/-!
# YM-R110x: a gap of a good kernel gives the decay of correlations (no lattice)

`gap_cluster`: let `k` be a good kernel on a probability space, and let every family of numbers `lam j ≥ 0` whose power sums
are the closed chains `loop μ k n` have a gap `ρ < 1` below its largest member.  Then for bounded measurable functions `F`,
`G` with the bounds `a`, `c`:

* the ratios `loopW μ k F n / loop μ k n` have a limit `f` (the expectation of `F` in the top eigenvector), and those of
  `G` a limit `g`;
* the ratios with `G` alone at the point `t+1` have the same limit `g` for every `t`;
* the ratios with `F` and `G` at the same point have a limit `cc 0`, with `G` moved by `t+1` steps a limit `cc (t+1)`;
* `|cc t - f * g| ≤ a * c * ρ ^ t`.
-/
set_option autoImplicit false
set_option maxHeartbeats 800000
noncomputable section
namespace YMR110x
open MeasureTheory Filter Topology Set
open scoped InnerProductSpace ENNReal

theorem top_exists' {ι : Type} {lam : ι → ℝ} (h0 : ∀ j, 0 ≤ lam j) (hs : Summable fun j => lam j ^ 2) {j0 : ι}
    (hj : lam j0 ≠ 0) : ∃ top, Spectrum lam top := by
  have hp : 0 < lam j0 := lt_of_le_of_ne (h0 j0) hj.symm
  have h1 := hs.tendsto_cofinite_zero.eventually (gt_mem_nhds (show 0 < lam j0 ^ 2 by positivity))
  have h2 : {j | ¬ lam j ^ 2 < lam j0 ^ 2}.Finite := h1
  obtain ⟨top, ht, hm⟩ := h2.toFinset.exists_max_image lam ⟨j0, by simp⟩
  have h3 : lam j0 ≤ lam top := hm j0 (by simp)
  refine ⟨top, ⟨hp.trans_le h3, h0, fun j => ?_, hs⟩⟩
  by_cases hq : lam j ^ 2 < lam j0 ^ 2
  · exact (lt_of_pow_lt_pow_left₀ 2 hp.le hq).le.trans h3
  · exact hm j (by simpa using hq)

section Hilbert
variable {E : Type} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

theorem pow_symm_eigen (T : E →L[ℝ] E) (hs : (T : E →ₗ[ℝ] E).IsSymmetric) {e : E} {l : ℝ} (h : T e = l • e) (n : ℕ)
    (x : E) : ⟪e, (T^n) x⟫_ℝ = l^n * ⟪e, x⟫_ℝ := by
  induction n with
  | zero => simp
  | succ n ih =>
    have e1 : (T^(n+1)) x = T ((T^n) x) := by rw [pow_succ']; rfl
    have h1 : ⟪e, T ((T^n) x)⟫_ℝ = ⟪T e, (T^n) x⟫_ℝ := (hs e ((T^n) x)).symm
    rw [e1, h1, h, real_inner_smul_left, ih, pow_succ]; ring
end Hilbert

variable {Ω : Type} [MeasurableSpace Ω] {μ : Measure Ω} [IsProbabilityMeasure μ] {k : Ω → Ω → ℝ} {C : ℝ}

/-- **A gap gives the decay of correlations.** -/
theorem gap_cluster [MeasurableSpace.CountablyGenerated Ω] (h : GoodKernel μ k C) {ρ : ℝ} (hρ0 : 0 ≤ ρ) (hρ1 : ρ < 1)
    (hne : loop μ k 0 ≠ 0)
    (hgap : ∀ (ι : Type) (lam : ι → ℝ) (top : ι), Spectrum lam top → (∀ n : ℕ, loop μ k n = ∑' j, lam j ^ (n+2)) →
      ∀ j, j ≠ top → lam j ≤ ρ * lam top)
    {F G : Ω → ℝ} {a c : ℝ} (hF : StronglyMeasurable F) (ha : ∀ u, |F u| ≤ a) (hG : StronglyMeasurable G)
    (hc : ∀ u, |G u| ≤ c) :
    ∃ (f g : ℝ) (cc : ℕ → ℝ),
      Tendsto (fun n => loopW μ k F n / loop μ k n) atTop (𝓝 f) ∧
      Tendsto (fun n => loopW μ k G n / loop μ k n) atTop (𝓝 g) ∧
      (∀ t : ℕ, Tendsto (fun n => loopFG μ k (fun _ => 1) G t n / loop μ k (n + t)) atTop (𝓝 g)) ∧
      Tendsto (fun n => loopW μ k (fun u => F u * G u) n / loop μ k n) atTop (𝓝 (cc 0)) ∧
      (∀ t : ℕ, Tendsto (fun n => loopFG μ k F G t n / loop μ k (n + t)) atTop (𝓝 (cc (t+1)))) ∧
      ∀ t : ℕ, |cc t - f * g| ≤ a * c * ρ ^ t := by
  haveI : Nonempty Ω := nonempty_of_isProbabilityMeasure μ
  have ha0 : 0 ≤ a := (abs_nonneg _).trans (ha (Classical.arbitrary Ω))
  have hc0 : 0 ≤ c := (abs_nonneg _).trans (hc (Classical.arbitrary Ω))
  have hC := h.C_nonneg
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
  have he : ‖b top‖ = 1 := b.orthonormal.1 top
  have hrl : 0 ≤ ρ * lam top := mul_nonneg hρ0 hl.le
  -- the function 1
  have m1 : StronglyMeasurable (fun _ : Ω => (1:ℝ)) := stronglyMeasurable_const
  have b1 : ∀ u : Ω, |(fun _ : Ω => (1:ℝ)) u| ≤ 1 := fun _ => by simp
  have hone : mulL m1 b1 (b top) = b top := by
    refine Lp.ext ?_
    filter_upwards [mulL_ae m1 b1 (b top)] with u hu
    rw [hu, one_mul]
  have hee : ⟪b top, b top⟫_ℝ = 1 := by rw [real_inner_self_eq_norm_sq, he]; norm_num
  -- the closed chains without a function
  have hD : ∀ n, |loop μ k n - lam top ^ n * lam top ^ 2| ≤ C^2 * (ρ * lam top)^n := by
    intro n
    have h1 := h.loopW_near b lam hb hpos top hρ0 hg m1 b1 n
    rw [loopW_one, hone, hee, mul_one, pow_add, one_mul] at h1
    exact h1
  have hDt : ∀ t n, |loop μ k (n + t) - lam top ^ n * lam top ^ (t+2)| ≤ C^2 * (ρ * lam top)^t * (ρ * lam top)^n := by
    intro t n
    have h1 := hD (n + t)
    have e1 : lam top ^ (n + t) * lam top ^ 2 = lam top ^ n * lam top ^ (t+2) := by ring
    have e2 : C^2 * (ρ * lam top)^(n + t) = C^2 * (ρ * lam top)^t * (ρ * lam top)^n := by ring
    rw [e1, e2] at h1
    exact h1
  have hB2 : lam top ^ 2 ≠ 0 := pow_ne_zero 2 hl.ne'
  have hBt : ∀ t : ℕ, lam top ^ (t+2) ≠ 0 := fun t => pow_ne_zero _ hl.ne'
  -- one function at one point
  have one : ∀ {H : Ω → ℝ} {d : ℝ} (hH : StronglyMeasurable H) (hd : ∀ u, |H u| ≤ d),
      Tendsto (fun n => loopW μ k H n / loop μ k n) atTop (𝓝 ⟪mulL hH hd (b top), b top⟫_ℝ) := by
    intro H d hH hd
    have hN : ∀ n, |loopW μ k H n - lam top ^ n * (lam top ^ 2 * ⟪mulL hH hd (b top), b top⟫_ℝ)| ≤
        d * C^2 * (ρ * lam top)^n := by
      intro n
      have h1 := h.loopW_near b lam hb hpos top hρ0 hg hH hd n
      have e1 : lam top ^ (n+2) * ⟪mulL hH hd (b top), b top⟫_ℝ =
          lam top ^ n * (lam top ^ 2 * ⟪mulL hH hd (b top), b top⟫_ℝ) := by ring
      rwa [e1] at h1
    have h2 := ratio_limit hl hρ0 hρ1 hB2 hN hD
    rwa [mul_div_cancel_left₀ _ hB2] at h2
  -- two functions
  have two : ∀ {H : Ω → ℝ} {d : ℝ} (hH : StronglyMeasurable H) (hd : ∀ u, |H u| ≤ d) (t : ℕ),
      Tendsto (fun n => loopFG μ k H G t n / loop μ k (n + t)) atTop
        (𝓝 (⟪mulL hH hd (b top), (h.opL^(t+1)) (mulL hG hc (b top))⟫_ℝ / lam top ^ (t+1))) := by
    intro H d hH hd t
    have hN : ∀ n, |loopFG μ k H G t n - lam top ^ n *
        (lam top * ⟪mulL hH hd (b top), (h.opL^(t+1)) (mulL hG hc (b top))⟫_ℝ)| ≤ d * c * C^(t+2) * (ρ * lam top)^n := by
      intro n
      have h1 := h.loopFG_near b lam hb hpos top hρ0 hg hH hd hG hc t n
      have e1 : lam top ^ (n+1) * ⟪mulL hH hd (b top), (h.opL^(t+1)) (mulL hG hc (b top))⟫_ℝ =
          lam top ^ n * (lam top * ⟪mulL hH hd (b top), (h.opL^(t+1)) (mulL hG hc (b top))⟫_ℝ) := by ring
      rwa [e1] at h1
    have h2 := ratio_limit hl hρ0 hρ1 (hBt t) hN (hDt t)
    have e2 : lam top * ⟪mulL hH hd (b top), (h.opL^(t+1)) (mulL hG hc (b top))⟫_ℝ / lam top ^ (t+2) =
        ⟪mulL hH hd (b top), (h.opL^(t+1)) (mulL hG hc (b top))⟫_ℝ / lam top ^ (t+1) := by
      rw [pow_succ (lam top) (t+1)]
      field_simp
    rwa [e2] at h2
  have gdef : ⟪b top, mulL hG hc (b top)⟫_ℝ = ⟪mulL hG hc (b top), b top⟫_ℝ := real_inner_comm _ _
  refine ⟨⟪mulL hF ha (b top), b top⟫_ℝ, ⟪mulL hG hc (b top), b top⟫_ℝ,
    fun t => ⟪mulL hF ha (b top), (h.opL^t) (mulL hG hc (b top))⟫_ℝ / lam top ^ t, one hF ha, one hG hc, ?_, ?_, ?_, ?_⟩
  · intro t
    have h1 := two m1 b1 t
    rw [hone, pow_symm_eigen h.opL h.opL_symm (hb top) (t+1), gdef, mul_div_cancel_left₀ _ (pow_ne_zero _ hl.ne')] at h1
    exact h1
  · have mFG : StronglyMeasurable fun u => F u * G u := hF.mul hG
    have bFG : ∀ u, |F u * G u| ≤ a * c := fun u => by
      rw [abs_mul]; exact mul_le_mul (ha u) (hc u) (abs_nonneg _) ha0
    have h1 := one mFG bFG
    have e1 : ⟪mulL mFG bFG (b top), b top⟫_ℝ = ⟪mulL hF ha (b top), (h.opL^0) (mulL hG hc (b top))⟫_ℝ / lam top ^ 0 := by
      have e0 : (h.opL^0) (mulL hG hc (b top)) = mulL hG hc (b top) := by rw [pow_zero]; rfl
      rw [e0, pow_zero, div_one, mulL_inner, mulL_inner]
      refine integral_congr_ae ?_
      filter_upwards [mulL_ae hG hc (b top)] with u hu
      rw [hu]; ring
    rwa [e1] at h1
  · exact fun t => two hF ha t
  · intro t
    obtain ⟨r, e, hr⟩ := pow_decomp b h.opL lam hb h.opL_symm hpos top hρ0 hg t (mulL hG hc (b top))
    have hlt : 0 < lam top ^ t := pow_pos hl t
    have e1 : ⟪mulL hF ha (b top), (h.opL^t) (mulL hG hc (b top))⟫_ℝ / lam top ^ t -
        ⟪mulL hF ha (b top), b top⟫_ℝ * ⟪mulL hG hc (b top), b top⟫_ℝ = ⟪mulL hF ha (b top), r⟫_ℝ / lam top ^ t := by
      rw [e, inner_add_right, real_inner_smul_right, gdef]
      field_simp
      ring
    rw [e1, abs_div, abs_of_pos hlt, div_le_iff₀ hlt]
    have h3 : ‖mulL hF ha (b top)‖ ≤ a := by
      have h4 := mulL_norm hF ha (b top)
      rwa [he, mul_one] at h4
    have h5 : ‖mulL hG hc (b top)‖ ≤ c := by
      have h4 := mulL_norm hG hc (b top)
      rwa [he, mul_one] at h4
    calc |⟪mulL hF ha (b top), r⟫_ℝ| ≤ ‖mulL hF ha (b top)‖ * ‖r‖ := abs_real_inner_le_norm _ _
      _ ≤ a * ((ρ * lam top)^t * c) :=
          mul_le_mul h3 (hr.trans (mul_le_mul_of_nonneg_left h5 (pow_nonneg hrl t))) (norm_nonneg _) ha0
      _ = a * c * ρ^t * lam top ^ t := by rw [mul_pow]; ring

end YMR110x
#print axioms YMR110x.gap_cluster
