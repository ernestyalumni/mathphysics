import DetKer
import Transfer
/-!
# YM-R110xw: the largest eigenvalues and their eigenfunctions in the two sectors

`Reads (Abox l ε β) y lam top`: `lam` are the eigenvalues on the circle `y` in the sector with the sign `ε` of the center symmetry of
the direction 1, `lam top` is the largest one.

* `top_le`: a comparison of the traces of all powers gives a comparison of the largest eigenvalues.
* `op_sector`: on functions with the sign `ε` the operators of `ker β` and of its part with the sign `ε` agree.
* `sector`: a function `φ` with `φ (flip u) = ε φ u` and `∫ φ² = 1`, bounded and measurable, with
  `∫ φ * T^n φ = lam top ^ n` for all `n`; and `∫ f * T^n f ≤ lam top ^ n * ∫ f²` for every `f` with the sign `ε`.
* `sector_abs`: `∫ |φ| * T^n |φ| ≤ lam₀ top₀ ^ n` for the eigenfunction `φ` of any of the two sectors, where `lam₀ top₀` is the
  largest eigenvalue for `ε = 1`, because `|φ|` is even.
* `box_le`: the partition function of the class `false` is at most a constant times the power of the largest eigenvalue for `ε = 1`.
-/
set_option autoImplicit false
set_option maxHeartbeats 800000
noncomputable section
namespace YMR110x.Det
open MeasureTheory Filter Topology Set YMR110x.Win
open scoped InnerProductSpace ENNReal

/-- A comparison of the traces of all powers gives a comparison of the largest eigenvalues. -/
theorem top_le {ι ι' : Type} {lam : ι → ℝ} {top : ι} {lam' : ι' → ℝ} {top' : ι'} (h : Spectrum lam top) (h' : Spectrum lam' top')
    (hle : ∀ n, 2 ≤ n → tr lam n ≤ tr lam' n) : lam top ≤ lam' top' := by
  have h1 : lam top ^ 2 ≤ lam' top' ^ 2 := by
    refine root_limit (C := 1 + exc lam' top' 2) (sq_nonneg _) fun n => ?_
    have hn : 2 ≤ 2 * (n+1) := by omega
    have a1 : lam top ^ (2*(n+1)) ≤ tr lam (2*(n+1)) := by
      rw [tr_eq h hn]
      exact le_mul_of_one_le_right (pow_nonneg h.top_pos.le _) (by linarith [exc_nonneg h (2*(n+1))])
    have a2 : tr lam' (2*(n+1)) ≤ (1 + exc lam' top' 2) * lam' top' ^ (2*(n+1)) := by
      rw [tr_eq h' hn, mul_comm]
      exact mul_le_mul_of_nonneg_right (by linarith [exc_anti h' (le_refl 2) hn]) (pow_nonneg h'.top_pos.le _)
    rw [← pow_mul, ← pow_mul]
    exact a1.trans ((hle _ hn).trans a2)
  exact (abs_le_of_sq_le_sq' h1 h'.top_pos.le).2

section Sign
variable {Ω : Type} [MeasurableSpace Ω] {μ : Measure Ω} [IsProbabilityMeasure μ] {K : Ω → Ω → ℝ} {C : ℝ} {τ : Ω → Ω} {ε : ℝ}

theorem op_sector (h : GoodKernel μ K C) (hτ : MeasurePreserving τ μ μ) (h2 : ∀ u, τ (τ u) = u)
    (hK : ∀ u v, K (τ u) (τ v) = K u v) (hε : ε * ε = 1) {f : Ω → ℝ} (hf : BM f) (hfe : ∀ u, f (τ u) = ε * f u) :
    op μ (half K τ ε) f = op μ K f ∧ ∀ u, op μ K f (τ u) = ε * op μ K f u := by
  have hK' : ∀ u v, K (τ u) v = K u (τ v) := fun u v => by rw [← hK u (τ v), h2]
  have i1 := fun u => h.section_int (hf.integrable (μ := μ)) u
  have e1 : ∀ u, ∫ v, K u (τ v) * f v ∂μ = ε * op μ K f u := by
    intro u
    unfold op
    rw [← int_flip hτ h2 fun v => K u v * f v, ← integral_const_mul]
    refine integral_congr_ae (Eventually.of_forall fun v => ?_)
    change K u (τ v) * f v = ε * (K u (τ v) * f (τ v))
    rw [hfe]
    linear_combination (-(K u (τ v) * f v)) * hε
  have i2 : ∀ u, Integrable (fun v => K u (τ v) * f v) μ := fun u =>
    prob_integrable ((h.meas.comp_measurable (measurable_const.prodMk hτ.measurable)).mul hf.1)
      (c := C * hf.2.choose) fun v => by
        rw [abs_mul]
        exact mul_le_mul (h.bound _ _) (hf.2.choose_spec v) (abs_nonneg _) h.C_nonneg
  constructor
  · funext u
    have e : ∀ v, half K τ ε u v * f v = (1/2) * (K u v * f v) + (ε/2) * (K u (τ v) * f v) := fun v => by
      unfold half; ring
    change ∫ v, half K τ ε u v * f v ∂μ = op μ K f u
    rw [integral_congr_ae (Eventually.of_forall e), integral_add ((i1 u).const_mul _) ((i2 u).const_mul _),
      integral_const_mul, integral_const_mul, e1 u]
    change 1/2 * op μ K f u + ε/2 * (ε * op μ K f u) = op μ K f u
    linear_combination (op μ K f u / 2) * hε
  · intro u
    rw [← e1 u]
    exact integral_congr_ae (Eventually.of_forall fun v => by change K (τ u) v * f v = K u (τ v) * f v; rw [hK'])

theorem iter_sector (h : GoodKernel μ K C) (hτ : MeasurePreserving τ μ μ) (h2 : ∀ u, τ (τ u) = u)
    (hK : ∀ u v, K (τ u) (τ v) = K u v) (hε : ε * ε = 1) {f : Ω → ℝ} (hf : BM f) (hfe : ∀ u, f (τ u) = ε * f u) (n : ℕ) :
    (op μ (half K τ ε))^[n] f = (op μ K)^[n] f ∧ ∀ u, ((op μ K)^[n] f) (τ u) = ε * ((op μ K)^[n] f) u := by
  induction n with
  | zero => exact ⟨rfl, hfe⟩
  | succ n ih =>
    obtain ⟨o1, o2⟩ := op_sector h hτ h2 hK hε (h.iter_BM hf n) ih.2
    constructor
    · rw [Function.iterate_succ_apply', Function.iterate_succ_apply', ih.1, o1]
    · intro u; rw [Function.iterate_succ_apply']; exact o2 u

/-- The quadratic form of a power of the operator of a kernel. -/
theorem quad_iter (h : GoodKernel μ K C) {f : Ω → ℝ} (hf : BM f) (n : ℕ) :
    ∫ u, f u * (op μ K)^[n] f u ∂μ = ⟪toL μ f, (h.opL^n) (toL μ f)⟫_ℝ := by
  rw [int_toL hf (h.iter_BM hf n), h.iter_class hf n]
end Sign

section Lattice
variable {y l : ℕ} [NeZero y] [NeZero l] {β ε : ℝ}

theorem loop_box (hβ : 0 ≤ β) (hε : ε = 1 ∨ ε = -1) (m : ℕ) :
    loop (spm ![y, l, l]) (half (ker β) flip ε) m = Abox l ε β (m+2) y := by
  rw [Abox_eq, loop_half (ker_good (M := ![y, l, l]) hβ) flip_mp flip_flip ker_flip hε m, Z_sd, Z_sd, Z_slices hβ, Z_slices hβ]
  rfl

/-- **The top eigenfunction of a sector.** -/
theorem sector (hβ : 0 ≤ β) (hε : ε = 1 ∨ ε = -1) {ι : Type} {lam : ι → ℝ} {top : ι} (H : Reads (Abox l ε β) y lam top) :
    (∃ φ : Space ![y, l, l] → ℝ, BM φ ∧ (∀ u, φ (flip u) = ε * φ u) ∧ ∫ u, φ u ^ 2 ∂spm ![y, l, l] = 1 ∧
      ∀ n : ℕ, ∫ u, φ u * (op (spm ![y, l, l]) (ker β))^[n] φ u ∂spm ![y, l, l] = lam top ^ n) ∧
    ∀ f : Space ![y, l, l] → ℝ, BM f → (∀ u, f (flip u) = ε * f u) → ∀ n : ℕ,
      ∫ u, f u * (op (spm ![y, l, l]) (ker β))^[n] f u ∂spm ![y, l, l] ≤ lam top ^ n * ∫ u, f u ^ 2 ∂spm ![y, l, l] := by
  have hk := ker_good (M := ![y, l, l]) hβ
  have hh := half_good hk flip_mp flip_flip ker_flip hε
  have hε2 : ε * ε = 1 := by rcases hε with rfl | rfl <;> norm_num
  obtain ⟨ι', b, lam', hb, hpos, hsum, htr⟩ := hh.eigen
  have hA : ∀ n, 2 ≤ n → Abox l ε β n y = tr lam' n := by
    intro n hn
    obtain ⟨m, rfl⟩ := Nat.exists_eq_add_of_le' hn
    rw [← loop_box hβ hε m]
    exact (htr m).tsum_eq.symm
  have hp : 0 < Abox l ε β 2 y := by
    rw [H.2 2 le_rfl, tr_eq H.1 le_rfl]
    exact mul_pos (pow_pos H.1.top_pos _) (by linarith [exc_nonneg H.1 2])
  have hj0 : ∃ j0, lam' j0 ≠ 0 := by
    by_contra hcon
    push Not at hcon
    have h1 : tr lam' 2 = 0 := by
      unfold tr
      have e0 : (fun j => lam' j ^ 2) = fun _ => (0:ℝ) := funext fun j => by rw [hcon j]; norm_num
      rw [e0]; exact tsum_zero
    rw [hA 2 le_rfl, h1] at hp
    exact lt_irrefl _ hp
  obtain ⟨j0, hj0⟩ := hj0
  obtain ⟨top', hsp⟩ := top_exists' hpos hsum hj0
  have htop : lam' top' = lam top := le_antisymm
    (top_le hsp H.1 fun n hn => by rw [← hA n hn, H.2 n hn]) (top_le H.1 hsp fun n hn => by rw [← hA n hn, H.2 n hn])
  have hl : lam top ≠ 0 := H.1.top_pos.ne'
  have he1 : ‖b top'‖ = 1 := b.orthonormal.1 top'
  have hee : ⟪b top', b top'⟫_ℝ = 1 := by rw [real_inner_self_eq_norm_sq, he1]; norm_num
  have hbt : hh.opL (b top') = lam top • b top' := by rw [hb, htop]
  have hsq : ∀ f : Space ![y, l, l] → ℝ, BM f → ∫ u, f u ^ 2 ∂spm ![y, l, l] = ‖toL (spm ![y, l, l]) f‖ ^ 2 := fun f hf => by
    rw [← real_inner_self_eq_norm_sq, ← int_toL hf hf]
    exact integral_congr_ae (Eventually.of_forall fun u => sq (f u))
  -- the sign of the eigenfunction
  have hkτ : ∀ u v, half (ker β) flip ε (flip u) v = ε * half (ker (M := ![y, l, l]) β) flip ε u v := by
    intro u v
    have hK' : ker β (flip u) v = ker β u (flip v) := by rw [← ker_flip u (flip v), flip_flip]
    unfold half
    rw [hK', ker_flip]
    linear_combination (-(ker β u (flip v)) / 2) * hε2
  have hφe : ∀ u, topf hh (b top') (lam top) (flip u) = ε * topf hh (b top') (lam top) u := by
    intro u
    have hs : hh.sec (flip u) = ε • hh.sec u := by
      refine Lp.ext ?_
      filter_upwards [hh.sec_ae (flip u), hh.sec_ae u, Lp.coeFn_smul ε (hh.sec u)] with v h1 h2 h3
      rw [h1, h3, Pi.smul_apply, h2, hkτ, smul_eq_mul]
    unfold topf
    rw [hs, real_inner_smul_left]
    ring
  have hφ := topf_BM hh (b top') (lam top)
  refine ⟨⟨topf hh (b top') (lam top), hφ, hφe, ?_, fun n => ?_⟩, fun f hf hfe n => ?_⟩
  · rw [hsq _ hφ, topf_class hh hl hbt, he1, one_pow]
  · rw [← (iter_sector hk flip_mp flip_flip ker_flip hε2 hφ hφe n).1, quad_iter hh hφ n, topf_class hh hl hbt,
      pow_eigen hh.opL hbt n, real_inner_smul_right, hee, mul_one]
  · rw [← (iter_sector hk flip_mp flip_flip ker_flip hε2 hf hfe n).1, quad_iter hh hf n, hsq f hf]
    have h1 := norm_le_top b hh.opL lam' hb hh.opL_symm hpos top' hsp.le_top
    rw [htop] at h1
    have h2 := pow_norm_le hh.opL H.1.top_pos.le h1 n (toL (spm ![y, l, l]) f)
    calc ⟪toL (spm ![y, l, l]) f, (hh.opL^n) (toL (spm ![y, l, l]) f)⟫_ℝ ≤
          ‖toL (spm ![y, l, l]) f‖ * ‖(hh.opL^n) (toL (spm ![y, l, l]) f)‖ := real_inner_le_norm _ _
      _ ≤ ‖toL (spm ![y, l, l]) f‖ * (lam top ^ n * ‖toL (spm ![y, l, l]) f‖) := mul_le_mul_of_nonneg_left h2 (norm_nonneg _)
      _ = _ := by ring

/-- The absolute value of a function with a sign is even. -/
theorem sector_abs (hβ : 0 ≤ β) (hε : ε = 1 ∨ ε = -1) {ι : Type} {lam : ι → ℝ} {top : ι} (H : Reads (Abox l 1 β) y lam top)
    {φ : Space ![y, l, l] → ℝ} (hφ : BM φ) (he : ∀ u, φ (flip u) = ε * φ u) (h1 : ∫ u, φ u ^ 2 ∂spm ![y, l, l] = 1) (n : ℕ) :
    ∫ u, |φ u| * (op (spm ![y, l, l]) (ker β))^[n] (fun v => |φ v|) u ∂spm ![y, l, l] ≤ lam top ^ n := by
  have h2 := (sector hβ (Or.inl rfl) H).2 (fun v => |φ v|) (abs_BM hφ) (fun u => by
    rw [he, abs_mul, one_mul]
    rcases hε with rfl | rfl <;> simp) n
  simp only [sq_abs, h1, mul_one] at h2
  exact h2

/-- The partition function of the class `false` and the largest eigenvalue for `ε = 1`. -/
theorem box_le {ι : Type} {lam : ι → ℝ} {top : ι} (H : Reads (Abox l 1 β) y lam top) {n : ℕ} [NeZero n] (hn : 2 ≤ n) :
    Z (sd y ![n, l, l]) false β ≤ 2 * (1 + exc lam top 2) * lam top ^ n := by
  have h1 := H.2 n hn
  rw [Abox_eq, tr_eq H.1 hn] at h1
  have h2 : 0 < Z (bx n y l) true β := Z_pos _ _
  have h3 : Z (sd y ![n, l, l]) false β = Z (bx n y l) false β := (Z_swap y n l false β)
  have h4 := mul_le_mul_of_nonneg_left (exc_anti H.1 (le_refl 2) hn) (pow_nonneg H.1.top_pos.le n)
  rw [h3]
  nlinarith
end Lattice
end YMR110x.Det
#print axioms YMR110x.Det.top_le
#print axioms YMR110x.Det.sector
#print axioms YMR110x.Det.sector_abs
#print axioms YMR110x.Det.box_le
