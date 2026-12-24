import Mathlib
import AltDiff
import AltGrid
import AltProduct
import AltNum
import AltFree
import Alternating

/-!
# YM-R110xa, part 7: from the matrix `K` to the function `r = log det (K / w)`

`H_of_K`: for a `4 × 4` matrix function `K a b c z` whose entries are analytic and bounded in a
strip, which is close to `w` near the zeros of `w` (third order) and whose determinant on the
real axis is real and at least `(λ w)^4`, the function `log (det K / w^4)` satisfies the
hypothesis of `alternating_core`.  `alternating_K`: Lemma 11 for such `K`.
-/

set_option maxHeartbeats 1000000

open Finset Real

noncomputable section

namespace YMAlt

/-! ### Determinants of `4 × 4` complex matrices -/

theorem det_differentiableAt (A : ℂ → Matrix (Fin 4) (Fin 4) ℂ) (z0 : ℂ)
    (h : ∀ i j, DifferentiableAt ℂ (fun z => A z i j) z0) :
    DifferentiableAt ℂ (fun z => (A z).det) z0 := by
  simp only [Matrix.det_apply, Units.smul_def, zsmul_eq_mul]
  fun_prop

theorem det_norm_le (A : Matrix (Fin 4) (Fin 4) ℂ) (M : ℝ) (h : ∀ i j, ‖A i j‖ ≤ M) :
    ‖A.det‖ ≤ 24 * M ^ 4 := by
  rw [Matrix.det_apply]
  refine (norm_sum_le _ _).trans ?_
  have h1 : ∀ σ ∈ (Finset.univ : Finset (Equiv.Perm (Fin 4))),
      ‖Equiv.Perm.sign σ • ∏ i, A (σ i) i‖ ≤ M ^ 4 := by
    intro σ _
    have h2 : ‖Equiv.Perm.sign σ • ∏ i, A (σ i) i‖ = ‖∏ i, A (σ i) i‖ := by
      rcases Int.units_eq_one_or (Equiv.Perm.sign σ) with h3 | h3 <;> rw [h3] <;> simp
    rw [h2, norm_prod]
    calc ∏ i, ‖A (σ i) i‖ ≤ ∏ _i : Fin 4, M :=
          Finset.prod_le_prod (fun i _ => norm_nonneg _) (fun i _ => h _ _)
      _ = M ^ 4 := by simp
  refine (Finset.sum_le_sum h1).trans ?_
  simp [Fintype.card_perm, Nat.factorial]

/-- A bounded analytic function on a disc is Lipschitz on the disc of a quarter of the radius. -/
theorem lip_of_bound {g : ℂ → ℂ} {z0 : ℂ} {R M : ℝ} (hR : 0 < R)
    (hg : ∀ z, ‖z - z0‖ < R → DifferentiableAt ℂ g z ∧ ‖g z‖ ≤ M) {z : ℂ}
    (hz : ‖z - z0‖ ≤ R / 4) : ‖g z - g z0‖ ≤ 2 * M / R * ‖z - z0‖ := by
  have hR0 : R ≠ 0 := hR.ne'
  have key : ∀ x ∈ segment ℝ z0 z, DifferentiableAt ℂ g x ∧ ‖deriv g x‖ ≤ M / (R / 2) := by
    intro x hx
    obtain ⟨u, v, hu, hv, huv, rfl⟩ := hx
    have hx' : u • z0 + v • z - z0 = (v : ℂ) * (z - z0) := by
      have hu' : (u : ℂ) = 1 - v := by
        have : u = 1 - v := by linarith
        rw [this]; push_cast; ring
      simp only [Complex.real_smul]
      rw [hu']; ring
    have hv1 : v ≤ 1 := by linarith
    have hxn : ‖u • z0 + v • z - z0‖ ≤ R / 4 := by
      rw [hx', norm_mul, Complex.norm_real, Real.norm_of_nonneg hv]
      calc v * ‖z - z0‖ ≤ 1 * ‖z - z0‖ := mul_le_mul_of_nonneg_right hv1 (norm_nonneg _)
        _ ≤ R / 4 := by rw [one_mul]; exact hz
    have hball : ∀ y : ℂ, ‖y - (u • z0 + v • z)‖ ≤ R / 2 →
        DifferentiableAt ℂ g y ∧ ‖g y‖ ≤ M := by
      intro y hy
      apply hg y
      have e : y - z0 = (y - (u • z0 + v • z)) + (u • z0 + v • z - z0) := by ring
      rw [e]
      exact lt_of_le_of_lt (norm_add_le _ _) (by linarith)
    refine ⟨(hball _ (by rw [sub_self, norm_zero]; positivity)).1, ?_⟩
    have hd : DiffContOnCl ℂ g (Metric.ball (u • z0 + v • z) (R / 2)) := by
      refine ⟨fun y hy => ((hball y ?_).1).differentiableWithinAt,
        fun y hy => ((hball y ?_).1).continuousAt.continuousWithinAt⟩
      · have h1 := Metric.mem_ball.mp hy
        rw [dist_eq_norm] at h1
        exact h1.le
      · have h1 := Metric.mem_closedBall.mp (Metric.closure_ball_subset_closedBall hy)
        rw [dist_eq_norm] at h1
        exact h1
    exact Complex.norm_deriv_le_of_forall_mem_sphere_norm_le (by positivity) hd (fun y hy => by
      have h1 := Metric.mem_sphere.mp hy
      rw [dist_eq_norm] at h1
      exact (hball y h1.le).2)
  have h2 := Convex.norm_image_sub_le_of_norm_deriv_le (f := g) (s := segment ℝ z0 z)
    (C := M / (R / 2)) (fun x hx => (key x hx).1) (fun x hx => (key x hx).2) (convex_segment _ _)
    (left_mem_segment ℝ z0 z) (right_mem_segment ℝ z0 z)
  have e2 : 2 * M / R = M / (R / 2) := by fs_ring
  rw [e2]; exact h2

/-- The determinant of a small perturbation of the unit matrix. -/
theorem det_one_add_sub_one_le (E : Matrix (Fin 4) (Fin 4) ℂ) {ε : ℝ} (hε : 0 < ε)
    (hε4 : ε ≤ 1 / 4) (hE : ∀ i j, ‖E i j‖ ≤ ε) : ‖(1 + E).det - 1‖ ≤ 768 * ε := by
  have hε0 : ε ≠ 0 := hε.ne'
  have hg : ∀ s : ℂ, ‖s - 0‖ < 1 / ε →
      DifferentiableAt ℂ (fun s : ℂ => (1 + s • E).det) s ∧ ‖(1 + s • E).det‖ ≤ 384 := by
    intro s hs
    rw [sub_zero] at hs
    constructor
    · apply det_differentiableAt
      intro i j
      simp only [Matrix.add_apply, Matrix.smul_apply, smul_eq_mul]
      fun_prop
    · have h1 : ∀ i j, ‖(1 + s • E) i j‖ ≤ 2 := by
        intro i j
        simp only [Matrix.add_apply, Matrix.smul_apply, smul_eq_mul]
        have h2 : ‖(1 : Matrix (Fin 4) (Fin 4) ℂ) i j‖ ≤ 1 := by
          rw [Matrix.one_apply]; split_ifs <;> simp
        have h3 : ‖s * E i j‖ ≤ 1 := by
          rw [norm_mul]
          calc ‖s‖ * ‖E i j‖ ≤ 1 / ε * ε :=
                mul_le_mul hs.le (hE i j) (norm_nonneg _) (by positivity)
            _ = 1 := by fs_ring
        exact (norm_add_le _ _).trans (by linarith)
      have h4 := det_norm_le (1 + s • E) 2 h1
      norm_num at h4
      exact h4
  have h1le : ‖(1 : ℂ) - 0‖ ≤ 1 / ε / 4 := by
    rw [sub_zero, norm_one, le_div_iff₀ (by norm_num), le_div_iff₀ hε]
    linarith
  have h5 := lip_of_bound (g := fun s : ℂ => (1 + s • E).det) (z0 := 0) (R := 1 / ε) (M := 384)
    (by positivity) hg h1le
  simp only [one_smul, zero_smul, add_zero, Matrix.det_one, sub_zero, norm_one, mul_one] at h5
  have e : 2 * 384 / (1 / ε) = 768 * ε := by fs_ring
  rw [e] at h5
  exact h5

/-! ### The symbol with a complex first variable -/

/-- The symbol of the lattice Laplacian, first variable complex. -/
def wc (z : ℂ) (a b c : ℝ) : ℂ := (2 - 2 * Complex.cos z) + ((W3 a b c : ℝ) : ℂ)

theorem wc_ofReal (t a b c : ℝ) : wc (t : ℂ) a b c = ((wr t a b c : ℝ) : ℂ) := by
  unfold wc wr; push_cast; ring

theorem wc_periodic (z : ℂ) (a b c : ℝ) : wc (z + ((2 * π : ℝ) : ℂ)) a b c = wc z a b c := by
  unfold wc; push_cast; rw [Complex.cos_add_two_pi]

theorem wc_differentiable (a b c : ℝ) : Differentiable ℂ (fun z => wc z a b c) := by
  unfold wc; fun_prop

theorem cos_sub_one_le {u : ℂ} (hu : ‖u‖ ≤ 1) : ‖Complex.cos u - 1‖ ≤ ‖u‖ ^ 2 := by
  have n1 : ‖u * Complex.I‖ = ‖u‖ := by simp
  have n2 : ‖-u * Complex.I‖ = ‖u‖ := by simp
  have h1 := Complex.norm_exp_sub_one_sub_id_le (x := u * Complex.I) (by rw [n1]; exact hu)
  have h2 := Complex.norm_exp_sub_one_sub_id_le (x := -u * Complex.I) (by rw [n2]; exact hu)
  have e : Complex.cos u - 1 = ((Complex.exp (u * Complex.I) - 1 - u * Complex.I)
      + (Complex.exp (-u * Complex.I) - 1 - -u * Complex.I)) / 2 := by
    rw [Complex.cos]; ring
  have h3 : ‖(2 : ℂ)‖ = 2 := by norm_num
  rw [e, norm_div, h3, div_le_iff₀ (by norm_num)]
  have h4 := norm_add_le (Complex.exp (u * Complex.I) - 1 - u * Complex.I)
      (Complex.exp (-u * Complex.I) - 1 - -u * Complex.I)
  rw [n1] at h1; rw [n2] at h2
  linarith

theorem sin_le_two {u : ℂ} (hu : ‖u‖ ≤ 1) : ‖Complex.sin u‖ ≤ 2 * ‖u‖ := by
  have n1 : ‖u * Complex.I‖ = ‖u‖ := by simp
  have n2 : ‖-u * Complex.I‖ = ‖u‖ := by simp
  have h1 := Complex.norm_exp_sub_one_le (x := u * Complex.I) (by rw [n1]; exact hu)
  have h2 := Complex.norm_exp_sub_one_le (x := -u * Complex.I) (by rw [n2]; exact hu)
  have e : Complex.sin u = ((Complex.exp (-u * Complex.I) - 1)
      - (Complex.exp (u * Complex.I) - 1)) * Complex.I / 2 := by
    rw [Complex.sin]; ring
  have h3 : ‖(2 : ℂ)‖ = 2 := by norm_num
  rw [e, norm_div, norm_mul, Complex.norm_I, mul_one, h3, div_le_iff₀ (by norm_num)]
  have h4 := norm_sub_le (Complex.exp (-u * Complex.I) - 1) (Complex.exp (u * Complex.I) - 1)
  rw [n1] at h1; rw [n2] at h2
  linarith

theorem wc_near {t a b c : ℝ} {z : ℂ} (hz : ‖z - t‖ ≤ √(wr t a b c) / 16) :
    ‖wc z a b c - ((wr t a b c : ℝ) : ℂ)‖ ≤ wr t a b c / 2 := by
  have hw0 : 0 ≤ wr t a b c := (W3_nonneg a b c).trans (W3_le_wr t a b c)
  have hw16 : wr t a b c ≤ 16 := by
    unfold wr W3
    linarith [neg_one_le_cos t, neg_one_le_cos a, neg_one_le_cos b, neg_one_le_cos c]
  have hsin : |Real.sin t| ≤ √(wr t a b c) := by
    apply Real.abs_le_sqrt
    unfold wr
    nlinarith [sin_sq_add_cos_sq t, sq_nonneg (1 - cos t), W3_nonneg a b c]
  obtain ⟨ν, hν⟩ : ∃ ν : ℝ, ν = √(wr t a b c) := ⟨_, rfl⟩
  rw [← hν] at hz hsin
  have hν0 : 0 ≤ ν := by rw [hν]; exact Real.sqrt_nonneg _
  have hν2 : ν ^ 2 = wr t a b c := by rw [hν]; exact Real.sq_sqrt hw0
  have hν4 : ν ≤ 4 := by
    by_contra hcon
    rw [not_le] at hcon
    nlinarith
  obtain ⟨u, hu⟩ : ∃ u : ℂ, u = z - t := ⟨_, rfl⟩
  rw [← hu] at hz
  have hu0 := norm_nonneg u
  have hu1 : ‖u‖ ≤ 1 := by linarith
  have hz' : z = t + u := by rw [hu]; ring
  have e : wc z a b c - ((wr t a b c : ℝ) : ℂ)
      = -2 * (Complex.cos t * (Complex.cos u - 1) - Complex.sin t * Complex.sin u) := by
    rw [← wc_ofReal]
    unfold wc
    rw [hz', Complex.cos_add]
    ring
  have h2 : ‖(-2 : ℂ)‖ = 2 := by norm_num
  rw [e, norm_mul, h2]
  have hc : ‖Complex.cos (t : ℂ)‖ ≤ 1 := by
    rw [← Complex.ofReal_cos, Complex.norm_real]
    exact abs_cos_le_one t
  have hs : ‖Complex.sin (t : ℂ)‖ ≤ ν := by
    rw [← Complex.ofReal_sin, Complex.norm_real]
    exact hsin
  have h3 := cos_sub_one_le hu1
  have h4 := sin_le_two hu1
  have h5 : ‖Complex.cos t * (Complex.cos u - 1) - Complex.sin t * Complex.sin u‖
      ≤ 1 * ‖u‖ ^ 2 + ν * (2 * ‖u‖) := by
    refine (norm_sub_le _ _).trans ?_
    rw [norm_mul, norm_mul]
    exact add_le_add (mul_le_mul hc h3 (norm_nonneg _) zero_le_one)
      (mul_le_mul hs h4 (norm_nonneg _) hν0)
  have h6 : ‖u‖ * ‖u‖ ≤ ν / 16 * (ν / 16) := mul_le_mul hz hz hu0 (by positivity)
  have h7 : ν * ‖u‖ ≤ ν * (ν / 16) := mul_le_mul_of_nonneg_left hz hν0
  nlinarith [h5, h6, h7, hν2]

theorem wc_lower {t a b c : ℝ} {z : ℂ} (hz : ‖z - t‖ ≤ √(wr t a b c) / 16) :
    wr t a b c / 2 ≤ ‖wc z a b c‖ := by
  have h1 := wc_near hz
  have hw0 : 0 ≤ wr t a b c := (W3_nonneg a b c).trans (W3_le_wr t a b c)
  have h2 : ‖((wr t a b c : ℝ) : ℂ)‖ = wr t a b c := by
    rw [Complex.norm_real, Real.norm_of_nonneg hw0]
  have h3 := norm_sub_norm_le ((wr t a b c : ℝ) : ℂ) (wc z a b c)
  rw [h2, norm_sub_rev] at h3
  linarith

/-! ### The two regimes -/

theorem near_log {C : ℝ} (hC : 1 ≤ C) {K : Matrix (Fin 4) (Fin 4) ℂ} {w : ℂ} {ν : ℝ}
    (hν : 0 < ν) (hν0 : ν ≤ 1 / (4000 * C)) (hw : ν ^ 2 / 2 ≤ ‖w‖)
    (hK : ∀ i j, ‖(K - w • (1 : Matrix (Fin 4) (Fin 4) ℂ)) i j‖ ≤ C * ν ^ 3) :
    ‖K.det / w ^ 4 - 1‖ ≤ 1536 * C * ν ∧ 1536 * C * ν ≤ 1 / 2 := by
  have hC0 : 0 < C := by linarith
  have hC00 : C ≠ 0 := hC0.ne'
  have hν2 : 0 < ν ^ 2 := pow_pos hν 2
  have hw0 : w ≠ 0 := by
    intro h0; rw [h0, norm_zero] at hw; linarith
  have hwpos : 0 < ‖w‖ := norm_pos_iff.mpr hw0
  obtain ⟨E, hE⟩ : ∃ E : Matrix (Fin 4) (Fin 4) ℂ, E = w⁻¹ • (K - w • 1) := ⟨_, rfl⟩
  have hE1 : 1 + E = w⁻¹ • K := by
    rw [hE, smul_sub, smul_smul, inv_mul_cancel₀ hw0, one_smul]; abel
  have hdet : (1 + E).det = K.det / w ^ 4 := by
    rw [hE1, Matrix.det_smul, Fintype.card_fin, inv_pow, div_eq_inv_mul]
  have hEb : ∀ i j, ‖E i j‖ ≤ 2 * C * ν := by
    intro i j
    rw [hE, Matrix.smul_apply, smul_eq_mul, norm_mul, norm_inv, inv_mul_le_iff₀ hwpos]
    calc ‖(K - w • (1 : Matrix (Fin 4) (Fin 4) ℂ)) i j‖ ≤ C * ν ^ 3 := hK i j
      _ = ν ^ 2 / 2 * (2 * C * ν) := by ring
      _ ≤ ‖w‖ * (2 * C * ν) := mul_le_mul_of_nonneg_right hw (by positivity)
  have hCν : C * ν ≤ 1 / 4000 := by
    calc C * ν ≤ C * (1 / (4000 * C)) := mul_le_mul_of_nonneg_left hν0 hC0.le
      _ = 1 / 4000 := by fs_ring
  have h := det_one_add_sub_one_le E (by positivity : (0 : ℝ) < 2 * C * ν) (by linarith) hEb
  rw [hdet] at h
  constructor
  · linarith
  · linarith

theorem far_log {g : ℂ → ℂ} {t : ℂ} {ρ M x lam4 : ℝ} (hρ : 0 < ρ) (hM : 0 < M) (hlam : 0 < lam4)
    (hg : ∀ z, ‖z - t‖ < ρ → DifferentiableAt ℂ g z ∧ ‖g z‖ ≤ M)
    (hx : g t = (x : ℂ)) (hxl : lam4 ≤ x) {z : ℂ} (hz : ‖z - t‖ ≤ ρ * lam4 / (4 * M))
    (hlamM : lam4 ≤ M) :
    DifferentiableAt ℂ g z ∧ 0 < (g z).re ∧ ‖Complex.log (g z)‖ ≤ |Real.log x| + 3 / 4 := by
  have hρ0 : ρ ≠ 0 := hρ.ne'
  have hM0 : M ≠ 0 := hM.ne'
  have hx0 : 0 < x := lt_of_lt_of_le hlam hxl
  have hzρ : ‖z - t‖ ≤ ρ / 4 := by
    refine hz.trans ?_
    rw [div_le_div_iff₀ (by positivity) (by norm_num)]
    nlinarith [mul_le_mul_of_nonneg_left hlamM hρ.le]
  have hlip := lip_of_bound hρ hg hzρ
  have hd : ‖g z - x‖ ≤ lam4 / 2 := by
    rw [← hx]
    refine hlip.trans ?_
    calc 2 * M / ρ * ‖z - t‖ ≤ 2 * M / ρ * (ρ * lam4 / (4 * M)) :=
          mul_le_mul_of_nonneg_left hz (by positivity)
      _ = lam4 / 2 := by fs_ring
  have hxc : (x : ℂ) ≠ 0 := by exact_mod_cast hx0.ne'
  obtain ⟨δ, hδ⟩ : ∃ δ : ℂ, δ = (g z - x) / x := ⟨_, rfl⟩
  have hgz : g z = (x : ℂ) * (1 + δ) := by rw [hδ]; fs_ring
  have hδn : ‖δ‖ ≤ 1 / 2 := by
    rw [hδ, norm_div, Complex.norm_real, Real.norm_of_nonneg hx0.le, div_le_iff₀ hx0]
    linarith
  have hne : (1 + δ) ≠ 0 := by
    intro h0
    have h1 : δ = -1 := by linear_combination h0
    rw [h1] at hδn
    norm_num at hδn
  refine ⟨(hg z (lt_of_le_of_lt hzρ (by linarith))).1, ?_, ?_⟩
  · have h1 : (g z).re = x + (g z - x).re := by simp
    have h2 : |(g z - x).re| ≤ ‖g z - (x : ℂ)‖ := Complex.abs_re_le_norm _
    have h3 := abs_le.mp (h2.trans hd)
    rw [h1]; linarith [h3.1]
  · rw [hgz, Complex.log_ofReal_mul hx0 hne]
    have h1 := Complex.norm_log_one_add_half_le_self hδn
    refine (norm_add_le _ _).trans ?_
    rw [Complex.norm_real, Real.norm_eq_abs]
    linarith

/-- **From `K` to the hypothesis of `alternating_core`.** -/
theorem H_of_K {σ C lam c0 : ℝ} (hσ : 0 < σ) (hC : 1 ≤ C) (hlam : 0 < lam) (hlam1 : lam ≤ 1)
    (hc0 : 0 < c0) :
    ∃ c B : ℝ, 0 < c ∧ 0 ≤ B ∧ ∀ (K : ℝ → ℝ → ℝ → ℂ → Matrix (Fin 4) (Fin 4) ℂ),
      (∀ a b c' (z : ℂ), |z.im| < σ → ∀ i j,
        DifferentiableAt ℂ (fun z => K a b c' z i j) z ∧ ‖K a b c' z i j‖ ≤ C) →
      (∀ a b c' (t : ℝ) (z : ℂ), 0 < W3 a b c' → ‖z - t‖ < c0 * √(wr t a b c') → ∀ i j,
        ‖(K a b c' z - wc z a b c' • (1 : Matrix (Fin 4) (Fin 4) ℂ)) i j‖
          ≤ C * √(wr t a b c') ^ 3) →
      (∀ a b c' (t : ℝ), 0 < W3 a b c' →
        ((K a b c' (t : ℂ)).det).im = 0
          ∧ lam ^ 4 * wr t a b c' ^ 4 ≤ ((K a b c' (t : ℂ)).det).re) →
      ∀ a b c' (t : ℝ) (z : ℂ), 0 < W3 a b c' → ‖z - t‖ < c * √(wr t a b c') →
        DifferentiableAt ℂ (fun z => Complex.log ((K a b c' z).det / wc z a b c' ^ 4)) z
          ∧ ‖Complex.log ((K a b c' z).det / wc z a b c' ^ 4)‖ ≤ B * √(wr t a b c') := by
  have hC0 : 0 < C := by linarith
  obtain ⟨ν0, hν0⟩ : ∃ ν0 : ℝ, ν0 = 1 / (4000 * C) := ⟨_, rfl⟩
  have hν0pos : 0 < ν0 := by rw [hν0]; positivity
  have hν0le : ν0 ≤ 1 := by
    rw [hν0, div_le_one (by positivity)]; linarith
  obtain ⟨Dmax, hDmax⟩ : ∃ Dmax : ℝ, Dmax = 24 * C ^ 4 / (ν0 ^ 2 / 2) ^ 4 := ⟨_, rfl⟩
  have hDpos : 0 < Dmax := by rw [hDmax]; positivity
  have hD1 : 1 ≤ Dmax := by
    rw [hDmax, le_div_iff₀ (by positivity)]
    have h1 : (ν0 ^ 2 / 2) ^ 4 ≤ 1 := by
      apply pow_le_one₀ (by positivity)
      nlinarith
    have h2 : (1 : ℝ) ≤ C ^ 4 := one_le_pow₀ hC
    linarith
  obtain ⟨ρf, hρf⟩ : ∃ ρf : ℝ, ρf = min (ν0 / 16) (σ / 2) := ⟨_, rfl⟩
  have hρfpos : 0 < ρf := by rw [hρf]; exact lt_min (by positivity) (by positivity)
  have hρf1 : ρf ≤ ν0 / 16 := by rw [hρf]; exact min_le_left _ _
  have hρf2 : ρf ≤ σ / 2 := by rw [hρf]; exact min_le_right _ _
  have hl4 : 0 < lam ^ 4 := by positivity
  have hl41 : lam ^ 4 ≤ 1 := pow_le_one₀ hlam.le hlam1
  obtain ⟨ρ2, hρ2⟩ : ∃ ρ2 : ℝ, ρ2 = ρf * lam ^ 4 / (4 * Dmax) := ⟨_, rfl⟩
  have hρ2pos : 0 < ρ2 := by rw [hρ2]; positivity
  obtain ⟨c, hc⟩ : ∃ c : ℝ, c = min (min c0 (1 / 16)) (min (σ / 8) (ρ2 / 4)) := ⟨_, rfl⟩
  have hcpos : 0 < c := by
    rw [hc]
    exact lt_min (lt_min hc0 (by norm_num)) (lt_min (by positivity) (by positivity))
  have hcc0 : c ≤ c0 := by rw [hc]; exact (min_le_left _ _).trans (min_le_left _ _)
  have hc16 : c ≤ 1 / 16 := by rw [hc]; exact (min_le_left _ _).trans (min_le_right _ _)
  have hcσ : c ≤ σ / 8 := by rw [hc]; exact (min_le_right _ _).trans (min_le_left _ _)
  have hcρ : c ≤ ρ2 / 4 := by rw [hc]; exact (min_le_right _ _).trans (min_le_right _ _)
  obtain ⟨B1, hB1def⟩ : ∃ B1 : ℝ, B1 = Real.log Dmax - 4 * Real.log lam + 3 / 4 := ⟨_, rfl⟩
  have hlogD : 0 ≤ Real.log Dmax := Real.log_nonneg hD1
  have hlogl : Real.log lam ≤ 0 := Real.log_nonpos hlam.le hlam1
  have hB1nn : 0 ≤ B1 := by rw [hB1def]; linarith
  refine ⟨c, 2304 * C + B1 / ν0, hcpos, by positivity, ?_⟩
  intro K hK1 hK2 hK3 a b c' t z hW hz
  have hw0 : 0 ≤ wr t a b c' := (W3_nonneg a b c').trans (W3_le_wr t a b c')
  have hwpos : 0 < wr t a b c' := lt_of_lt_of_le hW (W3_le_wr t a b c')
  have hw16 : wr t a b c' ≤ 16 := by
    unfold wr W3
    linarith [neg_one_le_cos t, neg_one_le_cos a, neg_one_le_cos b, neg_one_le_cos c']
  have hK2' := hK2 a b c' t z hW
  obtain ⟨ν, hνdef⟩ : ∃ ν : ℝ, ν = √(wr t a b c') := ⟨_, rfl⟩
  have hνpos : 0 < ν := by rw [hνdef]; exact Real.sqrt_pos.mpr hwpos
  have hν2 : ν ^ 2 = wr t a b c' := by rw [hνdef]; exact Real.sq_sqrt hw0
  have hz16' : ‖z - t‖ ≤ √(wr t a b c') / 16 := by
    have h1 := mul_le_mul_of_nonneg_right hc16 (Real.sqrt_nonneg (wr t a b c'))
    linarith
  rw [← hνdef] at hz hK2' ⊢
  have hν4 : ν ≤ 4 := by
    by_contra hcon
    rw [not_le] at hcon
    nlinarith
  have hzc0 : ‖z - t‖ < c0 * ν := lt_of_lt_of_le hz (mul_le_mul_of_nonneg_right hcc0 hνpos.le)
  have him : |z.im| < σ := by
    have h1 : |z.im| ≤ ‖z - t‖ := by
      have h2 := Complex.abs_im_le_norm (z - t)
      simpa using h2
    have h3 := mul_le_mul_of_nonneg_right hcσ hνpos.le
    nlinarith
  have hwl : ν ^ 2 / 2 ≤ ‖wc z a b c'‖ := by rw [hν2]; exact wc_lower hz16'
  have hwne : wc z a b c' ≠ 0 := by
    intro h0; rw [h0, norm_zero] at hwl; nlinarith [pow_pos hνpos 2]
  have hDd : DifferentiableAt ℂ (fun z => (K a b c' z).det / wc z a b c' ^ 4) z := by
    have d1 : DifferentiableAt ℂ (fun z => (K a b c' z).det) z :=
      det_differentiableAt _ _ (fun i j => (hK1 a b c' z him i j).1)
    have d2 : DifferentiableAt ℂ (fun z => wc z a b c' ^ 4) z :=
      ((wc_differentiable a b c').differentiableAt).pow 4
    exact d1.div d2 (pow_ne_zero 4 hwne)
  by_cases hnear : ν ≤ ν0
  · obtain ⟨h1, h2⟩ := near_log hC hνpos (by rw [← hν0]; exact hnear) hwl (hK2' hzc0)
    have h3 : ‖(K a b c' z).det / wc z a b c' ^ 4 - 1‖ ≤ 1 / 2 := h1.trans h2
    have e : (K a b c' z).det / wc z a b c' ^ 4
        = 1 + ((K a b c' z).det / wc z a b c' ^ 4 - 1) := by ring
    constructor
    · apply DifferentiableAt.clog hDd
      rw [e]; exact Complex.mem_slitPlane_of_norm_lt_one (by linarith)
    · rw [e]
      refine (Complex.norm_log_one_add_half_le_self h3).trans ?_
      have h4 : 0 ≤ B1 / ν0 * ν := by positivity
      nlinarith
  · rw [not_le] at hnear
    obtain ⟨hxim, hxre⟩ := hK3 a b c' t hW
    obtain ⟨x, hxdef⟩ : ∃ x : ℝ, x = ((K a b c' (t : ℂ)).det).re / wr t a b c' ^ 4 := ⟨_, rfl⟩
    have hw4pos : 0 < wr t a b c' ^ 4 := by positivity
    have hxl : lam ^ 4 ≤ x := by rw [hxdef, le_div_iff₀ hw4pos]; exact hxre
    have hdetre : (K a b c' (t : ℂ)).det = (((K a b c' (t : ℂ)).det).re : ℂ) :=
      Complex.ext (by simp) (by simp [hxim])
    have hgt : (K a b c' (t : ℂ)).det / wc (t : ℂ) a b c' ^ 4 = (x : ℂ) := by
      rw [wc_ofReal, hxdef, Complex.ofReal_div, Complex.ofReal_pow, ← hdetre]
    have hgbound : ∀ y : ℂ, ‖y - t‖ < ρf →
        DifferentiableAt ℂ (fun z => (K a b c' z).det / wc z a b c' ^ 4) y
          ∧ ‖(K a b c' y).det / wc y a b c' ^ 4‖ ≤ Dmax := by
      intro y hy
      have hy16 : ‖y - t‖ ≤ √(wr t a b c') / 16 := by
        rw [← hνdef]; linarith
      have hyim : |y.im| < σ := by
        have h1 : |y.im| ≤ ‖y - t‖ := by
          have h2 := Complex.abs_im_le_norm (y - t)
          simpa using h2
        linarith
      have hywl : ν ^ 2 / 2 ≤ ‖wc y a b c'‖ := by rw [hν2]; exact wc_lower hy16
      have hyne : wc y a b c' ≠ 0 := by
        intro h0; rw [h0, norm_zero] at hywl; nlinarith [pow_pos hνpos 2]
      have hwy4 : 0 < ‖wc y a b c'‖ ^ 4 := pow_pos (norm_pos_iff.mpr hyne) 4
      constructor
      · have d1 : DifferentiableAt ℂ (fun z => (K a b c' z).det) y :=
          det_differentiableAt _ _ (fun i j => (hK1 a b c' y hyim i j).1)
        have d2 : DifferentiableAt ℂ (fun z => wc z a b c' ^ 4) y :=
          ((wc_differentiable a b c').differentiableAt).pow 4
        exact d1.div d2 (pow_ne_zero 4 hyne)
      · rw [norm_div, norm_pow, hDmax, div_le_div_iff₀ hwy4 (by positivity)]
        have hdet := det_norm_le (K a b c' y) C (fun i j => (hK1 a b c' y hyim i j).2)
        have hlow : (ν0 ^ 2 / 2) ^ 4 ≤ ‖wc y a b c'‖ ^ 4 := by
          apply pow_le_pow_left₀ (by positivity)
          have h5 : ν0 ^ 2 ≤ ν ^ 2 := pow_le_pow_left₀ hν0pos.le hnear.le 2
          linarith
        exact mul_le_mul hdet hlow (by positivity) (by positivity)
    have hzρ : ‖z - t‖ ≤ ρf * lam ^ 4 / (4 * Dmax) := by
      rw [← hρ2]
      have h3 := mul_le_mul_of_nonneg_right hcρ hνpos.le
      have h4 := mul_le_mul_of_nonneg_left hν4 hρ2pos.le
      linarith
    have hlamM : lam ^ 4 ≤ Dmax := hl41.trans hD1
    obtain ⟨hd, hre, hlog⟩ := far_log (g := fun z => (K a b c' z).det / wc z a b c' ^ 4)
      hρfpos hDpos hl4 hgbound hgt hxl hzρ hlamM
    have hx0 : 0 < x := lt_of_lt_of_le hl4 hxl
    have hxD : x ≤ Dmax := by
      have h5 := (hgbound (t : ℂ) (by rw [sub_self, norm_zero]; exact hρfpos)).2
      rw [hgt, Complex.norm_real, Real.norm_of_nonneg hx0.le] at h5
      exact h5
    have hlogx : |Real.log x| ≤ Real.log Dmax - 4 * Real.log lam := by
      have h6 : Real.log x ≤ Real.log Dmax := Real.log_le_log hx0 hxD
      have h7 : 4 * Real.log lam ≤ Real.log x := by
        have h8 := Real.log_le_log hl4 hxl
        rw [Real.log_pow] at h8
        push_cast at h8
        exact h8
      rw [abs_le]; constructor <;> linarith
    constructor
    · exact DifferentiableAt.clog hd (Complex.mem_slitPlane_iff.mpr (Or.inl hre))
    · refine hlog.trans ?_
      have h9 : B1 ≤ B1 / ν0 * ν := by
        rw [div_mul_eq_mul_div, le_div_iff₀ hν0pos]
        exact mul_le_mul_of_nonneg_left hnear.le hB1nn
      have h10 : 0 ≤ 2304 * C * ν := by positivity
      linarith

/-- The real part of `log (det K / w^4)` at a real point. -/
theorem r_re {K : Matrix (Fin 4) (Fin 4) ℂ} {w lam : ℝ} (hw : 0 < w) (hlam : 0 < lam)
    (him : K.det.im = 0) (hre : lam ^ 4 * w ^ 4 ≤ K.det.re) :
    (Complex.log (K.det / ((w : ℝ) : ℂ) ^ 4)).re = Real.log K.det.re - 4 * Real.log w := by
  have hdetre : K.det = ((K.det.re : ℝ) : ℂ) := Complex.ext (by simp) (by simp [him])
  have hpos : 0 < K.det.re := lt_of_lt_of_le (by positivity) hre
  rw [hdetre, ← Complex.ofReal_pow, ← Complex.ofReal_div, Complex.log_ofReal_re,
    Real.log_div hpos.ne' (by positivity), Real.log_pow]
  simp

/-- **Lemma 11 for a matrix function `K`.** -/
theorem alternating_K {σ C lam c0 : ℝ} (hσ : 0 < σ) (hC : 1 ≤ C) (hlam : 0 < lam)
    (hlam1 : lam ≤ 1) (hc0 : 0 < c0) :
    ∃ l0 : ℕ, ∀ (K : ℝ → ℝ → ℝ → ℂ → Matrix (Fin 4) (Fin 4) ℂ),
      (∀ a b c' z, K a b c' (z + ((2 * π : ℝ) : ℂ)) = K a b c' z) →
      (∀ a b c' (z : ℂ), |z.im| < σ → ∀ i j,
        DifferentiableAt ℂ (fun z => K a b c' z i j) z ∧ ‖K a b c' z i j‖ ≤ C) →
      (∀ a b c' (t : ℝ) (z : ℂ), 0 < W3 a b c' → ‖z - t‖ < c0 * √(wr t a b c') → ∀ i j,
        ‖(K a b c' z - wc z a b c' • (1 : Matrix (Fin 4) (Fin 4) ℂ)) i j‖
          ≤ C * √(wr t a b c') ^ 3) →
      (∀ a b c' (t : ℝ), 0 < W3 a b c' →
        ((K a b c' (t : ℂ)).det).im = 0
          ∧ lam ^ 4 * wr t a b c' ^ 4 ≤ ((K a b c' (t : ℂ)).det).re) →
      ∀ l : ℕ, l0 ≤ l →
        -(1 / 2) * gridSum l (fun k2 m3 m4 => ∑ k ∈ range (6 * l),
            (-1 : ℝ) ^ k * (Real.log ((K (π * k2 / (3 * l)) (π * m3 / l) (π * m4 / l)
                  (((k : ℝ) * (π / (3 * l)) : ℝ) : ℂ)).det.re)
              - 2 * Real.log (wr ((k : ℝ) * (π / (3 * l))) (π * k2 / (3 * l)) (π * m3 / l)
                  (π * m4 / l))))
          ≤ 0.004 := by
  obtain ⟨c, B, hc, hB, hH⟩ := H_of_K hσ hC hlam hlam1 hc0
  obtain ⟨l0, hl0⟩ := alternating_core hc hB
  refine ⟨max l0 1, fun K hK0 hK1 hK2 hK3 l hl => ?_⟩
  have hl0' : l0 ≤ l := le_trans (le_max_left _ _) hl
  have hlpos : 0 < l := lt_of_lt_of_le (by norm_num) (le_trans (le_max_right l0 1) hl)
  have hper : ∀ a b c' z, (fun a b c' z => Complex.log ((K a b c' z).det / wc z a b c' ^ 4))
      a b c' (z + ((2 * π : ℝ) : ℂ))
      = (fun a b c' z => Complex.log ((K a b c' z).det / wc z a b c' ^ 4)) a b c' z := by
    intro a b c' z
    show Complex.log ((K a b c' (z + ((2 * π : ℝ) : ℂ))).det
        / wc (z + ((2 * π : ℝ) : ℂ)) a b c' ^ 4)
      = Complex.log ((K a b c' z).det / wc z a b c' ^ 4)
    rw [hK0, wc_periodic]
  have h := hl0 (fun a b c' z => Complex.log ((K a b c' z).det / wc z a b c' ^ 4)) hper
    (hH K hK1 hK2 hK3) l hl0'
  refine le_trans (le_of_eq ?_) h
  congr 1
  apply le_antisymm
  · apply gridSum_le
    intro k2 m3 m4 hk2 hm3 hm4 he
    have hm : 0 < m3 ∨ 0 < m4 := by
      rcases Nat.eq_zero_or_pos m3 with h3 | h3
      · rcases Nat.eq_zero_or_pos m4 with h4 | h4
        · subst h3; subst h4; exact absurd ⟨⟨0, rfl⟩, ⟨0, rfl⟩⟩ he
        · exact Or.inr h4
      · exact Or.inl h3
    have hW0 : 0 < W3 (π * k2 / (3 * l)) (π * m3 / l) (π * m4 / l) :=
      lt_of_lt_of_le (by positivity) (W3_grid_low hlpos hm3 hm4 hm)
    apply le_of_eq
    apply Finset.sum_congr rfl
    intro k _
    obtain ⟨him, hre⟩ := hK3 _ _ _ ((k : ℝ) * (π / (3 * l))) hW0
    have hwp : 0 < wr ((k : ℝ) * (π / (3 * l))) (π * k2 / (3 * l)) (π * m3 / l) (π * m4 / l) :=
      lt_of_lt_of_le hW0 (W3_le_wr _ _ _ _)
    have hr := r_re hwp hlam him hre
    rw [← wc_ofReal] at hr
    rw [hr]; ring
  · apply gridSum_le
    intro k2 m3 m4 hk2 hm3 hm4 he
    have hm : 0 < m3 ∨ 0 < m4 := by
      rcases Nat.eq_zero_or_pos m3 with h3 | h3
      · rcases Nat.eq_zero_or_pos m4 with h4 | h4
        · subst h3; subst h4; exact absurd ⟨⟨0, rfl⟩, ⟨0, rfl⟩⟩ he
        · exact Or.inr h4
      · exact Or.inl h3
    have hW0 : 0 < W3 (π * k2 / (3 * l)) (π * m3 / l) (π * m4 / l) :=
      lt_of_lt_of_le (by positivity) (W3_grid_low hlpos hm3 hm4 hm)
    apply le_of_eq
    apply Finset.sum_congr rfl
    intro k _
    obtain ⟨him, hre⟩ := hK3 _ _ _ ((k : ℝ) * (π / (3 * l))) hW0
    have hwp : 0 < wr ((k : ℝ) * (π / (3 * l))) (π * k2 / (3 * l)) (π * m3 / l) (π * m4 / l) :=
      lt_of_lt_of_le hW0 (W3_le_wr _ _ _ _)
    have hr := r_re hwp hlam him hre
    rw [← wc_ofReal] at hr
    rw [hr]; ring

end YMAlt

end
