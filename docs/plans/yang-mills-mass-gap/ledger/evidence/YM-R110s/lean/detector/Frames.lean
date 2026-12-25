import Scale
/-!
# YM-R110sd, Section 4: the frame exists for a large coupling

**`frame_num`**: for a coupling `b` that is large enough (depending on the number `κ` of the copies, on the constants of the source and on the
width `w`) and a lattice with `2 P √b ≤ n ^ 2 mm b ≤ B √b`, the structure `Frame` holds with `c = exp (- 20 P ^ 2 b / κ)`.  The number
`P = 64 CV 8 + 1` is an absolute constant.
-/
set_option autoImplicit false
set_option maxHeartbeats 4000000
set_option linter.unusedSectionVars false
noncomputable section
namespace YMR110sd
open YM YM.RG YM.Lattice YM.Wilson YM.Pairs MeasureTheory Set Function Filter
open YM.Sectors.TailNumbers
open scoped BigOperators Classical

/-- The bound of `n ^ 2` times the curvature of the vortex. -/
def Pv : ℝ := 64 * CV 8 + 1

theorem CV8_pos : 0 ≤ CV 8 := by unfold CV KF; positivity
theorem KF_pos : 0 ≤ KF := by unfold KF; positivity
theorem Pv_one : 1 ≤ Pv := by unfold Pv; linarith [CV8_pos]

/-- The sum of the constants in front of the small number. -/
def Sc (k B D L : ℝ) (w : ℕ) : ℝ :=
  (8 * w + 152) + 128 * (4 * (k * B) + 32 * KF) + (CV 8 + 4) * (k * B) + 5 * (k * B) + (512 * CV 8 + (CV 8 + 4) * (k * B)) + 10 * k +
    4 * (B ^ 2 * (D + L)) + CV 8 * (64 + k * B)

variable {n : Side} {C : Type} [AddCommGroup C] [Fintype C] [DecidableEq C]

theorem card_site (n : Side) : (Fintype.card (Site n) : ℝ) = ((n.val : ℝ) ^ 2) ^ 2 := by
  rw [site_card]; push_cast; ring

theorem card_edge (n : Side) : Fintype.card (Edge (Site n)) = 4 * Fintype.card (Site n) := by
  change Fintype.card (Site n × Axis) = _
  rw [Fintype.card_prod, Fintype.card_fin, mul_comm]

/-- **The frame.** -/
theorem frame_num [Nonempty C] {R : PathData (pairGroup C)} {cl : Clip} {p : BudgetPoint} {σ A Λ β b B e η a₁ : ℝ} {w : ℕ}
    (hs : Large σ cl.relaxation e b) (e0 : 0 < e) (e1 : e ≤ 1) (B0 : 0 ≤ B)
    (n1 : 2 * Pv * Real.sqrt b ≤ (n.val : ℝ) ^ 2 * mm b) (n2 : (n.val : ℝ) ^ 2 * mm b ≤ B * Real.sqrt b)
    (η0 : 0 < η) (η1 : η ≤ 1) (hη : η * Zc σ A Pv ≤ 2 * Pv ^ 2 / Fintype.card C)
    (he : Sc (Real.sqrt (Fintype.card C)) B (pairGroup C).lieDim |Real.log a₁| w * e ≤ η)
    (hR : Weak R σ A Λ) (hm : R.metric_zero cl) (ht : p.threshold = thr b) (hβ0 : 0 ≤ β) (hβ : β ≤ 2 * b) (Λ0 : 0 ≤ Λ) (hΛ : Λ ≤ 2 * mm b)
    (hw : 1 ≤ w) (ha₁ : 0 < a₁) (hball : ∀ s : ℝ, 0 < s → s ≤ 1 → a₁ * s ^ (pairGroup C).lieDim ≤ (nu C).real (bal C s)) :
    ∃ (r q : ℕ) (Γ : Finset (Edge (Site n))) (c₁ c₂ : Per n), Real.log b ^ 2 ≤ r ∧ Nonempty Γ ∧
      Frame R cl p σ A Λ β r w q Γ c₁ c₂ (Real.exp (-(20 * Pv ^ 2 * b / Fintype.card C))) (tst b) := by
  obtain ⟨κ, hκ⟩ : ∃ κ : ℝ, κ = Fintype.card C := ⟨_, rfl⟩
  have κ1 : 1 ≤ κ := by rw [hκ]; exact_mod_cast Fintype.card_pos (α := C)
  have κ0 : 0 < κ := by linarith
  obtain ⟨k, hk⟩ : ∃ k : ℝ, k = Real.sqrt κ := ⟨_, rfl⟩
  have k1 : 1 ≤ k := by rw [hk]; exact Real.one_le_sqrt.2 κ1
  have kk : k ^ 2 = κ := by rw [hk]; exact Real.sq_sqrt κ0.le
  obtain ⟨X, hX⟩ : ∃ X : ℝ, X = (n.val : ℝ) := ⟨_, rfl⟩
  have X1 : 1 ≤ X := by rw [hX]; exact_mod_cast n.pos
  have X0 : 0 < X := by linarith
  obtain ⟨D, hD⟩ : ∃ D : ℕ, D = (pairGroup C).lieDim := ⟨_, rfl⟩
  have b1 := hs.b1
  have b0 : 0 < b := by linarith
  have P1 := Pv_one
  have cv := CV8_pos
  have kf := KF_pos
  rw [← hκ] at hη
  rw [← hκ, ← hk, ← hD] at he
  rw [← hX] at n1 n2
  have hl := lev_of hs e0 e1 P1 X0 n1 n2
  have kB : 0 ≤ k * B := mul_nonneg (by linarith) B0
  have L0 := abs_nonneg (Real.log a₁)
  have D0 : (0:ℝ) ≤ D := Nat.cast_nonneg D
  have hDL : 0 ≤ B ^ 2 * (D + |Real.log a₁|) := by positivity
  have w0 : (0:ℝ) ≤ w := Nat.cast_nonneg w
  -- each constant times `e` is at most `η`
  have cBn : 0 ≤ (CV 8 + 4) * (k * B) := by positivity
  have cC : 0 ≤ CV 8 * (64 + k * B) := by positivity
  unfold Sc at he
  have n1' : 0 ≤ 8 * (w:ℝ) + 152 := by positivity
  have n2' : 0 ≤ 128 * (4 * (k * B) + 32 * KF) := by positivity
  have n4' : 0 ≤ 5 * (k * B) := by positivity
  have n5' : 0 ≤ 512 * CV 8 + (CV 8 + 4) * (k * B) := by positivity
  have n6' : 0 ≤ 10 * k := by linarith only [k1]
  have n7' : 0 ≤ 4 * (B ^ 2 * (D + |Real.log a₁|)) := by linarith only [hDL]
  have z1 : (8 * (w:ℝ) + 152) * e ≤ η :=
    le_trans (mul_le_mul_of_nonneg_right (by linarith only [n1', n2', cBn, n4', n5', n6', n7', cC]) e0.le) he
  have z2 : 128 * (4 * (k * B) + 32 * KF) * e ≤ η :=
    le_trans (mul_le_mul_of_nonneg_right (by linarith only [n1', n2', cBn, n4', n5', n6', n7', cC]) e0.le) he
  have z3 : (CV 8 + 4) * (k * B) * e ≤ η :=
    le_trans (mul_le_mul_of_nonneg_right (by linarith only [n1', n2', cBn, n4', n5', n6', n7', cC]) e0.le) he
  have z4 : 5 * (k * B) * e ≤ η :=
    le_trans (mul_le_mul_of_nonneg_right (by linarith only [n1', n2', cBn, n4', n5', n6', n7', cC]) e0.le) he
  have z5 : (512 * CV 8 + (CV 8 + 4) * (k * B)) * e ≤ η :=
    le_trans (mul_le_mul_of_nonneg_right (by linarith only [n1', n2', cBn, n4', n5', n6', n7', cC]) e0.le) he
  have z6 : 10 * k * e ≤ η :=
    le_trans (mul_le_mul_of_nonneg_right (by linarith only [n1', n2', cBn, n4', n5', n6', n7', cC]) e0.le) he
  have z7 : 4 * (B ^ 2 * (D + |Real.log a₁|)) * e ≤ η :=
    le_trans (mul_le_mul_of_nonneg_right (by linarith only [n1', n2', cBn, n4', n5', n6', n7', cC]) e0.le) he
  have z8 : CV 8 * (64 + k * B) * e ≤ η :=
    le_trans (mul_le_mul_of_nonneg_right (by linarith only [n1', n2', cBn, n4', n5', n6', n7', cC]) e0.le) he
  have z9 : 2 * e ≤ η := by
    have h1 := mul_nonneg w0 e0.le
    linarith only [z1, h1, e0]
  have kBe : 0 ≤ k * B * e := mul_nonneg kB e0.le
  have kfe : 0 ≤ KF * e := mul_nonneg kf e0.le
  have cve : 0 ≤ CV 8 * (k * B * e) := mul_nonneg cv kBe
  have kBe1 : k * B * e ≤ 1 / 512 := by linarith only [z2, η1, kfe]
  have Be : B * e ≤ η := by
    have h1 := mul_le_mul_of_nonneg_right k1 (mul_nonneg B0 e0.le)
    linarith only [h1, z4, kBe]
  -- the natural numbers
  obtain ⟨r, hr⟩ : ∃ r : ℕ, r = ⌈Real.log b ^ 2⌉₊ := ⟨_, rfl⟩
  have r1 : Real.log b ^ 2 ≤ r := by rw [hr]; exact Nat.le_ceil _
  have r2 : (r:ℝ) ≤ e * X := by
    have h1 : (r:ℝ) < Real.log b ^ 2 + 1 := by rw [hr]; exact Nat.ceil_lt_add_one (sq_nonneg _)
    have h2 := hl.lgX
    have h3 := hs.l1
    have h4 : (1 + Real.log b) ^ 2 = Real.log b ^ 2 + 1 + 2 * Real.log b := by ring
    linarith only [h1, h2, h3, h4]
  obtain ⟨q, hq⟩ : ∃ q : ℕ, q = 2 * (r + 8) := ⟨_, rfl⟩
  have hbig : 8 * (w + q) + 8 ≤ n.val := by
    have h1 : (8 * ((w:ℝ) + (2 * (r + 8))) + 8) ≤ X := by
      have h2 : (8 * (w:ℝ) + 136) * 1 ≤ (8 * (w:ℝ) + 136) * (e * X) := mul_le_mul_of_nonneg_left hl.X1 (by linarith only [w0])
      have h3 : (8 * (w:ℝ) + 152) * e * X ≤ 1 * X := mul_le_mul_of_nonneg_right (z1.trans η1) X0.le
      linarith only [h2, h3, r2]
    have h4 : ((8 * (w + q) + 8 : ℕ) : ℝ) ≤ (n.val : ℝ) := by rw [← hX, hq]; push_cast; exact h1
    exact_mod_cast h4
  obtain ⟨a, ha⟩ : ∃ a : ℕ, a = n.val / 4 := ⟨_, rfl⟩
  have fit : Fit n w q a := ⟨hw, by omega, by omega, by omega⟩
  -- the core
  obtain ⟨τ, hτ⟩ : ∃ τ : ℝ, τ = k * tst b := ⟨_, rfl⟩
  have τ0 : 0 ≤ τ := by rw [hτ]; exact mul_nonneg (by linarith) hl.ts0
  have yτ : X ^ 2 * τ ≤ k * B * e := by
    rw [hτ]
    calc X ^ 2 * (k * tst b) = k * (X ^ 2 * tst b) := by ring
      _ ≤ k * (B * e) := mul_le_mul_of_nonneg_left hl.yt (by linarith)
      _ = _ := by ring
  have Xτ : X * τ ≤ X ^ 2 * τ := mul_le_mul_of_nonneg_right (le_self_pow₀ X1 two_ne_zero) τ0
  have ττ : τ ≤ X ^ 2 * τ := le_mul_of_one_le_left τ0 (one_le_pow₀ X1)
  have iX : 1 / X ≤ e := by rw [div_le_iff₀ X0]; exact hl.X1
  have core : Core n (w + q) a (w + q) a 8 (8 / X) τ := by
    have a4 : X / 8 ≤ (a:ℝ) := by
      have h1 : n.val ≤ 8 * a := by omega
      have h2 : X ≤ 8 * (a:ℝ) := by rw [hX]; exact_mod_cast h1
      linarith only [h2]
    have a5 : 1 / (a:ℝ) ≤ 8 / X := by
      calc 1 / (a:ℝ) ≤ 1 / (X / 8) := one_div_le_one_div_of_le (by positivity) a4
        _ = 8 / X := by rw [one_div_div]
    refine ⟨by omega, by omega, a5, a5, ?_, by norm_num, ?_, τ0, ?_, ?_, ?_⟩
    · rw [← hX]; exact div_le_div_of_nonneg_right (by linarith only [Real.pi_le_four]) X0.le
    · rw [← hX, mul_div_cancel₀ _ X0.ne']
    · linarith only [ττ, yτ, kBe1]
    · rw [← hX]; linarith only [yτ, kBe1]
    · rw [← hX]
      have h1 : KF * (8 / X) ≤ KF * (8 * e) := mul_le_mul_of_nonneg_left (by
        calc 8 / X = 8 * (1 / X) := by ring
          _ ≤ 8 * e := by linarith only [iX]) kf
      linarith only [h1, Xτ, yτ, z2, η1]
  -- the size of the bounds
  obtain ⟨ε, hε⟩ : ∃ ε : ℝ, ε = k * (1 / b) := ⟨_, rfl⟩
  have ε0 : 0 ≤ ε := by rw [hε]; positivity
  have yε : X ^ 2 * ε ≤ k * B * e := by
    rw [hε]
    calc X ^ 2 * (k * (1 / b)) = k * (X ^ 2 * (1 / b)) := by ring
      _ ≤ k * (B * e) := mul_le_mul_of_nonneg_left hl.yb (by linarith)
      _ = _ := by ring
  obtain ⟨τ', hτ'⟩ : ∃ τ' : ℝ, τ' = τ + 4 * ε := ⟨_, rfl⟩
  have τ'0 : 0 ≤ τ' := by rw [hτ']; positivity
  have yτ' : X ^ 2 * τ' ≤ η := by rw [hτ']; linarith only [yτ, yε, z4]
  obtain ⟨K₂, hK₂⟩ : ∃ K₂ : ℝ, K₂ = CV 8 * ((8 / X) ^ 2 + τ) + 4 * ε := ⟨_, rfl⟩
  obtain ⟨K₃, hK₃⟩ : ∃ K₃ : ℝ, K₃ = CV 8 * ((8 / X) ^ 3 + τ) + 4 * ε := ⟨_, rfl⟩
  have K₂0 : 0 ≤ K₂ := by rw [hK₂]; positivity
  have K₃0 : 0 ≤ K₃ := by rw [hK₃]; positivity
  have yK₂ : X ^ 2 * K₂ ≤ Pv := by
    have h1 : X ^ 2 * K₂ = CV 8 * 64 + CV 8 * (X ^ 2 * τ) + 4 * (X ^ 2 * ε) := by rw [hK₂]; field_simp; ring
    have h2 := mul_le_mul_of_nonneg_left yτ cv
    rw [h1]; unfold Pv; linarith only [h2, yε, z3, η1, cve, kBe]
  have yK₃ : X ^ 2 * K₃ ≤ η := by
    have h1 : X ^ 2 * K₃ = CV 8 * 512 * (1 / X) + CV 8 * (X ^ 2 * τ) + 4 * (X ^ 2 * ε) := by rw [hK₃]; field_simp; ring
    have h2 := mul_le_mul_of_nonneg_left yτ cv
    have h3 := mul_le_mul_of_nonneg_left iX (by positivity : 0 ≤ CV 8 * 512)
    rw [h1]; linarith only [h2, h3, yε, z5]
  have t0 := hl.t0
  have τt : τ' ≤ thr b / 2 := by
    have h1 : τ ≤ k * (e * thr b) := by rw [hτ]; exact mul_le_mul_of_nonneg_left hl.tb (by linarith)
    have h2 : ε ≤ k * (e * thr b) := by rw [hε]; exact mul_le_mul_of_nonneg_left hl.ib (by linarith)
    have h3 : 10 * k * e * thr b ≤ 1 * thr b := mul_le_mul_of_nonneg_right (z6.trans η1) t0.le
    rw [hτ']; linarith only [h1, h2, h3]
  have Kt : K₂ ≤ thr b / 2 := by
    have h1 : X ^ 2 * K₂ ≤ X ^ 2 * (thr b / 2) := by have h2 := hl.yT; linarith only [h2, yK₂]
    exact le_of_mul_le_mul_left h1 (by positivity)
  obtain ⟨T, hT⟩ : ∃ T : ℝ, T = Real.sqrt (τ' ^ 2 + K₂ ^ 2 / κ) := ⟨_, rfl⟩
  have Tt : T ≤ thr b := by
    rw [hT, Real.sqrt_le_left t0.le]
    have h1 := pow_le_pow_left₀ τ'0 τt 2
    have h2 := pow_le_pow_left₀ K₂0 Kt 2
    have h3 : K₂ ^ 2 / κ ≤ K₂ ^ 2 := div_le_self (sq_nonneg _) κ1
    have h4 := sq_nonneg (thr b)
    linarith only [h1, h2, h3, h4]
  have tη : thr b ≤ η := hl.te.trans (by linarith only [z9, e0])
  have tsη : tst b ≤ thr b := hl.tb.trans (mul_le_of_le_one_left t0.le e1)
  have far : κ * (p.threshold ^ 2 + tst b ^ 2) < 4 := by
    have h1 : (k * thr b) ^ 2 ≤ (1 / 10) ^ 2 := by
      refine pow_le_pow_left₀ (by positivity) ?_ 2
      have h0 := mul_le_mul_of_nonneg_left hl.te (by linarith only [k1] : 0 ≤ k)
      linarith only [h0, z6, η1]
    have h2 := pow_le_pow_left₀ hl.ts0 tsη 2
    have h3 := mul_le_mul_of_nonneg_left h2 κ0.le
    rw [mul_pow, kk] at h1
    rw [ht]; linarith only [h1, h3]
  have range : 2 ≤ p.threshold * Real.exp (r / cl.relaxation) := by
    have hrel := cl.radius_pos
    have s0 : 0 < Real.sqrt b := Real.sqrt_pos.2 b0
    have h1 : Real.exp (Real.log b ^ 2 / cl.relaxation) ≤ Real.exp (r / cl.relaxation) :=
      Real.exp_le_exp.2 (div_le_div_of_nonneg_right r1 hrel.le)
    have h2 := hs.rg
    have h3 : 2 ≤ thr b * Real.exp (Real.log b ^ 2 / cl.relaxation) := by
      unfold thr
      rw [mul_right_comm, ← div_eq_mul_inv, le_div_iff₀ s0]; exact h2
    rw [ht]
    exact h3.trans (mul_le_mul_of_nonneg_left h1 t0.le)
  -- the measure of the ball
  obtain ⟨q₀, hq₀⟩ : ∃ q₀ : ℝ, q₀ = a₁ * (1 / b) ^ D := ⟨_, rfl⟩
  have q0 : 0 < q₀ := by rw [hq₀]; positivity
  have hLb : (4 * X ^ 4) * -Real.log q₀ ≤ η * b := by
    have h1 : -Real.log q₀ = D * Real.log b - Real.log a₁ := by
      rw [hq₀, Real.log_mul ha₁.ne' (by positivity), Real.log_pow, one_div, Real.log_inv]; ring
    have h2 : -Real.log q₀ ≤ (D + |Real.log a₁|) * (1 + Real.log b) := by
      rw [h1]
      have h3 := neg_abs_le (Real.log a₁)
      have h4 := hs.l1
      have h5 := mul_nonneg L0 (by linarith only [h4] : 0 ≤ Real.log b)
      have h6 : 0 ≤ (D:ℝ) := D0
      linarith only [h3, h4, h5, h6, L0]
    have h6 := mul_le_mul_of_nonneg_left hl.vol (by positivity : 0 ≤ 4 * (D + |Real.log a₁|))
    calc (4 * X ^ 4) * -Real.log q₀ ≤ (4 * X ^ 4) * ((D + |Real.log a₁|) * (1 + Real.log b)) := mul_le_mul_of_nonneg_left h2 (by positivity)
      _ = 4 * (D + |Real.log a₁|) * (X ^ 4 * (1 + Real.log b)) := by ring
      _ ≤ 4 * (D + |Real.log a₁|) * (B ^ 2 * e * b) := h6
      _ = 4 * (B ^ 2 * (D + |Real.log a₁|)) * e * b := by ring
      _ ≤ η * b := mul_le_mul_of_nonneg_right z7 b0.le
  have A0 := hR.A0
  have cost := cost_num (y := X ^ 2) (r := r) κ1 (by positivity) hR.width A0 Λ0 b0.le hβ0 hβ η0 η1 P1 K₂0 K₃0 τ'0 hl.ts0 yτ' yK₂ yK₃
    ((Real.exp_le_exp.2 (neg_le_neg (mul_le_mul_of_nonneg_left r1 hR.width.le))).trans (hs.ex.trans (by linarith only [z9, e0])))
    (hT ▸ Tt.trans tη) (tsη.trans tη) (hl.yt.trans Be) (hΛ.trans (by
      have h1 := hl.mb
      have h2 := mul_le_mul_of_nonneg_right z9 b0.le
      linarith only [h1, h2])) hLb hη
  rw [← hT] at cost
  have hN : (Fintype.card (Site n) : ℝ) = (X ^ 2) ^ 2 := by rw [card_site, hX]
  have hE : ((Fintype.card (Edge (Site n)) : ℕ) : ℝ) = 4 * X ^ 4 := by rw [card_edge]; push_cast; rw [hN]; ring
  refine ⟨r, q, gam n w q a, cA n w q a, cB n w q a, r1, gam_nonempty fit, ?_⟩
  refine frame_of (s := 1 / b) (ε := ε) (m := K₂ / Real.sqrt κ) (δ := Real.sqrt (τ' ^ 2 + K₃ ^ 2 / κ)) (T := T) (q₀ := q₀) (K₂ := K₂) (K₃ := K₃)
    fit hR hm hβ0 range (by omega) core (by rw [ht]; exact tsη) (by rw [← hκ]; exact far) (by rw [← hκ, ← hk, hτ]) hl.ts0 (by positivity)
    (by rw [← hκ, ← hk, hε]) (by rw [hK₂]) (by rw [hK₃]) ?_ (hT ▸ Real.sqrt_nonneg _) (by rw [ht]; exact Tt) ?_ (by positivity) ?_
    (Real.sqrt_nonneg _) ?_ A0 Λ0 q0.le ?_ (Real.exp_pos _).le ?_
  · have h1 : (8 / X) ^ 2 ≤ 64 * e := by
      have h2 : (1 / X) ^ 2 ≤ e := by
        have h3 : 0 ≤ 1 / X := by positivity
        calc (1 / X) ^ 2 ≤ e ^ 2 := pow_le_pow_left₀ h3 iX 2
          _ = e * e := sq e
          _ ≤ e := mul_le_of_le_one_left e0.le e1
      calc (8 / X) ^ 2 = 64 * (1 / X) ^ 2 := by ring
        _ ≤ _ := by linarith only [h2]
    have h4 : (8 / X) ^ 2 + τ ≤ (64 + k * B) * e := by linarith only [h1, ττ, yτ]
    have h5 := mul_le_mul_of_nonneg_left h4 cv
    linarith only [h5, z8, η1]
  · rw [← hκ, ← hτ', hT, Real.sq_sqrt (by positivity)]
  · rw [← hκ, div_pow, Real.sq_sqrt κ0.le]
  · rw [← hκ, ← hτ', Real.sq_sqrt (by positivity)]
  · rw [hq₀, hD]; exact hball (1 / b) (by positivity) (by rw [div_le_one b0]; exact b1)
  · have e2 : q₀ ^ Fintype.card (Edge (Site n)) = Real.exp ((4 * X ^ 4) * Real.log q₀) := by
      rw [← hE, Real.exp_nat_mul, Real.exp_log q0]
    rw [e2, ← Real.exp_add, ← Real.exp_add, hN, ← hκ]
    exact Real.exp_le_exp.2 (by linarith only [cost])
end YMR110sd
#print axioms YMR110sd.frame_num
