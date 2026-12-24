import CoarseAll
import Weights
import Numbers
import NearFlat
import Grid
/-!
# YM-R110x, Section 6: Proposition 10, the weights of the three sectors on the coarsest lattice

* `core`: for a density with the properties `Dens` and numbers with the properties `Nums`, the integrals over the sectors B and b
  are at most `2 e^.00405` times and `10^(-8)` times the integral over the sector D, and the latter is not too small;
* `KK_low`: the common factor of the three weights is not too small;
* `coarse_all`: **Proposition 10** in the form `CoarseAll`.  The bound `β₁` for the bar depends only on the constants of the first
  stage and on `C`, `q`; it does not depend on the history, on the number of levels `N` or on the period.
-/
set_option autoImplicit false
set_option maxHeartbeats 400000
noncomputable section
namespace YM.Sheets
open MeasureTheory Set Lattice Wilson Sectors RG
open YMR110x (a0 Box Field plaq sign Vx Lk flat TT GG gint er HaarChart rb ra rc big Nums mm NS KE sym)
open scoped BigOperators

/-! ### Numbers -/
theorem card_VD (n : Side) : Fintype.card (Vx Unit (LL n kD)) = 36 * n.val ^ 4 := by
  simp only [Fintype.card_prod, ZMod.card, Fintype.card_unit, Fintype.card_pi, Fin.prod_univ_four]
  change 1 * ((6 * n.val) * (6 * n.val) * (1 * n.val) * (1 * n.val)) = 36 * n.val ^ 4
  ring
theorem card_VB (n : Side) : Fintype.card (Vx (ZMod 2) (LL n kB)) = 36 * n.val ^ 4 := (YMR110x.card_eq n).trans (card_VD n)

theorem side_D (n : Side) (i : Axis) : LL n kD i ≤ 6 * n.val := by
  fin_cases i
  · change 6 * n.val ≤ 6 * n.val; omega
  · change 6 * n.val ≤ 6 * n.val; omega
  · change 1 * n.val ≤ 6 * n.val; omega
  · change 1 * n.val ≤ 6 * n.val; omega
theorem side_B (n : Side) (i : Axis) : LL n kB i ≤ 6 * n.val := by
  fin_cases i
  · change 3 * n.val ≤ 6 * n.val; omega
  · change 6 * n.val ≤ 6 * n.val; omega
  · change 1 * n.val ≤ 6 * n.val; omega
  · change 1 * n.val ≤ 6 * n.val; omega

theorem exp_nat_ge (k : ℕ) : (2718/1000 : ℝ) ^ k ≤ Real.exp k := by
  have h1 : (2718/1000 : ℝ) ≤ Real.exp 1 := by linarith [Real.exp_one_gt_d9]
  calc (2718/1000 : ℝ) ^ k ≤ Real.exp 1 ^ k := pow_le_pow_left₀ (by norm_num) h1 k
    _ = Real.exp k := by rw [← Real.exp_nat_mul, mul_one]
theorem exp_21 : Real.exp (-21) ≤ 1 / 10 ^ 9 := by
  have h := exp_nat_ge 21
  have h2 : (10:ℝ) ^ 9 ≤ Real.exp 21 := by
    refine le_trans ?_ (h.trans (le_of_eq (by norm_num)))
    norm_num
  rw [Real.exp_neg, one_div]; exact inv_anti₀ (by norm_num) h2
theorem exp_23 : 42 * 10 ^ 8 * Real.exp (2 * (1 / 10 ^ 6)) ≤ Real.exp 23 := by
  have h := exp_nat_ge 23
  have h2 : 9 * (10:ℝ) ^ 9 ≤ Real.exp 23 := by
    refine le_trans ?_ (h.trans (le_of_eq (by norm_num)))
    norm_num
  have h3 : Real.exp (2 * (1 / 10 ^ 6)) * Real.exp (-(2 * (1 / 10 ^ 6))) = 1 := by rw [← Real.exp_add, add_neg_cancel, Real.exp_zero]
  have h4 := Real.add_one_le_exp (-(2 * (1 / 10 ^ 6)) : ℝ)
  have h5 := mul_le_mul_of_nonneg_left h4 (Real.exp_pos (2 * (1 / 10 ^ 6))).le
  rw [h3] at h5
  norm_num at h5 ⊢
  linarith

theorem card_edge (n : Side) : Fintype.card (Edge (Site n)) = 4 * n.val ^ 4 := by
  have h : Fintype.card (Edge (Site n)) = n.val ^ 4 * 4 := by simp [Edge, Site, Four, Per, ZMod.card]
  rw [h]; ring

/-- The common factor of the three weights. -/
theorem KK_low (n : Side) : Real.exp (-(28 * (n.val : ℝ) ^ 4)) ≤ KK n := by
  have h1 : (1:ℝ) ≤ (Ex n).card := by
    have h : (dl (fun _ => 0) : Edge (Site n) → Comp) ∈ Ex n := by simp [Ex]
    exact_mod_cast Finset.card_pos.2 ⟨_, h⟩
  have h2 : (k0 n).toReal = (1/576 : ℝ) ^ (4 * n.val ^ 4) := by
    unfold k0
    rw [card_edge, ENNReal.toReal_pow, ENNReal.toReal_inv]
    norm_num
  have h3 : Real.exp (-7) ≤ 1/576 := by
    have h := exp_nat_ge 7
    have h4 : (576:ℝ) ≤ Real.exp 7 := by
      refine le_trans ?_ (h.trans (le_of_eq (by norm_num)))
      norm_num
    rw [Real.exp_neg, one_div]; exact inv_anti₀ (by norm_num) h4
  have h4 : Real.exp (-(28 * (n.val : ℝ) ^ 4)) ≤ (1/576 : ℝ) ^ (4 * n.val ^ 4) := by
    calc Real.exp (-(28 * (n.val : ℝ) ^ 4)) = Real.exp (-7) ^ (4 * n.val ^ 4) := by
          rw [← Real.exp_nat_mul]; congr 1; push_cast; ring
      _ ≤ _ := pow_le_pow_left₀ (Real.exp_pos _).le h3 _
  unfold KK
  rw [h2]
  exact h4.trans (le_mul_of_one_le_left (by positivity) h1)

/-- The last step for sector B: `W` stands for the weights, `X` for the part with large plaquettes. -/
theorem num_B {WB WD X EE u uB : ℝ} (hu : 0 ≤ u) (h1 : uB ≤ Real.exp 0.004 * u)
    (h2 : WB ≤ 4 * (Real.exp (EE + 12 * (1 / 10 ^ 6)) * uB) + X) (h3 : 2 * (Real.exp (EE - 30 * (1 / 10 ^ 6)) * u) ≤ WD)
    (h4 : X ≤ WD / 10 ^ 9) : WB ≤ 2 * Real.exp (405/100000) * WD := by
  have hD : 0 ≤ WD := le_trans (by positivity) h3
  have a1 : 4 * (Real.exp (EE + 12 * (1 / 10 ^ 6)) * uB) ≤ 2 * Real.exp (4042/1000000) * WD := by
    have e : Real.exp (EE + 12 * (1 / 10 ^ 6)) * Real.exp 0.004 = Real.exp (4042/1000000) * Real.exp (EE - 30 * (1 / 10 ^ 6)) := by
      rw [← Real.exp_add, ← Real.exp_add]; congr 1; ring
    calc _ ≤ 4 * (Real.exp (EE + 12 * (1 / 10 ^ 6)) * (Real.exp 0.004 * u)) := by gcongr
      _ = 2 * Real.exp (4042/1000000) * (2 * (Real.exp (EE - 30 * (1 / 10 ^ 6)) * u)) := by rw [← mul_assoc (Real.exp _) (Real.exp _) u, e]; ring
      _ ≤ _ := mul_le_mul_of_nonneg_left h3 (by positivity)
  have a2 : Real.exp (4042/1000000) + 8/1000000 ≤ Real.exp (405/100000) := by
    have e : Real.exp (405/100000) = Real.exp (4042/1000000) * Real.exp (8/1000000) := by rw [← Real.exp_add]; norm_num
    have e1 := Real.add_one_le_exp (8/1000000 : ℝ)
    have e2 : 1 ≤ Real.exp (4042/1000000) := Real.one_le_exp (by norm_num)
    rw [e]; nlinarith
  have a3 := mul_le_mul_of_nonneg_right a2 hD
  linarith

section
variable {n : Side} {F : Config sheetGroup n → ℝ} {R : PathData sheetGroup} {C : Clip} {p : BudgetPoint} {b σ c θ Λ E e₁ e₂ : ℝ}

theorem coeff_sum (hR : R.Bounds C σ c Λ) (Q : PlaqAxes) : ∑' m, |(rowsOf R (rows_sum hR)).c Q m| ≤ c := by
  refine le_trans ((rows_sum hR Q).tsum_le_tsum (fun m => ?_) (hR.rows Q).2.1) (hR.rows Q).2.2
  exact le_mul_of_one_le_right (abs_nonneg _) (Real.one_le_exp (mul_nonneg hR.width.le (Nat.cast_nonneg _)))

/-- The part with large plaquettes is small. -/
theorem XX_small {c0 : ℝ} (hS : Fintype.card (Site n) * PathData.loopsPrice p b c Λ ≤ 1 / 10 ^ 6) (h1 : e₁ ≤ 1 / 10 ^ 6) (h0 : 0 ≤ e₂)
    (h2 : e₂ ≤ 2) (hf : big c0 c b n.val + 22 ≤ b * (NS⁻¹ * (C.linear * p.threshold ^ 2))) {u WD : ℝ}
    (hu : Real.exp (-big c0 c b n.val) ≤ u) (h3 : 2 * (Real.exp (E - 30 * (1 / 10 ^ 6)) * u) ≤ WD) :
    XX n p C b c Λ E e₁ e₂ ≤ WD / 10 ^ 9 := by
  have a1 : XX n p C b c Λ E e₁ e₂ ≤ Real.exp (E - 30 * (1 / 10 ^ 6) + (-big c0 c b n.val) + (-21)) * 2 :=
    mul_le_mul (Real.exp_le_exp.2 (by norm_num at hS h1 ⊢; linarith)) h2 h0 (Real.exp_pos _).le
  rw [Real.exp_add, Real.exp_add] at a1
  have a2 := exp_21
  have a3 : Real.exp (E - 30 * (1 / 10 ^ 6)) * Real.exp (-big c0 c b n.val) ≤ Real.exp (E - 30 * (1 / 10 ^ 6)) * u :=
    mul_le_mul_of_nonneg_left hu (Real.exp_pos _).le
  have a4 : 0 ≤ Real.exp (E - 30 * (1 / 10 ^ 6)) * u := le_trans (by positivity) a3
  calc XX n p C b c Λ E e₁ e₂ ≤ Real.exp (E - 30 * (1 / 10 ^ 6)) * Real.exp (-big c0 c b n.val) * Real.exp (-21) * 2 := a1
    _ ≤ Real.exp (E - 30 * (1 / 10 ^ 6)) * u * (1 / 10 ^ 9) * 2 := by gcongr
    _ = 2 * (Real.exp (E - 30 * (1 / 10 ^ 6)) * u) / 10 ^ 9 := by ring
    _ ≤ WD / 10 ^ 9 := by gcongr

/-- **The three integrals.** -/
theorem core {l l0 : ℕ} (D : Dens F R C p b σ c (2 * mm b ^ θ) E ((l:ℝ) ^ 4 * b ^ (-(11/10) : ℝ))
      (Real.exp ((l:ℝ) ^ 4 * Real.exp (-(mm b ^ (1/5 : ℝ)))) - 1)) (hl : n.val = l) (hC1 : C.direct ≤ 1) {c0 : ℝ} (hch : HaarChart c0)
    {Cf Cb Cn : ℝ} {kf kb kn : ℕ} (hCf : 0 < Cf)
    (hN : ∀ (L : Fin 4 → ℕ) [∀ i, NeZero (L i)] (Λ : ℕ), (∀ i, L i ≤ Λ) → ∀ (U : Field L) (δ : ℝ), 0 ≤ δ →
      (∀ x i j, i < j → 1 - sign false x i j * a0 (plaq U x i j) ≤ δ ^ 2) → Cf * Λ ^ kf * δ ≤ 1 →
      ∃ (g : Box L → YMR110x.SU2) (s : Fin 2 → Bool), ∀ x i,
        1 - a0 (g x * U (x, i) * (g (x + YMR110x.e i))⁻¹ * (flat s (x, i))⁻¹) ≤ (Cf * Λ ^ kf * δ) ^ 2)
    (hNb : ∀ (L : Fin 4 → ℕ) [∀ i, NeZero (L i)] (Λ : ℕ), (∀ i, L i ≤ Λ) → ∀ (U : Field L) (δ : ℝ), 0 ≤ δ →
      (∀ x i j, i < j → 1 - sign true x i j * a0 (plaq U x i j) ≤ δ ^ 2) → 1 ≤ Cb * Λ ^ kb * δ)
    (hCn : 0 ≤ Cn)
    (hS : ∀ (L : Fin 4 → ℕ) [∀ i, NeZero (L i)] (Λ : ℕ), (∀ i, L i ≤ Λ) →
      ∀ (t : Box L → YMR110x.SU2) (s s' : Fin 2 → Bool) (δ : ℝ), 0 ≤ δ →
        (∀ x i, 1 - a0 (t x * flat s (x, i) * (t (x + YMR110x.e i))⁻¹ * (flat s' (x, i))⁻¹) ≤ δ ^ 2) → Cn * Λ ^ kn * δ ≤ 1 →
          s = s' ∧ ((∀ x, 1 - a0 (t x) ≤ (Cn * Λ ^ kn * δ) ^ 2) ∨ ∀ x, 1 - a0 (YMR110x.mone * t x) ≤ (Cn * Λ ^ kn * δ) ^ 2))
    (hR : ∀ n : Side, l0 ≤ n.val → ∀ R : YMR110x.Rows, (sym R).Admissible σ C.direct c → ∀ β : ℝ, 0 < β →
      gint (TT (P := ZMod 2) (L := LL n kB) (𝕜 := ℝ) R C.direct) β / gint (GG (P := ZMod 2) (L := LL n kB) (𝕜 := ℝ)) β ≤
        Real.exp 0.004 * (gint (TT (P := Unit) (L := LL n kD) (𝕜 := ℝ) R C.direct) β / gint (GG (P := Unit) (L := LL n kD) (𝕜 := ℝ)) β))
    (H : Nums (1 / 10 ^ 6) c0 Cf Cb Cn C.direct C.linear σ c θ kf kb kn l0 b l p.threshold) :
    WW dB 0 hB F ≤ 2 * Real.exp (405/100000) * WW dD 0 hD F ∧ WW dB fb hb F ≤ WW dD 0 hD F / 10 ^ 9 ∧
      Real.exp (E - big c0 c b l) ≤ WW dD 0 hD F ∧ (Fintype.card (Site n) : ℝ) * PathData.loopsPrice p b c (2 * mm b ^ θ) ≤ 1 / 10 ^ 6 := by
  subst hl
  have hb0 : 0 < b := by linarith [H.b_one]
  have hc0 := hch.1
  have hl1 : 1 ≤ (n.val:ℝ) := by exact_mod_cast H.l_one
  have hl0 : 0 < (n.val:ℝ) := by linarith
  have t0 := p.threshold_pos
  have hΛ0 : 0 < 6 * n.val := by have := H.l_one; omega
  have hη1 : (1 / 10 ^ 6 : ℝ) ≤ 1/2 := by norm_num
  have hη0 : (0:ℝ) ≤ 1 / 10 ^ 6 := by norm_num
  have hs : (Fintype.card (Site n) : ℝ) = (n.val:ℝ) ^ 4 := by rw [site_card]; push_cast; rfl
  have he : 0 ≤ Real.exp ((n.val:ℝ) ^ 4 * Real.exp (-(mm b ^ (1/5 : ℝ)))) - 1 := by
    have := Real.one_le_exp (by positivity : 0 ≤ (n.val:ℝ) ^ 4 * Real.exp (-(mm b ^ (1/5 : ℝ))))
    linarith
  have hloops : (Fintype.card (Site n) : ℝ) * PathData.loopsPrice p b c (2 * mm b ^ θ) ≤ 1 / 10 ^ 6 := by rw [hs]; exact H.loops
  have cVB : ((Fintype.card (Vx (ZMod 2) (LL n kB)) : ℕ) : ℝ) = 36 * (n.val:ℝ) ^ 4 := by rw [card_VB]; push_cast; ring
  have cVD : ((Fintype.card (Vx Unit (LL n kD)) : ℕ) : ℝ) = 36 * (n.val:ℝ) ^ 4 := by rw [card_VD]; push_cast; ring
  have cB3 : Fintype.card (Vx (ZMod 2) (LL n kB) × Fin 3) = 3 * (36 * n.val ^ 4) := by rw [Fintype.card_prod, card_VB, Fintype.card_fin]; ring
  have cD12 : Fintype.card (Lk Unit (LL n kD) × Fin 3) = 12 * (36 * n.val ^ 4) := by
    rw [Fintype.card_prod, YMR110x.card_Lk, card_VD, Fintype.card_fin]; ring
  have cDL : ((Fintype.card (Lk Unit (LL n kD)) : ℕ) : ℝ) = 4 * (36 * (n.val:ℝ) ^ 4) := by rw [YMR110x.card_Lk]; push_cast; rw [cVD]
  -- the sector B
  have rb0 : 0 < rb Cf kf n.val p.threshold := by unfold rb; have : (0:ℝ) < ((6 * n.val : ℕ) : ℝ) := by exact_mod_cast hΛ0
                                                  positivity
  have ra0 : 0 < ra Cf kf n.val p.threshold := by unfold ra; positivity
  have wB := WW_up (k := kB) D hb0 hC1 he hch hCf hN c1_B c2_B hΛ0 (side_B n) H.flat (r₁ := ra Cf kf n.val p.threshold)
    (r₂ := rb Cf kf n.val p.threshold) rfl ra0.le H.rad (by
      have e : (4 / ((6 * n.val : ℕ) : ℝ) ^ 2) ^ 2 * (ra Cf kf n.val p.threshold / 2) ^ 2 = 746496 * (n.val:ℝ) ^ 8 * rb Cf kf n.val p.threshold ^ 2 := by
        unfold ra; push_cast; field_simp; ring
      rw [e, cB3]
      push_cast
      have h8 : (n.val:ℝ) ^ 4 ≤ (n.val:ℝ) ^ 8 := pow_le_pow_right₀ hl1 (by norm_num)
      have h9 := mul_le_mul_of_nonneg_right h8 (sq_nonneg (rb Cf kf n.val p.threshold))
      have h10 : 0 ≤ (n.val:ℝ) ^ 8 * rb Cf kf n.val p.threshold ^ 2 := by positivity
      linarith) hη0 hη1 H.rest (by
      unfold price
      rw [cVB]
      linarith [H.cubB]) (by
      unfold YMR110x.er
      rw [cVB]
      exact H.orbB) (by rw [cVB]; exact H.denB) (by rw [cB3]; exact H.tailB)
  -- the sector D
  have wD := WW_low (k := kD) D hb0 hC1 hch hCn hS c1_D c2_D hΛ0 (side_D n) (r := p.threshold / 20) (by positivity) H.stab H.radD (by linarith)
    hη0 hη1 H.rest (by
      unfold price
      rw [cVD]
      linarith [H.cubD]) (by
      unfold YMR110x.er
      rw [cVD]
      exact H.orbD) (by rw [cDL]; exact H.denD) (by rw [cD12]; exact H.tailD)
  have wb := WW_far (k := kB) (δ := dB) (φ := fb) (h := hb) D he fun V =>
    no_calm_b hNb c1_b c2_b (side_B n) t0.le H.twist (0 : ZMod 2) V
  -- the Gaussian integrals
  have hquot := hR n H.l_large _ (adm_of D.bounds) (b / 72) (by positivity)
  have hlow := YMR110x.quot_low (P := Unit) (L := LL n kD) (rowsOf R (rows_sum D.bounds)) (coeff_sum D.bounds) C.quadratic_pos hC1 H.b_one
    (Λ := ((6 * n.val : ℕ) : ℝ)) (by exact_mod_cast hΛ0) (fun i => by exact_mod_cast side_D n i)
  rw [card_VB] at wB
  rw [card_VD] at wD hlow
  set QB := gint (TT (P := ZMod 2) (L := LL n kB) (𝕜 := ℝ) (rowsOf R (rows_sum D.bounds)) C.direct) (b / 72) /
    gint (GG (P := ZMod 2) (L := LL n kB) (𝕜 := ℝ)) (b / 72) with hQB
  set QD := gint (TT (P := Unit) (L := LL n kD) (𝕜 := ℝ) (rowsOf R (rows_sum D.bounds)) C.direct) (b / 72) /
    gint (GG (P := Unit) (L := LL n kD) (𝕜 := ℝ)) (b / 72) with hQD
  have hu1 : c0 ^ (3 * (36 * n.val ^ 4)) * QB ≤ Real.exp 0.004 * (c0 ^ (3 * (36 * n.val ^ 4)) * QD) := by
    have := mul_le_mul_of_nonneg_left hquot (by positivity : 0 ≤ c0 ^ (3 * (36 * n.val ^ 4)))
    linarith
  have hu : Real.exp (-big c0 c b n.val) ≤ c0 ^ (3 * (36 * n.val ^ 4)) * QD := by
    have a1 : Real.exp (-(36 * (n.val:ℝ) ^ 4 * (3 * |Real.log c0|))) ≤ c0 ^ (3 * (36 * n.val ^ 4)) := by
      have a2 : Real.exp (-|Real.log c0|) ≤ c0 := by
        calc _ ≤ Real.exp (Real.log c0) := Real.exp_le_exp.2 (neg_abs_le _)
          _ = c0 := Real.exp_log hc0
      calc _ = Real.exp (-|Real.log c0|) ^ (3 * (36 * n.val ^ 4)) := by rw [← Real.exp_nat_mul]; congr 1; push_cast; ring
        _ ≤ _ := pow_le_pow_left₀ (Real.exp_pos _).le a2 _
    have a3 := mul_le_mul a1 hlow (Real.exp_pos _).le (by positivity)
    refine le_trans (le_of_eq ?_) a3
    rw [← Real.exp_add]; congr 1
    unfold big; push_cast; ring
  have hu0 : 0 ≤ c0 ^ (3 * (36 * n.val ^ 4)) * QD := (Real.exp_pos _).le.trans hu
  rw [ZMod.card] at wB
  rw [Fintype.card_unit, pow_one] at wD
  have hX := XX_small (C := C) (E := E) hloops H.rest he H.gas H.far hu wD
  refine ⟨num_B hu0 hu1 (wB.trans (le_of_eq (by norm_num))) wD hX, wb.trans hX, ?_, hloops⟩
  -- the lower bound
  refine le_trans ?_ wD
  have a1 : Real.exp (E - 30 * (1 / 10 ^ 6)) * Real.exp (-big c0 c b n.val) ≤ Real.exp (E - 30 * (1 / 10 ^ 6)) * (c0 ^ (3 * (36 * n.val ^ 4)) * QD) :=
    mul_le_mul_of_nonneg_left hu (Real.exp_pos _).le
  have a2 : Real.exp (E - big c0 c b n.val) = Real.exp (30 * (1 / 10 ^ 6)) * (Real.exp (E - 30 * (1 / 10 ^ 6)) * Real.exp (-big c0 c b n.val)) := by
    rw [← Real.exp_add, ← Real.exp_add]; congr 1; ring
  have a3 : Real.exp (30 * (1 / 10 ^ 6)) ≤ 2 := by
    have h1 := Real.exp_le_exp.2 (by norm_num : (30 * (1 / 10 ^ 6) : ℝ) ≤ 1/2)
    have h2 : Real.exp (1/2) ^ 2 = Real.exp 1 := by rw [← Real.exp_nat_mul]; norm_num
    have h3 := Real.exp_one_lt_d9
    have h4 := Real.exp_pos (1/2)
    nlinarith
  rw [a2]
  exact mul_le_mul a3 a1 (by positivity) (by norm_num)
end

/-- **Proposition 10.** -/
theorem coarse_all : CoarseAll := by
  intro clip σ c θ₀ C q hσ hc hθ hθ1 hd
  obtain ⟨c0, hch⟩ := YMR110x.haarChart
  obtain ⟨Cf, kf, hCf, hN⟩ := YMR110x.near_flat
  obtain ⟨Cb, kb, hCb, hNb⟩ := YMR110x.no_flat_b
  obtain ⟨Cn, kn, hCn, hS⟩ := YMR110x.stabilizer
  obtain ⟨l0, hR⟩ := YMR110x.ratio_le hσ clip.quadratic_pos hd hc.le
  obtain ⟨β₁, hβ⟩ := Filter.eventually_atTop.1 (YMR110x.nums_ev (η := 1 / 10 ^ 6) (c0 := c0) (Cb := Cb) (C := C) (kf := kf) (kb := kb)
    (kn := kn) (l0 := l0) (q := q) (by norm_num) hCf hCn.le clip.quadratic_pos clip.tail_pos hσ hc.le (hθ1.trans (by norm_num)))
  refine ⟨β₁, fun A hA e1 e2 e3 e4 hβ₁ p hP N => ?_⟩
  have cl := History.clauses_of_selected hA p
  have H := hβ _ hβ₁ (A.S.period p).val cl.period_large hP
  have D := dens_of hA N p
  rw [e1, e2, e3, e4, show (mu : ℝ → ℝ) = mm from rfl] at D
  have hside : (A.S.side 0 p).val = (A.S.period p).val := A.side_zero p
  have hthr : (A.rep N p 0).p.threshold = mm A.levels.clock.bar * (√A.levels.clock.bar)⁻¹ := cl.threshold N
  rw [← hthr] at H
  obtain ⟨k1, k2, k3, k4⟩ := core D hside hd hch hCf hN hNb hCn.le hS hR H
  have hF := rep_integrable hA (p := p) (Nat.zero_le N)
  have hZ : 0 < partition sheetGroup (A.S.side N p) (A.β N p N) := partition_pos _
  have hK := KK_pos (n := A.S.side 0 p)
  have eD : P comp A N p 0 {hh hD} = KK (A.S.side 0 p) * WW dD 0 hD (A.rep N p 0).eval / partition sheetGroup (A.S.side N p) (A.β N p N) := by
    unfold P; rw [UV_integral (δ := dD) (φ := 0) hF D.gauge]; rfl
  have eB : P comp A N p 0 {hh hB} = KK (A.S.side 0 p) * WW dB 0 hB (A.rep N p 0).eval / partition sheetGroup (A.S.side N p) (A.β N p N) := by
    unfold P; rw [UV_integral (δ := dB) (φ := 0) hF D.gauge]; rfl
  have eb : P comp A N p 0 {hh hb} = KK (A.S.side 0 p) * WW dB fb hb (A.rep N p 0).eval / partition sheetGroup (A.S.side N p) (A.β N p N) := by
    unfold P; rw [UV_integral (δ := dB) (φ := fb) hF D.gauge]; rfl
  refine ⟨?_, ?_, ?_⟩
  · rw [eB, eD, ← mul_div_assoc]
    refine div_le_div_of_nonneg_right ?_ hZ.le
    calc _ ≤ KK (A.S.side 0 p) * (2 * Real.exp (405/100000) * WW dD 0 hD (A.rep N p 0).eval) := mul_le_mul_of_nonneg_left k1 hK.le
      _ = _ := by ring
  · have hW : 0 ≤ WW dD 0 hD (A.rep N p 0).eval := (Real.exp_pos _).le.trans k3
    rw [eb, eD, div_right_comm]
    refine div_le_div_of_nonneg_right ?_ hZ.le
    rw [mul_div_assoc]
    refine mul_le_mul_of_nonneg_left (k2.trans ?_) hK.le
    exact div_le_div_of_nonneg_left hW (by norm_num) (by norm_num)
  · -- the error of the sectors that are not flat
    set l := (A.S.period p).val with hl
    set b := A.levels.clock.bar with hbar
    set E := (A.rep N p 0).v * (l:ℝ) ^ 4 with hE
    set Z := partition sheetGroup (A.S.side N p) (A.β N p N) with hZd
    have he : 0 ≤ Real.exp ((l:ℝ) ^ 4 * Real.exp (-(mm b ^ (1/5 : ℝ)))) - 1 := by
      have := Real.one_le_exp (by positivity : 0 ≤ (l:ℝ) ^ 4 * Real.exp (-(mm b ^ (1/5 : ℝ))))
      linarith
    have z1 : Z ≤ 3 * Real.exp (E + 2 * (1 / 10 ^ 6)) := by
      rw [hZd, ← History.partition_eq A hA N p 0 (Nat.zero_le N)]
      have h1 := integral_mono hF (integrable_const (Real.exp (E + 2 * (1 / 10 ^ 6)) * 3)) fun U => by
        refine (dens_le D he U).trans ?_
        refine mul_le_mul (Real.exp_le_exp.2 ?_) (by linarith [H.gas]) (by linarith) (Real.exp_pos _).le
        have := H.rest
        linarith
      rw [integral_const, probReal_univ, one_smul] at h1
      linarith
    have z2 := KK_low (A.S.side 0 p)
    rw [hside] at z2
    rw [eD, div_div, le_div_iff₀ (by positivity)]
    have z3 : (l:ℝ) ^ 4 ≤ Real.exp ((l:ℝ) ^ 4) := by linarith [Real.add_one_le_exp ((l:ℝ) ^ 4)]
    have z4 := exp_23
    have z5 := H.mass
    calc 14 * (l:ℝ) ^ 4 * Real.exp (-(b / 2)) * (Z * 10 ^ 8)
        ≤ 14 * Real.exp ((l:ℝ) ^ 4) * Real.exp (-(b / 2)) * (3 * Real.exp (E + 2 * (1 / 10 ^ 6)) * 10 ^ 8) := by gcongr
      _ = 42 * 10 ^ 8 * Real.exp (2 * (1 / 10 ^ 6)) * (Real.exp ((l:ℝ) ^ 4) * Real.exp (-(b / 2)) * Real.exp E) := by
          rw [Real.exp_add E]; ring
      _ ≤ Real.exp 23 * (Real.exp ((l:ℝ) ^ 4) * Real.exp (-(b / 2)) * Real.exp E) := by gcongr
      _ = Real.exp (23 + ((l:ℝ) ^ 4 + -(b / 2) + E)) := by rw [Real.exp_add, Real.exp_add, Real.exp_add]
      _ ≤ Real.exp (-(28 * (l:ℝ) ^ 4) + (E - big c0 c b l)) := Real.exp_le_exp.2 (by linarith)
      _ = Real.exp (-(28 * (l:ℝ) ^ 4)) * Real.exp (E - big c0 c b l) := Real.exp_add _ _
      _ ≤ KK (A.S.side 0 p) * WW dD 0 hD (A.rep N p 0).eval := mul_le_mul z2 k3 (Real.exp_pos _).le hK.le
end YM.Sheets
#print axioms YM.Sheets.core
#print axioms YM.Sheets.coarse_all
