import BridgeErr
import BridgeMain
import BridgeProb
/-!
# YM-R110yb, (C4): a string tension on the finest lattice from two functions of the window of level `m`

`C = Z_(6 q₀) × Z_(6 q₁)`, `r = q₀ q₁`, `κ = 36 r` copies.  `Window` collects what is needed from the field of level `m`: two functions
`Φ`, `T` of the window with values in `[0, 1]`, such that

* the sum over the sectors in `four` is at most `c₀^4 (ε₁ M + ε₂ Z)`, where `M` bounds the weights of the sectors `pat B`;
* the weight of `1 - T` in a sector `pat B` is at most `ε₂ Z`.

**`tension_of_window`**: there is a number `δ > 0`, which depends on `κ` and on the constants of the first stage only, such that `Window`
with `ε₁ = δ` and `ε₂ ≤ exp (-(log bar)^(6q+3))` implies a string tension of the box with two short directions of length `l`:
`fluxE y ≥ c₀ y / (3 2^i κ l²)` for `y = 2^(i+j) 3 l`, for all large bar and all depths `N ≥ m`.

**What the statement does not say.**  `Window` is a hypothesis here.  The two short directions stay a torus of side `l` with a twist.
-/
set_option autoImplicit false
set_option maxHeartbeats 800000
set_option synthInstance.maxHeartbeats 400000
set_option linter.unusedSectionVars false
noncomputable section
namespace YM.Bridge
open Lattice Wilson RG Cells MeasureTheory Set Filter Function Sectors
open YM.Pairs (Lab pairGroup comp KK KK_pos pat holD First)
open YMR110x (Z bx Z_pos Abox Strip cost fluxE flDelta)
open YMR110x.Det (relErr relErr_bound tension_of_small I4_nn)

/-! ### The hypothesis on the window -/

/-- **What is needed from the field of level `m`.** -/
structure Window {C : Type} [AddCommGroup C] [Fintype C] [DecidableEq C] (A : History (pairGroup C)) (N p m w : ℕ)
    (Φ T : Config (pairGroup C) (A.S.side m p) → ℝ) (c₀ ε₁ ε₂ : ℝ) : Prop where
  int_Φ : Interior (win (A.S.side m p) w (false, false)) (cx Φ)
  int_T : Interior (win (A.S.side m p) w (false, false)) (cx T)
  Φ_nonneg : ∀ V, 0 ≤ Φ V
  Φ_le : ∀ V, Φ V ≤ 1
  T_nonneg : ∀ V, 0 ≤ T V
  T_le : ∀ V, T V ≤ 1
  total : ∀ M : ℝ, (∀ B : C → ZMod 2, (∫ V in Good (comp C) (A.S.side m p) {pat B}, (A.rep N p m).eval V
    ∂prior (pairGroup C) (A.S.side m p)) ≤ M) →
      |four (A.rep N p m).eval Φ T c₀| ≤ c₀^4 * (ε₁ * M + ε₂ * partition (pairGroup C) (A.S.side N p) (A.β N p N))
  large : ∀ B : C → ZMod 2, (∫ V in Good (comp C) (A.S.side m p) {pat B}, (1 - T V) * (A.rep N p m).eval V
    ∂prior (pairGroup C) (A.S.side m p)) ≤ ε₂ * partition (pairGroup C) (A.S.side N p) (A.β N p N)

theorem Window.mono {C : Type} [AddCommGroup C] [Fintype C] [DecidableEq C] {A : History (pairGroup C)} {N p m w : ℕ}
    {Φ T : Config (pairGroup C) (A.S.side m p) → ℝ} {c₀ ε₁ ε₂ ε₁' ε₂' : ℝ} (W : Window A N p m w Φ T c₀ ε₁ ε₂) (hA : A.Selected)
    (hm : m ≤ N) (h1 : ε₁ ≤ ε₁') (h2 : ε₂ ≤ ε₂') : Window A N p m w Φ T c₀ ε₁' ε₂' := by
  have hZ : 0 < partition (pairGroup C) (A.S.side N p) (A.β N p N) := partition_pos _
  refine ⟨W.int_Φ, W.int_T, W.Φ_nonneg, W.Φ_le, W.T_nonneg, W.T_le, fun M hM => (W.total M hM).trans ?_, fun B => (W.large B).trans ?_⟩
  · have hM0 : 0 ≤ M := le_trans (integral_nonneg fun V => rep_nonneg hA hm V) (hM 0)
    have h4 : 0 ≤ c₀^4 := by positivity
    exact mul_le_mul_of_nonneg_left (add_le_add (mul_le_mul_of_nonneg_right h1 hM0) (mul_le_mul_of_nonneg_right h2 hZ.le)) h4
  · exact mul_le_mul_of_nonneg_right h2 hZ.le

/-- The conditional expectation of the function 1. -/
theorem bk_one {G : Gauge} (A : History G) (N p : ℕ) {k m : ℕ} (q : k ≤ m) (U) : bk A N p q (fun _ => (1:ℝ)) U = 1 := by
  have z0 : bk A N p q (fun _ => (0:ℝ)) U = 0 :=
    abs_nonpos_iff.1 (bk_le A N p q (φ := fun _ => (0:ℝ)) measurable_const (C := 0) (fun _ => by simp) U)
  have h := bk_one_sub A N p q (φ := fun _ => (0:ℝ)) ⟨measurable_const, 0, fun _ => by simp⟩ U
  simp only [sub_zero] at h
  rw [z0, sub_zero] at h
  exact h

/-! ### Numbers -/

theorem log_pow_ev (k : ℕ) {ε : ℝ} (hε : 0 < ε) : ∀ᶠ b : ℝ in atTop, Real.log b ^ k ≤ ε * b := by
  have h := (Real.isLittleO_pow_log_id_atTop (n := k)).def hε
  filter_upwards [h, eventually_ge_atTop 0] with b h1 h2
  have h3 : Real.log b ^ k ≤ ‖Real.log b ^ k‖ := le_abs_self _
  refine h3.trans (h1.trans (le_of_eq ?_))
  rw [id, Real.norm_of_nonneg h2]

/-- What a large bar gives: the error of one sector, and `ε₂`, against the lower bound for the sector of long boxes. -/
theorem window_ev (Cq : ℝ) (q : ℕ) {η δ : ℝ} (hη : 0 < η) (hδ : 0 < δ) : ∀ᶠ b : ℝ in atTop,
    (∀ P : ℝ, 0 ≤ P → P ≤ Cq * Real.log b ^ q →
      224 * P ^ 4 * Real.exp (-(η / 2 * b)) ≤ δ * Real.exp (-Real.log b ^ (6 * q + 2))) ∧
    Real.exp (-Real.log b ^ (6 * q + 3)) ≤ δ * Real.exp (-Real.log b ^ (6 * q + 2)) := by
  have e1 := log_pow_ev (6 * q + 2) (show 0 < η / 4 by positivity)
  have e2 := log_pow_ev (4 * q) one_pos
  have e3 : ∀ᶠ b : ℝ in atTop, 1 - Real.log δ ≤ Real.log b := Real.tendsto_log_atTop.eventually_ge_atTop _
  have e4 : ∀ᶠ b : ℝ in atTop, 1 ≤ Real.log b := Real.tendsto_log_atTop.eventually_ge_atTop _
  filter_upwards [e1, e2, e3, e4, eventually_ge_atTop (224 * |Cq| ^ 4 * 32 / (η ^ 2 * δ)), eventually_gt_atTop 0]
    with b h1 h2 h3 h4 h5 h6
  constructor
  · intro P hP hPq
    have p1 : P ^ 4 ≤ |Cq| ^ 4 * b := by
      have p2 : P ≤ |Cq| * Real.log b ^ q := hPq.trans (mul_le_mul_of_nonneg_right (le_abs_self _) (by positivity))
      calc P ^ 4 ≤ (|Cq| * Real.log b ^ q) ^ 4 := pow_le_pow_left₀ hP p2 4
        _ = |Cq| ^ 4 * Real.log b ^ (4 * q) := by rw [mul_pow, ← pow_mul, Nat.mul_comm q 4]
        _ ≤ |Cq| ^ 4 * (1 * b) := mul_le_mul_of_nonneg_left h2 (by positivity)
        _ = |Cq| ^ 4 * b := by rw [one_mul]
    have x0 : 0 ≤ η / 4 * b := by positivity
    have p3 : (η / 4 * b) ^ 2 / 2 ≤ Real.exp (η / 4 * b) := by
      have := Real.quadratic_le_exp_of_nonneg x0
      linarith
    have p4 : 224 * (|Cq| ^ 4 * b) ≤ δ * Real.exp (η / 4 * b) := by
      have p5 : 224 * |Cq| ^ 4 * 32 ≤ b * (η ^ 2 * δ) := (div_le_iff₀ (by positivity)).1 h5
      have p7 := mul_le_mul_of_nonneg_left p5 h6.le
      have p6 : 224 * (|Cq| ^ 4 * b) ≤ δ * ((η / 4 * b) ^ 2 / 2) := by
        have e : δ * ((η / 4 * b) ^ 2 / 2) = b * (b * (η ^ 2 * δ)) / 32 := by ring
        rw [e, le_div_iff₀ (by norm_num)]
        linarith
      exact p6.trans (mul_le_mul_of_nonneg_left p3 hδ.le)
    calc 224 * P ^ 4 * Real.exp (-(η / 2 * b)) ≤ 224 * (|Cq| ^ 4 * b) * Real.exp (-(η / 2 * b)) := by gcongr
      _ ≤ δ * Real.exp (η / 4 * b) * Real.exp (-(η / 2 * b)) := mul_le_mul_of_nonneg_right p4 (Real.exp_pos _).le
      _ = δ * Real.exp (-(η / 4 * b)) := by rw [mul_assoc, ← Real.exp_add]; congr 2; ring
      _ ≤ δ * Real.exp (-Real.log b ^ (6 * q + 2)) := mul_le_mul_of_nonneg_left (Real.exp_le_exp.2 (neg_le_neg h1)) hδ.le
  · have p0 : 1 ≤ Real.log b ^ (6 * q + 2) := one_le_pow₀ h4
    have p1 : Real.log b ^ (6 * q + 2) - Real.log δ ≤ Real.log b ^ (6 * q + 3) := by
      have p2 : Real.log b ^ (6 * q + 3) = Real.log b ^ (6 * q + 2) * Real.log b := pow_succ _ _
      have p3 := mul_le_mul_of_nonneg_right p0 (sub_nonneg.2 h4)
      rw [p2]
      linarith
    calc Real.exp (-Real.log b ^ (6 * q + 3)) ≤ Real.exp (Real.log δ + -Real.log b ^ (6 * q + 2)) :=
          Real.exp_le_exp.2 (by linarith)
      _ = δ * Real.exp (-Real.log b ^ (6 * q + 2)) := by rw [Real.exp_add, Real.exp_log hδ]

/-- The error of one sector. -/
theorem num_D {P b η c4 δ G Zn D : ℝ} (hZ : 0 ≤ Zn) (hc4 : Real.exp (-((1 - η) * b)) ≤ c4)
    (h : 224 * P ^ 4 * Real.exp (-(η / 2 * b)) ≤ δ * G) (hD : D = 14 * P ^ 4 * Real.exp (-((1 - η / 2) * b)) * 1 * Zn) :
    16 * D ≤ c4 * δ * (G * Zn) := by
  have e : Real.exp (-((1 - η / 2) * b)) = Real.exp (-((1 - η) * b)) * Real.exp (-(η / 2 * b)) := by
    rw [← Real.exp_add]; congr 1; ring
  have c0 : 0 ≤ c4 := (Real.exp_pos _).le.trans hc4
  calc 16 * D = Real.exp (-((1 - η) * b)) * (224 * P ^ 4 * Real.exp (-(η / 2 * b))) * Zn := by rw [hD, e]; ring
    _ ≤ c4 * (δ * G) * Zn := mul_le_mul_of_nonneg_right (mul_le_mul hc4 h (by positivity) c0) hZ
    _ = c4 * δ * (G * Zn) := by ring

/-- The two integrals of the detector.  `W` is the weight of the sector of long boxes, `Zn` the partition function. -/
theorem num_window {Zn W G M D δ c4 Cκ ε₂ f k I₁ I₂ : ℝ} (hZ : 0 < Zn) (hG : G * Zn ≤ W) (hW : 0 ≤ W) (hδ : 0 ≤ δ) (hδ1 : δ ≤ 1)
    (hc : 0 ≤ c4) (hc1 : c4 ≤ 1) (hC : 1 ≤ Cκ) (hD : 16 * D ≤ c4 * δ * (G * Zn)) (hε : ε₂ ≤ δ * G) (hM : M = Cκ * W + D)
    (hf : f ≤ c4 * (δ * M + ε₂ * Zn)) (h1 : k * I₁ ≤ f + 16 * D) (h2 : k * I₂ ≤ c4 * (ε₂ * Zn) + 16 * D) :
    k * I₁ ≤ c4 * (δ * (Cκ + 3)) * W ∧ k * I₂ ≤ c4 * (δ * (Cκ + 3)) * W := by
  have a1 : 16 * D ≤ c4 * δ * W := hD.trans (mul_le_mul_of_nonneg_left hG (mul_nonneg hc hδ))
  have a2 : ε₂ * Zn ≤ δ * W := by
    calc ε₂ * Zn ≤ δ * G * Zn := mul_le_mul_of_nonneg_right hε hZ.le
      _ = δ * (G * Zn) := by ring
      _ ≤ δ * W := mul_le_mul_of_nonneg_left hG hδ
  have a3 : D ≤ W := by
    have h3 : c4 * δ ≤ 1 := mul_le_one₀ hc1 hδ hδ1
    have h4 := mul_le_of_le_one_left hW h3
    linarith
  have a4 : δ * M ≤ δ * ((Cκ + 1) * W) := mul_le_mul_of_nonneg_left (by rw [hM]; linarith) hδ
  have a5 : c4 * (δ * M + ε₂ * Zn) ≤ c4 * (δ * ((Cκ + 1) * W) + δ * W) := mul_le_mul_of_nonneg_left (add_le_add a4 a2) hc
  have a6 : c4 * (ε₂ * Zn) ≤ c4 * (δ * W) := mul_le_mul_of_nonneg_left a2 hc
  have a7 : 0 ≤ c4 * (δ * ((Cκ + 1) * W)) := mul_nonneg hc (mul_nonneg hδ (mul_nonneg (by linarith) hW))
  have e : c4 * (δ * (Cκ + 3)) * W = c4 * (δ * ((Cκ + 1) * W)) + c4 * (δ * W) + c4 * δ * W := by ring
  rw [e]
  constructor <;> linarith

theorem num_cancel {k I x Za Ab : ℝ} {r : ℕ} (hk : 0 < k) (hx : 0 ≤ x) (hZa : 0 ≤ Za) (hA : Za ≤ 2 * Ab)
    (h : k * I ≤ x * (k * Za ^ r)) : I ≤ x * 2 ^ r * Ab ^ r := by
  have h1 : I ≤ x * Za ^ r := by
    refine le_of_mul_le_mul_left ?_ hk
    calc k * I ≤ x * (k * Za ^ r) := h
      _ = k * (x * Za ^ r) := by ring
  calc I ≤ x * Za ^ r := h1
    _ ≤ x * (2 * Ab) ^ r := mul_le_mul_of_nonneg_left (pow_le_pow_left₀ hZa hA r) hx
    _ = x * 2 ^ r * Ab ^ r := by rw [mul_pow]; ring

theorem num_fourth {c₀ X Y : ℝ} (hc : 0 ≤ c₀) (hY : 0 < Y) (hX : X = 4096 * Y) : (c₀ ^ 4 * (X⁻¹ * Y)) ^ ((1:ℝ) / 4) = c₀ / 8 := by
  have e : c₀ ^ 4 * (X⁻¹ * Y) = (c₀ / 8) ^ (4 : ℕ) := by
    have h : X⁻¹ * Y = 1 / 4096 := by rw [hX]; field_simp
    rw [h]; ring
  rw [e, ← Real.rpow_natCast, ← Real.rpow_mul (by positivity)]
  norm_num

/-! ### The theorem -/
section Rect
variable {m₀ m₁ q₀ q₁ : ℕ} [NeZero m₀] [NeZero m₁] [NeZero q₀] [NeZero q₁]

/-- **A string tension on the finest lattice from two functions of the window of level `m`.** -/
theorem tension_of_window (h₀ : m₀ = 6 * q₀) (h₁ : m₁ = 6 * q₁) (Cl : Clip) {σ c θ₀ : ℝ} (Cq : ℝ) (q : ℕ) (hσ : 0 < σ) (hc : 0 < c)
    (hθ : θ₀ ≤ 1/4) (hd : Cl.direct ≤ 1) {η : ℝ} (hη : 0 < η) (hη1 : η ≤ 1) :
    ∃ δ β₁ : ℝ, 0 < δ ∧ ∀ (A : History (pairGroup (ZMod m₀ × ZMod m₁))) (p : ℕ), First A Cl σ c θ₀ Cq q p → β₁ ≤ A.levels.clock.bar →
      ∀ N m w : ℕ, m ≤ N → 30 * (A.levels.clock.J m + 5) + 1 ≤ w →
        ∀ (Φ T : Config (pairGroup (ZMod m₀ × ZMod m₁)) (A.S.side m p) → ℝ) (c₀ ε₂ : ℝ), 0 ≤ c₀ → c₀ ≤ 1 →
          Real.exp (-((1 - η) * A.levels.clock.bar)) ≤ c₀ ^ 4 → ε₂ ≤ Real.exp (-Real.log A.levels.clock.bar ^ (6 * q + 3)) →
            Window A N p m w Φ T c₀ δ ε₂ →
              ∃ (h0 : Strip (Abox (A.S.side N p).val 1 (A.β N p N / (m₀ * m₁))))
                (h1 : Strip (Abox (A.S.side N p).val (-1) (A.β N p N / (m₀ * m₁)))),
                (∀ ε : ℝ, ε = 1 ∨ ε = -1 →
                  cost (Abox (A.S.side N p).val ε (A.β N p N / (m₀ * m₁))) (3 * (A.S.side N p).val) (6 * (A.S.side N p).val) ≤ 84/10000) ∧
                ∀ i j : ℕ, 1 ≤ i → flDelta i ≤ c₀ / (m₀ * m₁) →
                  2^j * (c₀ / (m₀ * m₁ * (A.S.side N p).val)) ≤ fluxE h0 h1 (2^j * (2^i * (3 * (A.S.side N p).val))) := by
  obtain ⟨Cκ, β₂, hC1, H2⟩ := YM.Pairs.trivial_le h₀ h₁ Cl Cq q hσ hc hθ hd
  obtain ⟨β₃, H3⟩ := YM.Pairs.prob_low h₀ h₁ Cl Cq q hσ hc hθ hd
  obtain ⟨β₄, H4⟩ := YM.Pairs.pair_finest h₀ h₁ Cl Cq q hσ hc hθ hd
  have h36 := YM.Pairs.card_rect h₀ h₁
  obtain ⟨β₅, H5⟩ := sector_bk (π := comp (ZMod m₀ × ZMod m₁)) YM.Pairs.comp_price
    (YM.Pairs.pairGroup_nine (by rw [YM.Pairs.card_C]; exact le_trans (by norm_num) h36)) (η := η / 2) (by positivity) (by linarith)
  obtain ⟨Y, hY⟩ : ∃ Y : ℝ, Y = (Cκ + 3) * 2 ^ (q₀ * q₁) * Real.exp (((q₀ * q₁ : ℕ) : ℝ) / 100) := ⟨_, rfl⟩
  have hY1 : 1 ≤ Y := by
    have a1 : (1:ℝ) ≤ 2 ^ (q₀ * q₁) := one_le_pow₀ (by norm_num)
    have a2 : 1 ≤ Real.exp (((q₀ * q₁ : ℕ) : ℝ) / 100) := Real.one_le_exp (by positivity)
    rw [hY]
    exact one_le_mul_of_one_le_of_one_le (one_le_mul_of_one_le_of_one_le (by linarith) a1) a2
  obtain ⟨X, hX⟩ : ∃ X : ℝ, X = 4096 * Y := ⟨_, rfl⟩
  have hX1 : 1 ≤ X := by rw [hX]; linarith
  have hX0 : 0 < X⁻¹ := inv_pos.2 (by linarith)
  obtain ⟨β₆, H6⟩ := Filter.eventually_atTop.1 (window_ev Cq q hη hX0)
  refine ⟨X⁻¹, max (max β₂ β₃) (max β₄ (max β₅ β₆)), hX0, fun A p F hb N m w hm hw Φ T c₀ ε₂ c0 c1 hc4 hε W => ?_⟩
  have b2 : β₂ ≤ A.levels.clock.bar := ((le_max_left _ _).trans (le_max_left _ _)).trans hb
  have b3 : β₃ ≤ A.levels.clock.bar := ((le_max_right _ _).trans (le_max_left _ _)).trans hb
  have b4 : β₄ ≤ A.levels.clock.bar := ((le_max_left _ _).trans (le_max_right _ _)).trans hb
  have b5 : β₅ ≤ A.levels.clock.bar := (((le_max_left _ _).trans (le_max_right _ _)).trans (le_max_right _ _)).trans hb
  have b6 : β₆ ≤ A.levels.clock.bar := (((le_max_right _ _).trans (le_max_right _ _)).trans (le_max_right _ _)).trans hb
  -- the side of the finest lattice
  have cl := History.clauses_of_selected F.selected p
  have hPl : (100:ℝ) ≤ ((A.S.period p).val : ℝ) := by
    have := cl.period_large
    nlinarith [sq_nonneg (Real.log A.levels.clock.bar)]
  have hl100 : 100 ≤ (A.S.side N p).val := by
    have h1 : 100 ≤ (A.S.period p).val := by exact_mod_cast hPl
    have h2 : (A.S.side N p).val = (A.S.period p).val * (A.S.denominator N).val := rfl
    rw [h2]; exact h1.trans (Nat.le_mul_of_pos_right _ (A.S.denominator N).pos)
  obtain ⟨h, hh⟩ : ∃ h, (A.S.side N p).val = 2 * h := by
    obtain ⟨t, ht⟩ := A.S.side_four N p
    exact ⟨2 * t, by rw [ht]; ring⟩
  have h3 : 3 ≤ h := by omega
  haveI : NeZero (A.S.side N p).val := ⟨(A.S.side N p).ne_zero⟩
  -- the strips
  obtain ⟨β', hβ'⟩ : ∃ β' : ℝ, β' = A.β N p N / (m₀ * m₁) := ⟨_, rfl⟩
  have ec : ((Fintype.card (ZMod m₀ × ZMod m₁) : ℕ) : ℝ) = m₀ * m₁ := by rw [YM.Pairs.card_C, Nat.cast_mul]
  have hβ0 : 0 ≤ β' := by rw [hβ']; exact div_nonneg (YM.Pairs.coupling_nonneg F.selected N p) (by positivity)
  obtain ⟨a1, a2⟩ := H4 A p F b4 N (A.S.side N p).val rfl
  rw [← hβ'] at a1 a2
  obtain ⟨hS0, hk⟩ := YM.Sheets.strip_cost hβ0 (A.S.side N p).val a1 a2 (ε := 1) (Or.inl rfl)
  obtain ⟨hS1, -⟩ := YM.Sheets.strip_cost hβ0 (A.S.side N p).val a1 a2 (ε := -1) (Or.inr rfl)
  rw [← hβ']
  refine ⟨hS0, hS1, fun ε hε => (YM.Sheets.strip_cost hβ0 (A.S.side N p).val a1 a2 hε).2, fun i j hi1 hi => ?_⟩
  -- the error of one sector
  have hZ : 0 < partition (pairGroup (ZMod m₀ × ZMod m₁)) (A.S.side N p) (A.β N p N) := partition_pos _
  obtain ⟨D, hD⟩ : ∃ D : ℝ, D = 14 * ((A.S.period p).val : ℝ) ^ 4 * Real.exp (-((1 - η / 2) * A.levels.clock.bar)) * 1 *
    partition (pairGroup (ZMod m₀ × ZMod m₁)) (A.S.side N p) (A.β N p N) := ⟨_, rfl⟩
  have hS : ∀ (H : Set (Axis → Lab (ZMod m₀ × ZMod m₁))) (φ : Config (pairGroup (ZMod m₀ × ZMod m₁)) (A.S.side m p) → ℝ),
      Measurable φ → (∀ U, |φ U| ≤ 1) →
      |(∫ U in Good (comp (ZMod m₀ × ZMod m₁)) (A.S.side N p) H, bk A N p hm φ U * bare (A.β N p N) U
        ∂prior (pairGroup (ZMod m₀ × ZMod m₁)) (A.S.side N p)) - ∫ V in Good (comp (ZMod m₀ × ZMod m₁)) (A.S.side m p) H,
          φ V * (A.rep N p m).eval V ∂prior (pairGroup (ZMod m₀ × ZMod m₁)) (A.S.side m p)| ≤ D := fun H φ hφ h1 => by
    rw [hD]; exact H5 A F.selected F.penalty_eq F.frame_le F.predictor_le b5 N p m H hm φ 1 hφ h1
  obtain ⟨v1, v2⟩ := H6 _ b6
  have d1 := num_D hZ.le hc4 (v1 _ (Nat.cast_nonneg _) F.period_le) hD
  -- the weight of the sector of long boxes
  obtain ⟨Wt, hWt⟩ : ∃ Wt : ℝ, Wt = ∫ U in Good (comp (ZMod m₀ × ZMod m₁)) (A.S.side N p) {holD h₀ h₁}, bare (A.β N p N) U
    ∂prior (pairGroup (ZMod m₀ × ZMod m₁)) (A.S.side N p) := ⟨_, rfl⟩
  have w1 : Real.exp (-Real.log A.levels.clock.bar ^ (6 * q + 2)) *
      partition (pairGroup (ZMod m₀ × ZMod m₁)) (A.S.side N p) (A.β N p N) ≤ Wt := by
    have h5 := H3 A p F b3 N
    rw [YM.Pairs.prob_finest F.selected, ← hWt, le_div_iff₀ hZ] at h5
    exact h5
  have w2 : ∀ B : ZMod m₀ × ZMod m₁ → ZMod 2, (∫ U in Good (comp (ZMod m₀ × ZMod m₁)) (A.S.side N p) {pat B}, bare (A.β N p N) U
      ∂prior (pairGroup (ZMod m₀ × ZMod m₁)) (A.S.side N p)) ≤ Cκ * Wt := fun B => by
    have h5 := H2 A p F b2 N B (by omega)
    rw [YM.Pairs.prob_finest F.selected, YM.Pairs.prob_finest F.selected, ← hWt, ← mul_div_assoc, div_le_div_iff_of_pos_right hZ] at h5
    exact h5
  have w3 : ∀ B : ZMod m₀ × ZMod m₁ → ZMod 2, (∫ V in Good (comp (ZMod m₀ × ZMod m₁)) (A.S.side m p) {pat B}, (A.rep N p m).eval V
      ∂prior (pairGroup (ZMod m₀ × ZMod m₁)) (A.S.side m p)) ≤ Cκ * Wt + D := fun B => by
    have h5 := abs_le.1 (hS {pat B} (fun _ => 1) measurable_const (fun _ => by simp))
    simp only [bk_one, one_mul] at h5
    linarith [h5.1, w2 B]
  have w4 : Wt = KK (ZMod m₀ × ZMod m₁) (A.S.side N p) *
      Z (bx (6 * (A.S.side N p).val) (6 * (A.S.side N p).val) (A.S.side N p).val) false β' ^ (q₀ * q₁) := by
    rw [hWt, YM.Pairs.rect_D h₀ h₁, hβ']
  have w0 : 0 ≤ Wt := by rw [w4]; exact mul_nonneg KK_pos.le (pow_nonneg (Z_pos _ _).le _)
  -- the detector
  obtain ⟨K, hK⟩ : ∃ K : ℕ, K + 1 = m₀ * m₁ := ⟨m₀ * m₁ - 1, by omega⟩
  have ι : ZMod m₀ × ZMod m₁ ≃ Fin (K+1) := Fintype.equivFinOfCardEq (by rw [YM.Pairs.card_C, hK])
  obtain ⟨O, e₁, e₂, hOm, o0, o1, he, ⟨m1, bb1, i1⟩, ⟨m2, bb2, i2⟩, k1, k2⟩ := bridge ι F.selected hm hh h3 hw W.int_Φ W.int_T
    W.Φ_nonneg W.Φ_le W.T_nonneg W.T_le hS W.large c0 c1
  rw [ec, ← hβ'] at k1 k2 he
  obtain ⟨n1, n2⟩ := num_window hZ w1 w0 hX0.le (inv_le_one_of_one_le₀ hX1) (pow_nonneg c0 4) (pow_le_one₀ c0 c1) hC1 d1
    (hε.trans v2) rfl (W.total _ w3) k1 k2
  rw [w4] at n1 n2
  have hA := YMR110x.Abox_eq (A.S.side N p).val 1 β' (6 * (A.S.side N p).val) (6 * (A.S.side N p).val)
  have hZb := Z_pos (L := bx (6 * (A.S.side N p).val) (6 * (A.S.side N p).val) (A.S.side N p).val) true β'
  have hZa : Z (bx (6 * (A.S.side N p).val) (6 * (A.S.side N p).val) (A.S.side N p).val) false β' ≤
      2 * Abox (A.S.side N p).val 1 β' (6 * (A.S.side N p).val) (6 * (A.S.side N p).val) := by
    rw [hA]; linarith
  have x0 : 0 ≤ c₀ ^ 4 * (X⁻¹ * (Cκ + 3)) := mul_nonneg (pow_nonneg c0 4) (mul_nonneg hX0.le (by linarith))
  have I1 := num_cancel KK_pos x0 (Z_pos _ _).le hZa n1
  have I2 := num_cancel KK_pos x0 (Z_pos _ _).le hZa n2
  -- the relative errors
  have hKr : K + 1 = 36 * (q₀ * q₁) := by rw [hK, h₀, h₁]; ring
  have hy : 6 * (A.S.side N p).val ≤ 2^i * (3 * (A.S.side N p).val) := by
    obtain ⟨i', rfl⟩ := Nat.exists_eq_add_of_le' hi1
    calc 6 * (A.S.side N p).val = 2 * (3 * (A.S.side N p).val) := by ring
      _ ≤ 2^(i'+1) * (3 * (A.S.side N p).val) := Nat.mul_le_mul_right _ (by
          rw [pow_succ]; have := Nat.one_le_two_pow (n := i'); omega)
  have ef : c₀ ^ 4 * (X⁻¹ * (Cκ + 3)) * 2 ^ (q₀ * q₁) * Real.exp (((q₀ * q₁ : ℕ) : ℝ) / 100) = c₀ ^ 4 * (X⁻¹ * Y) := by
    rw [hY]; ring
  have x1 : 0 ≤ c₀ ^ 4 * (X⁻¹ * (Cκ + 3)) * 2 ^ (q₀ * q₁) := mul_nonneg x0 (by positivity)
  have r1 := relErr_bound hS0 (by omega) hk hKr hy (I4_nn hβ0 hh (by omega) m1 bb1 i1) x1 I1
  have r2 := relErr_bound hS0 (by omega) hk hKr hy (I4_nn hβ0 hh (by omega) m2 bb2 i2) x1 I2
  rw [ef, num_fourth c0 (by linarith) hX] at r1 r2
  have hKc : (K:ℝ) + 1 = m₀ * m₁ := by exact_mod_cast hK
  have t := tension_of_small hβ0 hh hS0 hS1 hk i j (a := 1) (b := 1) le_rfl (by omega) (by omega) hOm o0 o1 c0 c1 he m1 bb1 i1 m2 bb2 i2
    (by linarith) (by rw [hKc]; exact hi)
  rw [hKc] at t
  exact t
end Rect
end YM.Bridge
#print axioms YM.Bridge.tension_of_window
