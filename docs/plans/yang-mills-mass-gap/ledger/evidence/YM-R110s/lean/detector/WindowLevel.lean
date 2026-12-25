import Frames
import ShapeLevel
/-!
# YM-R110sd: the window of one level

**`window_level`**: let the constants `σ`, `A` of the source, the clip `Cl`, the width `w₀`, the number `B` and `δ > 0` be given.  For all large `b`,
every lattice with `2 Pv √b ≤ n ^ 2 mm b ≤ B √b` and every density `Q` in the form of the source with the coupling `b` there are two functions `Φ`
and `T` of the window of width `w₀` with values in `[0, 1]`, `T = 1` on every field without a plaquette above `√(mm b) / √b`, and

  `|four Q Φ T c₀| ≤ c₀ ^ 4 * (δ M + 32 loud Q)`,  `c₀ = exp (- 20 Pv ^ 2 b / κ)`,

for every upper bound `M` of the integrals of `Q` over the sectors.  This is Lemma 3 of the note YM-R110xv for the density of one level, up to the
weight `loud Q` of the fields with a large plaquette.
-/
set_option autoImplicit false
set_option maxHeartbeats 400000
set_option linter.unusedSectionVars false
noncomputable section
namespace YMR110sd
open YM YM.RG YM.Lattice YM.Wilson YM.Pairs YM.Sectors MeasureTheory Set Function Filter
open YM.Bridge (win rf cx)
open YM.Cells (Interior)
open YM.Sectors.TailNumbers
open YMR110s (loud)
open scoped BigOperators Classical

/-- The errors of the truncation and of the remainder are small. -/
theorem err_small {σ A B ζ : ℝ} (hσ : 0 < σ) (hA : 0 ≤ A) (ζ0 : 0 < ζ) : ∀ᶠ b : ℝ in atTop, ∀ (X β Λ δ : ℝ) (r : ℕ), 0 ≤ X →
    X ^ 2 * mm b ≤ B * Real.sqrt b → 0 ≤ β → β ≤ 2 * b → 0 ≤ Λ → Λ ≤ 2 * mm b → Real.log b ^ 2 ≤ r → δ ≤ b ^ (-(11/10) : ℝ) →
      X ^ 4 * (cutErr σ A Λ β r + δ) ≤ ζ := by
  obtain ⟨K, hK⟩ : ∃ K : ℝ, K = 2 * (24 * A ^ 2 + 24 * A) + 8 := ⟨_, rfl⟩
  have K0 : 0 ≤ K := by rw [hK]; positivity
  have hl := Real.tendsto_log_atTop
  filter_upwards [hl.eventually_ge_atTop (3 / σ), hl.eventually_ge_atTop 1, eventually_ge_atTop (2 * (B ^ 2 * K) / ζ), eventually_ge_atTop (3:ℝ),
    power_small 1 0 one_pos one_pos, power_small 0 0 (show (0:ℝ) < 1/10 by norm_num) (show 0 < ζ / (2 * (B ^ 2 + 1)) by positivity)]
    with b h1 h2 h3 h4 h5 h6 X β Λ δ r hX n2 hβ0 hβ hΛ0 hΛ hr hδ
  have b0 : 0 < b := by linarith
  have m1 := mm_one b
  have mb : mm b ≤ b := by
    have h7 : mm b ≤ mm (2 * b) := mm_mono (by linarith [Real.exp_one_lt_d9]) (by linarith)
    rw [pow_one, pow_zero, mul_one, Real.rpow_neg_one, ← div_eq_mul_inv, div_le_iff₀ b0, one_mul] at h5
    exact h7.trans h5
  have hX4 : X ^ 4 ≤ B ^ 2 * b := by
    have h7 : X ^ 2 ≤ B * Real.sqrt b := (le_mul_of_one_le_right (sq_nonneg X) m1).trans n2
    have h8 := pow_le_pow_left₀ (sq_nonneg X) h7 2
    rw [mul_pow, Real.sq_sqrt b0.le, ← pow_mul] at h8
    exact h8
  have X40 : 0 ≤ X ^ 4 := by positivity
  obtain ⟨x, hx⟩ : ∃ x, x = Real.exp (-(σ * Real.log b ^ 2)) := ⟨_, rfl⟩
  have x0 : 0 ≤ x := hx ▸ (Real.exp_pos _).le
  have hexp : Real.exp (-(σ * r)) ≤ x := by rw [hx]; exact Real.exp_le_exp.2 (neg_le_neg (mul_le_mul_of_nonneg_left hr hσ.le))
  have hcut : cutErr σ A Λ β r ≤ x * (K * b) := by
    unfold cutErr
    have h7 : β * (24 * A ^ 2 + 24 * A) ≤ 2 * b * (24 * A ^ 2 + 24 * A) := mul_le_mul_of_nonneg_right hβ (by positivity)
    have h8 : β * (24 * A ^ 2 + 24 * A) + 4 * Λ ≤ K * b := by rw [hK]; linarith
    exact mul_le_mul hexp h8 (by positivity) x0
  have hxb : x * b ^ 2 ≤ 1 / b := by
    have h7 : b ^ 2 = Real.exp (2 * Real.log b) := by rw [two_mul, Real.exp_add, Real.exp_log b0]; ring
    have h8 : 1 / b = Real.exp (-Real.log b) := by rw [Real.exp_neg, Real.exp_log b0, one_div]
    rw [h7, h8, hx, ← Real.exp_add]
    refine Real.exp_le_exp.2 ?_
    have h9 : 3 ≤ σ * Real.log b := by rw [div_le_iff₀ hσ] at h1; linarith
    nlinarith
  have e1 : X ^ 4 * cutErr σ A Λ β r ≤ ζ / 2 := by
    have h7 : B ^ 2 * K * (1 / b) ≤ ζ / 2 := by
      rw [div_le_iff₀ ζ0] at h3
      rw [mul_one_div, div_le_iff₀ b0]; linarith
    calc X ^ 4 * cutErr σ A Λ β r ≤ X ^ 4 * (x * (K * b)) := mul_le_mul_of_nonneg_left hcut X40
      _ ≤ (B ^ 2 * b) * (x * (K * b)) := mul_le_mul_of_nonneg_right hX4 (by positivity)
      _ = B ^ 2 * K * (x * b ^ 2) := by ring
      _ ≤ B ^ 2 * K * (1 / b) := mul_le_mul_of_nonneg_left hxb (by positivity)
      _ ≤ ζ / 2 := h7
  have e2 : X ^ 4 * δ ≤ ζ / 2 := by
    rw [pow_zero, pow_zero, one_mul, one_mul] at h6
    have h7 : b * b ^ (-(11/10) : ℝ) = b ^ (-(1/10) : ℝ) := by
      nth_rewrite 1 [← Real.rpow_one b]
      rw [← Real.rpow_add b0]; norm_num
    have h8 : 0 ≤ b ^ (-(11/10) : ℝ) := Real.rpow_nonneg b0.le _
    have h9 : 0 ≤ b ^ (-(1/10) : ℝ) := Real.rpow_nonneg b0.le _
    calc X ^ 4 * δ ≤ X ^ 4 * b ^ (-(11/10) : ℝ) := mul_le_mul_of_nonneg_left hδ X40
      _ ≤ (B ^ 2 * b) * b ^ (-(11/10) : ℝ) := mul_le_mul_of_nonneg_right hX4 h8
      _ = B ^ 2 * b ^ (-(1/10) : ℝ) := by rw [mul_assoc, h7]
      _ ≤ (B ^ 2 + 1) * (ζ / (2 * (B ^ 2 + 1))) := mul_le_mul (by linarith) h6 h9 (by positivity)
      _ = ζ / 2 := by field_simp
  rw [mul_add]; linarith

theorem exp_small {ζ δ : ℝ} (h0 : 0 ≤ ζ) (h1 : ζ ≤ 1/4) (h2 : 64 * ζ ≤ δ) :
    16 * ((Real.exp ζ - 1) * Real.exp ζ) ≤ δ ∧ 16 * Real.exp (2 * ζ) ≤ 32 := by
  have key : ∀ x : ℝ, 0 ≤ x → x ≤ 1/2 → Real.exp x ≤ 1 + 2 * x := by
    intro x x0 x1
    have h3 := Real.add_one_le_exp (-x)
    have h4 : Real.exp x * Real.exp (-x) = 1 := by rw [← Real.exp_add, add_neg_cancel, Real.exp_zero]
    have h5 := Real.exp_pos x
    have h6 : Real.exp x * (1 - x) ≤ 1 := by
      calc Real.exp x * (1 - x) ≤ Real.exp x * Real.exp (-x) := mul_le_mul_of_nonneg_left (by linarith) h5.le
        _ = 1 := h4
    nlinarith
  have k1 := key ζ h0 (by linarith)
  have k2 := key (2 * ζ) (by linarith) (by linarith)
  have k3 := Real.one_le_exp h0
  constructor
  · have h3 : (Real.exp ζ - 1) * Real.exp ζ ≤ 2 * ζ * 2 := mul_le_mul (by linarith) (by linarith) (by linarith) (by linarith)
    linarith
  · linarith

variable {C : Type} [AddCommGroup C] [Fintype C] [DecidableEq C]

/-- **The window of one level.** -/
theorem window_level [Nonempty C] {σ A B δ : ℝ} (Cl : Clip) {w₀ : ℕ} (hw : 1 ≤ w₀) (hσ : 0 < σ) (hA : 0 ≤ A) (B0 : 0 ≤ B) (δ0 : 0 < δ) :
    ∀ᶠ b : ℝ in atTop, ∀ (n : Side) (Q : Rep (pairGroup C) n) (Λ δ₁ w₁ : ℝ),
      2 * Pv * Real.sqrt b ≤ (n.val : ℝ) ^ 2 * mm b → (n.val : ℝ) ^ 2 * mm b ≤ B * Real.sqrt b →
      Q.Lawful σ A Λ δ₁ w₁ → Q.clip = Cl → Q.p.threshold = thr b → 0 ≤ Q.beta → Q.beta ≤ 2 * b → 0 ≤ Λ → Λ ≤ 2 * mm b →
      0 ≤ δ₁ → δ₁ ≤ b ^ (-(11/10) : ℝ) → FlagTests Q → (∀ U, 0 ≤ Q.eval U) →
        ∃ Φ T : Config (pairGroup C) n → ℝ, Interior (win n w₀ (false, false)) (cx Φ) ∧ Interior (win n w₀ (false, false)) (cx T) ∧
          (∀ V, 0 ≤ Φ V) ∧ (∀ V, Φ V ≤ 1) ∧ (∀ V, 0 ≤ T V) ∧ (∀ V, T V ≤ 1) ∧
          (∀ V, (∀ f : Face (Per n), (pairGroup C).chord (faceValue V f) ≤ tst b) → T V = 1) ∧
          ∀ M : ℝ, (∀ S : C → ZMod 2, ∫ V in Good (comp C) n {pat S}, Q.eval V ∂prior (pairGroup C) n ≤ M) →
            |YM.Bridge.four Q.eval Φ T (Real.exp (-(20 * Pv ^ 2 * b / Fintype.card C)))| ≤
              Real.exp (-(20 * Pv ^ 2 * b / Fintype.card C)) ^ 4 * (δ * M + 32 * loud Q) := by
  have P1 := Pv_one
  have κ0 : (0:ℝ) < Fintype.card C := by exact_mod_cast Fintype.card_pos (α := C)
  obtain ⟨a₁, ha₁, hball⟩ := bal_lower C
  have Z0 : 0 ≤ Zc σ A Pv := by unfold Zc; positivity
  -- the small numbers
  obtain ⟨η, hη⟩ : ∃ η : ℝ, η = min 1 (2 * Pv ^ 2 / Fintype.card C / (Zc σ A Pv + 1)) := ⟨_, rfl⟩
  have η0 : 0 < η := by rw [hη]; exact lt_min one_pos (by positivity)
  have η1 : η ≤ 1 := by rw [hη]; exact min_le_left _ _
  have η2 : η * Zc σ A Pv ≤ 2 * Pv ^ 2 / Fintype.card C := by
    have h1 : η ≤ 2 * Pv ^ 2 / Fintype.card C / (Zc σ A Pv + 1) := by rw [hη]; exact min_le_right _ _
    rw [le_div_iff₀ (by linarith)] at h1
    nlinarith
  obtain ⟨S, hS⟩ : ∃ S : ℝ, S = Sc (Real.sqrt (Fintype.card C)) B (pairGroup C).lieDim |Real.log a₁| w₀ := ⟨_, rfl⟩
  have S0 : 0 < S := by
    have h1 := CV8_pos
    have h2 := KF_pos
    rw [hS]; unfold Sc; positivity
  obtain ⟨e, he⟩ : ∃ e : ℝ, e = min 1 (η / S) := ⟨_, rfl⟩
  have e0 : 0 < e := by rw [he]; exact lt_min one_pos (by positivity)
  have e1 : e ≤ 1 := by rw [he]; exact min_le_left _ _
  have e2 : S * e ≤ η := by
    have h1 : e ≤ η / S := by rw [he]; exact min_le_right _ _
    rw [le_div_iff₀ S0] at h1; linarith
  obtain ⟨ζ, hζ⟩ : ∃ ζ : ℝ, ζ = min (1/4) (δ / 64) := ⟨_, rfl⟩
  have ζ0 : 0 < ζ := by rw [hζ]; exact lt_min (by norm_num) (by positivity)
  have ζ1 : ζ ≤ 1/4 := by rw [hζ]; exact min_le_left _ _
  have ζ2 : 64 * ζ ≤ δ := by
    have h1 : ζ ≤ δ / 64 := by rw [hζ]; exact min_le_right _ _
    linarith
  obtain ⟨x1, x2⟩ := exp_small ζ0.le ζ1 ζ2
  filter_upwards [sm_ev hσ Cl.radius_pos e0, err_small (B := B) hσ hA ζ0] with b hb herr n Q Λ δ₁ w₁ n1 n2 hQ hcl hthr hβ0 hβ hΛ0 hΛ hδ0 hδ ht hn
  subst hcl
  obtain ⟨r, q, Γ, c₁, c₂, hr, hne, hF⟩ := frame_num hb e0 e1 B0 n1 n2 η0 η1 η2 (hS ▸ e2) (weak_of hQ.paths) hQ.paths.metric hthr hβ0 hβ hΛ0 hΛ
    hw ha₁ hball
  haveI := hne
  have hE := herr n.val Q.beta Λ δ₁ r (Nat.cast_nonneg _) n2 hβ0 hβ hΛ0 hΛ hr hδ
  refine ⟨Phi1 Q.path Q.clip Q.p Q.beta r w₀ q Γ _ (tst b), T1 w₀ (tst b), hF.phi, T1_int w₀ (tst b), fun V => (obs_mem hF.pos V).1,
    fun V => (obs_mem hF.pos V).2, fun V => (ind_mem V).1, fun V => (ind_mem V).2, fun V hV => if_pos fun f _ => hV f, fun M hM => ?_⟩
  refine (four_level hF hQ ht hn hβ0 ζ0.le hE hM).trans ?_
  refine mul_le_mul_of_nonneg_left ?_ (pow_nonneg (Real.exp_pos _).le 4)
  have M0 : 0 ≤ M := (setIntegral_nonneg_of_ae (Filter.Eventually.of_forall hn)).trans (hM 0)
  have L0 : 0 ≤ loud Q := integral_nonneg fun U => by
    show (0:ℝ) ≤ if _ then _ else _
    split_ifs
    · exact le_rfl
    · exact mul_nonneg (Real.exp_pos _).le (YMR110s.majorant_gas_nonneg zero_le_one U)
  have y1 := mul_le_mul_of_nonneg_right x1 M0
  have y2 := mul_le_mul_of_nonneg_right x2 L0
  linarith
end YMR110sd
#print axioms YMR110sd.err_small
#print axioms YMR110sd.window_level
