import CirclesNumbers
import CirclesPage
import PiMain
/-!
# YM-R110ya: the lowest mass from both sides on all long circles, the proof

* `lattices_of_history`: a property `Good l β` that holds on the finest lattice of every selected history with a large bar and a short
  period holds along sequences of lattices with arbitrarily large coupling at the coarsest one (`OnePage.Lattices`);
* `pair_circles`: for the group with the copies `ZMod (12 q) × ZMod (48 q)`, `q ≥ 16`: on every lattice, in both sectors, on every circle of
  length `y ≥ 48 q l`, the lowest mass `m` satisfies `π - log (243 q)/(3 q) ≤ m l ≤ π + (2 log q + 14)/q`;
* **`theorem_circles`**, **`theorem_circles_pi : OnePage.TheoremCirclesPi`**: without a hypothesis.
-/
set_option autoImplicit false
noncomputable section
namespace YM.Pairs
open MeasureTheory Set Lattice Wilson Sectors RG Filter Topology
open OnePage (OneBox MassBetween Lattices TheoremCircles TheoremCirclesPi)
open YMR110x (Abox Reads)

/-- **From the histories to the sequences of lattices.** -/
theorem lattices_of_history {m₀ m₁ : ℕ} [NeZero m₀] [NeZero m₁] (h36 : 36 ≤ m₀ * m₁)
    (hS : HypothesisS (pairGroup (ZMod m₀ × ZMod m₁))) (Good : ℕ → ℝ → Prop)
    (hG : ∀ (Cl : Clip) (σ c θ₀ Cq : ℝ) (k : ℕ), 0 < σ → 0 < c → θ₀ ≤ 1/4 → Cl.direct ≤ 1 →
      ∃ β₁ : ℝ, ∀ (A : History (pairGroup (ZMod m₀ × ZMod m₁))) (i : ℕ), First A Cl σ c θ₀ Cq k i → β₁ ≤ A.levels.clock.bar →
        ∀ N : ℕ, Good (A.S.side N i).val (A.β N i N / ((m₀ * m₁ : ℕ) : ℝ))) : Lattices Good := by
  obtain ⟨Cl, σ, c, θ₀, Cq, k, hσ, hc, hθ, hd, H⟩ := first_stage hS
  obtain ⟨β₁, hβ₁⟩ := hG Cl σ c θ₀ Cq k hσ hc hθ hd
  have hK36 : (36 : ℝ) ≤ ((m₀ * m₁ : ℕ) : ℝ) := by exact_mod_cast h36
  have hK : (0 : ℝ) < ((m₀ * m₁ : ℕ) : ℝ) := by linarith
  refine ⟨2^k * |Cq|, k, fun β₀ => ?_⟩
  obtain ⟨A, F, hb⟩ := H (max β₁ (((m₀ * m₁ : ℕ) : ℝ) * max β₀ ((m₀ * m₁ : ℕ) : ℝ)))
  have cl := History.clauses_of_selected F.selected 0
  have b1 : β₁ ≤ A.levels.clock.bar := (le_max_left _ _).trans hb
  have b2 : ((m₀ * m₁ : ℕ) : ℝ) * max β₀ ((m₀ * m₁ : ℕ) : ℝ) ≤ A.levels.clock.bar := (le_max_right _ _).trans hb
  -- the coupling of the coarsest lattice
  have c0 : A.β 0 0 0 = A.levels.clock.bar := cl.coarsest 0
  obtain ⟨b, hbd⟩ : ∃ b : ℝ, b = A.β 0 0 0 / ((m₀ * m₁ : ℕ) : ℝ) := ⟨_, rfl⟩
  have b3 : max β₀ ((m₀ * m₁ : ℕ) : ℝ) ≤ b := by
    rw [hbd, c0, le_div_iff₀ hK, mul_comm]; exact b2
  have bK : ((m₀ * m₁ : ℕ) : ℝ) ≤ b := (le_max_right _ _).trans b3
  have b0 : 0 < b := hK.trans_le bK
  have lK : 0 ≤ Real.log ((m₀ * m₁ : ℕ) : ℝ) := Real.log_nonneg (by linarith)
  have l1 : Real.log ((m₀ * m₁ : ℕ) : ℝ) ≤ Real.log b := Real.log_le_log hK bK
  have l2 : Real.log A.levels.clock.bar = Real.log b + Real.log ((m₀ * m₁ : ℕ) : ℝ) := by
    rw [← Real.log_mul b0.ne' hK.ne', hbd, c0, div_mul_cancel₀ _ hK.ne']
  refine ⟨(A.S.period 0).val, fun N => (A.S.denominator N).val, fun N => A.β N 0 N / ((m₀ * m₁ : ℕ) : ℝ),
    ?_, ?_, ?_, cl.den_zero, ?_, ?_, ?_, ?_⟩
  · change β₀ ≤ A.β 0 0 0 / ((m₀ * m₁ : ℕ) : ℝ)
    rw [← hbd]; exact (le_max_left _ _).trans b3
  · have h := cl.period_large
    change 100 * (Real.log (A.β 0 0 0 / ((m₀ * m₁ : ℕ) : ℝ)) ^ 2 + 1) ≤ ((A.S.period 0).val : ℝ)
    rw [← hbd]
    have h1 : Real.log b ^ 2 ≤ Real.log A.levels.clock.bar ^ 2 := pow_le_pow_left₀ (lK.trans l1) (by rw [l2]; linarith) 2
    exact le_trans (by linarith) h
  · have h := F.period_le
    change ((A.S.period 0).val : ℝ) ≤ 2^k * |Cq| * Real.log (A.β 0 0 0 / ((m₀ * m₁ : ℕ) : ℝ)) ^ k
    rw [← hbd]
    have h0 : 0 ≤ Real.log A.levels.clock.bar := by rw [l2]; linarith
    have h1 : Real.log A.levels.clock.bar ^ k ≤ (2 * Real.log b) ^ k := pow_le_pow_left₀ h0 (by rw [l2]; linarith) k
    calc ((A.S.period 0).val : ℝ) ≤ Cq * Real.log A.levels.clock.bar ^ k := h
      _ ≤ |Cq| * Real.log A.levels.clock.bar ^ k := mul_le_mul_of_nonneg_right (le_abs_self _) (pow_nonneg h0 _)
      _ ≤ |Cq| * (2 * Real.log b) ^ k := mul_le_mul_of_nonneg_left h1 (abs_nonneg _)
      _ = 2^k * |Cq| * Real.log b ^ k := by rw [mul_pow]; ring
  · intro N
    have h := den_ge A.S N
    exact_mod_cast h
  · intro N
    have a1 := coupling_lower F.selected (N := N) (p := 0) (m := N) le_rfl
    have a2 := slope_13 (C := ZMod m₀ × ZMod m₁) (by rw [card_C]; exact h36)
    rw [card_C] at a2
    have a3 : 0 ≤ Real.log ((A.S.denominator N).val : ℝ) :=
      Real.log_nonneg (Nat.one_le_cast.2 (A.S.denominator N).pos)
    have a4 := mul_le_mul_of_nonneg_right a2 a3
    change A.β 0 0 0 / ((m₀ * m₁ : ℕ) : ℝ) + 13 / 36 * Real.log ((A.S.denominator N).val : ℝ) ≤
      A.β N 0 N / ((m₀ * m₁ : ℕ) : ℝ)
    rw [c0, le_div_iff₀ hK, add_mul, div_mul_cancel₀ _ hK.ne']
    linarith
  · have h := cl.asymptotic.div_const ((m₀ * m₁ : ℕ) : ℝ)
    have hs : (pairGroup (ZMod m₀ × ZMod m₁)).slopeConstant / ((m₀ * m₁ : ℕ) : ℝ) = 11 / (3 * Real.pi ^ 2) := by
      rw [pairGroup_slope, card_C, mul_div_cancel_left₀ _ hK.ne']
    rw [hs] at h
    refine h.congr fun N => ?_
    change A.β N 0 N / Real.log ((A.S.denominator N).val : ℝ) / ((m₀ * m₁ : ℕ) : ℝ) =
      A.β N 0 N / ((m₀ * m₁ : ℕ) : ℝ) / Real.log ((A.S.denominator N).val : ℝ)
    exact div_right_comm _ _ _
  · intro N
    have hside : (A.S.period 0).val * (A.S.denominator N).val = (A.S.side N 0).val := (cl.side_eq N).symm
    change Good ((A.S.period 0).val * (A.S.denominator N).val) (A.β N 0 N / ((m₀ * m₁ : ℕ) : ℝ))
    rw [hside]
    exact hβ₁ A 0 F b1 N

theorem Lattices.mono {G G' : ℕ → ℝ → Prop} (h : Lattices G) (hG : ∀ l β, G l β → G' l β) : Lattices G' := by
  obtain ⟨C, k, H⟩ := h
  refine ⟨C, k, fun β₀ => ?_⟩
  obtain ⟨P, d, β, h1, h2, h3, h4, h5, h6, h7, h8⟩ := H β₀
  exact ⟨P, d, β, h1, h2, h3, h4, h5, h6, h7, fun N => hG _ _ (h8 N)⟩

/-- `101 (8 q) e^(-3πq) ≤ 1/9` for `q ≥ 16`. -/
theorem cond_eight {q : ℕ} (hq : 16 ≤ q) : 101 * ((8*q : ℕ) : ℝ) * Real.exp (-(3 * Real.pi * q)) ≤ 1/9 := by
  have q16 : (16:ℝ) ≤ q := by exact_mod_cast hq
  have h1 : 7272 * (q:ℝ) ≤ Real.exp (3 * Real.pi * q) := by
    have a1 : (7272:ℝ) ≤ Real.exp ((9:ℕ) : ℝ) := YMR110x.exp_pow_ge (by norm_num)
    have a2 : (q:ℝ) ≤ Real.exp q := by linarith [Real.add_one_le_exp (q:ℝ)]
    have a3 : Real.exp ((9:ℕ) : ℝ) * Real.exp q ≤ Real.exp (3 * Real.pi * q) := by
      rw [← Real.exp_add]
      refine Real.exp_le_exp.2 ?_
      have b1 := mul_le_mul_of_nonneg_right Real.pi_gt_three.le (by linarith : (0:ℝ) ≤ q)
      push_cast; linarith
    exact (mul_le_mul a1 a2 (by linarith) (Real.exp_pos _).le).trans a3
  have h2 : Real.exp (3 * Real.pi * q) * Real.exp (-(3 * Real.pi * q)) = 1 := by
    rw [← Real.exp_add, add_neg_cancel, Real.exp_zero]
  have h3 := mul_le_mul_of_nonneg_right h1 (Real.exp_pos (-(3 * Real.pi * q))).le
  rw [h2] at h3
  push_cast
  linarith

/-- **All long circles, on every lattice of a history.**  The copies are `ZMod (12 q) × ZMod (48 q)`. -/
theorem pair_circles {m₀ m₁ q : ℕ} [NeZero m₀] [NeZero m₁] (hq : 16 ≤ q) (h₀ : m₀ = 12 * q) (h₁ : m₁ = 48 * q) (Cl : Clip)
    {σ c θ₀ : ℝ} (Cq : ℝ) (k : ℕ) (hσ : 0 < σ) (hc : 0 < c) (hθ : θ₀ ≤ 1/4) (hd : Cl.direct ≤ 1) :
    ∃ β₁ : ℝ, ∀ (A : History (pairGroup (ZMod m₀ × ZMod m₁))) (i : ℕ), First A Cl σ c θ₀ Cq k i → β₁ ≤ A.levels.clock.bar →
      ∀ N : ℕ, OneBox (A.S.side N i).val (A.β N i N / ((m₀ * m₁ : ℕ) : ℝ)) ∧ ∀ y : ℕ, 48 * q * (A.S.side N i).val ≤ y →
        MassBetween (A.S.side N i).val (A.β N i N / ((m₀ * m₁ : ℕ) : ℝ)) y (Real.pi - Real.log (243 * q) / (3 * q))
          (Real.pi + (2 * Real.log q + 14) / q) := by
  haveI : NeZero (2*q) := ⟨by omega⟩
  haveI : NeZero (8*q) := ⟨by omega⟩
  have hq0 : 0 < q := by omega
  obtain ⟨β₁, H1⟩ := pair_box (m₀ := m₀) (m₁ := m₁) (q₀ := 2*q) (q₁ := 8*q) (by rw [h₀]; ring) (by rw [h₁]; ring) Cl Cq k hσ hc hθ hd
  obtain ⟨β₂, H2⟩ := pair_cost (m₀ := m₀) (m₁ := m₁) (r := 2) (s := 8) (p := q) (q := q) hq0 hq0 (by rw [h₀]; ring) (by rw [h₁]; ring)
    Cl Cq k hσ hc hθ hd
  obtain ⟨β₃, H3⟩ := pair_mass (m₀ := m₀) (m₁ := m₁) (p := 8*q) (q := q) (by omega) hq0 h₀ (by rw [h₁]; ring) (cond_eight hq)
    Cl Cq k hσ hc hθ hd
  refine ⟨max β₁ (max β₂ β₃), fun A i F hb N => ?_⟩
  have hbox := H1 A i F ((le_max_left _ _).trans hb) N
  refine ⟨hbox, fun y hy ε hε => ?_⟩
  have hl : (A.S.side N i).val ≠ 0 := (A.S.side N i).ne_zero
  have hβ : 0 ≤ A.β N i N / ((m₀ * m₁ : ℕ) : ℝ) := div_nonneg (coupling_nonneg F.selected N i) (Nat.cast_nonneg _)
  obtain ⟨hS, -⟩ := OnePage.strip_of_box hl hβ hbox hε
  have h2 := H2 A i F (((le_max_left _ _).trans (le_max_right _ _)).trans hb) N _ rfl ε hε
  have h3 := H3 A i F (((le_max_right _ _).trans (le_max_right _ _)).trans hb) N _ rfl ε hε
  have ec : (m₀:ℝ) * (m₁:ℝ) = ((m₀ * m₁ : ℕ) : ℝ) := (Nat.cast_mul _ _).symm
  rw [ec] at h2 h3
  have hy2 : 2 ≤ y := by
    have a1 : 1 ≤ q * (A.S.side N i).val := Nat.mul_pos hq0 (Nat.pos_of_ne_zero hl)
    rw [Nat.mul_assoc] at hy
    omega
  obtain ⟨ι, lam, top, hr⟩ := hS.spec y hy2
  refine ⟨⟨ι, lam, top, (OnePage.reads_iff _ _ _ _).2 hr⟩, fun ι' lam' top' hr' => ?_⟩
  exact YMR110x.circles_near_pi hS hq (Nat.pos_of_ne_zero hl) h2.2 (fun ι lam top hr => (h3 ι lam top hr).2) hy
    ((OnePage.reads_iff _ _ _ _).1 hr')

/-- **The lowest mass from both sides on every circle of length at least `48 q l`**, on every lattice of the sequences, for `q ≥ 16`. -/
theorem theorem_circles (q : ℕ) (hq : 16 ≤ q) :
    TheoremCircles (48 * q) (Real.pi - Real.log (243 * q) / (3 * q)) (Real.pi + (2 * Real.log q + 14) / q) := by
  haveI : NeZero (12*q) := ⟨by omega⟩
  haveI : NeZero (48*q) := ⟨by omega⟩
  have h36 : 36 ≤ 12*q * (48*q) := by
    calc 36 ≤ 12 * 48 := by norm_num
      _ ≤ 12*q * (48*q) := Nat.mul_le_mul (by omega) (by omega)
  unfold TheoremCircles
  exact lattices_of_history (m₀ := 12*q) (m₁ := 48*q) h36 (pair_history _) _ fun Cl σ c θ₀ Cq k hσ hc hθ hd =>
    pair_circles hq rfl rfl Cl Cq k hσ hc hθ hd

/-- **The lowest mass is as close to `π / l` as one likes, on all long circles at once.** -/
theorem theorem_circles_pi : TheoremCirclesPi := by
  intro η hη
  obtain ⟨m₀, hm₀⟩ := exists_nat_ge (18 / η)
  obtain ⟨m, hm⟩ : ∃ m : ℕ, m = max m₀ 4 := ⟨_, rfl⟩
  have m4 : 4 ≤ m := by rw [hm]; exact le_max_right _ _
  have m4r : (4:ℝ) ≤ m := by exact_mod_cast m4
  have m1 : 18 / η ≤ m := hm₀.trans (by rw [hm]; exact_mod_cast le_max_left _ _)
  have m2 : 18 ≤ η * m := by rw [div_le_iff₀ hη] at m1; linarith
  have q16 : 16 ≤ m^2 := by
    calc 16 = 4^2 := by norm_num
      _ ≤ m^2 := Nat.pow_le_pow_left m4 2
  have mr : ((m^2 : ℕ) : ℝ) = (m:ℝ)^2 := by push_cast; rfl
  have lm : Real.log (m:ℝ) ≤ m - 1 := Real.log_le_sub_one_of_pos (by linarith)
  have lq : Real.log ((m^2 : ℕ) : ℝ) = 2 * Real.log m := by rw [mr, Real.log_pow]; norm_num
  have l243 : Real.log (243 * ((m^2 : ℕ) : ℝ)) = Real.log 243 + 2 * Real.log m := by
    rw [Real.log_mul (by norm_num) (by rw [mr]; positivity), lq]
  have hmm : 0 < (m:ℝ)^2 := by positivity
  have big : 18 * (m:ℝ) ≤ η * (m:ℝ)^2 := by
    calc 18 * (m:ℝ) ≤ η * m * m := mul_le_mul_of_nonneg_right m2 (by linarith)
      _ = η * (m:ℝ)^2 := by ring
  have h1 : (2 * Real.log ((m^2 : ℕ) : ℝ) + 14) / ((m^2 : ℕ) : ℝ) ≤ η := by
    rw [lq, mr, div_le_iff₀ hmm]; linarith
  have h2 : Real.log (243 * ((m^2 : ℕ) : ℝ)) / (3 * ((m^2 : ℕ) : ℝ)) ≤ η := by
    rw [l243, mr, div_le_iff₀ (by positivity)]
    linarith [YMR110x.log_243]
  refine ⟨48 * m^2, Lattices.mono (theorem_circles (m^2) q16) fun l β h => ⟨h.1, fun y hy => ?_⟩⟩
  exact MassBetween.mono (h.2 y hy) (by linarith) (by linarith)
end YM.Pairs
#print axioms YM.Pairs.lattices_of_history
#print axioms YM.Pairs.theorem_circles
#print axioms YM.Pairs.theorem_circles_pi
