import PairCost
import PairHypothesis
import PiPage
/-!
# YM-R110xu: the lowest mass from both sides, the proof

* `mass_of_history`: hypothesis (S) for the group with the copies `ZMod (12 q) × ZMod (6 p)` implies `TheoremMass (72 p q) p a b` with
  `a = π - (4 + log p)/(6q)` and `b = π + (4 + log p)/(3q)`;
* **`theorem_mass`**: the same without a hypothesis (`pair_history`, YM-R110xz);
* `theorem_mass_six`: `p = 1`, the circle `6 l`: `|m l - π| ≤ 4/(3q)` for every `q ≥ 1`, with `72 q` copies;
* **`theorem_pi : OnePage.TheoremPi`**.
-/
set_option autoImplicit false
noncomputable section
namespace YM.Pairs
open MeasureTheory Set Lattice Wilson Sectors RG Filter Topology
open OnePage (OneBox MassBetween TheoremMass TheoremPi)

theorem MassBetween.mono {l : ℕ} {β : ℝ} {y : ℕ} {a b a' b' : ℝ} (h : MassBetween l β y a b) (ha : a' ≤ a) (hb : b ≤ b') :
    MassBetween l β y a' b' := by
  intro ε hε
  obtain ⟨h1, h2⟩ := h ε hε
  refine ⟨h1, fun ι lam top hr => ?_⟩
  obtain ⟨u, j, hj, v⟩ := h2 ι lam top hr
  have hl : (0:ℝ) ≤ l := Nat.cast_nonneg l
  have ht : 0 ≤ lam top := hr.1.1.le
  have e1 : Real.exp (-a / l) ≤ Real.exp (-a' / l) := Real.exp_le_exp.2 (div_le_div_of_nonneg_right (by linarith) hl)
  have e2 : Real.exp (-b' / l) ≤ Real.exp (-b / l) := Real.exp_le_exp.2 (div_le_div_of_nonneg_right (by linarith) hl)
  exact ⟨fun i hi => (u i hi).trans (mul_le_mul_of_nonneg_right e1 ht), j, hj, (mul_le_mul_of_nonneg_right e2 ht).trans v⟩

theorem TheoremMass.mono {K p : ℕ} {a b a' b' : ℝ} (h : TheoremMass K p a b) (ha : a' ≤ a) (hb : b ≤ b') : TheoremMass K p a' b' := by
  obtain ⟨C, k, H⟩ := h
  refine ⟨C, k, fun β₀ => ?_⟩
  obtain ⟨b₀, P, d, β, h1, h2, h3, h4, h5, h6, h7, h8, h9⟩ := H β₀
  exact ⟨b₀, P, d, β, h1, h2, h3, h4, h5, h6, h7, h8, fun N => ⟨(h9 N).1, MassBetween.mono (h9 N).2 ha hb⟩⟩

/-- **The theorem from the existence of the histories.** -/
theorem mass_of_history {m₀ m₁ p q : ℕ} [NeZero m₀] [NeZero m₁] (hp : 0 < p) (hq : 0 < q) (h₀ : m₀ = 12 * q) (h₁ : m₁ = 6 * p)
    (hpq : 101 * p * Real.exp (-(3 * Real.pi * q)) ≤ 1/9) (hS : HypothesisS (pairGroup (ZMod m₀ × ZMod m₁))) :
    TheoremMass (m₀ * m₁) p (Real.pi - (4 + Real.log p) / (6 * q)) (Real.pi + (4 + Real.log p) / (3 * q)) := by
  haveI : NeZero (2*q) := ⟨by omega⟩
  haveI : NeZero p := ⟨hp.ne'⟩
  have h₀' : m₀ = 6 * (2*q) := by rw [h₀]; ring
  obtain ⟨Cl, σ, c, θ₀, Cq, k, hσ, hc, hθ, hd, H⟩ := first_stage hS
  obtain ⟨β₁, hβ₁⟩ := pair_box h₀' h₁ Cl Cq k hσ hc hθ hd
  obtain ⟨β₂, hβ₂⟩ := pair_mass hp hq h₀ h₁ hpq Cl Cq k hσ hc hθ hd
  have hK36 := card_rect h₀' h₁
  have hK' : (36 : ℝ) ≤ ((m₀ * m₁ : ℕ) : ℝ) := by exact_mod_cast hK36
  have hK : (0 : ℝ) < ((m₀ * m₁ : ℕ) : ℝ) := by linarith
  refine ⟨Cq, k, fun β₀ => ?_⟩
  obtain ⟨A, F, hb⟩ := H (max β₀ (max β₁ β₂))
  have cl := History.clauses_of_selected F.selected 0
  refine ⟨A.levels.clock.bar, (A.S.period 0).val, fun N => (A.S.denominator N).val, fun N => A.β N 0 N / ((m₀ * m₁ : ℕ) : ℝ),
    (le_max_left _ _).trans hb, cl.period_large, F.period_le, cl.den_zero, ?_, ?_, ?_, ?_, ?_⟩
  · intro N
    have h := den_ge A.S N
    exact_mod_cast h
  · change A.β 0 0 0 / ((m₀ * m₁ : ℕ) : ℝ) = A.levels.clock.bar / ((m₀ * m₁ : ℕ) : ℝ)
    rw [cl.coarsest 0]
  · intro N
    have a1 := coupling_lower F.selected (N := N) (p := 0) (m := N) le_rfl
    have a2 := slope_13 (C := ZMod m₀ × ZMod m₁) (by rw [card_C]; exact hK36)
    rw [card_C] at a2
    have a3 : 0 ≤ Real.log ((A.S.denominator N).val : ℝ) :=
      Real.log_nonneg (Nat.one_le_cast.2 (A.S.denominator N).pos)
    have a4 := mul_le_mul_of_nonneg_right a2 a3
    change A.levels.clock.bar / ((m₀ * m₁ : ℕ) : ℝ) + 13 / 36 * Real.log ((A.S.denominator N).val : ℝ) ≤
      A.β N 0 N / ((m₀ * m₁ : ℕ) : ℝ)
    rw [le_div_iff₀ hK, add_mul, div_mul_cancel₀ _ hK.ne']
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
    have hbox := hβ₁ A 0 F (((le_max_left _ _).trans (le_max_right _ _)).trans hb) N
    have hmass := hβ₂ A 0 F (((le_max_right _ _).trans (le_max_right _ _)).trans hb) N (A.S.side N 0).val rfl
    have hl : (A.S.side N 0).val ≠ 0 := (A.S.side N 0).ne_zero
    have hβ : 0 ≤ A.β N 0 N / ((m₀ * m₁ : ℕ) : ℝ) := div_nonneg (coupling_nonneg F.selected N 0) hK.le
    change OneBox ((A.S.period 0).val * (A.S.denominator N).val) (A.β N 0 N / ((m₀ * m₁ : ℕ) : ℝ)) ∧
      MassBetween ((A.S.period 0).val * (A.S.denominator N).val) (A.β N 0 N / ((m₀ * m₁ : ℕ) : ℝ))
        (6 * p * ((A.S.period 0).val * (A.S.denominator N).val)) _ _
    rw [hside]
    refine ⟨hbox, fun ε hε => ?_⟩
    obtain ⟨hS', -⟩ := OnePage.strip_of_box hl hβ hbox hε
    have hy : 2 ≤ 6 * p * (A.S.side N 0).val := by
      have : 0 < p * (A.S.side N 0).val := Nat.mul_pos hp (Nat.pos_of_ne_zero hl)
      rw [Nat.mul_assoc]; omega
    obtain ⟨ι, lam, top, hr⟩ := hS'.spec _ hy
    refine ⟨⟨ι, lam, top, (OnePage.reads_iff _ _ _ _).2 hr⟩, fun ι' lam' top' hr' => ?_⟩
    have hr'' := (OnePage.reads_iff _ _ _ _).1 hr'
    rw [Nat.cast_mul] at hr''
    exact hmass ε hε ι' lam' top' hr''

/-- **The lowest mass from both sides on every lattice of the sequences**, for the circle `6 p l`, with `72 p q` copies. -/
theorem theorem_mass (p q : ℕ) (hp : 0 < p) (hq : 0 < q) (hpq : 101 * p * Real.exp (-(3 * Real.pi * q)) ≤ 1/9) :
    TheoremMass (72 * p * q) p (Real.pi - (4 + Real.log p) / (6 * q)) (Real.pi + (4 + Real.log p) / (3 * q)) := by
  haveI : NeZero (12*q) := ⟨by omega⟩
  haveI : NeZero (6*p) := ⟨by omega⟩
  have h := mass_of_history (m₀ := 12*q) (m₁ := 6*p) hp hq rfl rfl hpq (pair_history _)
  rwa [show 12*q*(6*p) = 72*p*q by ring] at h

theorem exp_small {q : ℕ} : Real.exp (-(3 * Real.pi * q)) * (1 + 9 * q) ≤ 1 := by
  have h1 := Real.add_one_le_exp (3 * Real.pi * q)
  have h2 : (9:ℝ) * q ≤ 3 * Real.pi * q := mul_le_mul_of_nonneg_right (by linarith [Real.pi_gt_three]) (Nat.cast_nonneg q)
  calc Real.exp (-(3 * Real.pi * q)) * (1 + 9 * q) ≤ Real.exp (-(3 * Real.pi * q)) * Real.exp (3 * Real.pi * q) :=
        mul_le_mul_of_nonneg_left (by linarith) (Real.exp_pos _).le
    _ = 1 := by rw [← Real.exp_add, neg_add_cancel, Real.exp_zero]

/-- The condition of `theorem_mass` holds for `q ≥ 101 p`. -/
theorem cond_large {p q : ℕ} (h : 101 * p ≤ q) : 101 * p * Real.exp (-(3 * Real.pi * q)) ≤ 1/9 := by
  have h1 := exp_small (q := q)
  have h2 : (101:ℝ) * p ≤ q := by exact_mod_cast h
  have h3 := mul_le_mul_of_nonneg_right h2 (Real.exp_pos (-(3 * Real.pi * q))).le
  have h4 := Real.exp_pos (-(3 * Real.pi * q))
  linarith

/-- `101 e^(-3π) ≤ 1/9`. -/
theorem cond_one {q : ℕ} (hq : 0 < q) : 101 * ((1:ℕ):ℝ) * Real.exp (-(3 * Real.pi * q)) ≤ 1/9 := by
  have h1 : Real.exp (-(3 * Real.pi * q)) ≤ Real.exp (-9) := by
    refine Real.exp_le_exp.2 ?_
    have a1 : (1:ℝ) ≤ q := by exact_mod_cast hq
    nlinarith [Real.pi_gt_three]
  have h2 : Real.exp (-9) ≤ 1/1000 := by
    have a1 := Real.exp_one_gt_d9
    have a2 : Real.exp 9 = Real.exp 1 ^ 9 := by rw [← Real.exp_nat_mul]; norm_num
    have a3 : (1000:ℝ) ≤ Real.exp 9 := by
      rw [a2]
      calc (1000:ℝ) ≤ 2.7182818283 ^ 9 := by norm_num
        _ ≤ Real.exp 1 ^ 9 := pow_le_pow_left₀ (by norm_num) a1.le 9
    rw [Real.exp_neg, one_div]
    exact inv_anti₀ (by norm_num) a3
  push_cast
  linarith

/-- **The circle `6 l`**: `|m l - π| ≤ 4/(3q)` in both sectors, on every lattice of the sequences, for every `q ≥ 1`, with
`72 q` copies. -/
theorem theorem_mass_six (q : ℕ) (hq : 0 < q) : TheoremMass (72 * q) 1 (Real.pi - 4 / (3 * q)) (Real.pi + 4 / (3 * q)) := by
  have h := theorem_mass 1 q one_pos hq (cond_one hq)
  rw [Nat.cast_one, Real.log_one, add_zero, Nat.mul_one] at h
  have q0 : (0:ℝ) < q := Nat.cast_pos.2 hq
  refine TheoremMass.mono h ?_ le_rfl
  have h1 : (4:ℝ) / (6 * q) ≤ 4 / (3 * q) := div_le_div_of_nonneg_left (by norm_num) (by positivity) (by linarith)
  linarith

/-- **The lowest mass is as close to `π / l` as one likes, on every lattice of the sequences.** -/
theorem theorem_pi : TheoremPi := by
  intro p hp η hη
  obtain ⟨n, hn⟩ := exists_nat_ge ((4 + Real.log p) / (3 * η))
  obtain ⟨q, hq⟩ : ∃ q : ℕ, q = max (101 * p) (max n 1) := ⟨_, rfl⟩
  have q1 : 101 * p ≤ q := by rw [hq]; exact le_max_left _ _
  have q2 : n ≤ q := by rw [hq]; exact (le_max_left _ _).trans (le_max_right _ _)
  have q3 : 0 < q := by rw [hq]; exact Nat.lt_of_lt_of_le one_pos ((le_max_right _ _).trans (le_max_right _ _))
  have q0 : (0:ℝ) < q := Nat.cast_pos.2 q3
  have p1 : (1:ℝ) ≤ p := by exact_mod_cast hp
  have hlog := Real.log_nonneg p1
  have h1 : (4 + Real.log p) / (3 * q) ≤ η := by
    have a1 : (4 + Real.log p) / (3 * η) ≤ q := hn.trans (by exact_mod_cast q2)
    rw [div_le_iff₀ (by positivity)] at a1 ⊢
    linarith
  have h2 : (4 + Real.log p) / (6 * q) ≤ (4 + Real.log p) / (3 * q) :=
    div_le_div_of_nonneg_left (by linarith) (by positivity) (by linarith)
  refine ⟨72 * p * q, ?_, TheoremMass.mono (theorem_mass p q hp q3 (cond_large q1)) (by linarith) (by linarith)⟩
  calc 72 = 72 * 1 * 1 := rfl
    _ ≤ 72 * p * q := Nat.mul_le_mul (Nat.mul_le_mul le_rfl hp) q3
end YM.Pairs
#print axioms YM.Pairs.theorem_mass
#print axioms YM.Pairs.theorem_mass_six
#print axioms YM.Pairs.theorem_pi
