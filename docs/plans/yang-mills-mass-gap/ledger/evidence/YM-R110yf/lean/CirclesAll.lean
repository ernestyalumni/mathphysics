import PairCirc
import CirclesMain
import CirclesAllPage
/-!
# YM-R110yf: the lowest mass from both sides on all circles of whole length, the proof

* `pair_circles_all`: for the group with the copies `ZMod (12 q) × ZMod (48 q s)`, `q ≥ 16`, where every `j < 48 q` divides `48 q s`: on every
  lattice of a selected history with a large bar and a short period, in both sectors, on every circle of length `y ≥ 48 q l` and on every circle
  `j l`, `j ≥ 1`, the lowest mass `m` satisfies `π - log (243 q)/(3 q) ≤ m l ≤ π + (2 log q + 14)/q`.  The long circles are those of
  `pair_circles` (YM-R110ya), the short ones are `pair_mass_circ` for each `j < 48 q`.
* `near_pi_ex`: these two numbers are as close to `π` as one likes, for `q` as large as one likes.
* **`theorem_circles_all`**, **`theorem_circles_all_pi : OnePage.TheoremCirclesAllPi`**: without a hypothesis, with `s = (48 q)!`.
-/
set_option autoImplicit false
set_option maxHeartbeats 400000
noncomputable section
namespace YM.Pairs
open MeasureTheory Set Lattice Wilson Sectors RG Filter Topology
open OnePage (OneBox MassBetween Lattices TheoremCirclesAll TheoremCirclesAllPi)
open YMR110x (Abox Reads)

/-- `101 j e^(-3πq) ≤ 1/9` for `j ≤ 48 q` and `q ≥ 16`. -/
theorem cond_short {q j : ℕ} (hq : 16 ≤ q) (hj : j ≤ 48*q) : 101 * (j : ℝ) * Real.exp (-(3 * Real.pi * q)) ≤ 1/9 := by
  have q16 : (16:ℝ) ≤ q := by exact_mod_cast hq
  have jr : (j:ℝ) ≤ 48 * q := by exact_mod_cast hj
  have h1 : 43632 * (q:ℝ) ≤ Real.exp (3 * Real.pi * q) := by
    have a1 : (43632:ℝ) ≤ Real.exp ((11:ℕ) : ℝ) := YMR110x.exp_pow_ge (by norm_num)
    have a2 : (q:ℝ) ≤ Real.exp q := by linarith [Real.add_one_le_exp (q:ℝ)]
    have a3 : Real.exp ((11:ℕ) : ℝ) * Real.exp q ≤ Real.exp (3 * Real.pi * q) := by
      rw [← Real.exp_add]
      refine Real.exp_le_exp.2 ?_
      have b1 := mul_le_mul_of_nonneg_right Real.pi_gt_three.le (by linarith : (0:ℝ) ≤ q)
      push_cast; linarith
    exact (mul_le_mul a1 a2 (by linarith) (Real.exp_pos _).le).trans a3
  have h2 : Real.exp (3 * Real.pi * q) * Real.exp (-(3 * Real.pi * q)) = 1 := by
    rw [← Real.exp_add, add_neg_cancel, Real.exp_zero]
  have E0 := Real.exp_pos (-(3 * Real.pi * q))
  have h3 := mul_le_mul_of_nonneg_right h1 E0.le
  rw [h2] at h3
  have h4 := mul_le_mul_of_nonneg_right jr E0.le
  linarith

/-- A common bound for finitely many statements that stay true for larger bounds. -/
theorem common_bound {P : ℕ → ℝ → Prop} (mono : ∀ j x y, x ≤ y → P j x → P j y) (n : ℕ) (h : ∀ j, j < n → ∃ x, P j x) :
    ∃ x, ∀ j, j < n → P j x := by
  induction n with
  | zero => exact ⟨0, fun j hj => absurd hj (Nat.not_lt_zero j)⟩
  | succ n ih =>
    obtain ⟨x, hx⟩ := ih fun j hj => h j (by omega)
    obtain ⟨y, hy⟩ := h n (Nat.lt_succ_self n)
    refine ⟨max x y, fun j hj => ?_⟩
    rcases Nat.lt_or_ge j n with h1 | h1
    · exact mono j _ _ (le_max_left _ _) (hx j h1)
    · obtain rfl : j = n := by omega
      exact mono _ _ _ (le_max_right _ _) hy

/-- The numbers of the short circles are inside those of the long ones. -/
theorem short_numbers {q j : ℕ} (hq : 16 ≤ q) (hj : 1 ≤ j) (hj1 : j < 48*q) :
    Real.pi - Real.log (243 * q) / (3 * q) ≤ Real.pi - (4 + Real.log j) / (6 * q) ∧
      Real.pi + (4 + Real.log j) / (3 * q) ≤ Real.pi + (2 * Real.log q + 14) / q := by
  have q16 : (16:ℝ) ≤ q := by exact_mod_cast hq
  have q0 : (0:ℝ) < q := by linarith
  have j1 : (1:ℝ) ≤ j := by exact_mod_cast hj
  have jr : (j:ℝ) ≤ 48 * q := by exact_mod_cast hj1.le
  have lq : 0 ≤ Real.log q := Real.log_nonneg (by linarith)
  have l48 : Real.log 48 ≤ 4 := by
    have h1 : (48:ℝ) ≤ Real.exp ((4:ℕ) : ℝ) := YMR110x.exp_pow_ge (by norm_num)
    have h2 := Real.log_le_log (by norm_num) h1
    rw [Real.log_exp] at h2
    exact_mod_cast h2
  have lj : Real.log j ≤ Real.log 48 + Real.log q := by
    rw [← Real.log_mul (by norm_num) q0.ne']
    exact Real.log_le_log (by linarith) jr
  have l243 : 4 + Real.log j ≤ 2 * Real.log (243 * q) := by
    have h1 : Real.log j ≤ Real.log (243 * q) := Real.log_le_log (by linarith) (by linarith)
    have h2 : 4 ≤ Real.log (243 * q) := by
      rw [Real.le_log_iff_exp_le (by positivity)]
      have h3 : Real.exp 4 ≤ 243 := by
        have e : Real.exp 4 = Real.exp 1 ^ 4 := by rw [← Real.exp_nat_mul]; norm_num
        rw [e]
        calc Real.exp 1 ^ 4 ≤ 2.7182818286 ^ 4 := pow_le_pow_left₀ (Real.exp_pos _).le Real.exp_one_lt_d9.le 4
          _ ≤ 243 := by norm_num
      linarith
    linarith
  constructor
  · have h : (4 + Real.log j) / (6 * q) ≤ Real.log (243 * q) / (3 * q) := by
      rw [div_le_div_iff₀ (by positivity) (by positivity)]
      have h1 := mul_le_mul_of_nonneg_right l243 (by positivity : (0:ℝ) ≤ 3 * q)
      calc (4 + Real.log j) * (3 * q) ≤ 2 * Real.log (243 * q) * (3 * q) := h1
        _ = Real.log (243 * q) * (6 * q) := by ring
    linarith
  · have h : (4 + Real.log j) / (3 * q) ≤ (2 * Real.log q + 14) / q := by
      rw [div_le_div_iff₀ (by positivity) q0]
      have h0 : 4 + Real.log j ≤ (2 * Real.log q + 14) * 3 := by linarith
      calc (4 + Real.log j) * q ≤ (2 * Real.log q + 14) * 3 * q := mul_le_mul_of_nonneg_right h0 q0.le
        _ = (2 * Real.log q + 14) * (3 * q) := by ring
    linarith

/-- **All circles of whole length, on every lattice of a history.**  The copies are `ZMod (12 q) × ZMod (48 q s)`, and every `j < 48 q` divides
`48 q s`. -/
theorem pair_circles_all {m₀ m₁ q s : ℕ} [NeZero m₀] [NeZero m₁] (hq : 16 ≤ q) (h₀ : m₀ = 12 * q) (h₁ : m₁ = 48 * q * s)
    (hdvd : ∀ j, 1 ≤ j → j < 48 * q → j ∣ m₁) (Cl : Clip) {σ c θ₀ : ℝ} (Cq : ℝ) (k : ℕ) (hσ : 0 < σ) (hc : 0 < c) (hθ : θ₀ ≤ 1/4)
    (hd : Cl.direct ≤ 1) :
    ∃ β₁ : ℝ, ∀ (A : History (pairGroup (ZMod m₀ × ZMod m₁))) (i : ℕ), First A Cl σ c θ₀ Cq k i → β₁ ≤ A.levels.clock.bar →
      ∀ N : ℕ, OneBox (A.S.side N i).val (A.β N i N / ((m₀ * m₁ : ℕ) : ℝ)) ∧
        (∀ y : ℕ, 48 * q * (A.S.side N i).val ≤ y → MassBetween (A.S.side N i).val (A.β N i N / ((m₀ * m₁ : ℕ) : ℝ)) y
          (Real.pi - Real.log (243 * q) / (3 * q)) (Real.pi + (2 * Real.log q + 14) / q)) ∧
        ∀ j : ℕ, 1 ≤ j → MassBetween (A.S.side N i).val (A.β N i N / ((m₀ * m₁ : ℕ) : ℝ)) (j * (A.S.side N i).val)
          (Real.pi - Real.log (243 * q) / (3 * q)) (Real.pi + (2 * Real.log q + 14) / q) := by
  have hq0 : 0 < q := by omega
  haveI hs : NeZero s := ⟨by rintro rfl; exact NeZero.ne m₁ (by rw [h₁, Nat.mul_zero])⟩
  haveI : NeZero (2*q) := ⟨by omega⟩
  haveI : NeZero (8*q*s) := ⟨Nat.mul_ne_zero (by omega) (NeZero.ne s)⟩
  haveI : NeZero (8*s) := ⟨Nat.mul_ne_zero (by omega) (NeZero.ne s)⟩
  have h25 : 25 ≤ m₀ * m₁ := by
    have a1 : 1 ≤ s := Nat.pos_of_ne_zero (NeZero.ne s)
    have a2 : 48 * q * 1 ≤ 48 * q * s := Nat.mul_le_mul_left _ a1
    calc 25 ≤ 12 * 48 := by norm_num
      _ ≤ m₀ * m₁ := Nat.mul_le_mul (by omega) (by omega)
  have ec : (m₀:ℝ) * (m₁:ℝ) = ((m₀ * m₁ : ℕ) : ℝ) := (Nat.cast_mul _ _).symm
  obtain ⟨β₁, H1⟩ := pair_box (m₀ := m₀) (m₁ := m₁) (q₀ := 2*q) (q₁ := 8*q*s) (by rw [h₀]; ring) (by rw [h₁]; ring) Cl Cq k hσ hc hθ hd
  obtain ⟨β₂, H2⟩ := pair_cost (m₀ := m₀) (m₁ := m₁) (r := 2) (s := 8*s) (p := q) (q := q) hq0 hq0 (by rw [h₀]; ring) (by rw [h₁]; ring)
    Cl Cq k hσ hc hθ hd
  obtain ⟨β₃, H3⟩ := pair_mass_mul (m₀ := m₀) (m₁ := m₁) (p := 8*q) (q := q) (s := s) (by omega) hq0 h₀ (by rw [h₁]; ring) (cond_eight hq)
    Cl Cq k hσ hc hθ hd
  -- the short circles
  obtain ⟨β₄, H4⟩ := common_bound (P := fun j x => 1 ≤ j →
      ∀ (A : History (pairGroup (ZMod m₀ × ZMod m₁))) (i : ℕ), First A Cl σ c θ₀ Cq k i → x ≤ A.levels.clock.bar →
        ∀ N l : ℕ, l = (A.S.side N i).val → ∀ ε : ℝ, (ε = 1 ∨ ε = -1) →
          ∀ (ι : Type) (lam : ι → ℝ) (top : ι), Reads (Abox l ε (A.β N i N / (m₀ * m₁))) (j*l) lam top →
            (∀ i, i ≠ top → lam i ≤ Real.exp (-(Real.pi - (4 + Real.log j) / (6 * q)) / l) * lam top) ∧
              ∃ i, i ≠ top ∧ Real.exp (-(Real.pi + (4 + Real.log j) / (3 * q)) / l) * lam top ≤ lam i)
    (fun j x y hxy h h1 A i F hb => h h1 A i F (hxy.trans hb)) (48*q) (fun j hj => by
      rcases Nat.eq_zero_or_pos j with h0 | h0
      · exact ⟨0, fun h1 => absurd h1 (by omega)⟩
      · obtain ⟨t, ht⟩ := hdvd j h0 hj
        haveI : NeZero j := ⟨by omega⟩
        haveI : NeZero t := ⟨by rintro rfl; exact NeZero.ne m₁ (by rw [ht, Nat.mul_zero])⟩
        obtain ⟨x, hx⟩ := pair_mass_circ (m₀ := m₀) (m₁ := m₁) (c' := j) (s := t) hq0 h25 h₀ ht (cond_short hq hj.le) Cl Cq k hσ hc hθ hd
        exact ⟨x, fun _ => hx⟩)
  refine ⟨max (max β₁ β₂) (max β₃ β₄), fun A i F hb N => ?_⟩
  have b1 := ((le_max_left _ _).trans (le_max_left _ _)).trans hb
  have b2 := ((le_max_right _ _).trans (le_max_left _ _)).trans hb
  have b3 := ((le_max_left _ _).trans (le_max_right _ _)).trans hb
  have b4 := ((le_max_right _ _).trans (le_max_right _ _)).trans hb
  have hbox := H1 A i F b1 N
  have hl : (A.S.side N i).val ≠ 0 := (A.S.side N i).ne_zero
  have hl4 : 4 ≤ (A.S.side N i).val := Nat.le_of_dvd (Nat.pos_of_ne_zero hl) (A.S.side_four N i)
  have hβ : 0 ≤ A.β N i N / ((m₀ * m₁ : ℕ) : ℝ) := div_nonneg (coupling_nonneg F.selected N i) (Nat.cast_nonneg _)
  -- the long circles, as in `pair_circles`
  have long : ∀ y : ℕ, 48 * q * (A.S.side N i).val ≤ y → MassBetween (A.S.side N i).val (A.β N i N / ((m₀ * m₁ : ℕ) : ℝ)) y
      (Real.pi - Real.log (243 * q) / (3 * q)) (Real.pi + (2 * Real.log q + 14) / q) := by
    intro y hy ε hε
    obtain ⟨hS, -⟩ := OnePage.strip_of_box hl hβ hbox hε
    have h2 := H2 A i F b2 N _ rfl ε hε
    have h3 := H3 A i F b3 N _ rfl ε hε
    rw [ec] at h2 h3
    have hy2 : 2 ≤ y := by
      have a1 : 1 ≤ q * (A.S.side N i).val := Nat.mul_pos hq0 (Nat.pos_of_ne_zero hl)
      rw [Nat.mul_assoc] at hy
      omega
    obtain ⟨ι, lam, top, hr⟩ := hS.spec y hy2
    refine ⟨⟨ι, lam, top, (OnePage.reads_iff _ _ _ _).2 hr⟩, fun ι' lam' top' hr' => ?_⟩
    exact YMR110x.circles_near_pi hS hq (Nat.pos_of_ne_zero hl) h2.2 (fun ι lam top hr => (h3 ι lam top hr).2) hy
      ((OnePage.reads_iff _ _ _ _).1 hr')
  refine ⟨hbox, long, fun j hj => ?_⟩
  rcases Nat.lt_or_ge j (48*q) with hj1 | hj1
  · have hm : MassBetween (A.S.side N i).val (A.β N i N / ((m₀ * m₁ : ℕ) : ℝ)) (j * (A.S.side N i).val)
        (Real.pi - (4 + Real.log j) / (6 * q)) (Real.pi + (4 + Real.log j) / (3 * q)) := by
      intro ε hε
      obtain ⟨hS, -⟩ := OnePage.strip_of_box hl hβ hbox hε
      have h4 := H4 j hj1 hj A i F b4 N _ rfl ε hε
      rw [ec] at h4
      have hy2 : 2 ≤ j * (A.S.side N i).val := by
        calc 2 ≤ 1 * 4 := by norm_num
          _ ≤ j * (A.S.side N i).val := Nat.mul_le_mul hj hl4
      obtain ⟨ι, lam, top, hr⟩ := hS.spec _ hy2
      exact ⟨⟨ι, lam, top, (OnePage.reads_iff _ _ _ _).2 hr⟩, fun ι' lam' top' hr' => h4 ι' lam' top' ((OnePage.reads_iff _ _ _ _).1 hr')⟩
    exact MassBetween.mono hm (short_numbers hq hj hj1).1 (short_numbers hq hj hj1).2
  · exact long _ (Nat.mul_le_mul_right _ hj1)

/-- The two numbers are as close to `π` as one likes, for `q` as large as one likes. -/
theorem near_pi_ex {η : ℝ} (hη : 0 < η) (B : ℝ) : ∃ q : ℕ, 16 ≤ q ∧ B ≤ q ∧
    Real.log (243 * (q:ℝ)) / (3 * (q:ℝ)) ≤ η ∧ (2 * Real.log (q:ℝ) + 14) / (q:ℝ) ≤ η := by
  obtain ⟨m₀, hm₀⟩ := exists_nat_ge (18 / η)
  obtain ⟨n, hn⟩ := exists_nat_ge B
  obtain ⟨m, hm⟩ : ∃ m : ℕ, m = max m₀ (max n 4) := ⟨_, rfl⟩
  have m4 : 4 ≤ m := by rw [hm]; exact (le_max_right _ _).trans (le_max_right _ _)
  have m4r : (4:ℝ) ≤ m := by exact_mod_cast m4
  have mn : (n:ℝ) ≤ m := by rw [hm]; exact_mod_cast (le_max_left _ _).trans (le_max_right _ _)
  have m1 : 18 / η ≤ m := hm₀.trans (by rw [hm]; exact_mod_cast le_max_left _ _)
  have m2 : 18 ≤ η * m := by rw [div_le_iff₀ hη] at m1; linarith
  have q16 : 16 ≤ m^2 := by
    calc 16 = 4^2 := by norm_num
      _ ≤ m^2 := Nat.pow_le_pow_left m4 2
  have mr : ((m^2 : ℕ) : ℝ) = (m:ℝ)^2 := by push_cast; rfl
  have mm : (m:ℝ) ≤ (m:ℝ)^2 := by
    calc (m:ℝ) = m * 1 := (mul_one _).symm
      _ ≤ m * m := mul_le_mul_of_nonneg_left (by linarith) (by linarith)
      _ = (m:ℝ)^2 := (sq _).symm
  have lm : Real.log (m:ℝ) ≤ m - 1 := Real.log_le_sub_one_of_pos (by linarith)
  have lq : Real.log ((m^2 : ℕ) : ℝ) = 2 * Real.log m := by rw [mr, Real.log_pow]; norm_num
  have l243 : Real.log (243 * ((m^2 : ℕ) : ℝ)) = Real.log 243 + 2 * Real.log m := by
    rw [Real.log_mul (by norm_num) (by rw [mr]; positivity), lq]
  have hmm : 0 < (m:ℝ)^2 := by positivity
  have big : 18 * (m:ℝ) ≤ η * (m:ℝ)^2 := by
    calc 18 * (m:ℝ) ≤ η * m * m := mul_le_mul_of_nonneg_right m2 (by linarith)
      _ = η * (m:ℝ)^2 := by ring
  refine ⟨m^2, q16, by rw [mr]; exact (hn.trans mn).trans mm, ?_, ?_⟩
  · rw [l243, mr, div_le_iff₀ (by positivity)]
    linarith [YMR110x.log_243]
  · rw [lq, mr, div_le_iff₀ hmm]; linarith

/-- **The lowest mass from both sides on every circle of `j = 1, 2, 3, …` units**, on every lattice of the sequences, for `q ≥ 16`. -/
theorem theorem_circles_all (q : ℕ) (hq : 16 ≤ q) :
    TheoremCirclesAll (Real.pi - Real.log (243 * q) / (3 * q)) (Real.pi + (2 * Real.log q + 14) / q) := by
  obtain ⟨s, hs0, hs⟩ : ∃ s : ℕ, s ≠ 0 ∧ ∀ j, 1 ≤ j → j < 48 * q → j ∣ s :=
    ⟨(48 * q).factorial, Nat.factorial_ne_zero _, fun j h1 h2 => Nat.dvd_factorial h1 h2.le⟩
  haveI : NeZero (12*q) := ⟨by omega⟩
  haveI : NeZero (48*q*s) := ⟨Nat.mul_ne_zero (by omega) hs0⟩
  have h36 : 36 ≤ 12*q * (48*q*s) := by
    have a1 : 48 * q * 1 ≤ 48 * q * s := Nat.mul_le_mul_left _ (Nat.pos_of_ne_zero hs0)
    calc 36 ≤ 12 * 48 := by norm_num
      _ ≤ 12*q * (48*q*s) := Nat.mul_le_mul (by omega) (by omega)
  unfold TheoremCirclesAll
  refine lattices_of_history (m₀ := 12*q) (m₁ := 48*q*s) h36 (pair_history _) _ fun Cl σ c θ₀ Cq k hσ hc hθ hd => ?_
  obtain ⟨β₁, H⟩ := pair_circles_all (m₀ := 12*q) (m₁ := 48*q*s) hq rfl rfl (fun j h1 h2 => dvd_mul_of_dvd_right (hs j h1 h2) _)
    Cl Cq k hσ hc hθ hd
  exact ⟨β₁, fun A i F hb N => ⟨(H A i F hb N).1, (H A i F hb N).2.2⟩⟩

/-- **The lowest mass is as close to `π / l` as one likes, on every circle of whole length at once.** -/
theorem theorem_circles_all_pi : TheoremCirclesAllPi := by
  intro η hη
  obtain ⟨q, hq, -, h1, h2⟩ := near_pi_ex hη 0
  refine Lattices.mono (theorem_circles_all q hq) fun l β h => ⟨h.1, fun j hj => ?_⟩
  exact MassBetween.mono (h.2 j hj) (by linarith) (by linarith)
end YM.Pairs
#print axioms YM.Pairs.pair_circles_all
#print axioms YM.Pairs.theorem_circles_all
#print axioms YM.Pairs.theorem_circles_all_pi
