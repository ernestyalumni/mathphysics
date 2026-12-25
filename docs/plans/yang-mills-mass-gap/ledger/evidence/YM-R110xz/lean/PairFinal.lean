import PairRatios
import InfiniteMain
/-!
# YM-R110xz: the small-torus theorem for the groups with `K = 36 q₀ q₁` copies

* `Theorem1K K`: the statement `Theorem1box` of `InfinitePage.lean` (YM-R110xn) with `K` in place of 36;  `theorem1K_36`: for `K = 36` it
  is that statement;
* `Theorem1S K`: the same with a sharper lower bound for the couplings.  `Theorem1K` has `(b + 13 log (d N)) / K ≤ β N`; this is true, but
  it becomes weak when `K` grows.  The coupling of every copy grows with the slope of SU(2), so `b / K + (13/36) log (d N) ≤ β N` holds
  for every `K ≥ 36` (`13/36 < 11 / (3 π²)`).  `Theorem1S.weaken`: it implies `Theorem1K`;
* `pair_box`: the inequality `OneBox` on the finest lattice of every selected history with a large bar and a short period;
* **`theorem1_sharp`, `theorem1_pairs`**: hypothesis (S) for `pairGroup (ZMod m₀ × ZMod m₁)`, `m₀ = 6 q₀`, `m₁ = 6 q₁`, implies
  `Theorem1S (m₀ m₁)` and `Theorem1K (m₀ m₁)`.

**What the statements do not say.**  The two small directions stay a torus of side `l` with a twist, and the gap comes from this twist.  They
are not statements about `ℝ⁴` or `ℤ⁴`.
-/
set_option autoImplicit false
set_option linter.unusedSectionVars false
noncomputable section
namespace YM.Pairs
open MeasureTheory Set Lattice Wilson Sectors RG Filter Topology
open OnePage (OneBox)

/-! ### The statements -/

/-- The small-torus theorem in the form of one inequality on one box, for every lattice of the theorem: `OnePage.Theorem1box` with `K`
copies in place of 36. -/
def Theorem1K (K : ℕ) : Prop :=
  ∃ (C : ℝ) (q : ℕ), ∀ β₀ : ℝ, ∃ (b : ℝ) (P : ℕ) (d : ℕ → ℕ) (β : ℕ → ℝ),
    β₀ ≤ b ∧ 100 * (Real.log b ^ 2 + 1) ≤ (P : ℝ) ∧ (P : ℝ) ≤ C * Real.log b ^ q ∧
    d 0 = 1 ∧ (∀ N, 3 ^ N ≤ d N) ∧ β 0 = b / K ∧
    (∀ N, (b + 13 * Real.log (d N)) / K ≤ β N) ∧
    Tendsto (fun N => β N / Real.log (d N)) atTop (𝓝 (11 / (3 * Real.pi ^ 2))) ∧
    ∀ N : ℕ, OneBox (P * d N) (β N)

/-- For 36 copies it is the statement of YM-R110xn. -/
theorem theorem1K_36 : Theorem1K 36 ↔ OnePage.Theorem1box := by
  simp only [Theorem1K, OnePage.Theorem1box, Nat.cast_ofNat]

/-- `Theorem1K` with a lower bound for the couplings that does not become weaker when the number of copies grows. -/
def Theorem1S (K : ℕ) : Prop :=
  ∃ (C : ℝ) (q : ℕ), ∀ β₀ : ℝ, ∃ (b : ℝ) (P : ℕ) (d : ℕ → ℕ) (β : ℕ → ℝ),
    β₀ ≤ b ∧ 100 * (Real.log b ^ 2 + 1) ≤ (P : ℝ) ∧ (P : ℝ) ≤ C * Real.log b ^ q ∧
    d 0 = 1 ∧ (∀ N, 3 ^ N ≤ d N) ∧ β 0 = b / K ∧
    (∀ N, b / K + 13 / 36 * Real.log (d N) ≤ β N) ∧
    Tendsto (fun N => β N / Real.log (d N)) atTop (𝓝 (11 / (3 * Real.pi ^ 2))) ∧
    ∀ N : ℕ, OneBox (P * d N) (β N)

theorem Theorem1S.weaken {K : ℕ} (hK : 36 ≤ K) (h : Theorem1S K) : Theorem1K K := by
  obtain ⟨C, q, H⟩ := h
  refine ⟨C, q, fun β₀ => ?_⟩
  obtain ⟨b, P, d, β, h1, h2, h3, h4, h5, h6, h7, h8, h9⟩ := H β₀
  refine ⟨b, P, d, β, h1, h2, h3, h4, h5, h6, fun N => le_trans ?_ (h7 N), h8, h9⟩
  have hK' : (36 : ℝ) ≤ K := by exact_mod_cast hK
  have hK0 : (0 : ℝ) < K := by linarith
  have hd : 0 < d N := Nat.lt_of_lt_of_le (pow_pos (by norm_num : 0 < 3) N) (h5 N)
  have h10 : 0 ≤ Real.log (d N) := Real.log_nonneg (Nat.one_le_cast.2 hd)
  have h11 : 13 * Real.log (d N) / K ≤ 13 / 36 * Real.log (d N) := by
    rw [div_le_iff₀ hK0]
    nlinarith [mul_nonneg h10 (sub_nonneg.2 hK')]
  rw [add_div]
  linarith

/-! ### The proof -/

/-- The slope of the coupling is larger than 13/36 per copy. -/
theorem slope_13 {C : Type} [AddCommGroup C] [Fintype C] [DecidableEq C] (h : 36 ≤ Fintype.card C) :
    13 / 36 * (Fintype.card C : ℝ) ≤ (pairGroup C).slopeConstant - 1 / 16 := by
  have p2 : Real.pi ^ 2 < 10 := by nlinarith [Real.pi_lt_d2, Real.pi_gt_three]
  have p4 : (11 : ℝ) / 30 ≤ 11 / (3 * Real.pi ^ 2) := by
    rw [div_le_div_iff₀ (by norm_num) (by positivity)]
    linarith
  have p5 : (36 : ℝ) ≤ Fintype.card C := by exact_mod_cast h
  have p6 := mul_le_mul_of_nonneg_left p4 (by linarith : (0 : ℝ) ≤ Fintype.card C)
  rw [pairGroup_slope]
  linarith

variable {m₀ m₁ q₀ q₁ : ℕ} [NeZero m₀] [NeZero m₁] [NeZero q₀] [NeZero q₁]

/-- **The inequality `OneBox` on the finest lattice**, for every selected history with a large bar and a short period, for every depth. -/
theorem pair_box (h₀ : m₀ = 6 * q₀) (h₁ : m₁ = 6 * q₁) (Cl : Clip) {σ c θ₀ : ℝ} (Cq : ℝ) (q : ℕ) (hσ : 0 < σ) (hc : 0 < c)
    (hθ : θ₀ ≤ 1/4) (hd : Cl.direct ≤ 1) :
    ∃ β₁ : ℝ, ∀ (A : History (pairGroup (ZMod m₀ × ZMod m₁))) (p : ℕ), First A Cl σ c θ₀ Cq q p → β₁ ≤ A.levels.clock.bar →
      ∀ N : ℕ, OneBox (A.S.side N p).val (A.β N p N / ((m₀ * m₁ : ℕ) : ℝ)) := by
  obtain ⟨β₁, H⟩ := pair_finest h₀ h₁ Cl Cq q hσ hc hθ hd
  refine ⟨β₁, fun A p F hb N => ?_⟩
  rw [Nat.cast_mul]
  haveI : NeZero (A.S.side N p).val := ⟨(A.S.side N p).ne_zero⟩
  have hl : 1 ≤ (A.S.side N p).val := (A.S.side N p).pos
  have hβ : 0 ≤ A.β N p N / (m₀ * m₁) := div_nonneg (coupling_nonneg F.selected N p) (by positivity)
  obtain ⟨a1, a2⟩ := H A p F hb N (A.S.side N p).val rfl
  intro ε hε
  obtain ⟨hS, hk⟩ := YM.Sheets.strip_cost hβ (A.S.side N p).val a1 a2 hε
  exact YM.Sheets.onebox_of_strip hl hS hk

/-- **The small-torus theorem for `K = m₀ m₁` copies**, from the existence of the histories, with the sharper bound for the couplings. -/
theorem theorem1_sharp (h₀ : m₀ = 6 * q₀) (h₁ : m₁ = 6 * q₁) (hS : HypothesisS (pairGroup (ZMod m₀ × ZMod m₁))) :
    Theorem1S (m₀ * m₁) := by
  obtain ⟨Cl, σ, c, θ₀, Cq, q, hσ, hc, hθ, hd, H⟩ := first_stage hS
  obtain ⟨β₁, hβ₁⟩ := pair_box h₀ h₁ Cl Cq q hσ hc hθ hd
  have hK36 := card_rect h₀ h₁
  have hK' : (36 : ℝ) ≤ ((m₀ * m₁ : ℕ) : ℝ) := by exact_mod_cast hK36
  have hK : (0 : ℝ) < ((m₀ * m₁ : ℕ) : ℝ) := by linarith
  refine ⟨Cq, q, fun β₀ => ?_⟩
  obtain ⟨A, F, hb⟩ := H (max β₀ β₁)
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
    have h := hβ₁ A 0 F ((le_max_right _ _).trans hb) N
    rw [← hside] at h
    exact h

/-- **The small-torus theorem for `K = m₀ m₁` copies**, from the existence of the histories. -/
theorem theorem1_pairs (h₀ : m₀ = 6 * q₀) (h₁ : m₁ = 6 * q₁) (hS : HypothesisS (pairGroup (ZMod m₀ × ZMod m₁))) :
    Theorem1K (m₀ * m₁) :=
  (theorem1_sharp h₀ h₁ hS).weaken (card_rect h₀ h₁)

end YM.Pairs
#print axioms YM.Pairs.theorem1K_36
#print axioms YM.Pairs.pair_box
#print axioms YM.Pairs.theorem1_sharp
#print axioms YM.Pairs.theorem1_pairs
