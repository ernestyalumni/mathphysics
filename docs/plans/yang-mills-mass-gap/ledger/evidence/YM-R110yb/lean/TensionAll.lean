import BridgeNumber
import TensionCheck
/-!
# YM-R110yb: the string tension on **all** lattices of a sequence, not only from some cutoff on

`TheoremStringTension` (`TensionPage.lean`) has a cutoff `m`: the lower bound `s / l²` holds on the lattices `N ≥ m`.  The number `m` is not
needed.  On each of the finitely many other lattices the string tension is positive as well (`tension_pos`), so a smaller `s` serves for all.

* **`TheoremStringTensionAll`**: `TheoremStringTension` without `m`;  `all_implies`: it is the stronger statement;
* `tension_all`: the step for one sequence;
* **`string_tension_all`**: `HypothesisWindow m₀ m₁ C'` with `4 C' < m₀ m₁` implies `TheoremStringTensionAll`.
* `tensionBox_side`: `TensionBox l β σ` fails for `l = 0`, the lattice on which all partition functions of the page are 0.

The order of the choices is: first `β₀`; then the sequence `P`, `d`, `β`; then `s`; then the cutoff `N`.  So `s` depends on the sequence and not
on the cutoff.  What the statement does not say is written in `TensionPage.lean`.
-/
set_option autoImplicit false
set_option maxHeartbeats 800000
set_option synthInstance.maxHeartbeats 400000
noncomputable section
namespace OnePage
open Filter Topology

/-- **The string tension is positive on all lattices of the sequence, uniformly in the cutoff**, in units of the side `l = P * d N` of the
small torus. -/
def TheoremStringTensionAll : Prop :=
  ∃ (C : ℝ) (k : ℕ), ∀ β₀ : ℝ, ∃ (P : ℕ) (d : ℕ → ℕ) (β : ℕ → ℝ),
    (β₀ ≤ β 0 ∧ 100 * (Real.log (β 0) ^ 2 + 1) ≤ (P : ℝ) ∧ (P : ℝ) ≤ C * Real.log (β 0) ^ k ∧
      d 0 = 1 ∧ (∀ N, 3 ^ N ≤ d N) ∧ (∀ N, β 0 + 13 / 36 * Real.log (d N) ≤ β N) ∧
      Tendsto (fun N => β N / Real.log (d N)) atTop (𝓝 (11 / (3 * Real.pi ^ 2)))) ∧
    (∀ N : ℕ, OneBox (P * d N) (β N)) ∧
    ∃ s : ℝ, 0 < s ∧ ∀ N : ℕ,
      ∃ σ : ℝ, s / ((P * d N : ℕ) : ℝ) ^ 2 ≤ σ ∧ σ ≤ 1 / (2000 * ((P * d N : ℕ) : ℝ) ^ 2) ∧ TensionBox (P * d N) (β N) σ

/-- It is stronger than the statement with a cutoff `m`. -/
theorem all_implies (h : TheoremStringTensionAll) : TheoremStringTension := by
  obtain ⟨C, k, H⟩ := h
  refine ⟨C, k, fun β₀ => ?_⟩
  obtain ⟨P, d, β, h1, h2, s, hs, h3⟩ := H β₀
  exact ⟨P, d, β, h1, h2, 0, s, hs, fun N _ => h3 N⟩

/-- Finitely many positive numbers have a positive lower bound. -/
theorem low_min (f : ℕ → ℝ) (hf : ∀ N, 0 < f N) (m : ℕ) : ∃ s : ℝ, 0 < s ∧ ∀ N, N ≤ m → s ≤ f N := by
  induction m with
  | zero => exact ⟨f 0, hf 0, fun N hN => by rw [Nat.le_zero.1 hN]⟩
  | succ m ih =>
    obtain ⟨s, hs, h⟩ := ih
    refine ⟨min s (f (m+1)), lt_min hs (hf _), fun N hN => ?_⟩
    rcases Nat.lt_or_ge m N with h1 | h1
    · have e : N = m+1 := by omega
      rw [e]; exact min_le_right _ _
    · exact (min_le_left _ _).trans (h N h1)

/-- **From some cutoff on to all cutoffs.** -/
theorem tension_all {l : ℕ → ℕ} {β : ℕ → ℝ} (hl : ∀ N, 1 ≤ l N)
    (h1 : ∀ N, ∃ σ : ℝ, 0 < σ ∧ σ ≤ 1 / (2000 * (l N : ℝ) ^ 2) ∧ TensionBox (l N) (β N) σ) {m : ℕ} {s : ℝ} (hs : 0 < s)
    (h2 : ∀ N, m ≤ N → ∃ σ : ℝ, s / (l N : ℝ) ^ 2 ≤ σ ∧ σ ≤ 1 / (2000 * (l N : ℝ) ^ 2) ∧ TensionBox (l N) (β N) σ) :
    ∃ s' : ℝ, 0 < s' ∧ ∀ N, ∃ σ : ℝ, s' / (l N : ℝ) ^ 2 ≤ σ ∧ σ ≤ 1 / (2000 * (l N : ℝ) ^ 2) ∧ TensionBox (l N) (β N) σ := by
  choose σ p1 p2 p3 using h1
  have l0 : ∀ N, (0:ℝ) < (l N : ℝ) ^ 2 := fun N => by
    have h3 : (0:ℝ) < l N := by exact_mod_cast hl N
    exact pow_pos h3 2
  obtain ⟨t, ht, H⟩ := low_min (fun N => σ N * (l N : ℝ) ^ 2) (fun N => mul_pos (p1 N) (l0 N)) m
  refine ⟨min s t, lt_min hs ht, fun N => ?_⟩
  rcases Nat.lt_or_ge N m with h | h
  · refine ⟨σ N, ?_, p2 N, p3 N⟩
    rw [div_le_iff₀ (l0 N)]
    exact (min_le_right _ _).trans (H N h.le)
  · obtain ⟨σ', q1, q2, q3⟩ := h2 N h
    exact ⟨σ', (div_le_div_of_nonneg_right (min_le_left _ _) (l0 N).le).trans q1, q2, q3⟩

/-- The lattice without sites has no string tension: the definition is not satisfied by a degenerate lattice. -/
theorem tensionBox_side {l : ℕ} {β σ : ℝ} (h : TensionBox l β σ) : 1 ≤ l := by
  rcases Nat.eq_zero_or_pos l with h0 | h0
  · exfalso
    subst h0
    obtain ⟨ι, a, t, ⟨p, h2, -, hs⟩, hr⟩ := (h 1 (by omega)).1 1 (Or.inl rfl)
    have e := hr 2 le_rfl
    have e0 : Abox 0 1 β 2 1 = 0 := by
      unfold Abox
      exact dif_neg fun h => h.2.2 rfl
    rw [e0] at e
    have h3 : a t ^ 2 ≤ ∑' j, a j ^ 2 := hs.le_tsum t fun j _ => sq_nonneg _
    rw [← e] at h3
    exact absurd h3 (not_le.2 (pow_pos p 2))
  · exact h0
end OnePage

namespace YM.Bridge
open Lattice Wilson RG Cells MeasureTheory Set Filter Function Sectors Topology
open YM.Pairs (pairGroup First)
open YMR110x.Det (index_ex)

section Rect
variable {m₀ m₁ q₀ q₁ : ℕ} [NeZero m₀] [NeZero m₁] [NeZero q₀] [NeZero q₁]

/-- **The conditional theorem on all lattices of the sequence.** -/
theorem string_tension_all (h₀ : m₀ = 6 * q₀) (h₁ : m₁ = 6 * q₁) {C' : ℝ} (hC0 : 0 ≤ C') (hC1 : 4 * C' < m₀ * m₁)
    (HW : HypothesisWindow m₀ m₁ C') : OnePage.TheoremStringTensionAll := by
  obtain ⟨Cl, σ, c, θ₀, Cq, q, j₀, L₀, hσ, hc, hθ, hd, H⟩ := HW
  obtain ⟨β₁, hβ₁⟩ := YM.Pairs.pair_box h₀ h₁ Cl Cq q hσ hc hθ hd
  obtain ⟨δ, β₂, hδ, hβ₂⟩ := tension_at_level h₀ h₁ Cl Cq q j₀ L₀ hσ hc hθ hd hC0 hC1
  obtain ⟨β₃, hβ₃⟩ := YM.Pairs.pair_finest h₀ h₁ Cl Cq q hσ hc hθ hd
  have hK36 := YM.Pairs.card_rect h₀ h₁
  have hK' : (36 : ℝ) ≤ ((m₀ * m₁ : ℕ) : ℝ) := by exact_mod_cast hK36
  have hK : (0 : ℝ) < ((m₀ * m₁ : ℕ) : ℝ) := by linarith
  have hκ : (0:ℝ) < m₀ * m₁ := by rw [← Nat.cast_mul]; exact hK
  refine ⟨2^q * |Cq|, q, fun β₀ => ?_⟩
  obtain ⟨A, m, F, hb, hJ, hj, hL, h8, h4, W⟩ :=
    H δ (6 * q + 3) (max (((m₀ * m₁ : ℕ) : ℝ) * max β₀ ((m₀ * m₁ : ℕ) : ℝ)) (max β₁ (max β₂ β₃))) hδ
  have b0 := (le_max_left _ _).trans hb
  have b1 : β₁ ≤ A.levels.clock.bar := ((le_max_left _ _).trans (le_max_right _ _)).trans hb
  have b2 : β₂ ≤ A.levels.clock.bar := (((le_max_left _ _).trans (le_max_right _ _)).trans (le_max_right _ _)).trans hb
  have b3 : β₃ ≤ A.levels.clock.bar := (((le_max_right _ _).trans (le_max_right _ _)).trans (le_max_right _ _)).trans hb
  have cl := History.clauses_of_selected F.selected 0
  have side : ∀ N, (A.S.period 0).val * (A.S.denominator N).val = (A.S.side N 0).val := fun N => (cl.side_eq N).symm
  have hc0 : 0 < cNum A m C' (m₀ * m₁) := Real.exp_pos _
  obtain ⟨i, hi1, hi, hi2⟩ := index_ex (div_pos hc0 hκ)
  refine ⟨(A.S.period 0).val, fun N => (A.S.denominator N).val, fun N => A.β N 0 N / ((m₀ * m₁ : ℕ) : ℝ), history_clauses hK36 A F b0,
    fun N => ?_, ?_⟩
  · have h := hβ₁ A 0 F b1 N
    rw [← side N] at h
    exact h
  · refine OnePage.tension_all (l := fun N => (A.S.period 0).val * (A.S.denominator N).val)
      (β := fun N => A.β N 0 N / ((m₀ * m₁ : ℕ) : ℝ)) (m := m + 1) (s := cNum A m C' (m₀ * m₁) / (m₀ * m₁) / (6 * 2^i))
      (fun N => ?_) (fun N => ?_) (div_pos (div_pos hc0 hκ) (by positivity)) (fun N hm => ?_)
    · change 1 ≤ (A.S.period 0).val * (A.S.denominator N).val
      rw [side N]; exact (A.S.side N 0).pos
    · -- one lattice at a time
      haveI : NeZero (A.S.side N 0).val := ⟨(A.S.side N 0).ne_zero⟩
      have l100 : 100 ≤ (A.S.side N 0).val := by
        have k1 : (100:ℝ) ≤ ((A.S.period 0).val : ℝ) := le_trans (by nlinarith [sq_nonneg (Real.log A.levels.clock.bar)]) cl.period_large
        have k2 : 100 ≤ (A.S.period 0).val := by exact_mod_cast k1
        rw [cl.side_eq N]
        exact k2.trans (Nat.le_mul_of_pos_right _ (A.S.denominator N).pos)
      obtain ⟨r, hr⟩ := A.S.side_four N 0
      obtain ⟨a1, a2⟩ := hβ₃ A 0 F b3 N (A.S.side N 0).val rfl
      rw [← Nat.cast_mul] at a1 a2
      have hβ : 0 ≤ A.β N 0 N / ((m₀ * m₁ : ℕ) : ℝ) := div_nonneg (YM.Pairs.coupling_nonneg F.selected N 0) (Nat.cast_nonneg _)
      have hk := fun (ε : ℝ) (hε : ε = 1 ∨ ε = -1) => YM.Sheets.strip_cost hβ (A.S.side N 0).val a1 a2 hε
      have t := tension_pos (h := 2*r) hβ (by omega) (by omega) (hk 1 (Or.inl rfl)).1 (hk (-1) (Or.inr rfl)).1 (fun ε hε => (hk ε hε).2)
        (abox_near _ a2)
      rw [← side N] at t
      exact t
    · -- the lattices from the cutoff `m + 1` on, as in `string_tension`
      haveI : NeZero (A.S.side N 0).val := ⟨(A.S.side N 0).ne_zero⟩
      obtain ⟨h0, h1, k, h⟩ := hβ₂ A 0 F b2 m hJ hj hL h8 h4 N (Nat.le_of_succ_le hm) (W N (Nat.lt_of_succ_le hm))
      have h5 := h i 0 hi1 hi
      rw [pow_zero, one_mul, pow_zero, one_mul, ← div_div] at h5
      have t := tension_box (A.S.side N 0).pos hi1 h0 h1 k (abox_near _ (hβ₃ A 0 F b3 N _ rfl).2) hi2 h5
      rw [← side N, ← Nat.cast_mul m₀ m₁] at t
      rw [← Nat.cast_mul m₀ m₁]
      exact t
end Rect
end YM.Bridge
#print axioms OnePage.all_implies
#print axioms OnePage.tensionBox_side
#print axioms YM.Bridge.string_tension_all
