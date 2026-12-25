import JointLimit
import CirclesMain
import StringTension
import TensionAll
/-!
# YM-R110ye: the small twisted torus, all results for one sequence of lattices and for its limit, the proof

* `joint_of_window`: `HypothesisWindow m₀ m₁ C'` with `m₀ = 12 q`, `m₁ = 48 q`, `q ≥ 16`, `4 C' < m₀ m₁` gives one history with all properties
  of `OnePage.OnLattices`: the gap and the lowest mass on all long circles (`pair_circles`, YM-R110ya), and the string tension
  on every lattice (`tension_at_level`, `tension_box`, `tension_pos`, `tension_all`, YM-R110yb).  `joint_limit` carries them over to the limit of zero spacing.
* **`theorem_joint`**, **`theorem_joint_pi : OnePage.TheoremJointPi`**: without a hypothesis (`window_holds`, YM-R110sd).

What the statements do not say is written on the page `JointPage.lean`.  They are not about `ℝ⁴`.
-/
set_option autoImplicit false
set_option maxHeartbeats 800000
set_option synthInstance.maxHeartbeats 400000
set_option linter.unusedSectionVars false
noncomputable section

namespace OnePage

theorem OnLattices.mono {c : ℕ} {a b a' b' : ℝ} {l : ℕ → ℕ} {β : ℕ → ℝ} (h : OnLattices c a b l β) (ha : a' ≤ a) (hb : b ≤ b') :
    OnLattices c a' b' l β :=
  ⟨h.1, fun N y hy => YM.Pairs.MassBetween.mono (h.2.1 N y hy) ha hb, h.2.2⟩

theorem InTheLimit.mono {c : ℕ} {a b a' b' : ℝ} {l : ℕ → ℕ} {β : ℕ → ℝ} (h : InTheLimit c a b l β) (ha : a' ≤ a) (hb : b ≤ b') :
    InTheLimit c a' b' l β :=
  ⟨h.1, fun ε hε j hj r hr => ⟨(Real.exp_le_exp.2 (neg_le_neg hb)).trans (h.2.1 ε hε j hj r hr).1,
    (h.2.1 ε hε j hj r hr).2.trans (Real.exp_le_exp.2 (neg_le_neg ha))⟩, h.2.2⟩

theorem TheoremJoint.mono {c : ℕ} {a b a' b' : ℝ} (h : TheoremJoint c a b) (ha : a' ≤ a) (hb : b ≤ b') : TheoremJoint c a' b' := by
  obtain ⟨C, k, H⟩ := h
  refine ⟨C, k, fun β₀ => ?_⟩
  obtain ⟨P, d, β, h1, h2, φ, hφ, h3⟩ := H β₀
  exact ⟨P, d, β, h1, h2.mono ha hb, φ, hφ, h3.mono ha hb⟩

end OnePage

namespace YM.Bridge
open Lattice Wilson RG Cells MeasureTheory Set Filter Function Sectors Topology
open YM.Pairs (Lab pairGroup comp pat First)
open YMR110x (Z bx Z_pos Abox Abox_eq Strip Reads cost fluxE flDelta mm)
open YMR110x.Det (tension_ex area_of_one index_ex flux_upper tension_upper)
open OnePage (OneBox TensionBox OnLattices TheoremJoint TheoremJointPi joint_limit)

/-- **All results for one sequence of lattices and for its limit**, from the window hypothesis. -/
theorem joint_of_window {m₀ m₁ p : ℕ} [NeZero m₀] [NeZero m₁] (hp : 16 ≤ p) (h₀ : m₀ = 12 * p) (h₁ : m₁ = 48 * p) {C' : ℝ} (hC0 : 0 ≤ C')
    (hC1 : 4 * C' < m₀ * m₁) (HW : HypothesisWindow m₀ m₁ C') :
    TheoremJoint (48 * p) (Real.pi - Real.log (243 * p) / (3 * p)) (Real.pi + (2 * Real.log p + 14) / p) := by
  haveI : NeZero (2 * p) := ⟨by omega⟩
  haveI : NeZero (8 * p) := ⟨by omega⟩
  have e₀ : m₀ = 6 * (2 * p) := by rw [h₀]; ring
  have e₁ : m₁ = 6 * (8 * p) := by rw [h₁]; ring
  obtain ⟨Cl, σ, c, θ₀, Cq, q, j₀, L₀, hσ, hc, hθ, hd, H⟩ := HW
  obtain ⟨β₁, hβ₁⟩ := YM.Pairs.pair_circles hp h₀ h₁ Cl Cq q hσ hc hθ hd
  obtain ⟨δ, β₂, hδ, hβ₂⟩ := tension_at_level e₀ e₁ Cl Cq q j₀ L₀ hσ hc hθ hd hC0 hC1
  obtain ⟨β₃, hβ₃⟩ := YM.Pairs.pair_finest e₀ e₁ Cl Cq q hσ hc hθ hd
  have hK36 := YM.Pairs.card_rect e₀ e₁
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
  have hlat : OnLattices (48 * p) (Real.pi - Real.log (243 * p) / (3 * p)) (Real.pi + (2 * Real.log p + 14) / p)
      (fun N => (A.S.period 0).val * (A.S.denominator N).val) (fun N => A.β N 0 N / ((m₀ * m₁ : ℕ) : ℝ)) := by
    refine ⟨fun N => ?_, fun N y hy => ?_, OnePage.tension_all (l := fun N => (A.S.period 0).val * (A.S.denominator N).val)
      (β := fun N => A.β N 0 N / ((m₀ * m₁ : ℕ) : ℝ)) (m := m + 1) (s := cNum A m C' (m₀ * m₁) / (m₀ * m₁) / (6 * 2^i))
      (fun N => ?_) (fun N => ?_) (div_pos (div_pos hc0 hκ) (by positivity)) (fun N hm => ?_)⟩
    · have h := (hβ₁ A 0 F b1 N).1
      rw [← side N] at h
      exact h
    · have h := (hβ₁ A 0 F b1 N).2 y
      rw [← side N] at h
      exact h hy
    · rw [side N]; exact (A.S.side N 0).pos
    · -- one lattice at a time, as in `string_tension_all`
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
  exact ⟨(A.S.period 0).val, fun N => (A.S.denominator N).val, fun N => A.β N 0 N / ((m₀ * m₁ : ℕ) : ℝ), history_clauses hK36 A F b0, hlat,
    joint_limit (fun N => Nat.mul_ne_zero (A.S.period 0).ne_zero (A.S.denominator N).ne_zero)
      (fun N => div_nonneg (YM.Pairs.coupling_nonneg F.selected N 0) (Nat.cast_nonneg _)) hlat⟩

/-- **All results for one sequence of lattices and for its limit**, without a hypothesis.  `Pv` is an absolute constant. -/
theorem theorem_joint (p : ℕ) (hp : 16 ≤ p) (hv : YMR110sd.Pv ≤ p) :
    TheoremJoint (48 * p) (Real.pi - Real.log (243 * p) / (3 * p)) (Real.pi + (2 * Real.log p + 14) / p) := by
  haveI : NeZero (12 * p) := ⟨by omega⟩
  haveI : NeZero (48 * p) := ⟨by omega⟩
  have P1 := YMR110sd.Pv_one
  refine joint_of_window (m₀ := 12 * p) (m₁ := 48 * p) hp rfl rfl (C' := 20 * YMR110sd.Pv ^ 2) (by positivity) ?_ (YMR110sd.window_holds _ _)
  have h1 : YMR110sd.Pv ^ 2 ≤ (p:ℝ) ^ 2 := pow_le_pow_left₀ (by linarith) hv 2
  have h2 : (0:ℝ) < (p:ℝ) ^ 2 := pow_pos (by linarith) 2
  have h3 : ((12 * p : ℕ) : ℝ) * ((48 * p : ℕ) : ℝ) = 576 * (p:ℝ) ^ 2 := by push_cast; ring
  rw [h3]
  linarith

/-- **The small twisted torus**: on every lattice of a sequence and in the limit of zero spacing, the lowest mass is as close to `π` as one
likes on all long circles, and the string tension is positive. -/
theorem theorem_joint_pi : TheoremJointPi := by
  intro η hη
  obtain ⟨m₀, hm₀⟩ := exists_nat_ge (18 / η)
  have P1 := YMR110sd.Pv_one
  obtain ⟨n, hn⟩ := exists_nat_ge (Real.sqrt YMR110sd.Pv)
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
  have hv : YMR110sd.Pv ≤ ((m^2 : ℕ) : ℝ) := by
    rw [mr]
    calc YMR110sd.Pv = Real.sqrt YMR110sd.Pv ^ 2 := (Real.sq_sqrt (by linarith)).symm
      _ ≤ (m:ℝ)^2 := pow_le_pow_left₀ (Real.sqrt_nonneg _) (hn.trans mn) 2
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
  exact ⟨48 * m^2, (theorem_joint (m^2) q16 hv).mono (by linarith) (by linarith)⟩

end YM.Bridge
#print axioms YM.Bridge.joint_of_window
#print axioms YM.Bridge.theorem_joint
#print axioms YM.Bridge.theorem_joint_pi
