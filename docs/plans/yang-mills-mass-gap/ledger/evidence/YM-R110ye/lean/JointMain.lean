import JointLimit
import JointLattice
import CouplingSize
import CirclesAll
import StringTension
import TensionSize
import TensionSmall
/-!
# YM-R110ye: the small twisted torus, all results for one sequence of lattices and for its limit, the proof

* `joint_of_window`: `HypothesisWindow m₀ m₁ C'` with `m₀ = 12 p`, `m₁ = 48 p r`, `p ≥ 16`, `4 C' < m₀ m₁`, and `m₁` a multiple of 1, 2, …, 48 p - 1
  gives one history with all properties of `OnePage.TheoremJoint`: the gap and the lowest mass on all circles of 1, 2, 3, … units
  (`pair_circles_all`, YM-R110yf); the string tension on every lattice (`tension_at_level`, `tension_box`, `tension_pos`, `tension_all`,
  YM-R110yb), and its size: at least `exp (-(4 C' + 1) β 0) / l²` (`TensionSize.lean`) and at most `exp (-p) / l²` (`TensionSmall.lean`);
  the coupling of every lattice from both sides (`CouplingSize.lean`);
  the infinite plane with the decay of correlations and the area law (`JointLattice.lean`).  `joint_limit` carries them over to the limit of
  zero spacing.
* **`theorem_joint`**, **`theorem_joint_pi : OnePage.TheoremJointPi`**: without a hypothesis (`window_holds`, YM-R110sd).

What the statements do not say is written on the page `JointPage.lean`.  They are not about `ℝ⁴`.
-/
set_option autoImplicit false
set_option maxHeartbeats 800000
set_option synthInstance.maxHeartbeats 400000
set_option linter.unusedSectionVars false
noncomputable section

namespace OnePage
open MeasureTheory

theorem OnLattice.mono {a b a' b' : ℝ} {l : ℕ} {β σ : ℝ} {μ : Measure ZField} (h : OnLattice a b l β σ μ) (ha : a' ≤ a) (hb : b ≤ b') :
    OnLattice a' b' l β σ μ :=
  { h with mass := fun j hj => YM.Pairs.MassBetween.mono (h.mass j hj) ha hb }

theorem InTheLimit.mono {a b a' b' : ℝ} {l : ℕ → ℕ} {β σ : ℕ → ℝ} {s : ℝ} {e : ℕ → ℝ} (h : InTheLimit a b l β σ s e) (ha : a' ≤ a) (hb : b ≤ b') :
    InTheLimit a' b' l β σ s e :=
  { h with first := fun ε hε j hj r hr => ⟨(Real.exp_le_exp.2 (neg_le_neg hb)).trans (h.first ε hε j hj r hr).1,
      (h.first ε hε j hj r hr).2.trans (Real.exp_le_exp.2 (neg_le_neg ha))⟩ }

theorem TheoremJoint.mono {a b u a' b' u' D : ℝ} (h : TheoremJoint a b u D) (ha : a' ≤ a) (hb : b ≤ b') (hu : u ≤ u') :
    TheoremJoint a' b' u' D := by
  obtain ⟨C, k, H⟩ := h
  refine ⟨C, k, fun β₀ => ?_⟩
  obtain ⟨P, d, β, σ, μ, h1, h2, h3, h4, h5, φ, s, e, hφ, g1, g2, g3⟩ := H β₀
  exact ⟨P, d, β, σ, μ, h1, fun N => (h2 N).mono ha hb, fun N => (h3 N).trans hu, h4, h5, φ, s, e, hφ, g1, g2.trans hu, g3.mono ha hb⟩

end OnePage

namespace YM.Bridge
open Lattice Wilson RG Cells MeasureTheory Set Filter Function Sectors Topology
open YM.Pairs (Lab pairGroup comp pat First)
open YMR110x (Z bx Z_pos Abox Abox_eq Strip Reads cost fluxE flDelta mm)
open YMR110x.Det (tension_ex area_of_one flux_upper tension_upper)
open OnePage (OneBox TensionBox MassBetween TheoremJoint TheoremJointPi joint_limit)

/-- **All results for one sequence of lattices and for its limit**, from the window hypothesis. -/
theorem joint_of_window {m₀ m₁ p r : ℕ} [NeZero m₀] [NeZero m₁] [NeZero r] (hp : 16 ≤ p) (h₀ : m₀ = 12 * p) (h₁ : m₁ = 48 * p * r)
    (hdiv : ∀ j : ℕ, 1 ≤ j → j < 48 * p → j ∣ m₁) {C' : ℝ} (hC0 : 0 ≤ C') (hC1 : 4 * C' < m₀ * m₁) (HW : HypothesisWindow m₀ m₁ C') :
    TheoremJoint (Real.pi - Real.log (243 * p) / (3 * p)) (Real.pi + (2 * Real.log p + 14) / p) (Real.exp (-p)) (4 * C' + 1) := by
  haveI : NeZero p := ⟨by omega⟩
  haveI : NeZero (2 * p) := ⟨by omega⟩
  haveI : NeZero (8 * p * r) := ⟨Nat.mul_ne_zero (by omega) (NeZero.ne r)⟩
  have e₀ : m₀ = 6 * (2 * p) := by rw [h₀]; ring
  have e₁ : m₁ = 6 * (8 * p * r) := by rw [h₁]; ring
  obtain ⟨Cl, σ, c, θ₀, Cq, q, j₀, L₀, hσ, hc, hθ, hd, H⟩ := HW
  obtain ⟨β₁, hβ₁⟩ := YM.Pairs.pair_circles_all hp h₀ h₁ hdiv Cl Cq q hσ hc hθ hd
  obtain ⟨δ, β₂, hδ, hβ₂⟩ := tension_at_level e₀ e₁ Cl Cq q j₀ L₀ hσ hc hθ hd hC0 hC1
  obtain ⟨β₃, hβ₃⟩ := YM.Pairs.pair_finest e₀ e₁ Cl Cq q hσ hc hθ hd
  obtain ⟨β₅, hβ₅⟩ := YM.Pairs.pair_tension_low hp h₀ h₁ Cl Cq q hσ hc hθ hd
  have hK36 := YM.Pairs.card_rect e₀ e₁
  have hK' : (36 : ℝ) ≤ ((m₀ * m₁ : ℕ) : ℝ) := by exact_mod_cast hK36
  have hK : (0 : ℝ) < ((m₀ * m₁ : ℕ) : ℝ) := by linarith
  have hκ : (0:ℝ) < m₀ * m₁ := by rw [← Nat.cast_mul]; exact hK
  have hG : 0 ≤ (pairGroup (ZMod m₀ × ZMod m₁)).slopeConstant := by rw [YM.Pairs.pairGroup_slope]; positivity
  obtain ⟨β₄, hβ₄⟩ := Filter.eventually_atTop.1 (log_pow_ev 1
    (show 0 < 1 / ((pairGroup (ZMod m₀ × ZMod m₁)).slopeConstant + 1) by positivity))
  refine ⟨2^q * |Cq|, q, fun β₀ => ?_⟩
  obtain ⟨A, m, F, hb', hJ, hj, hL, h8, h4, W⟩ :=
    H δ (6 * q + 3) (max (max (((m₀ * m₁ : ℕ) : ℝ) * max β₀ ((m₀ * m₁ : ℕ) : ℝ)) (max β₁ (max β₂ β₃))) (max β₄ β₅)) hδ
  have hb := (le_max_left _ _).trans hb'
  have b4 : β₄ ≤ A.levels.clock.bar := ((le_max_left _ _).trans (le_max_right _ _)).trans hb'
  have b5 : β₅ ≤ A.levels.clock.bar := ((le_max_right _ _).trans (le_max_right _ _)).trans hb'
  have b0 := (le_max_left _ _).trans hb
  have b1 : β₁ ≤ A.levels.clock.bar := ((le_max_left _ _).trans (le_max_right _ _)).trans hb
  have b2 : β₂ ≤ A.levels.clock.bar := (((le_max_left _ _).trans (le_max_right _ _)).trans (le_max_right _ _)).trans hb
  have b3 : β₃ ≤ A.levels.clock.bar := (((le_max_right _ _).trans (le_max_right _ _)).trans (le_max_right _ _)).trans hb
  have cl := History.clauses_of_selected F.selected 0
  have side : ∀ N, (A.S.period 0).val * (A.S.denominator N).val = (A.S.side N 0).val := fun N => (cl.side_eq N).symm
  have hc0 : 0 < cNum A m C' (m₀ * m₁) := Real.exp_pos _
  have hbm : 0 < A.levels.clock.hatBeta m := zero_lt_one.trans (A.levels.fits.delayed m)
  have hc1 : cNum A m C' (m₀ * m₁) ≤ 1 := Real.exp_le_one_iff.2 (neg_nonpos.2 (div_nonneg (mul_nonneg hC0 hbm.le) hκ.le))
  have hκ36 : (36:ℝ) ≤ m₀ * m₁ := by rw [← Nat.cast_mul]; exact hK'
  obtain ⟨i, hi1, hi, hi2, hi3⟩ := index_le (div_pos hc0 hκ) (by rw [div_le_one hκ]; linarith)
  -- the size of the lower bound
  have ebar : A.levels.clock.bar = (m₀:ℝ) * m₁ * (A.β 0 0 0 / ((m₀ * m₁ : ℕ) : ℝ)) := by
    rw [cl.coarsest 0, ← Nat.cast_mul, mul_div_cancel₀ _ hK.ne']
  have hκb : (m₀:ℝ) * m₁ ≤ A.β 0 0 0 / ((m₀ * m₁ : ℕ) : ℝ) := by
    rw [cl.coarsest 0, le_div_iff₀ hK, ← Nat.cast_mul, mul_comm]
    exact (mul_le_mul_of_nonneg_left (le_max_right _ _) hK.le).trans b0
  have hlog : (pairGroup (ZMod m₀ × ZMod m₁)).slopeConstant * Real.log A.levels.clock.bar ≤ A.levels.clock.bar := by
    have h5 := hβ₄ _ b4
    rw [pow_one, div_mul_eq_mul_div, one_mul, le_div_iff₀ (by linarith)] at h5
    have h6 : 0 ≤ Real.log A.levels.clock.bar :=
      Real.log_nonneg (by rw [← A.hatBeta_zero]; exact (A.levels.fits.delayed 0).le)
    linarith
  have hsize : Real.exp (-((4 * C' + 1) * (A.β 0 0 0 / ((m₀ * m₁ : ℕ) : ℝ)))) ≤ cNum A m C' (m₀ * m₁) / (m₀ * m₁) / (6 * 2^i) :=
    size_num hκ36 hC0 (hat_two A hG h4 hlog) ebar hκb hi3
  -- the lattices from the cutoff `m + 1` on, as in `string_tension`
  have hfar : ∀ N, m + 1 ≤ N → ∃ σ : ℝ, cNum A m C' (m₀ * m₁) / (m₀ * m₁) / (6 * 2^i) /
      (((A.S.period 0).val * (A.S.denominator N).val : ℕ) : ℝ) ^ 2 ≤ σ ∧
      σ ≤ 1 / (2000 * (((A.S.period 0).val * (A.S.denominator N).val : ℕ) : ℝ) ^ 2) ∧
        TensionBox ((A.S.period 0).val * (A.S.denominator N).val) (A.β N 0 N / ((m₀ * m₁ : ℕ) : ℝ)) σ := by
    intro N hm
    haveI : NeZero (A.S.side N 0).val := ⟨(A.S.side N 0).ne_zero⟩
    obtain ⟨h0, h1, k, h⟩ := hβ₂ A 0 F b2 m hJ hj hL h8 h4 N (Nat.le_of_succ_le hm) (W N (Nat.lt_of_succ_le hm))
    have h5 := h i 0 hi1 hi
    rw [pow_zero, one_mul, pow_zero, one_mul, ← div_div] at h5
    have t := tension_box (A.S.side N 0).pos hi1 h0 h1 k (abox_near _ (hβ₃ A 0 F b3 N _ rfl).2) hi2 h5
    rw [← side N, ← Nat.cast_mul m₀ m₁] at t
    rw [← Nat.cast_mul m₀ m₁]
    exact t
  have hone : ∀ N, 1 ≤ (A.S.period 0).val * (A.S.denominator N).val := fun N => by rw [side N]; exact (A.S.side N 0).pos
  -- the string tension of every lattice is small
  have hlow : ∀ N, ∀ σ' : ℝ, TensionBox ((A.S.period 0).val * (A.S.denominator N).val) (A.β N 0 N / ((m₀ * m₁ : ℕ) : ℝ)) σ' →
      σ' ≤ Real.exp (-p) / (((A.S.period 0).val * (A.S.denominator N).val : ℕ) : ℝ) ^ 2 := by
    intro N σ' hσ'
    rw [side N] at hσ' ⊢
    exact hβ₅ A 0 F b5 N σ' hσ'
  -- one lattice at a time, as in `string_tension_all`
  have hpos : ∀ N, ∃ σ : ℝ, 0 < σ ∧ σ ≤ 1 / (2000 * (((A.S.period 0).val * (A.S.denominator N).val : ℕ) : ℝ) ^ 2) ∧
      TensionBox ((A.S.period 0).val * (A.S.denominator N).val) (A.β N 0 N / ((m₀ * m₁ : ℕ) : ℝ)) σ := by
    intro N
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
  have hall := OnePage.tension_all (l := fun N => (A.S.period 0).val * (A.S.denominator N).val)
    (β := fun N => A.β N 0 N / ((m₀ * m₁ : ℕ) : ℝ)) (m := m + 1) (s := cNum A m C' (m₀ * m₁) / (m₀ * m₁) / (6 * 2^i))
    hone hpos (div_pos (div_pos hc0 hκ) (by positivity)) hfar
  obtain ⟨s, hs, hall⟩ := hall
  choose σ' q1 _ q3 using hall
  have hl : ∀ N, (A.S.period 0).val * (A.S.denominator N).val ≠ 0 := fun N => Nat.one_le_iff_ne_zero.1 (hone N)
  have hβ : ∀ N, 0 ≤ A.β N 0 N / ((m₀ * m₁ : ℕ) : ℝ) := fun N =>
    div_nonneg (YM.Pairs.coupling_nonneg F.selected N 0) (Nat.cast_nonneg _)
  have hbox : ∀ N, OneBox ((A.S.period 0).val * (A.S.denominator N).val) (A.β N 0 N / ((m₀ * m₁ : ℕ) : ℝ)) := fun N => by
    have h := (hβ₁ A 0 F b1 N).1
    rw [← side N] at h
    exact h
  have hmass : ∀ N j : ℕ, 1 ≤ j → MassBetween ((A.S.period 0).val * (A.S.denominator N).val) (A.β N 0 N / ((m₀ * m₁ : ℕ) : ℝ))
      (j * ((A.S.period 0).val * (A.S.denominator N).val)) (Real.pi - Real.log (243 * p) / (3 * p))
      (Real.pi + (2 * Real.log p + 14) / p) := fun N j hj => by
    have h := (hβ₁ A 0 F b1 N).2.2 j hj
    rw [← side N] at h
    exact h
  -- the state on the infinite plane, with the decay of correlations and the area law
  choose μ hμ using fun N => OnePage.onLattice_of (hl N) (hβ N) (hbox N) (hmass N) (q3 N)
  -- the size of the string tension in units of the short side
  have l2 : ∀ N, (0:ℝ) < (((A.S.period 0).val * (A.S.denominator N).val : ℕ) : ℝ) ^ 2 := fun N =>
    pow_pos (Nat.cast_pos.2 (Nat.pos_of_ne_zero (hl N))) 2
  have hu : ∀ N, σ' N * (((A.S.period 0).val * (A.S.denominator N).val : ℕ) : ℝ) ^ 2 ≤ Real.exp (-p) := fun N =>
    (le_div_iff₀ (l2 N)).1 (hlow N (σ' N) (q3 N))
  have hs0 : ∃ s₀ : ℝ, 0 < s₀ ∧ ∀ N, s₀ ≤ σ' N * (((A.S.period 0).val * (A.S.denominator N).val : ℕ) : ℝ) ^ 2 :=
    ⟨s, hs, fun N => (div_le_iff₀ (l2 N)).1 (q1 N)⟩
  have hm1 : ∃ m' : ℕ, ∀ N, m' ≤ N → Real.exp (-((4 * C' + 1) * (A.β 0 0 0 / ((m₀ * m₁ : ℕ) : ℝ)))) ≤
      σ' N * (((A.S.period 0).val * (A.S.denominator N).val : ℕ) : ℝ) ^ 2 := by
    refine ⟨m + 1, fun N hm => ?_⟩
    obtain ⟨σ'', r1, -, r3⟩ := hfar N hm
    rw [OnePage.tensionBox_unique (hone N) (q3 N) r3]
    exact (div_le_iff₀ (l2 N)).1 ((div_le_div_of_nonneg_right hsize (l2 N).le).trans r1)
  -- the coupling of every lattice
  have hK6 : 62500 ≤ m₀ * m₁ := by
    have r1 : 1 ≤ r := Nat.one_le_iff_ne_zero.2 (NeZero.ne r)
    have p2 : 16 * 16 ≤ p * p := Nat.mul_le_mul hp hp
    calc 62500 ≤ 576 * (16 * 16) * 1 := by norm_num
      _ ≤ 576 * (p * p) * r := Nat.mul_le_mul (Nat.mul_le_mul_left _ p2) r1
      _ = m₀ * m₁ := by rw [h₀, h₁]; ring
  obtain ⟨k1, k2, k3, k4, k5, -, k7⟩ := history_clauses hK36 A F b0
  exact ⟨(A.S.period 0).val, fun N => (A.S.denominator N).val, fun N => A.β N 0 N / ((m₀ * m₁ : ℕ) : ℝ), σ', μ,
    ⟨k1, k2, k3, k4, k5, fun N => coupling_window hK6 F.selected N, k7⟩, hμ, hu, hs0, hm1, joint_limit (l := fun N => (A.S.period 0).val * (A.S.denominator N).val)
      (β := fun N => A.β N 0 N / ((m₀ * m₁ : ℕ) : ℝ)) hl hβ hμ hu hs0 hm1⟩

/-- **All results for one sequence of lattices and for its limit**, without a hypothesis.  `Pv` is an absolute constant. -/
theorem theorem_joint (p : ℕ) (hp : 16 ≤ p) :
    TheoremJoint (Real.pi - Real.log (243 * p) / (3 * p)) (Real.pi + (2 * Real.log p + 14) / p) (Real.exp (-p))
      (4 * (20 * YMR110sd.Pv ^ 2) + 1) := by
  obtain ⟨n, hn⟩ := exists_nat_ge (YMR110sd.Pv ^ 2)
  obtain ⟨f, hf⟩ : ∃ f : ℕ, f = Nat.factorial (48 * p) := ⟨_, rfl⟩
  have f0 : f ≠ 0 := by rw [hf]; exact Nat.factorial_ne_zero _
  haveI : NeZero (12 * p) := ⟨by omega⟩
  haveI : NeZero (f * (n + 1)) := ⟨Nat.mul_ne_zero f0 (Nat.succ_ne_zero n)⟩
  haveI : NeZero (48 * p * (f * (n + 1))) := ⟨Nat.mul_ne_zero (by omega) (NeZero.ne _)⟩
  refine joint_of_window (m₀ := 12 * p) (m₁ := 48 * p * (f * (n + 1))) hp rfl rfl (fun j h1 hj => ?_) (C' := 20 * YMR110sd.Pv ^ 2)
    (by positivity) ?_ (YMR110sd.window_holds _ _)
  · rw [hf]
    exact Dvd.dvd.mul_left (Dvd.dvd.mul_right (Nat.dvd_factorial h1 hj.le) _) _
  · have h1 : 1 ≤ p * p * f := Nat.one_le_iff_ne_zero.2 (Nat.mul_ne_zero (Nat.mul_ne_zero (by omega) (by omega)) f0)
    have h2 : 80 * (n + 1) ≤ 12 * p * (48 * p * (f * (n + 1))) := by
      calc 80 * (n + 1) ≤ 576 * (n + 1) * 1 := by omega
        _ ≤ 576 * (n + 1) * (p * p * f) := Nat.mul_le_mul_left _ h1
        _ = 12 * p * (48 * p * (f * (n + 1))) := by ring
    have h3 : (80:ℝ) * ((n:ℝ) + 1) ≤ ((12 * p : ℕ) : ℝ) * ((48 * p * (f * (n + 1)) : ℕ) : ℝ) := by exact_mod_cast h2
    linarith

/-- **The small twisted torus**: on every lattice of a sequence and in the limit of zero spacing, the lowest mass is as close to `π` as one
likes on all circles of 1, 2, 3, … units, and the string tension is as small as one likes, but at least `exp (-D β 0)`. -/
theorem theorem_joint_pi : TheoremJointPi := by
  refine ⟨4 * (20 * YMR110sd.Pv ^ 2) + 1, fun η hη => ?_⟩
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
  have h3 : Real.exp (-((m^2 : ℕ) : ℝ)) ≤ η := by
    rw [mr, Real.exp_neg, inv_le_comm₀ (Real.exp_pos _) hη]
    have a1 : 18 / η = 18 * η⁻¹ := div_eq_mul_inv _ _
    have a2 : 0 < η⁻¹ := inv_pos.2 hη
    have a3 : (m:ℝ) ≤ (m:ℝ)^2 := by nlinarith
    linarith [Real.add_one_le_exp ((m:ℝ)^2)]
  exact (theorem_joint (m^2) q16).mono (by linarith) (by linarith) h3

end YM.Bridge
#print axioms YM.Bridge.joint_of_window
#print axioms YM.Bridge.theorem_joint
#print axioms YM.Bridge.theorem_joint_pi
