import BridgeTension
import BridgeArea
import BridgeRare
import PairFinal
/-!
# YM-R110yb: the conditional theorem on the string tension

`κ = m₀ m₁` copies of SU(2), `m₀ = 6 q₀`, `m₁ = 6 q₁`, and `c₀ = exp (-C' b / κ)`, where `b` is the inverse coupling of level `m`.

* `WindowAt`: **what is still open.**  Two functions `Φ`, `T` of the window of level `m` with values in `[0, 1]`, `T = 1` on every field without
  a large plaquette, for which the sum over the sectors `four` is at most `c₀^4 (ε₁ M + ε₂ Z)`.  (YM-R110sd describes `Φ` and `T`.)
* `tension_at_level`: `WindowAt` at a level of the first stage, whose lattice has a side between `bar^(1/8)` and `bar^(1/4)`, gives a string
  tension on the finest lattice, for every depth.  The weight of `1 - T` is no longer a hypothesis (`BridgeRare.lean`).
* `TensionBox l β σ`: the energy of a unit of electric flux on the circle `y` is `σ y` up to `(11/8) exp (-y/l) / y`, for all `y ≥ 6 l`;
* `StringTension K`: the statement of `Theorem1S K` (YM-R110xz) together with `TensionBox` and `σ ≥ s / l^2`, `l = P d_N` the side of the short
  directions, with ONE number `s > 0` for all lattices `N ≥ m`.  So the bound survives the continuum limit in units of `l`.
* **`string_tension`**: `HypothesisWindow m₀ m₁ C'` with `4 C' < m₀ m₁` implies `StringTension (m₀ m₁)`.

**What the statements do not say.**  `HypothesisWindow` is not proved here.  The two short directions stay a torus of side `l` with a twist, and
nothing is said about `ℝ⁴`.  The energy of the flux is that of the box with two short directions; a linear growth of it does not need a group
that is not abelian.
-/
set_option autoImplicit false
set_option maxHeartbeats 800000
set_option synthInstance.maxHeartbeats 400000
set_option linter.unusedSectionVars false
noncomputable section
namespace YM.Bridge
open Lattice Wilson RG Cells MeasureTheory Set Filter Function Sectors Topology
open YM.Pairs (Lab pairGroup comp pat First)
open YMR110x (Abox Strip Reads cost fluxE flDelta mm)
open YMR110x.Det (tension_ex area_of_one index_ex)
open OnePage (OneBox)

/-! ### The open hypothesis -/

/-- The number `c₀ = exp (-C' b / κ)`, `b` the inverse coupling of level `m`. -/
def cNum {G : Gauge} (A : History G) (m : ℕ) (C' κ : ℝ) : ℝ := Real.exp (-(C' * A.levels.clock.hatBeta m / κ))

/-- **What is still open**, for one history, one level `m` and one depth `N`. -/
def WindowAt {C : Type} [AddCommGroup C] [Fintype C] [DecidableEq C] (A : History (pairGroup C)) (N p m : ℕ) (c₀ ε₁ ε₂ : ℝ) : Prop :=
  ∃ (w : ℕ) (Φ T : Config (pairGroup C) (A.S.side m p) → ℝ), 30 * (A.levels.clock.J m + 5) + 1 ≤ w ∧
    Interior (win (A.S.side m p) w (false, false)) (cx Φ) ∧ Interior (win (A.S.side m p) w (false, false)) (cx T) ∧
    (∀ V, 0 ≤ Φ V) ∧ (∀ V, Φ V ≤ 1) ∧ (∀ V, 0 ≤ T V) ∧ (∀ V, T V ≤ 1) ∧
    (∀ V, (∀ f : Face (Per (A.S.side m p)),
      (pairGroup C).chord (faceValue V f) ≤ √(mm (A.levels.clock.hatBeta m) / A.levels.clock.hatBeta m)) → T V = 1) ∧
    ∀ M : ℝ, (∀ B : C → ZMod 2, (∫ V in Good (comp C) (A.S.side m p) {pat B}, (A.rep N p m).eval V
      ∂prior (pairGroup C) (A.S.side m p)) ≤ M) →
        |four (A.rep N p m).eval Φ T c₀| ≤ c₀^4 * (ε₁ * M + ε₂ * partition (pairGroup C) (A.S.side N p) (A.β N p N))

/-- **The open hypothesis.**  The constants of the first stage are chosen first.  Then, for every `δ > 0`, every `k` and arbitrarily large
bars, there are a history and a level `m` of its first stage with `WindowAt` for all depths `N ≥ m`, with the errors `δ` and
`exp (-(log bar)^k)`. -/
def HypothesisWindow (m₀ m₁ : ℕ) [NeZero m₀] [NeZero m₁] (C' : ℝ) : Prop :=
  ∃ (Cl : Clip) (σ c θ₀ Cq : ℝ) (q j₀ L₀ : ℕ), 0 < σ ∧ 0 < c ∧ θ₀ ≤ 1/4 ∧ Cl.direct ≤ 1 ∧
    ∀ (δ : ℝ) (k : ℕ) (β₀ : ℝ), 0 < δ → ∃ (A : History (pairGroup (ZMod m₀ × ZMod m₁))) (m : ℕ),
      First A Cl σ c θ₀ Cq q 0 ∧ β₀ ≤ A.levels.clock.bar ∧
      A.levels.clock.J m = A.levels.clock.J 0 ∧ A.levels.clock.J 0 ≤ j₀ ∧ (∀ j < m, (A.S.block j).val ≤ L₀) ∧
      A.levels.clock.bar ^ (1/8 : ℝ) ≤ ((A.S.side m 0).val : ℝ) ∧ ((A.S.side m 0).val : ℝ) ≤ A.levels.clock.bar ^ (1/4 : ℝ) ∧
      ∀ N : ℕ, m ≤ N → WindowAt A N 0 m (cNum A m C' (m₀ * m₁)) δ (Real.exp (-Real.log A.levels.clock.bar ^ k))

/-! ### One history -/
section Rect
variable {m₀ m₁ q₀ q₁ : ℕ} [NeZero m₀] [NeZero m₁] [NeZero q₀] [NeZero q₁]

/-- The numbers behind the condition on `c₀`. -/
theorem num_c0 {C' κ η b bar sG lg : ℝ} (hκ : 0 < κ) (hη : 0 < η) (hC : 4 * C' = (1 - 2 * η) * κ)
    (hb : b = bar + sG * lg) (h0 : 0 ≤ sG * lg) (h1 : sG * lg ≤ η * bar) :
    Real.exp (-((1 - η) * bar)) ≤ Real.exp (-(C' * b / κ)) ^ 4 := by
  rw [← Real.exp_nat_mul]
  refine Real.exp_le_exp.2 ?_
  have e : ((4 : ℕ) : ℝ) * -(C' * b / κ) = -((1 - 2 * η) * b) := by
    have h2 : 4 * (C' * b / κ) = (1 - 2 * η) * b := by
      rw [← mul_div_assoc, ← mul_assoc, hC, mul_right_comm, mul_div_assoc, div_self hκ.ne', mul_one]
    push_cast
    linarith
  rw [e, hb]
  have h3 : (1 - 2 * η) * (sG * lg) ≤ sG * lg := mul_le_of_le_one_left h0 (by linarith)
  linarith

/-- **A string tension on the finest lattice from the window of one level.** -/
theorem tension_at_level (h₀ : m₀ = 6 * q₀) (h₁ : m₁ = 6 * q₁) (Cl : Clip) {σ c θ₀ : ℝ} (Cq : ℝ) (q j₀ L₀ : ℕ) (hσ : 0 < σ) (hc : 0 < c)
    (hθ : θ₀ ≤ 1/4) (hd : Cl.direct ≤ 1) {C' : ℝ} (hC0 : 0 ≤ C') (hC1 : 4 * C' < m₀ * m₁) :
    ∃ δ β₁ : ℝ, 0 < δ ∧ ∀ (A : History (pairGroup (ZMod m₀ × ZMod m₁))) (p : ℕ), First A Cl σ c θ₀ Cq q p → β₁ ≤ A.levels.clock.bar →
      ∀ m : ℕ, A.levels.clock.J m = A.levels.clock.J 0 → A.levels.clock.J 0 ≤ j₀ → (∀ j < m, (A.S.block j).val ≤ L₀) →
        A.levels.clock.bar ^ (1/8 : ℝ) ≤ ((A.S.side m p).val : ℝ) → ((A.S.side m p).val : ℝ) ≤ A.levels.clock.bar ^ (1/4 : ℝ) →
          ∀ N : ℕ, m ≤ N → WindowAt A N p m (cNum A m C' (m₀ * m₁)) δ (Real.exp (-Real.log A.levels.clock.bar ^ (6 * q + 3))) →
            ∃ (h0 : Strip (Abox (A.S.side N p).val 1 (A.β N p N / (m₀ * m₁))))
              (h1 : Strip (Abox (A.S.side N p).val (-1) (A.β N p N / (m₀ * m₁)))),
              (∀ ε : ℝ, ε = 1 ∨ ε = -1 →
                cost (Abox (A.S.side N p).val ε (A.β N p N / (m₀ * m₁))) (3 * (A.S.side N p).val) (6 * (A.S.side N p).val) ≤ 84/10000) ∧
              ∀ i j : ℕ, 1 ≤ i → flDelta i ≤ cNum A m C' (m₀ * m₁) / (m₀ * m₁) →
                2^j * (cNum A m C' (m₀ * m₁) / (m₀ * m₁ * (A.S.side N p).val)) ≤
                  fluxE h0 h1 (2^j * (2^i * (3 * (A.S.side N p).val))) := by
  have hκ : (0:ℝ) < m₀ * m₁ := by linarith
  obtain ⟨η, hη⟩ : ∃ η : ℝ, η = (1 - 4 * C' / (m₀ * m₁)) / 2 := ⟨_, rfl⟩
  have r1 : 4 * C' / (m₀ * m₁) < 1 := (div_lt_one hκ).2 hC1
  have r0 : 0 ≤ 4 * C' / (m₀ * m₁) := div_nonneg (by linarith) hκ.le
  have hη0 : 0 < η := by rw [hη]; linarith
  have hη1 : η ≤ 1 := by rw [hη]; linarith
  have hC : 4 * C' = (1 - 2 * η) * (m₀ * m₁) := by
    have e : 1 - 2 * η = 4 * C' / (m₀ * m₁) := by rw [hη]; ring
    rw [e, div_mul_cancel₀ _ hκ.ne']
  have hG : 0 ≤ (pairGroup (ZMod m₀ × ZMod m₁)).slopeConstant := by rw [YM.Pairs.pairGroup_slope]; positivity
  obtain ⟨δ, β₂, hδ, H2⟩ := tension_of_window h₀ h₁ Cl Cq q hσ hc hθ hd hη0 hη1
  obtain ⟨β₃, H3⟩ := YM.Rare.rare_rest (pairGroup (ZMod m₀ × ZMod m₁)) hG Cl σ c θ₀ Cq q j₀ L₀ (6 * q + 3)
  obtain ⟨β₄, H4⟩ := Filter.eventually_atTop.1 (log_pow_ev 1
    (show 0 < η / ((pairGroup (ZMod m₀ × ZMod m₁)).slopeConstant + 1) by positivity))
  refine ⟨δ, max β₂ (max β₃ β₄), hδ, fun A p F hb m hJ hj hL h8 h4 N hm W => ?_⟩
  obtain ⟨w, Φ, T, hw, iΦ, iT, Φ0, Φ1, T0, T1, hT, tot⟩ := W
  have b2 : β₂ ≤ A.levels.clock.bar := (le_max_left _ _).trans hb
  have b3 : β₃ ≤ A.levels.clock.bar := ((le_max_left _ _).trans (le_max_right _ _)).trans hb
  have b4 : β₄ ≤ A.levels.clock.bar := ((le_max_right _ _).trans (le_max_right _ _)).trans hb
  have hbar1 : 1 < A.levels.clock.bar := by rw [← A.hatBeta_zero]; exact A.levels.fits.delayed 0
  have hbm : 0 < A.levels.clock.hatBeta m := zero_lt_one.trans (A.levels.fits.delayed m)
  have c0 : 0 ≤ cNum A m C' (m₀ * m₁) := (Real.exp_pos _).le
  have c1 : cNum A m C' (m₀ * m₁) ≤ 1 := Real.exp_le_one_iff.2 (neg_nonpos.2 (div_nonneg (mul_nonneg hC0 hbm.le) hκ.le))
  -- the coupling of level `m`
  have hsc : A.S.scale m = Real.log ((A.S.denominator m).val : ℝ) := by simp [Schedule.scale, Schedule.a]
  have hden : (1:ℝ) ≤ ((A.S.denominator m).val : ℝ) := by exact_mod_cast (A.S.denominator m).pos
  have hsc0 : 0 ≤ A.S.scale m := by rw [hsc]; exact Real.log_nonneg hden
  have hsc1 : A.S.scale m ≤ Real.log A.levels.clock.bar := by
    have h5 : ((A.S.denominator m).val : ℝ) ≤ A.levels.clock.bar := by
      have h6 : (A.S.denominator m).val ≤ (A.S.side m p).val := by
        have h7 : (A.S.side m p).val = (A.S.period p).val * (A.S.denominator m).val := rfl
        rw [h7]; exact Nat.le_mul_of_pos_left _ (A.S.period p).pos
      calc ((A.S.denominator m).val : ℝ) ≤ ((A.S.side m p).val : ℝ) := by exact_mod_cast h6
        _ ≤ A.levels.clock.bar ^ (1/4 : ℝ) := h4
        _ ≤ A.levels.clock.bar ^ (1 : ℝ) := Real.rpow_le_rpow_of_exponent_le hbar1.le (by norm_num)
        _ = A.levels.clock.bar := Real.rpow_one _
    rw [hsc]; exact Real.log_le_log (by linarith) h5
  have hs1 : (pairGroup (ZMod m₀ × ZMod m₁)).slopeConstant * A.S.scale m ≤ η * A.levels.clock.bar := by
    have h5 := H4 _ b4
    rw [pow_one, div_mul_eq_mul_div, le_div_iff₀ (by linarith)] at h5
    have h6 : 0 ≤ Real.log A.levels.clock.bar := Real.log_nonneg hbar1.le
    calc (pairGroup (ZMod m₀ × ZMod m₁)).slopeConstant * A.S.scale m
        ≤ (pairGroup (ZMod m₀ × ZMod m₁)).slopeConstant * Real.log A.levels.clock.bar := mul_le_mul_of_nonneg_left hsc1 hG
      _ ≤ Real.log A.levels.clock.bar * ((pairGroup (ZMod m₀ × ZMod m₁)).slopeConstant + 1) := by linarith
      _ ≤ η * A.levels.clock.bar := h5
  have hc4 : Real.exp (-((1 - η) * A.levels.clock.bar)) ≤ cNum A m C' (m₀ * m₁) ^ 4 :=
    num_c0 (sG := (pairGroup (ZMod m₀ × ZMod m₁)).slopeConstant) (lg := A.S.scale m) hκ hη0 hC rfl (mul_nonneg hG hsc0) hs1
  exact H2 A p F b2 N m w hm hw Φ T _ _ c0 c1 hc4 le_rfl
    ⟨iΦ, iT, Φ0, Φ1, T0, T1, tot, fun B => H3 A p F b3 m N hm hJ hj hL h8 h4 T T0 T1 hT _⟩
end Rect

/-! ### The statement for a sequence of lattices -/

/-- **The string tension of one box is `σ`**: the energy of a unit of electric flux on the circle `y`, times the short directions of length `l`,
is `σ y` up to an exponentially small error.  `Reads` says that a family of numbers gives the partition functions of all lengths, so `a₀ t₀`
and `a₁ t₁` are the largest eigenvalues of the transfer matrix in the two sectors. -/
def TensionBox (l : ℕ) (β σ : ℝ) : Prop :=
  ∀ (y : ℕ) (ι₀ ι₁ : Type) (a₀ : ι₀ → ℝ) (t₀ : ι₀) (a₁ : ι₁ → ℝ) (t₁ : ι₁), 6 * l ≤ y →
    Reads (Abox l 1 β) y a₀ t₀ → Reads (Abox l (-1) β) y a₁ t₁ →
      |Real.log (a₀ t₀ / a₁ t₁) - σ * y| ≤ 11/8 * Real.exp (-((y:ℝ)/l)) / y

/-- The small-torus theorem for `K` copies in the form `Theorem1S K`, together with a string tension of at least `s / l^2` on all lattices
`N ≥ m`, with a number `s > 0` that does not depend on `N`.  Here `l = P d_N` is the side of the two short directions. -/
def StringTension (K : ℕ) : Prop :=
  ∃ (C : ℝ) (q : ℕ), ∀ β₀ : ℝ, ∃ (b : ℝ) (P : ℕ) (d : ℕ → ℕ) (β : ℕ → ℝ) (m : ℕ) (s : ℝ),
    β₀ ≤ b ∧ 100 * (Real.log b ^ 2 + 1) ≤ (P : ℝ) ∧ (P : ℝ) ≤ C * Real.log b ^ q ∧
    d 0 = 1 ∧ (∀ N, 3 ^ N ≤ d N) ∧ β 0 = b / K ∧
    (∀ N, b / K + 13 / 36 * Real.log (d N) ≤ β N) ∧
    Tendsto (fun N => β N / Real.log (d N)) atTop (𝓝 (11 / (3 * Real.pi ^ 2))) ∧
    (∀ N : ℕ, OneBox (P * d N) (β N)) ∧
    0 < s ∧ ∀ N : ℕ, m ≤ N → ∃ σ : ℝ, s / ((P * d N : ℕ) : ℝ) ^ 2 ≤ σ ∧ TensionBox (P * d N) (β N) σ

/-- From the energy of the flux on one circle to the string tension. -/
theorem tension_box {l i : ℕ} {β e : ℝ} (hl : 1 ≤ l) (hi : 1 ≤ i) (h0 : Strip (Abox l 1 β)) (h1 : Strip (Abox l (-1) β))
    (hk : ∀ ε : ℝ, ε = 1 ∨ ε = -1 → cost (Abox l ε β) (3*l) (6*l) ≤ 84/10000) (he : 11/8 * Real.exp (-(3 * 2^i)) ≤ e)
    (h : e / l ≤ fluxE h0 h1 (2^i * (3*l))) : ∃ σ : ℝ, e / (6 * 2^i) / (l:ℝ)^2 ≤ σ ∧ TensionBox l β σ := by
  have k0 := hk 1 (Or.inl rfl)
  have k1 := hk (-1) (Or.inr rfl)
  obtain ⟨σ, hσ, H⟩ := tension_ex h0 h1 hl k0 k1
  refine ⟨σ, ge_of_tendsto hσ ((eventually_ge_atTop (2^i * (3*l))).mono fun y hy => ?_), fun y ι₀ ι₁ a₀ t₀ a₁ t₁ hy r0 r1 => ?_⟩
  · have hy0 : (0:ℝ) < y := by
      have h2 : 1 ≤ 2^i * (3*l) := Nat.mul_pos (Nat.two_pow_pos i) (by omega)
      exact_mod_cast (show 0 < y by omega)
    rw [le_div_iff₀ hy0]
    refine le_trans (le_of_eq ?_) (area_of_one h0 h1 hl k0 k1 hi he h hy)
    ring
  · have h2 := H y hy
    unfold YMR110x.fluxE at h2
    rwa [h0.topv_eq (by omega) r0, h1.topv_eq (by omega) r1] at h2

section Rect
variable {m₀ m₁ q₀ q₁ : ℕ} [NeZero m₀] [NeZero m₁] [NeZero q₀] [NeZero q₁]

/-- **The conditional theorem on the string tension.**  For the group with `m₀ m₁` copies of SU(2), `m₀ = 6 q₀`, `m₁ = 6 q₁`, and a number
`C'` with `4 C' < m₀ m₁`: the open hypothesis on the window implies the small-torus theorem together with a string tension of at least
`s / l^2` on all lattices `N ≥ m`, with one number `s > 0`. -/
theorem string_tension (h₀ : m₀ = 6 * q₀) (h₁ : m₁ = 6 * q₁) {C' : ℝ} (hC0 : 0 ≤ C') (hC1 : 4 * C' < m₀ * m₁)
    (HW : HypothesisWindow m₀ m₁ C') : StringTension (m₀ * m₁) := by
  obtain ⟨Cl, σ, c, θ₀, Cq, q, j₀, L₀, hσ, hc, hθ, hd, H⟩ := HW
  obtain ⟨β₁, hβ₁⟩ := YM.Pairs.pair_box h₀ h₁ Cl Cq q hσ hc hθ hd
  obtain ⟨δ, β₂, hδ, hβ₂⟩ := tension_at_level h₀ h₁ Cl Cq q j₀ L₀ hσ hc hθ hd hC0 hC1
  have hK36 := YM.Pairs.card_rect h₀ h₁
  have hK' : (36 : ℝ) ≤ ((m₀ * m₁ : ℕ) : ℝ) := by exact_mod_cast hK36
  have hK : (0 : ℝ) < ((m₀ * m₁ : ℕ) : ℝ) := by linarith
  refine ⟨Cq, q, fun β₀ => ?_⟩
  obtain ⟨A, m, F, hb, hJ, hj, hL, h8, h4, W⟩ := H δ (6 * q + 3) (max β₀ (max β₁ β₂)) hδ
  have cl := History.clauses_of_selected F.selected 0
  have hc0 : 0 < cNum A m C' (m₀ * m₁) := Real.exp_pos _
  have hκ : (0:ℝ) < m₀ * m₁ := by rw [← Nat.cast_mul]; exact hK
  obtain ⟨i, hi1, hi, hi2⟩ := index_ex (div_pos hc0 hκ)
  refine ⟨A.levels.clock.bar, (A.S.period 0).val, fun N => (A.S.denominator N).val, fun N => A.β N 0 N / ((m₀ * m₁ : ℕ) : ℝ), m,
    cNum A m C' (m₀ * m₁) / (m₀ * m₁) / (6 * 2^i), (le_max_left _ _).trans hb, cl.period_large, F.period_le, cl.den_zero, ?_, ?_, ?_, ?_, ?_,
    div_pos (div_pos hc0 hκ) (by positivity), ?_⟩
  · intro N
    have h := YM.Sectors.den_ge A.S N
    exact_mod_cast h
  · change A.β 0 0 0 / ((m₀ * m₁ : ℕ) : ℝ) = A.levels.clock.bar / ((m₀ * m₁ : ℕ) : ℝ)
    rw [cl.coarsest 0]
  · intro N
    have a1 := coupling_lower F.selected (N := N) (p := 0) (m := N) le_rfl
    have a2 := YM.Pairs.slope_13 (C := ZMod m₀ × ZMod m₁) (by rw [YM.Pairs.card_C]; exact hK36)
    rw [YM.Pairs.card_C] at a2
    have a3 : 0 ≤ Real.log ((A.S.denominator N).val : ℝ) :=
      Real.log_nonneg (Nat.one_le_cast.2 (A.S.denominator N).pos)
    have a4 := mul_le_mul_of_nonneg_right a2 a3
    change A.levels.clock.bar / ((m₀ * m₁ : ℕ) : ℝ) + 13 / 36 * Real.log ((A.S.denominator N).val : ℝ) ≤
      A.β N 0 N / ((m₀ * m₁ : ℕ) : ℝ)
    rw [le_div_iff₀ hK, add_mul, div_mul_cancel₀ _ hK.ne']
    linarith
  · have h := cl.asymptotic.div_const ((m₀ * m₁ : ℕ) : ℝ)
    have hs : (pairGroup (ZMod m₀ × ZMod m₁)).slopeConstant / ((m₀ * m₁ : ℕ) : ℝ) = 11 / (3 * Real.pi ^ 2) := by
      rw [YM.Pairs.pairGroup_slope, YM.Pairs.card_C, mul_div_cancel_left₀ _ hK.ne']
    rw [hs] at h
    refine h.congr fun N => ?_
    change A.β N 0 N / Real.log ((A.S.denominator N).val : ℝ) / ((m₀ * m₁ : ℕ) : ℝ) =
      A.β N 0 N / ((m₀ * m₁ : ℕ) : ℝ) / Real.log ((A.S.denominator N).val : ℝ)
    exact div_right_comm _ _ _
  · intro N
    have hside : (A.S.period 0).val * (A.S.denominator N).val = (A.S.side N 0).val := (cl.side_eq N).symm
    have h := hβ₁ A 0 F (((le_max_left _ _).trans (le_max_right _ _)).trans hb) N
    rw [← hside] at h
    exact h
  · intro N hm
    have hside : (A.S.period 0).val * (A.S.denominator N).val = (A.S.side N 0).val := (cl.side_eq N).symm
    obtain ⟨h0, h1, k, h⟩ := hβ₂ A 0 F (((le_max_right _ _).trans (le_max_right _ _)).trans hb) m hJ hj hL h8 h4 N hm (W N hm)
    have h5 := h i 0 hi1 hi
    rw [pow_zero, one_mul, pow_zero, one_mul, ← div_div] at h5
    have t := tension_box (A.S.side N 0).pos hi1 h0 h1 k hi2 h5
    rw [← hside, ← Nat.cast_mul m₀ m₁] at t
    rw [← Nat.cast_mul m₀ m₁]
    exact t
end Rect
end YM.Bridge
#print axioms YM.Bridge.tension_at_level
#print axioms YM.Bridge.string_tension
