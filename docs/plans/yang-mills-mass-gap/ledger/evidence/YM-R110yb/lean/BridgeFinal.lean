import BridgeTension
import BridgeArea
import BridgeRare
import CirclesMain
import TensionPage
/-!
# YM-R110yb: the string tension from a statement on one window of one level

**Status.**  The hypothesis `HypothesisWindow` of this file was open when the file was written.  It is proved since (`window_holds` in
`StringTension.lean` of YM-R110sd, by `claude-mac-b`).  So the conclusion of `string_tension` holds without an open hypothesis
(`string_tension_holds`, in the same file).

`κ = m₀ m₁` copies of SU(2), `m₀ = 6 q₀`, `m₁ = 6 q₁`, and `c₀ = exp (-C' b / κ)`, where `b` is the inverse coupling of level `m`.

* `WindowAt`: **the statement on the window**, for one history, one level and one depth: two functions `Φ`, `T` of the window of level `m`
  with values in `[0, 1]`, `T = 1` on every field without
  a large plaquette, for which the sum over the sectors `four` is at most `c₀^4 (ε₁ M + ε₂ Z)`.  (YM-R110sd describes `Φ` and `T`.)
* `tension_at_level`: `WindowAt` at a level of the first stage, whose lattice has a side between `bar^(1/8)` and `bar^(1/4)`, gives a string
  tension on the finest lattice, for every depth.  The weight of `1 - T` is no longer a hypothesis (`BridgeRare.lean`).
* `tension_box`: from the energy of the flux on one circle to the number `σ` with `OnePage.TensionBox l β σ`, with both bounds for `σ`;
* `history_clauses`: the clauses of `OnePage.Lattices` for one history;
* **`string_tension`**: `HypothesisWindow m₀ m₁ C'` with `4 C' < m₀ m₁` implies `OnePage.TheoremStringTension` (`TensionPage.lean`): sequences
  of lattices with a string tension between `s / l^2` and `1 / (2000 l^2)`, with one number `s > 0` for all cutoffs `N ≥ m`.

**What the statements do not say.**  `HypothesisWindow` is not proved in this file.  The two short directions stay a torus of side `l` with a
twist, and nothing is said about `ℝ⁴`.  The energy of the flux is that of the box with two short directions; a linear growth of it does not
need a group that is not abelian.
-/
set_option autoImplicit false
set_option maxHeartbeats 800000
set_option synthInstance.maxHeartbeats 400000
set_option linter.unusedSectionVars false
noncomputable section
namespace YM.Bridge
open Lattice Wilson RG Cells MeasureTheory Set Filter Function Sectors Topology
open YM.Pairs (Lab pairGroup comp pat First)
open YMR110x (Z bx Z_pos Abox Abox_eq Strip Reads cost fluxE flDelta mm)
open YMR110x.Det (tension_ex area_of_one index_ex flux_upper tension_upper)
open OnePage (OneBox TensionBox TheoremStringTension)

/-! ### The hypothesis on the window -/

/-- The number `c₀ = exp (-C' b / κ)`, `b` the inverse coupling of level `m`. -/
def cNum {G : Gauge} (A : History G) (m : ℕ) (C' κ : ℝ) : ℝ := Real.exp (-(C' * A.levels.clock.hatBeta m / κ))

/-- **The statement on the window**, for one history, one level `m` and one depth `N`. -/
def WindowAt {C : Type} [AddCommGroup C] [Fintype C] [DecidableEq C] (A : History (pairGroup C)) (N p m : ℕ) (c₀ ε₁ ε₂ : ℝ) : Prop :=
  ∃ (w : ℕ) (Φ T : Config (pairGroup C) (A.S.side m p) → ℝ), 30 * (A.levels.clock.J m + 5) + 1 ≤ w ∧
    Interior (win (A.S.side m p) w (false, false)) (cx Φ) ∧ Interior (win (A.S.side m p) w (false, false)) (cx T) ∧
    (∀ V, 0 ≤ Φ V) ∧ (∀ V, Φ V ≤ 1) ∧ (∀ V, 0 ≤ T V) ∧ (∀ V, T V ≤ 1) ∧
    (∀ V, (∀ f : Face (Per (A.S.side m p)),
      (pairGroup C).chord (faceValue V f) ≤ √(mm (A.levels.clock.hatBeta m) / A.levels.clock.hatBeta m)) → T V = 1) ∧
    ∀ M : ℝ, (∀ B : C → ZMod 2, (∫ V in Good (comp C) (A.S.side m p) {pat B}, (A.rep N p m).eval V
      ∂prior (pairGroup C) (A.S.side m p)) ≤ M) →
        |four (A.rep N p m).eval Φ T c₀| ≤ c₀^4 * (ε₁ * M + ε₂ * partition (pairGroup C) (A.S.side N p) (A.β N p N))

/-- **The hypothesis on the window** (proved in YM-R110sd).  The constants of the first stage are chosen first.  Then, for every `δ > 0`,
every `k` and arbitrarily large
bars, there are a history and a level `m` of its first stage with `WindowAt` for all depths `N > m`, with the errors `δ` and
`exp (-(log bar)^k)`. -/
def HypothesisWindow (m₀ m₁ : ℕ) [NeZero m₀] [NeZero m₁] (C' : ℝ) : Prop :=
  ∃ (Cl : Clip) (σ c θ₀ Cq : ℝ) (q j₀ L₀ : ℕ), 0 < σ ∧ 0 < c ∧ θ₀ ≤ 1/4 ∧ Cl.direct ≤ 1 ∧
    ∀ (δ : ℝ) (k : ℕ) (β₀ : ℝ), 0 < δ → ∃ (A : History (pairGroup (ZMod m₀ × ZMod m₁))) (m : ℕ),
      First A Cl σ c θ₀ Cq q 0 ∧ β₀ ≤ A.levels.clock.bar ∧
      A.levels.clock.J m = A.levels.clock.J 0 ∧ A.levels.clock.J 0 ≤ j₀ ∧ (∀ j < m, (A.S.block j).val ≤ L₀) ∧
      A.levels.clock.bar ^ (1/8 : ℝ) ≤ ((A.S.side m 0).val : ℝ) ∧ ((A.S.side m 0).val : ℝ) ≤ A.levels.clock.bar ^ (1/4 : ℝ) ∧
      ∀ N : ℕ, m < N → WindowAt A N 0 m (cNum A m C' (m₀ * m₁)) δ (Real.exp (-Real.log A.levels.clock.bar ^ k))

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

/-! ### One box -/

/-- The partition functions of the two sectors on the box `(3 l, 6 l)` hardly differ. -/
theorem abox_near {β : ℝ} (l : ℕ) [NeZero l] (h : Z (bx (3*l) (6*l) l) true β ≤ Z (bx (3*l) (6*l) l) false β / 1000) :
    Abox l 1 β (3*l) (6*l) ≤ 1001/999 * Abox l (-1) β (3*l) (6*l) := by
  rw [Abox_eq, Abox_eq]
  have := Z_pos (L := bx (3*l) (6*l) l) false β
  linarith

/-- **From the energy of the flux on one circle to the string tension.** -/
theorem tension_box {l i : ℕ} {β e : ℝ} (hl : 1 ≤ l) (hi : 1 ≤ i) (h0 : Strip (Abox l 1 β)) (h1 : Strip (Abox l (-1) β))
    (hk : ∀ ε : ℝ, ε = 1 ∨ ε = -1 → cost (Abox l ε β) (3*l) (6*l) ≤ 84/10000)
    (hn : Abox l 1 β (3*l) (6*l) ≤ 1001/999 * Abox l (-1) β (3*l) (6*l)) (he : 11/8 * Real.exp (-(3 * 2^i)) ≤ e)
    (h : e / l ≤ fluxE h0 h1 (2^i * (3*l))) :
    ∃ σ : ℝ, e / (6 * 2^i) / (l:ℝ)^2 ≤ σ ∧ σ ≤ 1 / (2000 * (l:ℝ)^2) ∧ TensionBox l β σ := by
  have k0 := hk 1 (Or.inl rfl)
  have k1 := hk (-1) (Or.inr rfl)
  obtain ⟨σ, hσ, H⟩ := tension_ex h0 h1 hl k0 k1
  refine ⟨σ, ge_of_tendsto hσ ((eventually_ge_atTop (2^i * (3*l))).mono fun y hy => ?_),
    tension_upper h0 h1 hl (H (6*l) le_rfl) (flux_upper h0 h1 hl k1 hn),
    fun y hy => ⟨fun ε hε => ?_, fun ι₀ ι₁ a₀ t₀ a₁ t₁ r0 r1 => ?_⟩⟩
  · have hy0 : (0:ℝ) < y := by
      have h2 : 1 ≤ 2^i * (3*l) := Nat.mul_pos (Nat.two_pow_pos i) (by omega)
      exact_mod_cast (show 0 < y by omega)
    rw [le_div_iff₀ hy0]
    refine le_trans (le_of_eq ?_) (area_of_one h0 h1 hl k0 k1 hi he h hy)
    ring
  · -- the spectrum exists in both sectors
    have hy2 : 2 ≤ y := by omega
    rcases hε with rfl | rfl
    · obtain ⟨ι, a, t, h2⟩ := h0.spec y hy2
      exact ⟨ι, a, t, (OnePage.reads_iff _ _ _ _).2 h2⟩
    · obtain ⟨ι, a, t, h2⟩ := h1.spec y hy2
      exact ⟨ι, a, t, (OnePage.reads_iff _ _ _ _).2 h2⟩
  · have hy2 : 2 ≤ y := by omega
    have r0' : Reads (Abox l 1 β) y a₀ t₀ := (OnePage.reads_iff _ _ _ _).1 r0
    have r1' : Reads (Abox l (-1) β) y a₁ t₁ := (OnePage.reads_iff _ _ _ _).1 r1
    have h2 := H y hy
    unfold YMR110x.fluxE at h2
    rwa [h0.topv_eq hy2 r0', h1.topv_eq hy2 r1'] at h2

/-! ### The statement for a sequence of lattices -/

/-- **The clauses of `Lattices` for one history** (as in `lattices_of_history`, YM-R110ya). -/
theorem history_clauses {m₀ m₁ : ℕ} [NeZero m₀] [NeZero m₁] (h36 : 36 ≤ m₀ * m₁) {Cl : Clip} {σ c θ₀ Cq : ℝ} {k : ℕ}
    (A : History (pairGroup (ZMod m₀ × ZMod m₁))) (F : First A Cl σ c θ₀ Cq k 0) {β₀ : ℝ}
    (b2 : ((m₀ * m₁ : ℕ) : ℝ) * max β₀ ((m₀ * m₁ : ℕ) : ℝ) ≤ A.levels.clock.bar) :
    β₀ ≤ A.β 0 0 0 / ((m₀ * m₁ : ℕ) : ℝ) ∧
    100 * (Real.log (A.β 0 0 0 / ((m₀ * m₁ : ℕ) : ℝ)) ^ 2 + 1) ≤ ((A.S.period 0).val : ℝ) ∧
    ((A.S.period 0).val : ℝ) ≤ 2^k * |Cq| * Real.log (A.β 0 0 0 / ((m₀ * m₁ : ℕ) : ℝ)) ^ k ∧
    (A.S.denominator 0).val = 1 ∧ (∀ N, 3 ^ N ≤ (A.S.denominator N).val) ∧
    (∀ N, A.β 0 0 0 / ((m₀ * m₁ : ℕ) : ℝ) + 13 / 36 * Real.log ((A.S.denominator N).val : ℝ) ≤ A.β N 0 N / ((m₀ * m₁ : ℕ) : ℝ)) ∧
    Tendsto (fun N => A.β N 0 N / ((m₀ * m₁ : ℕ) : ℝ) / Real.log ((A.S.denominator N).val : ℝ)) atTop (𝓝 (11 / (3 * Real.pi ^ 2))) := by
  have hK36 : (36 : ℝ) ≤ ((m₀ * m₁ : ℕ) : ℝ) := by exact_mod_cast h36
  have hK : (0 : ℝ) < ((m₀ * m₁ : ℕ) : ℝ) := by linarith
  have cl := History.clauses_of_selected F.selected 0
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
  refine ⟨?_, ?_, ?_, cl.den_zero, ?_, ?_, ?_⟩
  · rw [← hbd]; exact (le_max_left _ _).trans b3
  · have h := cl.period_large
    rw [← hbd]
    have h1 : Real.log b ^ 2 ≤ Real.log A.levels.clock.bar ^ 2 := pow_le_pow_left₀ (lK.trans l1) (by rw [l2]; linarith) 2
    exact le_trans (by linarith) h
  · have h := F.period_le
    rw [← hbd]
    have h0 : 0 ≤ Real.log A.levels.clock.bar := by rw [l2]; linarith
    have h1 : Real.log A.levels.clock.bar ^ k ≤ (2 * Real.log b) ^ k := pow_le_pow_left₀ h0 (by rw [l2]; linarith) k
    calc ((A.S.period 0).val : ℝ) ≤ Cq * Real.log A.levels.clock.bar ^ k := h
      _ ≤ |Cq| * Real.log A.levels.clock.bar ^ k := mul_le_mul_of_nonneg_right (le_abs_self _) (pow_nonneg h0 _)
      _ ≤ |Cq| * (2 * Real.log b) ^ k := mul_le_mul_of_nonneg_left h1 (abs_nonneg _)
      _ = 2^k * |Cq| * Real.log b ^ k := by rw [mul_pow]; ring
  · intro N
    have h := YM.Sectors.den_ge A.S N
    exact_mod_cast h
  · intro N
    have a1 := coupling_lower F.selected (N := N) (p := 0) (m := N) le_rfl
    have a2 := YM.Pairs.slope_13 (C := ZMod m₀ × ZMod m₁) (by rw [YM.Pairs.card_C]; exact h36)
    rw [YM.Pairs.card_C] at a2
    have a3 : 0 ≤ Real.log ((A.S.denominator N).val : ℝ) :=
      Real.log_nonneg (Nat.one_le_cast.2 (A.S.denominator N).pos)
    have a4 := mul_le_mul_of_nonneg_right a2 a3
    rw [c0, le_div_iff₀ hK, add_mul, div_mul_cancel₀ _ hK.ne']
    linarith
  · have h := cl.asymptotic.div_const ((m₀ * m₁ : ℕ) : ℝ)
    have hs : (pairGroup (ZMod m₀ × ZMod m₁)).slopeConstant / ((m₀ * m₁ : ℕ) : ℝ) = 11 / (3 * Real.pi ^ 2) := by
      rw [YM.Pairs.pairGroup_slope, YM.Pairs.card_C, mul_div_cancel_left₀ _ hK.ne']
    rw [hs] at h
    exact h.congr fun N => div_right_comm _ _ _

section Rect
variable {m₀ m₁ q₀ q₁ : ℕ} [NeZero m₀] [NeZero m₁] [NeZero q₀] [NeZero q₁]

/-- **The conditional theorem on the string tension.**  For the group with `m₀ m₁` copies of SU(2), `m₀ = 6 q₀`, `m₁ = 6 q₁`, and a number
`C'` with `4 C' < m₀ m₁`: the hypothesis on the window implies that there are sequences of lattices with a string tension of at least
`s / l^2` and at most `1 / (2000 l^2)` on all lattices from some depth on, with one number `s > 0`. -/
theorem string_tension (h₀ : m₀ = 6 * q₀) (h₁ : m₁ = 6 * q₁) {C' : ℝ} (hC0 : 0 ≤ C') (hC1 : 4 * C' < m₀ * m₁)
    (HW : HypothesisWindow m₀ m₁ C') : TheoremStringTension := by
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
    fun N => ?_, m + 1, cNum A m C' (m₀ * m₁) / (m₀ * m₁) / (6 * 2^i), div_pos (div_pos hc0 hκ) (by positivity), fun N hm => ?_⟩
  · have h := hβ₁ A 0 F b1 N
    rw [← side N] at h
    exact h
  · haveI : NeZero (A.S.side N 0).val := ⟨(A.S.side N 0).ne_zero⟩
    obtain ⟨h0, h1, k, h⟩ := hβ₂ A 0 F b2 m hJ hj hL h8 h4 N (Nat.le_of_succ_le hm) (W N (Nat.lt_of_succ_le hm))
    have h5 := h i 0 hi1 hi
    rw [pow_zero, one_mul, pow_zero, one_mul, ← div_div] at h5
    have t := tension_box (A.S.side N 0).pos hi1 h0 h1 k (abox_near _ (hβ₃ A 0 F b3 N _ rfl).2) hi2 h5
    rw [← side N, ← Nat.cast_mul m₀ m₁] at t
    rw [← Nat.cast_mul m₀ m₁]
    exact t
end Rect
end YM.Bridge
#print axioms YM.Bridge.tension_at_level
#print axioms YM.Bridge.string_tension
