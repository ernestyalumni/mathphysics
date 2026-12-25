import PairLaplace
/-!
# YM-R110xz: the estimates on the coarsest lattice, for the selected histories of `pairGroup C`

The port of `KK_low` and `coarse_all` (`Laplace.lean`, YM-R110x) to every cover of the cube by the copies.

* `KK_low`: the common factor of the weights of all sectors is at least `exp (-(lab4 C) n⁴)`, `lab4 C = 4 log (number of components)`;
* `First A Cl σ c θ₀ Cq q p`: all that is used about a history: it is selected, it has these constants of the first stage and the
  kernel of hypothesis (S), and its period number `p` is at most `Cq (log b)^q`;  `first_stage`: hypothesis (S) gives such histories
  with an arbitrarily large bar `b`;
* `weak_of`: for a large bar the coarsest lattice of such a history is at weak coupling (`Weak` of `PairLaplace.lean`), for every
  depth `N`;
* `prob_zero`: the probability of a sector on the coarsest lattice as a weight on the cover;
* `coarse_error`, **`coarse_every`**: for EVERY cover with all components of class a, also for the trivial one, the error
  `14 P⁴ e^(-b/2)` of `sectors_keep` is at most `10⁻⁸` times the probability of the sector on the coarsest lattice;
* `CoarseR`, **`coarse_pairs`**: what `PairRatios.lean` uses about the boxes (6n, 6n) and (3n, 6n).
-/
set_option autoImplicit false
set_option maxHeartbeats 400000
set_option linter.unusedSectionVars false
noncomputable section
namespace YM.Pairs
open MeasureTheory Set Lattice Wilson Sectors RG
open YM.Sheets (LL exp_23 card_edge)
open YMR110x (mm)
open scoped BigOperators

/-! ### The common factor of the weights -/

/-- Four times the logarithm of the number of components of the group: the price of the component field per site. -/
def lab4 (C : Type) [AddCommGroup C] [Fintype C] [DecidableEq C] : ℝ := 4 * Real.log (Fintype.card (Lab C))

/-- The common factor of the weights of all sectors. -/
theorem KK_low (C : Type) [AddCommGroup C] [Fintype C] [DecidableEq C] (n : Side) :
    Real.exp (-(lab4 C * (n.val : ℝ) ^ 4)) ≤ KK C n := by
  have hc : (0 : ℝ) < Fintype.card (Lab C) := Nat.cast_pos.2 Fintype.card_pos
  have h1 : (1 : ℝ) ≤ (Gs C n).card := by
    have h : (fun _ => 1 : Site n → Lab C) ∈ Gs C n := by simp [Gs]
    exact_mod_cast Finset.card_pos.2 ⟨_, h⟩
  have h2 : (k0 C n).toReal = ((Fintype.card (Lab C) : ℝ)⁻¹) ^ (4 * n.val ^ 4) := by
    unfold k0 cL
    rw [card_edge, ENNReal.toReal_pow, ENNReal.toReal_inv, ENNReal.toReal_natCast]
  have h3 : Real.exp (-(lab4 C * (n.val : ℝ) ^ 4)) = ((Fintype.card (Lab C) : ℝ)⁻¹) ^ (4 * n.val ^ 4) := by
    calc Real.exp (-(lab4 C * (n.val : ℝ) ^ 4)) = Real.exp (-Real.log (Fintype.card (Lab C))) ^ (4 * n.val ^ 4) := by
          rw [← Real.exp_nat_mul]; congr 1; unfold lab4; push_cast; ring
      _ = ((Fintype.card (Lab C) : ℝ)⁻¹) ^ (4 * n.val ^ 4) := by rw [Real.exp_neg, Real.exp_log hc]
  unfold KK
  rw [h2, h3]
  exact le_mul_of_one_le_left (by positivity) h1

/-! ### Histories with given constants of the first stage -/

/-- What is used about a history `A` and its period number `p`: `A` is selected, its kernel satisfies the conditions of
`sectors_keep`, its first stage has the constants `Cl`, `σ`, `c`, `θ₀`, and the period is at most `Cq (log b)^q`. -/
structure First {G : Gauge} (A : History G) (Cl : Clip) (σ c θ₀ Cq : ℝ) (q p : ℕ) : Prop where
  selected : A.Selected
  penalty_eq : A.levels.clock.kernel.penalty = 3
  frame_le : A.levels.clock.kernel.frame_cut ≤ 1/5
  predictor_le : A.levels.clock.kernel.predictor_cut ≤ 1
  clip_eq : (A.levels.params 0).clip = Cl
  width_eq : (A.levels.params 0).width = σ
  paths_eq : (A.levels.params 0).paths = c
  theta_eq : A.levels.clock.theta (A.levels.clock.J 0) = θ₀
  period_le : ((A.S.period p).val : ℝ) ≤ Cq * Real.log A.levels.clock.bar ^ q

/-- Hypothesis (S) with the constants of the first stage written out.  (`HypothesisS.clauses` of `Clauses.lean` gives the clauses, but it
does not keep the property `Selected`.) -/
theorem first_stage {G : Gauge} (h : HypothesisS G) :
    ∃ (Cl : Clip) (σ c θ₀ Cq : ℝ) (q : ℕ), 0 < σ ∧ 0 < c ∧ θ₀ ≤ 1/4 ∧ Cl.direct ≤ 1 ∧
      ∀ β₀ : ℝ, ∃ A : History G, First A Cl σ c θ₀ Cq q 0 ∧ β₀ ≤ A.levels.clock.bar := by
  obtain ⟨K, k1, k2, k3, stage, first, θ, factor, Cq, q, -, H⟩ := h
  have par : ∀ A : History G, A.levels.clock.stage = stage → A.levels.clock.J 0 = first → A.levels.params 0 = stage first := by
    intro A e1 e2
    change A.levels.clock.stage (A.levels.clock.J 0) = _
    rw [e1, e2]
  obtain ⟨A₀, hA₀, -, a1, a2, -, a3, -, -, -, -⟩ := H 0
  have c0 := History.clauses_of_selected hA₀ 0
  have ht := c0.tail
  have hx := c0.exponent
  rw [par A₀ a1 a2] at ht
  rw [a2, a3] at hx
  refine ⟨(stage first).clip, (stage first).width, (stage first).paths, θ first, Cq, q, (stage first).width_pos,
    (stage first).paths_pos, hx.2, ht.1, fun β₀ => ?_⟩
  obtain ⟨A, hA, e0, e1, e2, -, e3, -, hb, -, hP⟩ := H β₀
  exact ⟨A, ⟨hA, by rw [e0]; exact k1, by rw [e0]; exact k2, by rw [e0]; exact k3, by rw [par A e1 e2], by rw [par A e1 e2],
    by rw [par A e1 e2], by rw [e2, e3], hP⟩, hb⟩

/-- The coarsest lattice of the history `A` with depth `N` and period number `p` is at weak coupling. -/
abbrev WeakAt {C : Type} [AddCommGroup C] [Fintype C] [DecidableEq C] (A : History (pairGroup C)) (N p : ℕ) (Cl : Clip)
    (σ c θ₀ c0 Cf Cb Cn : ℝ) (kf kb kn l0 : ℕ) : Prop :=
  Weak (A.rep N p 0).eval (A.rep N p 0).path Cl (A.rep N p 0).p A.levels.clock.bar σ c θ₀
    ((A.rep N p 0).v * ((A.S.side 0 p).val : ℝ) ^ 4) (1 + lab4 C) (1 / 1000000) c0 Cf Cb Cn kf kb kn l0

/-- **For a large bar the coarsest lattice is at weak coupling**, for every depth `N`. -/
theorem weak_of (C : Type) [AddCommGroup C] [Fintype C] [DecidableEq C] (Cl : Clip) {σ c θ₀ : ℝ} (Cq : ℝ) (q : ℕ) (hσ : 0 < σ)
    (hc : 0 < c) (hθ : θ₀ ≤ 1/4) (hd : Cl.direct ≤ 1) :
    ∃ (c0 Cf Cb Cn : ℝ) (kf kb kn l0 : ℕ) (β₁ : ℝ), Ratio σ Cl.direct c l0 ∧
      ∀ (A : History (pairGroup C)) (p : ℕ), First A Cl σ c θ₀ Cq q p → β₁ ≤ A.levels.clock.bar →
        ∀ N : ℕ, WeakAt A N p Cl σ c θ₀ c0 Cf Cb Cn kf kb kn l0 := by
  obtain ⟨c0, Cf, Cb, Cn, kf, kb, kn, hc0⟩ := consts_ex
  obtain ⟨l0, hR⟩ := ratio_ex hσ Cl.quadratic_pos hd hc.le
  obtain ⟨β₁, hβ⟩ := Filter.eventually_atTop.1 (nums_evK (K := Fintype.card C) (η := 1 / 1000000) (c0 := c0) (Cb := Cb)
    (M := 1 + lab4 C) (Cq := Cq) (kf := kf) (kb := kb) (kn := kn) (l0 := l0) (q := q) (one_le_card C) (by norm_num) hc0.cf hc0.cn
    Cl.quadratic_pos Cl.tail_pos hσ hc.le (hθ.trans (by norm_num)))
  refine ⟨c0, Cf, Cb, Cn, kf, kb, kn, l0, β₁, hR, fun A p F hb N => ?_⟩
  have cl := History.clauses_of_selected F.selected p
  have hside : (A.S.side 0 p).val = (A.S.period p).val := A.side_zero p
  have H := hβ _ hb (A.S.side 0 p).val (by rw [hside]; exact cl.period_large) (by rw [hside]; exact F.period_le)
  have hthr : (A.rep N p 0).p.threshold = mm A.levels.clock.bar * (√A.levels.clock.bar)⁻¹ := cl.threshold N
  rw [← hthr] at H
  have D := dens_of F.selected N p
  rw [F.clip_eq, F.width_eq, F.paths_eq, F.theta_eq, show (mu : ℝ → ℝ) = mm from rfl, ← hside] at D
  exact ⟨hc0, D, hd, by norm_num, le_rfl, H⟩

/-! ### The probabilities of the sectors on the coarsest lattice -/

/-- The numbers behind `coarse_error`. -/
theorem num_err {l b E Z U V L big : ℝ} (hZ : 0 < Z) (hU : 0 ≤ U) (z1 : Z ≤ 3 * Real.exp (E + 2 * (1 / 1000000)))
    (z2 : Real.exp (-(L * l ^ 4)) ≤ U) (z3 : Real.exp (E - big) ≤ V) (z5 : 23 + (1 + L) * l ^ 4 + big ≤ b / 2) :
    14 * l ^ 4 * Real.exp (-(b / 2)) ≤ U * V / Z / 10 ^ 8 := by
  have e : (1 : ℝ) / 1000000 = 1 / 10 ^ 6 := by norm_num
  rw [e] at z1
  have z4 := exp_23
  have z6 : l ^ 4 ≤ Real.exp (l ^ 4) := by linarith [Real.add_one_le_exp (l ^ 4)]
  rw [div_div, le_div_iff₀ (by positivity)]
  calc 14 * l ^ 4 * Real.exp (-(b / 2)) * (Z * 10 ^ 8)
      ≤ 14 * Real.exp (l ^ 4) * Real.exp (-(b / 2)) * (3 * Real.exp (E + 2 * (1 / 10 ^ 6)) * 10 ^ 8) := by gcongr
    _ = 42 * 10 ^ 8 * Real.exp (2 * (1 / 10 ^ 6)) * (Real.exp (l ^ 4) * Real.exp (-(b / 2)) * Real.exp E) := by
        rw [Real.exp_add E]; ring
    _ ≤ Real.exp 23 * (Real.exp (l ^ 4) * Real.exp (-(b / 2)) * Real.exp E) := by gcongr
    _ = Real.exp (23 + (l ^ 4 + -(b / 2) + E)) := by rw [Real.exp_add, Real.exp_add, Real.exp_add]
    _ ≤ Real.exp (-(L * l ^ 4) + (E - big)) := Real.exp_le_exp.2 (by linarith)
    _ = Real.exp (-(L * l ^ 4)) * Real.exp (E - big) := Real.exp_add _ _
    _ ≤ U * V := mul_le_mul z2 z3 (Real.exp_pos _).le hU

/-- The numbers behind `coarse_rect`. -/
theorem num_rect {U Z VB VD Vb x : ℝ} (hU : 0 ≤ U) (hZ : 0 < Z) (hD : 0 ≤ VD) (k1 : VB ≤ x * VD) (k2 : Vb ≤ VD / 10 ^ 9) :
    U * VB / Z ≤ x * (U * VD / Z) ∧ U * Vb / Z ≤ U * VD / Z / 10 ^ 8 := by
  constructor
  · calc U * VB / Z ≤ U * (x * VD) / Z := div_le_div_of_nonneg_right (mul_le_mul_of_nonneg_left k1 hU) hZ.le
      _ = x * (U * VD / Z) := by ring
  · have h : VD / 10 ^ 9 ≤ VD / 10 ^ 8 := div_le_div_of_nonneg_left hD (by norm_num) (by norm_num)
    calc U * Vb / Z ≤ U * (VD / 10 ^ 8) / Z := div_le_div_of_nonneg_right (mul_le_mul_of_nonneg_left (k2.trans h) hU) hZ.le
      _ = U * VD / Z / 10 ^ 8 := by ring

section Cover
variable {C : Type} [AddCommGroup C] [Fintype C] [DecidableEq C]

/-- The density is bounded. -/
theorem weak_le {n : Side} {F : Config (pairGroup C) n → ℝ} {R : PathData (pairGroup C)} {Cl : Clip} {p : BudgetPoint}
    {b σ c θ E M η c0 Cf Cb Cn : ℝ} {kf kb kn l0 : ℕ} (W : Weak F R Cl p b σ c θ E M η c0 Cf Cb Cn kf kb kn l0)
    (U : Config (pairGroup C) n) : F U ≤ Real.exp (E + 2 * η) * 3 := by
  have h1 := W.nums.gas
  have h2 := W.nums.rest
  have h3 := W.loops
  have h4 := gas_nonneg n b
  refine (dens_le W.dens h4 U).trans ?_
  exact mul_le_mul (Real.exp_le_exp.2 (by linarith)) (by linarith) (by linarith) (Real.exp_pos _).le

/-- The partition function is bounded. -/
theorem part_le {A : History (pairGroup C)} (hA : A.Selected) {N p : ℕ} {Cl : Clip} {b σ c θ E M η c0 Cf Cb Cn : ℝ} {kf kb kn l0 : ℕ}
    (W : Weak (A.rep N p 0).eval (A.rep N p 0).path Cl (A.rep N p 0).p b σ c θ E M η c0 Cf Cb Cn kf kb kn l0) :
    partition (pairGroup C) (A.S.side N p) (A.β N p N) ≤ 3 * Real.exp (E + 2 * η) := by
  rw [← History.partition_eq A hA N p 0 (Nat.zero_le N)]
  have h1 := integral_mono (rep_integrable hA (p := p) (Nat.zero_le N)) (integrable_const (Real.exp (E + 2 * η) * 3)) fun U =>
    weak_le W U
  rw [integral_const, probReal_univ, one_smul] at h1
  linarith

variable {J : Type} [Fintype J] {k : Fin 4 → ℕ} [∀ i, NeZero (k i)] {δ : C ≃ J × (∀ i, ZMod (k i))} {tr : Axis → C} {B : J → ZMod 2}

/-- The probability of a sector on the coarsest lattice of a history. -/
theorem prob_zero {A : History (pairGroup C)} (hA : A.Selected) (N p : ℕ) (h1 : C1 δ tr) :
    P (comp C) A N p 0 {cov δ tr B} =
      KK C (A.S.side 0 p) * WW δ tr B (A.rep N p 0).eval / partition (pairGroup C) (A.S.side N p) (A.β N p N) := by
  unfold P
  rw [UV_integral h1 (rep_integrable hA (p := p) (Nat.zero_le N)) (dens_of hA N p).gauge]; rfl

/-- **The error of the sectors is small against every sector with all components of class a**, for every cover. -/
theorem coarse_error [DecidableEq J] {A : History (pairGroup C)} (hA : A.Selected) {N p : ℕ} {Cl : Clip} {σ c θ₀ c0 Cf Cb Cn : ℝ}
    {kf kb kn l0 : ℕ} (W : WeakAt A N p Cl σ c θ₀ c0 Cf Cb Cn kf kb kn l0) (h1 : C1 δ tr) (h3 : C3 δ) (hB : ∀ j, B j = 0) :
    14 * ((A.S.period p).val : ℝ) ^ 4 * Real.exp (-(A.levels.clock.bar / 2)) ≤ P (comp C) A N p 0 {cov δ tr B} / 10 ^ 8 := by
  have hZ : 0 < partition (pairGroup C) (A.S.side N p) (A.β N p N) := partition_pos _
  have hK : 0 < KK C (A.S.side 0 p) := KK_pos
  rw [← A.side_zero p, prob_zero hA N p h1]
  exact num_err hZ hK.le (part_le hA W) (KK_low C (A.S.side 0 p)) (pair_rough W h1 h3 hB) W.nums.mass
end Cover

/-- **Every cover, also the trivial one**: for a large bar the error `14 P⁴ e^(-b/2)` of `sectors_keep` is at most `10⁻⁸` times the
probability of the sector on the coarsest lattice, if all components have class a. -/
theorem coarse_every (C : Type) [AddCommGroup C] [Fintype C] [DecidableEq C] (Cl : Clip) {σ c θ₀ : ℝ} (Cq : ℝ) (q : ℕ) (hσ : 0 < σ)
    (hc : 0 < c) (hθ : θ₀ ≤ 1/4) (hd : Cl.direct ≤ 1) :
    ∃ β₁ : ℝ, ∀ (A : History (pairGroup C)) (p : ℕ), First A Cl σ c θ₀ Cq q p → β₁ ≤ A.levels.clock.bar → ∀ N : ℕ,
      ∀ (J : Type) [Fintype J] [DecidableEq J] (k : Fin 4 → ℕ) [∀ i, NeZero (k i)] (δ : C ≃ J × (∀ i, ZMod (k i))) (tr : Axis → C),
        C1 δ tr → C3 δ → 14 * ((A.S.period p).val : ℝ) ^ 4 * Real.exp (-(A.levels.clock.bar / 2)) ≤
          P (comp C) A N p 0 {cov δ tr fun _ => 0} / 10 ^ 8 := by
  obtain ⟨c0, Cf, Cb, Cn, kf, kb, kn, l0, β₁, -, H⟩ := weak_of C Cl Cq q hσ hc hθ hd
  exact ⟨β₁, fun A p F hb N J _ _ k _ δ tr h1 h3 => coarse_error (B := fun _ => 0) F.selected (H A p F hb N) h1 h3 fun _ => rfl⟩

/-! ### The boxes (6n, 6n) and (3n, 6n) -/
section Rect
variable {m₀ m₁ q₀ q₁ : ℕ} [NeZero m₀] [NeZero m₁] [NeZero q₀] [NeZero q₁]

/-- The holonomies of the sector with `q₀ q₁` boxes (6n, 6n), all in class a. -/
abbrev holD (h₀ : m₀ = 6 * q₀) (h₁ : m₁ = 6 * q₁) : Axis → Lab (ZMod m₀ × ZMod m₁) :=
  cov (dr h₀ h₁) (sr m₀ m₁ q₀ q₁) fun _ => 0

/-- The holonomies of the sector with `2 q₀ q₁` boxes (3n, 6n), all in class a. -/
abbrev holB (h₀ : m₀ = 6 * q₀) (h₁ : m₁ = 6 * q₁) : Axis → Lab (ZMod m₀ × ZMod m₁) :=
  cov (dr (half3 h₀) h₁) (sr m₀ m₁ (2 * q₀) q₁) fun _ => 0

/-- The same boxes, but the box number 0 is in class b. -/
abbrev holb (h₀ : m₀ = 6 * q₀) (h₁ : m₁ = 6 * q₁) : Axis → Lab (ZMod m₀ × ZMod m₁) :=
  cov (dr (half3 h₀) h₁) (sr m₀ m₁ (2 * q₀) q₁) oneb

/-- The estimates for the coarsest lattice that `PairRatios.lean` uses (compare `Coarse` in `Ratios.lean`). -/
structure CoarseR (h₀ : m₀ = 6 * q₀) (h₁ : m₁ = 6 * q₁) (A : History (pairGroup (ZMod m₀ × ZMod m₁))) (N p : ℕ) : Prop where
  B_le : P (comp (ZMod m₀ × ZMod m₁)) A N p 0 {holB h₀ h₁} ≤
    (2 * Real.exp (405/100000)) ^ (q₀ * q₁) * P (comp (ZMod m₀ × ZMod m₁)) A N p 0 {holD h₀ h₁}
  b_le : P (comp (ZMod m₀ × ZMod m₁)) A N p 0 {holb h₀ h₁} ≤ P (comp (ZMod m₀ × ZMod m₁)) A N p 0 {holD h₀ h₁} / 10 ^ 8
  error : 14 * ((A.S.period p).val : ℝ) ^ 4 * Real.exp (-(A.levels.clock.bar / 2)) ≤
    P (comp (ZMod m₀ × ZMod m₁)) A N p 0 {holD h₀ h₁} / 10 ^ 8

theorem coarse_rect (h₀ : m₀ = 6 * q₀) (h₁ : m₁ = 6 * q₁) {A : History (pairGroup (ZMod m₀ × ZMod m₁))} (hA : A.Selected) {N p : ℕ}
    {Cl : Clip} {σ c θ₀ c0 Cf Cb Cn : ℝ} {kf kb kn l0 : ℕ} (W : WeakAt A N p Cl σ c θ₀ c0 Cf Cb Cn kf kb kn l0)
    (hR : Ratio σ Cl.direct c l0) : CoarseR h₀ h₁ A N p := by
  obtain ⟨k1, k2⟩ := pair_rect h₀ h₁ W hR
  have hZ : 0 < partition (pairGroup (ZMod m₀ × ZMod m₁)) (A.S.side N p) (A.β N p N) := partition_pos _
  have hK : 0 < KK (ZMod m₀ × ZMod m₁) (A.S.side 0 p) := KK_pos
  have hD := (Real.exp_pos _).le.trans (pair_rough W (B := fun _ => 0) (c1_r h₀ h₁) (c3_r h₀ h₁) fun _ => rfl)
  obtain ⟨n1, n2⟩ := num_rect hK.le hZ hD k1 k2
  have eD := prob_zero hA N p (B := fun _ => 0) (c1_r h₀ h₁)
  have eB := prob_zero hA N p (B := fun _ => 0) (c1_r (half3 h₀) h₁)
  have eb := prob_zero hA N p (B := oneb) (c1_r (half3 h₀) h₁)
  refine ⟨?_, ?_, coarse_error hA W (B := fun _ => 0) (c1_r h₀ h₁) (c3_r h₀ h₁) fun _ => rfl⟩
  · rw [eB, eD]; exact n1
  · rw [eb, eD]; exact n2

/-- **The estimates on the coarsest lattice for the two kinds of boxes**, uniformly in the depth, for all large couplings. -/
theorem coarse_pairs (h₀ : m₀ = 6 * q₀) (h₁ : m₁ = 6 * q₁) (Cl : Clip) {σ c θ₀ : ℝ} (Cq : ℝ) (q : ℕ) (hσ : 0 < σ) (hc : 0 < c)
    (hθ : θ₀ ≤ 1/4) (hd : Cl.direct ≤ 1) :
    ∃ β₁ : ℝ, ∀ (A : History (pairGroup (ZMod m₀ × ZMod m₁))) (p : ℕ), First A Cl σ c θ₀ Cq q p → β₁ ≤ A.levels.clock.bar →
      ∀ N : ℕ, CoarseR h₀ h₁ A N p := by
  obtain ⟨c0, Cf, Cb, Cn, kf, kb, kn, l0, β₁, hR, H⟩ := weak_of (ZMod m₀ × ZMod m₁) Cl Cq q hσ hc hθ hd
  exact ⟨β₁, fun A p F hb N => coarse_rect h₀ h₁ F.selected (H A p F hb N) hR⟩
end Rect
end YM.Pairs
#print axioms YM.Pairs.first_stage
#print axioms YM.Pairs.weak_of
#print axioms YM.Pairs.coarse_every
#print axioms YM.Pairs.coarse_pairs
