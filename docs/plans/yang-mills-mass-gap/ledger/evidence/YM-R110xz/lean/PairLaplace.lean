import PairQuo
import PairWeights
import PairNumbers
/-!
# YM-R110xz: the weights of the sectors on the coarsest lattice, for the group `pairGroup C`

The port of `core` in `Laplace.lean` (YM-R110x), for every cover of the cube by the copies and every choice of classes.
`K = card C`, `n` the side of the cube, `η ≤ 10⁻⁶` bounds all errors.

* `Weak`: a density with the properties `Dens` at a coupling where all errors are small (`NumsK`);
* `UK`: the main term `c0^(3 K n⁴) (gint TT / gint GG)`;  `XK`: the part with large plaquettes;
* `pair_up`, `pair_low`: (a) **all components of class a**: the weight is `2^(components) e^E UK` up to `e^(±30 η)`, from above plus `XK`;
* `pair_far`: (b) if ONE component has class b, the weight is at most `XK`;
* `pair_rough`: (d) `exp (E - bigK) ≤` the weight, for EVERY cover with all components of class a, also for the trivial cover;
* `pair_small`: `XK` is at most `10^(-9)` times each of these weights;
* `pair_core`: these statements in one theorem;
* `pair_rect`: (c) for `C = ZMod (6 q₀) × ZMod (6 q₁)`: the `2 q₀ q₁` boxes (3n, 6n) weigh at most `(2 e^.00405)^(q₀ q₁)` times the
  `q₀ q₁` boxes (6n, 6n), and at most `10^(-9)` times if one of them has class b.
-/
set_option autoImplicit false
set_option maxHeartbeats 400000
set_option linter.unusedSectionVars false
noncomputable section
namespace YM.Pairs
open MeasureTheory Set Lattice Wilson Sectors RG
open YM.Sheets (LL kD kB XX exp_21)
open YMR110x (Vx Lk Rows HaarChart mm NS sym er)
open scoped BigOperators

/-! ### The constants of the lemmas that do not mention the group -/

structure Consts (c0 Cf Cb Cn : ℝ) (kf kb kn : ℕ) : Prop where
  haar : HaarChart c0
  cf : 0 < Cf
  near : NearFlat Cf kf
  twist : NoFlat Cb kb
  cn : 0 ≤ Cn
  stab : Stab Cn kn

theorem consts_ex : ∃ (c0 Cf Cb Cn : ℝ) (kf kb kn : ℕ), Consts c0 Cf Cb Cn kf kb kn := by
  obtain ⟨c0, hch⟩ := YMR110x.haarChart
  obtain ⟨Cf, kf, hCf, hN⟩ := YMR110x.near_flat
  obtain ⟨Cb, kb, -, hNb⟩ := YMR110x.no_flat_b
  obtain ⟨Cn, kn, hCn, hS⟩ := YMR110x.stabilizer
  exact ⟨c0, Cf, Cb, Cn, kf, kb, kn, ⟨hch, hCf, hN, hNb, hCn.le, hS⟩⟩

/-! ### Numbers -/

/-- The condition on the radii of the gauge transformations. -/
theorem radii {K l : ℕ} (hK : 1 ≤ (K : ℝ)) (hl : 1 ≤ (l : ℝ)) (Cf t : ℝ) (kf : ℕ) :
    ((3 * (K * l ^ 4) : ℕ) : ℝ) * (8 * rbK K Cf kf l t) ^ 2 ≤ (4 / ((K * l : ℕ) : ℝ) ^ 2) ^ 2 * (raK K Cf kf l t / 2) ^ 2 := by
  have k0 : (K : ℝ) ≠ 0 := (by linarith : (0 : ℝ) < K).ne'
  have l0 : (l : ℝ) ≠ 0 := (by linarith : (0 : ℝ) < l).ne'
  have e : (4 / ((K * l : ℕ) : ℝ) ^ 2) ^ 2 * (raK K Cf kf l t / 2) ^ 2 = 196 * ((K : ℝ) ^ 2 * (l : ℝ) ^ 8 * rbK K Cf kf l t ^ 2) := by
    unfold raK; push_cast; field_simp <;> ring
  have e2 : ((3 * (K * l ^ 4) : ℕ) : ℝ) * (8 * rbK K Cf kf l t) ^ 2 = 192 * ((K : ℝ) * (l : ℝ) ^ 4 * rbK K Cf kf l t ^ 2) := by
    push_cast; ring
  have h1 : (K : ℝ) * (l : ℝ) ^ 4 ≤ (K : ℝ) ^ 2 * (l : ℝ) ^ 8 :=
    mul_le_mul (le_self_pow₀ hK (by norm_num)) (pow_le_pow_right₀ hl (by norm_num)) (by positivity) (by positivity)
  have h2 := mul_le_mul_of_nonneg_right h1 (sq_nonneg (rbK K Cf kf l t))
  have h3 : 0 ≤ (K : ℝ) ^ 2 * (l : ℝ) ^ 8 * rbK K Cf kf l t ^ 2 := by positivity
  rw [e, e2]
  linarith

theorem gas_nonneg (n : Side) (b : ℝ) : 0 ≤ Real.exp ((n.val : ℝ) ^ 4 * Real.exp (-(mm b ^ (1/5 : ℝ)))) - 1 := by
  have := Real.one_le_exp (by positivity : 0 ≤ (n.val : ℝ) ^ 4 * Real.exp (-(mm b ^ (1/5 : ℝ))))
  linarith

/-- The last step for `2 r` boxes against `r` boxes: `WB`, `WD` are the weights, `X` is the part with large plaquettes. -/
theorem num_BK {WB WD X EE u uB η : ℝ} {r : ℕ} (hr : 1 ≤ r) (hη : η ≤ 1 / 1000000) (hu : 0 ≤ u)
    (h1 : uB ≤ Real.exp 0.004 ^ r * u) (h2 : WB ≤ 2 ^ (2 * r) * (Real.exp (EE + 12 * η) * uB) + X)
    (h3 : 2 ^ r * (Real.exp (EE - 30 * η) * u) ≤ WD) (h4 : X ≤ WD / 10 ^ 9) :
    WB ≤ (2 * Real.exp (405/100000)) ^ r * WD := by
  have hD : 0 ≤ WD := le_trans (by positivity) h3
  obtain ⟨T, hT⟩ : ∃ T : ℝ, T = 2 ^ r * Real.exp 0.004 ^ r := ⟨_, rfl⟩
  have T1 : 1 ≤ T := by
    rw [hT]
    exact one_le_mul_of_one_le_of_one_le (one_le_pow₀ (by norm_num)) (one_le_pow₀ (Real.one_le_exp (by norm_num)))
  have T0 : 0 ≤ T := by linarith
  have a1 : 2 ^ (2 * r) * (Real.exp (EE + 12 * η) * uB) ≤ T * Real.exp (42 * η) * WD := by
    have e1 : Real.exp (EE + 12 * η) = Real.exp (42 * η) * Real.exp (EE - 30 * η) := by rw [← Real.exp_add]; congr 1; ring
    have e2 : (2 : ℝ) ^ (2 * r) = 2 ^ r * 2 ^ r := by rw [two_mul, pow_add]
    calc 2 ^ (2 * r) * (Real.exp (EE + 12 * η) * uB)
        ≤ 2 ^ (2 * r) * (Real.exp (EE + 12 * η) * (Real.exp 0.004 ^ r * u)) :=
          mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left h1 (Real.exp_pos _).le) (by positivity)
      _ = T * Real.exp (42 * η) * (2 ^ r * (Real.exp (EE - 30 * η) * u)) := by rw [e1, e2, hT]; ring
      _ ≤ T * Real.exp (42 * η) * WD := mul_le_mul_of_nonneg_left h3 (mul_nonneg T0 (Real.exp_pos _).le)
  have b2 : Real.exp (42 * η) + 8/1000000 ≤ Real.exp (5/100000) := by
    have c1 : Real.exp (42 * η) ≤ Real.exp (42/1000000) := Real.exp_le_exp.2 (by linarith)
    have c2 : Real.exp (5/100000) = Real.exp (42/1000000) * Real.exp (8/1000000) := by rw [← Real.exp_add]; norm_num
    have c3 := Real.add_one_le_exp (8/1000000 : ℝ)
    have c4 : 1 ≤ Real.exp (42/1000000) := Real.one_le_exp (by norm_num)
    have c5 := mul_le_mul_of_nonneg_left c3 (Real.exp_pos (42/1000000)).le
    rw [← c2] at c5
    linarith
  have a2 : T * Real.exp (42 * η) + 1 / 10 ^ 9 ≤ (2 * Real.exp (405/100000)) ^ r := by
    have e : (2 * Real.exp (405/100000)) ^ r = T * Real.exp (5/100000) ^ r := by
      rw [show Real.exp (405/100000) = Real.exp 0.004 * Real.exp (5/100000) by rw [← Real.exp_add]; norm_num, hT, mul_pow, mul_pow]
      ring
    have b1 : Real.exp (5/100000) ≤ Real.exp (5/100000) ^ r := le_self_pow₀ (Real.one_le_exp (by norm_num)) (by omega)
    have b3 := mul_le_mul_of_nonneg_left (b2.trans b1) T0
    rw [e]
    have b4 : (1 : ℝ) / 10 ^ 9 ≤ 8/1000000 := by norm_num
    linarith
  have a3 := mul_le_mul_of_nonneg_right a2 hD
  linarith

/-! ### The weights -/
section Core
variable {C : Type} [AddCommGroup C] [Fintype C] [DecidableEq C] {n : Side}

theorem coeff_sum {G : Gauge} {R : PathData G} {Cl : Clip} {σ A Λ : ℝ} (hR : R.Bounds Cl σ A Λ) (Q : PlaqAxes) :
    ∑' m, |(rowsOf R (rows_sum hR)).c Q m| ≤ A := by
  refine le_trans ((rows_sum hR Q).tsum_le_tsum (fun m => ?_) (hR.rows Q).2.1) (hR.rows Q).2.2
  exact le_mul_of_one_le_right (abs_nonneg _) (Real.one_le_exp (mul_nonneg hR.width.le (Nat.cast_nonneg _)))

/-- A density of the coarsest lattice with `n` sites per side, at a coupling `b` for which all errors are at most `η`. -/
structure Weak (F : Config (pairGroup C) n → ℝ) (R : PathData (pairGroup C)) (Cl : Clip) (p : BudgetPoint)
    (b σ A θ E M η c0 Cf Cb Cn : ℝ) (kf kb kn l0 : ℕ) : Prop where
  consts : Consts c0 Cf Cb Cn kf kb kn
  dens : Dens F R Cl p b σ A (2 * mm b ^ θ) E ((n.val : ℝ) ^ 4 * b ^ (-(11/10) : ℝ))
    (Real.exp ((n.val : ℝ) ^ 4 * Real.exp (-(mm b ^ (1/5 : ℝ)))) - 1)
  direct : Cl.direct ≤ 1
  eta0 : 0 ≤ η
  eta1 : η ≤ 1 / 1000000
  nums : NumsK (Fintype.card C) η c0 Cf Cb Cn Cl.direct Cl.linear σ A θ M kf kb kn l0 b n.val p.threshold

/-- The part of the weights with large plaquettes. -/
def XK (n : Side) (p : BudgetPoint) (Cl : Clip) (b A θ E : ℝ) : ℝ :=
  XX n p Cl b A (2 * mm b ^ θ) E ((n.val : ℝ) ^ 4 * b ^ (-(11/10) : ℝ))
    (Real.exp ((n.val : ℝ) ^ 4 * Real.exp (-(mm b ^ (1/5 : ℝ)))) - 1)

/-- The main term, without `e^E` and the factors 2: the constant of Haar measure and the quotient of the Gaussian integrals. -/
def UK (K : ℕ) (n : Side) (P : Type) [Fintype P] (k : Fin 4 → ℕ) [∀ i, NeZero (k i)] (R : Rows) (c0 lam b : ℝ) : ℝ :=
  c0 ^ (3 * (K * n.val ^ 4)) * quo P (LL n k) R lam (b / (2 * (K : ℝ)))

variable {F : Config (pairGroup C) n → ℝ} {R : PathData (pairGroup C)} {Cl : Clip} {p : BudgetPoint}
  {b σ A θ E M η c0 Cf Cb Cn : ℝ} {kf kb kn l0 : ℕ} (W : Weak F R Cl p b σ A θ E M η c0 Cf Cb Cn kf kb kn l0)

/-- The rows of the averaged action. -/
abbrev Weak.rows : Rows := rowsOf R (rows_sum W.dens.bounds)

include W

theorem Weak.b_pos : 0 < b := by linarith [W.nums.b_one]
theorem Weak.l_ge : (1 : ℝ) ≤ n.val := by exact_mod_cast W.nums.l_one
theorem Weak.side_pos : 0 < Fintype.card C * n.val :=
  Nat.mul_pos Fintype.card_pos (Nat.lt_of_lt_of_le Nat.zero_lt_one W.nums.l_one)

theorem Weak.loops : (Fintype.card (Site n) : ℝ) * PathData.loopsPrice p b A (2 * mm b ^ θ) ≤ η := by
  have hs : (Fintype.card (Site n) : ℝ) = (n.val : ℝ) ^ 4 := by rw [site_card]; push_cast; rfl
  rw [hs]; exact W.nums.loops

variable {P : Type} [Fintype P] [DecidableEq P] {k : Fin 4 → ℕ} [∀ i, NeZero (k i)]
variable {δ : C ≃ P × (∀ i, ZMod (k i))} {tr : Axis → C} {B : P → ZMod 2}

/-- **(a), from above.** -/
theorem pair_up (h1 : C1 δ tr) (h3 : C3 δ) (hB : ∀ p, B p = 0) :
    WW δ tr B F ≤ 2 ^ Fintype.card P * (Real.exp (E + 12 * η) * UK (Fintype.card C) n P k W.rows c0 Cl.direct b) +
      XK n p Cl b A θ E := by
  have H := W.nums
  have hK1 := one_le_card C
  have hl1 := W.l_ge
  have t0 := p.threshold_pos
  have hη0 := W.eta0
  have hη1 := W.eta1
  have hloops := W.loops
  have hCf := W.consts.cf
  have cV : Fintype.card (Vx P (LL n k)) = Fintype.card C * n.val ^ 4 := card_cover (δ := δ)
  have cVr : ((Fintype.card (Vx P (LL n k)) : ℕ) : ℝ) = (Fintype.card C : ℝ) * (n.val : ℝ) ^ 4 := by rw [cV]; push_cast; ring
  have cV3 : Fintype.card (Vx P (LL n k) × Fin 3) = 3 * (Fintype.card C * n.val ^ 4) := by
    rw [Fintype.card_prod, cV, Fintype.card_fin]; ring
  have rb0 : 0 < rbK (Fintype.card C) Cf kf n.val p.threshold := by
    have h : (0 : ℝ) < ((Fintype.card C * n.val : ℕ) : ℝ) := by exact_mod_cast W.side_pos
    have h' := card_pos' C
    unfold rbK; positivity
  have ra0 : 0 ≤ raK (Fintype.card C) Cf kf n.val p.threshold := by unfold raK; positivity
  have w := WW_up (B := B) W.dens W.b_pos W.direct (gas_nonneg n b) W.consts.haar W.consts.cf W.consts.near
    (bK := b / (2 * (Fintype.card C : ℝ))) rfl h1 h3 hB W.side_pos (side_le (n := n) (δ := δ)) H.flat
    (r₁ := raK (Fintype.card C) Cf kf n.val p.threshold) (r₂ := rbK (Fintype.card C) Cf kf n.val p.threshold) rfl ra0 H.rad
    (by rw [cV3]; exact radii hK1 hl1 Cf p.threshold kf) hη0 (by linarith) H.rest
    (by
      unfold price
      rw [cVr]
      linarith [H.cubB])
    (by
      unfold er
      rw [cVr]
      exact H.orbB)
    (by rw [cVr]; exact H.denB) (by rw [cV3]; exact H.tailB)
  rw [cV] at w
  exact w

/-- **(a), from below.** -/
theorem pair_low (h1 : C1 δ tr) (h3 : C3 δ) (hB : ∀ p, B p = 0) :
    2 ^ Fintype.card P * (Real.exp (E - 30 * η) * UK (Fintype.card C) n P k W.rows c0 Cl.direct b) ≤ WW δ tr B F := by
  have H := W.nums
  have t0 := p.threshold_pos
  have hη0 := W.eta0
  have hη1 := W.eta1
  have hloops := W.loops
  have cV : Fintype.card (Vx P (LL n k)) = Fintype.card C * n.val ^ 4 := card_cover (δ := δ)
  have cVr : ((Fintype.card (Vx P (LL n k)) : ℕ) : ℝ) = (Fintype.card C : ℝ) * (n.val : ℝ) ^ 4 := by rw [cV]; push_cast; ring
  have cL : ((Fintype.card (Lk P (LL n k)) : ℕ) : ℝ) = 4 * ((Fintype.card C : ℝ) * (n.val : ℝ) ^ 4) := by
    rw [YMR110x.card_Lk, cV]; push_cast; ring
  have cL3 : Fintype.card (Lk P (LL n k) × Fin 3) = 12 * (Fintype.card C * n.val ^ 4) := by
    rw [Fintype.card_prod, YMR110x.card_Lk, cV, Fintype.card_fin]; ring
  have w := WW_low (B := B) W.dens W.b_pos W.direct W.consts.haar W.consts.cn W.consts.stab
    (bK := b / (2 * (Fintype.card C : ℝ))) rfl h1 h3 hB W.side_pos (side_le (n := n) (δ := δ)) (r := p.threshold / 20)
    (by positivity) H.stab H.radD (by linarith) hη0 (by linarith) H.rest
    (by
      unfold price
      rw [cVr]
      linarith [H.cubD])
    (by
      unfold er
      rw [cVr]
      exact H.orbD)
    (by rw [cL]; exact H.denD) (by rw [cL3]; exact H.tailD)
  rw [cV] at w
  exact w

/-- **(b)** If one component has class b, only fields with a large plaquette are left. -/
theorem pair_far (h1 : C1 δ tr) (h3 : C3 δ) {q : P} (hq : B q = 1) : WW δ tr B F ≤ XK n p Cl b A θ E :=
  WW_far W.dens (gas_nonneg n b) fun V =>
    no_calm_b W.consts.twist h1 h3 (side_le (n := n) (δ := δ)) p.threshold_pos.le W.nums.twist hq V

/-- The main term is not too small, for every cover. -/
theorem UK_low (δ : C ≃ P × (∀ i, ZMod (k i))) :
    Real.exp (-bigK (Fintype.card C) c0 A b n.val) ≤ UK (Fintype.card C) n P k W.rows c0 Cl.direct b := by
  have H := W.nums
  have hc0 := W.consts.haar.1
  have hΛ : (1 : ℝ) ≤ ((Fintype.card C * n.val : ℕ) : ℝ) := by exact_mod_cast Nat.succ_le_of_lt W.side_pos
  have cV : Fintype.card (Vx P (LL n k)) = Fintype.card C * n.val ^ 4 := card_cover (δ := δ)
  have cVr : ((Fintype.card (Vx P (LL n k)) : ℕ) : ℝ) = (Fintype.card C : ℝ) * (n.val : ℝ) ^ 4 := by rw [cV]; push_cast; ring
  have hlow := quo_low (P := P) (L := LL n k) W.rows (coeff_sum W.dens.bounds) Cl.quadratic_pos W.direct (one_le_card C) H.b_card
    hΛ (fun i => by exact_mod_cast side_le (n := n) (δ := δ) i)
  rw [cVr] at hlow
  have a2 : Real.exp (-|Real.log c0|) ≤ c0 := by
    calc Real.exp (-|Real.log c0|) ≤ Real.exp (Real.log c0) := Real.exp_le_exp.2 (neg_abs_le _)
      _ = c0 := Real.exp_log hc0
  have a1 : Real.exp (-((Fintype.card C : ℝ) * (n.val : ℝ) ^ 4 * (3 * |Real.log c0|))) ≤ c0 ^ (3 * (Fintype.card C * n.val ^ 4)) := by
    calc Real.exp (-((Fintype.card C : ℝ) * (n.val : ℝ) ^ 4 * (3 * |Real.log c0|)))
        = Real.exp (-|Real.log c0|) ^ (3 * (Fintype.card C * n.val ^ 4)) := by
          rw [← Real.exp_nat_mul]; congr 1; push_cast; ring
      _ ≤ c0 ^ (3 * (Fintype.card C * n.val ^ 4)) := pow_le_pow_left₀ (Real.exp_pos _).le a2 _
  have a3 := mul_le_mul a1 hlow (Real.exp_pos _).le (pow_pos hc0 _).le
  refine le_trans (le_of_eq ?_) a3
  rw [← Real.exp_add]; congr 1
  unfold bigK; push_cast; ring

/-- The part with large plaquettes is small, in terms of the numbers. -/
theorem XK_small {u WD : ℝ} (hu : Real.exp (-bigK (Fintype.card C) c0 A b n.val) ≤ u)
    (h3 : 2 * (Real.exp (E - 30 * η) * u) ≤ WD) : XK n p Cl b A θ E ≤ WD / 10 ^ 9 := by
  have H := W.nums
  have hS := W.loops
  have hη0 := W.eta0
  have hη1 := W.eta1
  have a1 : XK n p Cl b A θ E ≤ Real.exp (E - 30 * η + -bigK (Fintype.card C) c0 A b n.val + -21) * 2 := by
    unfold XK XX
    refine mul_le_mul (Real.exp_le_exp.2 ?_) H.gas (gas_nonneg n b) (Real.exp_pos _).le
    have h1 := H.rest
    have h2 := H.far
    linarith
  rw [Real.exp_add, Real.exp_add] at a1
  have a2 := exp_21
  have a3 : Real.exp (E - 30 * η) * Real.exp (-bigK (Fintype.card C) c0 A b n.val) ≤ Real.exp (E - 30 * η) * u :=
    mul_le_mul_of_nonneg_left hu (Real.exp_pos _).le
  have a4 : 0 ≤ Real.exp (E - 30 * η) * u := le_trans (by positivity) a3
  calc XK n p Cl b A θ E
      ≤ Real.exp (E - 30 * η) * Real.exp (-bigK (Fintype.card C) c0 A b n.val) * Real.exp (-21) * 2 := a1
    _ ≤ Real.exp (E - 30 * η) * u * (1 / 10 ^ 9) * 2 :=
        mul_le_mul_of_nonneg_right (mul_le_mul a3 a2 (Real.exp_pos _).le a4) zero_le_two
    _ = 2 * (Real.exp (E - 30 * η) * u) / 10 ^ 9 := by ring
    _ ≤ WD / 10 ^ 9 := div_le_div_of_nonneg_right h3 (by positivity)

/-- The part with large plaquettes is small against the weight of every sector with all components of class a. -/
theorem pair_small (h1 : C1 δ tr) (h3 : C3 δ) (hB : ∀ p, B p = 0) : XK n p Cl b A θ E ≤ WW δ tr B F / 10 ^ 9 := by
  have hu := UK_low W δ
  refine XK_small W hu (le_trans ?_ (pair_low W h1 h3 hB))
  exact mul_le_mul_of_nonneg_right (two_le_pow (δ := δ)) (mul_nonneg (Real.exp_pos _).le ((Real.exp_pos _).le.trans hu))

/-- **(d)** The rough lower bound for every cover with all components of class a. -/
theorem pair_rough (h1 : C1 δ tr) (h3 : C3 δ) (hB : ∀ p, B p = 0) :
    Real.exp (E - bigK (Fintype.card C) c0 A b n.val) ≤ WW δ tr B F := by
  have hη0 := W.eta0
  have hη1 := W.eta1
  refine le_trans ?_ (pair_low W h1 h3 hB)
  have a1 := mul_le_mul_of_nonneg_left (UK_low W δ) (Real.exp_pos (E - 30 * η)).le
  have a2 : Real.exp (E - bigK (Fintype.card C) c0 A b n.val) =
      Real.exp (30 * η) * (Real.exp (E - 30 * η) * Real.exp (-bigK (Fintype.card C) c0 A b n.val)) := by
    rw [← Real.exp_add, ← Real.exp_add]; congr 1; ring
  have a3 : Real.exp (30 * η) ≤ 2 := by
    have b1 : Real.exp (30 * η) ≤ Real.exp (1/2) := Real.exp_le_exp.2 (by linarith)
    have b2 : Real.exp (1/2) ^ 2 = Real.exp 1 := by rw [← Real.exp_nat_mul]; norm_num
    have b3 := Real.exp_one_lt_d9
    have b4 := Real.exp_pos (1/2)
    nlinarith
  rw [a2]
  exact mul_le_mul (a3.trans (two_le_pow (δ := δ))) a1 (by positivity) (by positivity)

/-- **The weights of the sectors on the coarsest lattice**, for every cover: (a) and (d) if all components have class a, (b) if one
component has class b. -/
theorem pair_core :
    (∀ (P : Type) [Fintype P] [DecidableEq P] (k : Fin 4 → ℕ) [∀ i, NeZero (k i)] (δ : C ≃ P × (∀ i, ZMod (k i))) (tr : Axis → C),
      C1 δ tr → C3 δ →
        2 ^ Fintype.card P * (Real.exp (E - 30 * η) * UK (Fintype.card C) n P k W.rows c0 Cl.direct b) ≤ WW δ tr (fun _ => 0) F ∧
        WW δ tr (fun _ => 0) F ≤
          2 ^ Fintype.card P * (Real.exp (E + 12 * η) * UK (Fintype.card C) n P k W.rows c0 Cl.direct b) + XK n p Cl b A θ E ∧
        Real.exp (E - bigK (Fintype.card C) c0 A b n.val) ≤ WW δ tr (fun _ => 0) F ∧
        XK n p Cl b A θ E ≤ WW δ tr (fun _ => 0) F / 10 ^ 9) ∧
    ∀ (P : Type) [Fintype P] [DecidableEq P] (k : Fin 4 → ℕ) [∀ i, NeZero (k i)] (δ : C ≃ P × (∀ i, ZMod (k i))) (tr : Axis → C)
      (B : P → ZMod 2) (q : P), C1 δ tr → C3 δ → B q = 1 → WW δ tr B F ≤ XK n p Cl b A θ E :=
  ⟨fun _ _ _ _ _ _ _ h1 h3 => ⟨pair_low W h1 h3 fun _ => rfl, pair_up W h1 h3 fun _ => rfl, pair_rough W h1 h3 fun _ => rfl,
    pair_small W h1 h3 fun _ => rfl⟩, fun _ _ _ _ _ _ _ _ _ h1 h3 hq => pair_far W h1 h3 hq⟩
end Core

/-! ### The boxes (6n, 6n) and (3n, 6n) -/
section Rect

/-- Only the component 0 has class b. -/
def oneb {P : Type} [Zero P] [DecidableEq P] : P → ZMod 2 := fun p => if p = 0 then 1 else 0
theorem oneb_zero {P : Type} [Zero P] [DecidableEq P] : oneb (0 : P) = 1 := if_pos rfl

instance twice_ne (q : ℕ) [NeZero q] : NeZero (2 * q) := ⟨mul_ne_zero two_ne_zero (NeZero.ne q)⟩

theorem half3 {m q : ℕ} (h : m = 6 * q) : m = 3 * (2 * q) := by omega

variable {m₀ m₁ q₀ q₁ : ℕ} [NeZero m₀] [NeZero m₁] [NeZero q₀] [NeZero q₁] {n : Side}
variable {F : Config (pairGroup (ZMod m₀ × ZMod m₁)) n → ℝ} {R : PathData (pairGroup (ZMod m₀ × ZMod m₁))} {Cl : Clip}
  {p : BudgetPoint} {b σ A θ E M η c0 Cf Cb Cn : ℝ} {kf kb kn l0 : ℕ}

/-- **(c)** The boxes of half the length against the boxes (6n, 6n): `B` with all components of class a, `b` with one component of
class b. -/
theorem pair_rect (h₀ : m₀ = 6 * q₀) (h₁ : m₁ = 6 * q₁) (W : Weak F R Cl p b σ A θ E M η c0 Cf Cb Cn kf kb kn l0)
    (hR : Ratio σ Cl.direct A l0) :
    WW (dr (half3 h₀) h₁) (sr m₀ m₁ (2 * q₀) q₁) (fun _ => 0) F ≤
        (2 * Real.exp (405/100000)) ^ (q₀ * q₁) * WW (dr h₀ h₁) (sr m₀ m₁ q₀ q₁) (fun _ => 0) F ∧
      WW (dr (half3 h₀) h₁) (sr m₀ m₁ (2 * q₀) q₁) oneb F ≤ WW (dr h₀ h₁) (sr m₀ m₁ q₀ q₁) (fun _ => 0) F / 10 ^ 9 := by
  have hb0 := W.b_pos
  have hK := card_pos' (ZMod m₀ × ZMod m₁)
  have hβ : 0 < b / (2 * (Fintype.card (ZMod m₀ × ZMod m₁) : ℝ)) := by positivity
  have hr : 1 ≤ q₀ * q₁ :=
    Nat.succ_le_of_lt (Nat.mul_pos (Nat.pos_of_ne_zero (NeZero.ne q₀)) (Nat.pos_of_ne_zero (NeZero.ne q₁)))
  have cD : Fintype.card (ZMod q₀ × ZMod q₁) = q₀ * q₁ := by rw [Fintype.card_prod, ZMod.card, ZMod.card]
  have cB : Fintype.card (ZMod (2 * q₀) × ZMod q₁) = 2 * (q₀ * q₁) := by
    rw [Fintype.card_prod, ZMod.card, ZMod.card, mul_assoc]
  have upB := pair_up W (B := fun _ => 0) (c1_r (half3 h₀) h₁) (c3_r (half3 h₀) h₁) fun _ => rfl
  have lowD := pair_low W (B := fun _ => 0) (c1_r h₀ h₁) (c3_r h₀ h₁) fun _ => rfl
  have smD := pair_small W (B := fun _ => 0) (c1_r h₀ h₁) (c3_r h₀ h₁) fun _ => rfl
  have farb := pair_far W (B := oneb) (c1_r (half3 h₀) h₁) (c3_r (half3 h₀) h₁) oneb_zero
  rw [cB] at upB
  rw [cD] at lowD
  have hc0 := pow_pos W.consts.haar.1 (3 * (Fintype.card (ZMod m₀ × ZMod m₁) * n.val ^ 4))
  have hq := hR n W.nums.l_large W.rows (adm_of W.dens.bounds) _ hβ
  have hq' := quo_ratio (P := ZMod (2 * q₀) × ZMod q₁) (P' := ZMod q₀ × ZMod q₁) (n := n) W.rows hβ Cl.quadratic_pos W.direct hq cB cD
  have hu := (Real.exp_pos _).le.trans (UK_low W (dr h₀ h₁))
  have hu1 : UK (Fintype.card (ZMod m₀ × ZMod m₁)) n (ZMod (2 * q₀) × ZMod q₁) (kr 3 6) W.rows c0 Cl.direct b ≤
      Real.exp 0.004 ^ (q₀ * q₁) * UK (Fintype.card (ZMod m₀ × ZMod m₁)) n (ZMod q₀ × ZMod q₁) (kr 6 6) W.rows c0 Cl.direct b := by
    unfold UK
    refine (mul_le_mul_of_nonneg_left hq' hc0.le).trans (le_of_eq ?_)
    ring
  exact ⟨num_BK hr W.eta1 hu hu1 upB lowD smD, farb.trans smD⟩
end Rect
end YM.Pairs
#print axioms YM.Pairs.consts_ex
#print axioms YM.Pairs.pair_core
#print axioms YM.Pairs.pair_rect
