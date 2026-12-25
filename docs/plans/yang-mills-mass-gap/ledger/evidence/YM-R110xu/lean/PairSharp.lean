import PairRatios
import GridTwo
/-!
# YM-R110xu, part 4: two boxes against one box on the finest lattice, with the main term kept

YM-R110xz compares `2 r` boxes (3n, 6n) with `r` boxes (6n, 6n) up to a factor `e^.0041`.  Here all errors are made smaller than any given
`d > 0`, and the main term is kept.  For boxes of `a = 3q` by `c = 6p` cubes and of `b = 6q` by `c` cubes, on the finest lattice of every
selected history with a large bar, for every depth:

    Z_a(a, c)² = 2 e^S Z_a(b, c)  up to a factor e^(±d),   3 e^(-3πq) ≤ S ≤ 100 p e^(-3πq),   Z_b ≤ d Z_a  for both boxes.

* `Near d x y`: `x` and `y` are equal up to the factor `e^d`;
* `csmall`: the conditions `NumsK` with a smaller constant of Haar measure make the part with large plaquettes and the error of
  `sectors_keep` smaller by a factor `e^(-κ)`; nothing in YM-R110xz has to be proved again;
* `cover_finest`: one cover by boxes of one kind;
* **`pair_sharp`**: the statement above.
-/
set_option autoImplicit false
set_option maxHeartbeats 400000
set_option linter.unusedSectionVars false
noncomputable section
namespace YM.Pairs
open MeasureTheory Set Lattice Wilson Sectors RG
open YM.Sheets (LL XX exp_21)
open YMR110x (Z bx Z_pos mm NS Rows sym)
open scoped BigOperators

/-! ### Equal up to a factor -/

/-- `x` and `y` are equal up to the factor `e^d`. -/
def Near (d x y : ℝ) : Prop := x ≤ Real.exp d * y ∧ y ≤ Real.exp d * x

theorem Near.symm {d x y : ℝ} (h : Near d x y) : Near d y x := ⟨h.2, h.1⟩

theorem Near.trans {d d' x y z : ℝ} (h : Near d x y) (h' : Near d' y z) : Near (d + d') x z := by
  have e : Real.exp (d + d') = Real.exp d * Real.exp d' := Real.exp_add d d'
  constructor
  · calc x ≤ Real.exp d * y := h.1
      _ ≤ Real.exp d * (Real.exp d' * z) := mul_le_mul_of_nonneg_left h'.1 (Real.exp_pos _).le
      _ = Real.exp (d + d') * z := by rw [e]; ring
  · calc z ≤ Real.exp d' * y := h'.2
      _ ≤ Real.exp d' * (Real.exp d * x) := mul_le_mul_of_nonneg_left h.2 (Real.exp_pos _).le
      _ = Real.exp (d + d') * x := by rw [e]; ring

theorem Near.scale {d x y c : ℝ} (h : Near d x y) (hc : 0 ≤ c) : Near d (c * x) (c * y) := by
  constructor
  · calc c * x ≤ c * (Real.exp d * y) := mul_le_mul_of_nonneg_left h.1 hc
      _ = Real.exp d * (c * y) := by ring
  · calc c * y ≤ c * (Real.exp d * x) := mul_le_mul_of_nonneg_left h.2 hc
      _ = Real.exp d * (c * x) := by ring

theorem Near.mono {d d' x y : ℝ} (h : Near d x y) (hx : 0 ≤ x) (hy : 0 ≤ y) (hd : d ≤ d') : Near d' x y :=
  ⟨h.1.trans (mul_le_mul_of_nonneg_right (Real.exp_le_exp.2 hd) hy),
    h.2.trans (mul_le_mul_of_nonneg_right (Real.exp_le_exp.2 hd) hx)⟩

/-- The r-th root. -/
theorem Near.root {d x y : ℝ} {r : ℕ} (h : Near d (x ^ r) (y ^ r)) (hr : r ≠ 0) (hd : 0 ≤ d) (hx : 0 ≤ x) (hy : 0 ≤ y) :
    Near d x y := by
  have e1 : Real.exp d ≤ Real.exp d ^ r := le_self_pow₀ (Real.one_le_exp hd) hr
  have key : ∀ u v : ℝ, 0 ≤ v → u ^ r ≤ Real.exp d * v ^ r → u ≤ Real.exp d * v := fun u v hv h => by
    refine le_of_pow_le_pow_left₀ hr (mul_nonneg (Real.exp_pos _).le hv) ?_
    rw [mul_pow]
    exact h.trans (mul_le_mul_of_nonneg_right e1 (pow_nonneg hv r))
  exact ⟨key x y hy h.1, key y x hx h.2⟩

theorem Near.log {d x y : ℝ} (h : Near d x y) (hx : 0 < x) (hy : 0 < y) : |Real.log x - Real.log y| ≤ d := by
  have a := Real.log_le_log hx h.1
  have b := Real.log_le_log hy h.2
  rw [Real.log_mul (Real.exp_pos _).ne' hy.ne', Real.log_exp] at a
  rw [Real.log_mul (Real.exp_pos _).ne' hx.ne', Real.log_exp] at b
  exact abs_le.2 ⟨by linarith, by linarith⟩

/-- `1 ≤ (1 + 2κ)(1 - κ)` for `0 ≤ κ ≤ 1/2`. -/
theorem undo {W κ : ℝ} (hW : 0 ≤ W) (hκ : 0 ≤ κ) (hκ1 : κ ≤ 1/2) : W ≤ (1 + 2 * κ) * ((1 - κ) * W) := by
  have h := mul_nonneg hW (mul_nonneg hκ (by linarith : 0 ≤ 1 - 2 * κ))
  have e : (1 + 2 * κ) * ((1 - κ) * W) = W + W * (κ * (1 - 2 * κ)) := by ring
  rw [e]; linarith

/-- A small relative error. -/
theorem near_of_abs {x y κ : ℝ} (hx : 0 ≤ x) (hκ : 0 ≤ κ) (hκ1 : κ ≤ 1/2) (h : |x - y| ≤ κ * x) : Near (2 * κ) x y := by
  have a := abs_le.1 h
  have e1 : 1 + 2 * κ ≤ Real.exp (2 * κ) := by linarith [Real.add_one_le_exp (2 * κ)]
  have h0 : 0 ≤ (1 - κ) * x := mul_nonneg (by linarith) hx
  have h1 : (1 - κ) * x ≤ y := by linarith [a.2]
  have hy : 0 ≤ y := h0.trans h1
  constructor
  · exact (undo hx hκ hκ1).trans ((mul_le_mul_of_nonneg_left h1 (by linarith)).trans (mul_le_mul_of_nonneg_right e1 hy))
  · have h2 : y ≤ (1 + 2 * κ) * x := by linarith [a.1, mul_nonneg hκ hx]
    exact h2.trans (mul_le_mul_of_nonneg_right e1 hx)

/-! ### Real numbers -/

/-- From `pair_low`, `pair_up` and a small part with large plaquettes. -/
theorem near_weight {W X E U η κ : ℝ} {c : ℕ} (hη : 0 ≤ η) (hκ : 0 ≤ κ) (hκ1 : κ ≤ 1/2) (hU : 0 ≤ U)
    (low : 2 ^ c * (Real.exp (E - 30 * η) * U) ≤ W) (up : W ≤ 2 ^ c * (Real.exp (E + 12 * η) * U) + X) (hX : X ≤ κ * W) :
    Near (30 * η + 2 * κ) W (2 ^ c * (Real.exp E * U)) := by
  obtain ⟨V, hV⟩ : ∃ V : ℝ, V = 2 ^ c * (Real.exp E * U) := ⟨_, rfl⟩
  have hV0 : 0 ≤ V := by rw [hV]; positivity
  have low' : Real.exp (-(30 * η)) * V ≤ W := by
    refine le_trans (le_of_eq ?_) low
    rw [hV, sub_eq_add_neg, Real.exp_add]; ring
  have up' : W ≤ Real.exp (12 * η) * V + X := by
    refine up.trans (le_of_eq ?_)
    rw [hV, Real.exp_add]; ring
  have hW : 0 ≤ W := le_trans (mul_nonneg (Real.exp_pos _).le hV0) low'
  have e1 : 1 + 2 * κ ≤ Real.exp (2 * κ) := by linarith [Real.add_one_le_exp (2 * κ)]
  rw [← hV]
  constructor
  · have h1 : (1 - κ) * W ≤ Real.exp (12 * η) * V := by linarith
    have h3 : Real.exp (2 * κ) * Real.exp (12 * η) ≤ Real.exp (30 * η + 2 * κ) := by
      rw [← Real.exp_add]; exact Real.exp_le_exp.2 (by linarith)
    calc W ≤ (1 + 2 * κ) * ((1 - κ) * W) := undo hW hκ hκ1
      _ ≤ Real.exp (2 * κ) * (Real.exp (12 * η) * V) := mul_le_mul e1 h1 (mul_nonneg (by linarith) hW) (Real.exp_pos _).le
      _ = Real.exp (2 * κ) * Real.exp (12 * η) * V := by ring
      _ ≤ Real.exp (30 * η + 2 * κ) * V := mul_le_mul_of_nonneg_right h3 hV0
  · have h1 : V ≤ Real.exp (30 * η) * W := by
      have h2 := mul_le_mul_of_nonneg_left low' (Real.exp_pos (30 * η)).le
      rwa [← mul_assoc, ← Real.exp_add, add_neg_cancel, Real.exp_zero, one_mul] at h2
    exact h1.trans (mul_le_mul_of_nonneg_right (Real.exp_le_exp.2 (by linarith)) hW)

/-- `2 r` short boxes against `r` long boxes: the common factors drop out and the r-th root is taken. -/
theorem root_two {d y u E Us Ul S zs zl : ℝ} {r : ℕ} (hr : r ≠ 0) (hy : 0 < y) (hd : 0 ≤ d) (hl : 0 ≤ zl)
    (hU : Us = Real.exp S ^ r * Ul)
    (n1 : Near d (y * zs ^ (2 * r)) (u * (2 ^ (2 * r) * (E * Us)))) (n2 : Near d (y * zl ^ r) (u * (2 ^ r * (E * Ul)))) :
    Near (2 * d) (zs ^ 2) (2 * Real.exp S * zl) := by
  have h1 := n2.symm.scale (by positivity : 0 ≤ (2 * Real.exp S) ^ r)
  have e1 : (2 * Real.exp S) ^ r * (u * (2 ^ r * (E * Ul))) = u * (2 ^ (2 * r) * (E * Us)) := by
    rw [hU, mul_pow, two_mul r, pow_add]; ring
  rw [e1] at h1
  have h2 := (n1.trans h1).scale (inv_nonneg.2 hy.le)
  have hy1 : y⁻¹ * y = 1 := inv_mul_cancel₀ hy.ne'
  have e2 : y⁻¹ * (y * zs ^ (2 * r)) = (zs ^ 2) ^ r := by
    rw [← mul_assoc, hy1, one_mul, pow_mul]
  have e3 : y⁻¹ * ((2 * Real.exp S) ^ r * (y * zl ^ r)) = (2 * Real.exp S * zl) ^ r := by
    calc y⁻¹ * ((2 * Real.exp S) ^ r * (y * zl ^ r)) = y⁻¹ * y * ((2 * Real.exp S) ^ r * zl ^ r) := by ring
      _ = (2 * Real.exp S * zl) ^ r := by rw [hy1, one_mul, ← mul_pow]
  rw [e2, e3] at h2
  have h3 := h2.root hr (by linarith) (by positivity) (by positivity)
  rwa [← two_mul] at h3

/-! ### A smaller constant of Haar measure -/

/-- A smaller constant of Haar measure.  In `NumsK` the constant occurs only in `bigK`, as `|log c0|`. -/
def csmall (c0 κ : ℝ) : ℝ := Real.exp (-(|Real.log c0| + κ))

theorem bigK_small {K : ℕ} (c0 c b : ℝ) {κ : ℝ} {l : ℕ} (hK : 1 ≤ (K : ℝ)) (hl : 1 ≤ (l : ℝ)) (hκ : 0 ≤ κ) :
    bigK K c0 c b l + κ ≤ bigK K (csmall c0 κ) c b l := by
  have e : |Real.log (csmall c0 κ)| = |Real.log c0| + κ := by
    unfold csmall
    rw [Real.log_exp, abs_neg, abs_of_nonneg (add_nonneg (abs_nonneg _) hκ)]
  have h1 : 1 ≤ (K : ℝ) * (l : ℝ) ^ 4 := one_le_mul_of_one_le_of_one_le hK (one_le_pow₀ hl)
  have h2 := mul_le_mul_of_nonneg_right h1 hκ
  have h3 : bigK K (csmall c0 κ) c b l = bigK K c0 c b l + 3 * ((K : ℝ) * (l : ℝ) ^ 4 * κ) := by
    unfold bigK
    rw [e]; ring
  rw [h3]
  linarith

section Core
variable {C : Type} [AddCommGroup C] [Fintype C] [DecidableEq C] {n : Side}

/-- `Weak` (YM-R110xz), and the same list of conditions with a smaller constant of Haar measure. -/
structure Sharp (F : Config (pairGroup C) n → ℝ) (R : PathData (pairGroup C)) (Cl : Clip) (p : BudgetPoint)
    (b σ A θ E M η c0 Cf Cb Cn κ : ℝ) (kf kb kn l0 : ℕ) : Prop where
  weak : Weak F R Cl p b σ A θ E M η c0 Cf Cb Cn kf kb kn l0
  kap0 : 0 ≤ κ
  nums : NumsK (Fintype.card C) η (csmall c0 κ) Cf Cb Cn Cl.direct Cl.linear σ A θ M kf kb kn l0 b n.val p.threshold

variable {F : Config (pairGroup C) n → ℝ} {R : PathData (pairGroup C)} {Cl : Clip} {p : BudgetPoint}
  {b σ A θ E M η c0 Cf Cb Cn κ : ℝ} {kf kb kn l0 : ℕ} (W : Sharp F R Cl p b σ A θ E M η c0 Cf Cb Cn κ kf kb kn l0)
variable {P : Type} [Fintype P] [DecidableEq P] {k : Fin 4 → ℕ} [∀ i, NeZero (k i)]
variable {δ : C ≃ P × (∀ i, ZMod (k i))} {tr : Axis → C} {B : P → ZMod 2}
include W

theorem Sharp.big : bigK (Fintype.card C) c0 A b n.val + κ ≤ bigK (Fintype.card C) (csmall c0 κ) A b n.val :=
  bigK_small c0 A b (one_le_card C) W.weak.l_ge W.kap0

/-- The part with large plaquettes is at most `e^(-κ)` times the weight of every sector with all components of class a. -/
theorem sharp_small (h1 : C1 δ tr) (h3 : C3 δ) (hB : ∀ j, B j = 0) : XK n p Cl b A θ E ≤ Real.exp (-κ) * WW δ tr B F := by
  have H := W.weak.nums
  have hS := W.weak.loops
  have hη0 := W.weak.eta0
  have hη1 := W.weak.eta1
  have hbig := W.big
  have hu := UK_low W.weak δ
  have hlow := pair_low W.weak h1 h3 hB
  obtain ⟨Y, hY⟩ : ∃ Y : ℝ, Y = E - 30 * η + -bigK (Fintype.card C) c0 A b n.val + -κ := ⟨_, rfl⟩
  have a1 : XK n p Cl b A θ E ≤ Real.exp Y := by
    have b1 : XK n p Cl b A θ E ≤ Real.exp (Y + -21) * 2 := by
      unfold XK XX
      refine mul_le_mul (Real.exp_le_exp.2 ?_) H.gas (gas_nonneg n b) (Real.exp_pos _).le
      have h4 := H.rest
      have h5 := W.nums.far
      rw [hY]
      linarith
    have b2 : Real.exp (-21) * 2 ≤ 1 := by
      have h := exp_21
      have h' : (1 : ℝ) / 10 ^ 9 * 2 ≤ 1 := by norm_num
      linarith
    calc XK n p Cl b A θ E ≤ Real.exp (Y + -21) * 2 := b1
      _ = Real.exp Y * (Real.exp (-21) * 2) := by rw [Real.exp_add]; ring
      _ ≤ Real.exp Y * 1 := mul_le_mul_of_nonneg_left b2 (Real.exp_pos _).le
      _ = Real.exp Y := mul_one _
  have a2 : Real.exp (E - 30 * η) * Real.exp (-bigK (Fintype.card C) c0 A b n.val) ≤ WW δ tr B F := by
    have b3 := mul_le_mul_of_nonneg_left hu (Real.exp_pos (E - 30 * η)).le
    have b4 : (1 : ℝ) ≤ 2 ^ Fintype.card P := one_le_pow₀ (by norm_num)
    exact (b3.trans (le_mul_of_one_le_left ((mul_nonneg (Real.exp_pos _).le (Real.exp_pos _).le).trans b3) b4)).trans hlow
  calc XK n p Cl b A θ E ≤ Real.exp Y := a1
    _ = Real.exp (-κ) * (Real.exp (E - 30 * η) * Real.exp (-bigK (Fintype.card C) c0 A b n.val)) := by
        rw [← Real.exp_add, ← Real.exp_add, hY]; congr 1; ring
    _ ≤ Real.exp (-κ) * WW δ tr B F := mul_le_mul_of_nonneg_left a2 (Real.exp_pos _).le

/-- The weight of a sector with all components of class a is its main term, up to `30 η + 2 e^(-κ)` in the exponent. -/
theorem sharp_weight (hκ : Real.exp (-κ) ≤ 1/2) (h1 : C1 δ tr) (h3 : C3 δ) (hB : ∀ j, B j = 0) :
    Near (30 * η + 2 * Real.exp (-κ)) (WW δ tr B F)
      (2 ^ Fintype.card P * (Real.exp E * UK (Fintype.card C) n P k W.weak.rows c0 Cl.direct b)) :=
  near_weight W.weak.eta0 (Real.exp_pos _).le hκ ((Real.exp_pos _).le.trans (UK_low W.weak δ)) (pair_low W.weak h1 h3 hB)
    (pair_up W.weak h1 h3 hB) (sharp_small W h1 h3 hB)
end Core

/-! ### The main terms of the short and of the long boxes -/

theorem UK_two {K : ℕ} {n : Side} {P P' : Type} [Fintype P] [DecidableEq P] [Fintype P'] [DecidableEq P'] {a b' c : ℕ}
    [NeZero a] [NeZero b'] [NeZero c] (R : Rows) {c0 lam b S : ℝ} (hβ : 0 < b / (2 * (K : ℝ))) (hlam : 0 < lam) (hlam1 : lam ≤ 1)
    (h : quo (ZMod 2) (LL n (kr a c)) R lam (b / (2 * (K : ℝ))) = Real.exp S * quo Unit (LL n (kr b' c)) R lam (b / (2 * (K : ℝ))))
    {r : ℕ} (e1 : Fintype.card P = 2 * r) (e2 : Fintype.card P' = r) :
    UK K n P (kr a c) R c0 lam b = Real.exp S ^ r * UK K n P' (kr b' c) R c0 lam b := by
  have a1 : quo P (LL n (kr a c)) R lam (b / (2 * (K : ℝ))) = quo (ZMod 2) (LL n (kr a c)) R lam (b / (2 * (K : ℝ))) ^ r := by
    rw [quo_pow (P := P) R hβ hlam hlam1, e1, pow_mul, quo_pow (P := ZMod 2) R hβ hlam hlam1, ZMod.card]
  have a2 : quo P' (LL n (kr b' c)) R lam (b / (2 * (K : ℝ))) = quo Unit (LL n (kr b' c)) R lam (b / (2 * (K : ℝ))) ^ r := by
    rw [quo_pow (P := P') R hβ hlam hlam1, e2]
  unfold UK
  rw [a1, a2, h, mul_pow]; ring

/-- What `ratio_two` gives, for all periods from `l0` on. -/
def RatioTwo (σ lam A : ℝ) (p q l0 : ℕ) : Prop :=
  ∀ n : Side, l0 ≤ n.val → ∀ (a b c : ℕ) [NeZero a] [NeZero b] [NeZero c], a = 3 * q → b = 6 * q → c = 6 * p →
    ∀ R : Rows, (sym R).Admissible σ lam A →
      ∃ S : ℝ, 3 * Real.exp (-(3 * Real.pi * q)) ≤ S ∧ S ≤ 100 * p * Real.exp (-(3 * Real.pi * q)) ∧ ∀ β : ℝ, 0 < β →
        quo (ZMod 2) (LL n (kr a c)) R lam β = Real.exp S * quo Unit (LL n (kr b c)) R lam β

theorem ratioTwo_ex {σ lam A : ℝ} (hσ : 0 < σ) (hlam : 0 < lam) (hlam1 : lam ≤ 1) (hA : 0 ≤ A) {p q : ℕ} (hp : 0 < p) (hq : 0 < q) :
    ∃ l0 : ℕ, RatioTwo σ lam A p q l0 := by
  obtain ⟨l0, h⟩ := YMR110x.ratio_two hσ hlam hlam1 hA hp hq
  exact ⟨l0, fun n hn a b c _ _ _ ha hb hc R hR => h n hn a b c ha hb hc R hR⟩

/-! ### The coarsest lattice of a history -/

/-- The coarsest lattice of the history `A` with depth `N` and period number `p`, with errors `η` and `e^(-κ)`. -/
abbrev SharpAt {C : Type} [AddCommGroup C] [Fintype C] [DecidableEq C] (A : History (pairGroup C)) (N p : ℕ) (Cl : Clip)
    (σ c θ₀ η c0 Cf Cb Cn κ : ℝ) (kf kb kn l0 : ℕ) : Prop :=
  Sharp (A.rep N p 0).eval (A.rep N p 0).path Cl (A.rep N p 0).p A.levels.clock.bar σ c θ₀
    ((A.rep N p 0).v * ((A.S.side 0 p).val : ℝ) ^ 4) (1 + lab4 C) η c0 Cf Cb Cn κ kf kb kn l0

/-- **All errors on the coarsest lattice are as small as one likes**, for a large bar, for every depth `N`. -/
theorem sharp_of (C : Type) [AddCommGroup C] [Fintype C] [DecidableEq C] (Cl : Clip) {σ c θ₀ : ℝ} (Cq : ℝ) (q : ℕ) (hσ : 0 < σ)
    (hc : 0 < c) (hθ : θ₀ ≤ 1/4) (hd : Cl.direct ≤ 1) {η κ : ℝ} (hη : 0 < η) (hη1 : η ≤ 1/1000000) (hκ : 0 ≤ κ) :
    ∃ (c0 Cf Cb Cn : ℝ) (kf kb kn : ℕ), ∀ l0 : ℕ, ∃ β₁ : ℝ,
      ∀ (A : History (pairGroup C)) (p : ℕ), First A Cl σ c θ₀ Cq q p → β₁ ≤ A.levels.clock.bar →
        ∀ N : ℕ, SharpAt A N p Cl σ c θ₀ η c0 Cf Cb Cn κ kf kb kn l0 := by
  obtain ⟨c0, Cf, Cb, Cn, kf, kb, kn, hc0⟩ := consts_ex
  refine ⟨c0, Cf, Cb, Cn, kf, kb, kn, fun l0 => ?_⟩
  have ev := fun c1 : ℝ => nums_evK (K := Fintype.card C) (η := η) (c0 := c1) (Cb := Cb)
    (M := 1 + lab4 C) (Cq := Cq) (kf := kf) (kb := kb) (kn := kn) (l0 := l0) (q := q) (one_le_card C) hη hc0.cf hc0.cn
    Cl.quadratic_pos Cl.tail_pos hσ hc.le (hθ.trans (by norm_num))
  obtain ⟨β₁, hβ⟩ := Filter.eventually_atTop.1 ((ev c0).and (ev (csmall c0 κ)))
  refine ⟨β₁, fun A p F hb N => ?_⟩
  have cl := History.clauses_of_selected F.selected p
  have hside : (A.S.side 0 p).val = (A.S.period p).val := A.side_zero p
  obtain ⟨H1, H2⟩ := hβ _ hb
  have g1 := H1 (A.S.side 0 p).val (by rw [hside]; exact cl.period_large) (by rw [hside]; exact F.period_le)
  have g2 := H2 (A.S.side 0 p).val (by rw [hside]; exact cl.period_large) (by rw [hside]; exact F.period_le)
  have hthr : (A.rep N p 0).p.threshold = mm A.levels.clock.bar * (√A.levels.clock.bar)⁻¹ := cl.threshold N
  rw [← hthr] at g1 g2
  have D := dens_of F.selected N p
  rw [F.clip_eq, F.width_eq, F.paths_eq, F.theta_eq, show (mu : ℝ → ℝ) = mm from rfl, ← hside] at D
  exact ⟨⟨hc0, D, hd, hη.le, hη1, g1⟩, hκ, g2⟩

/-- The error of `sectors_keep` is at most `e^(-κ)` times the probability of every sector with all components of class a. -/
theorem sharp_error {C : Type} [AddCommGroup C] [Fintype C] [DecidableEq C] {J : Type} [Fintype J] [DecidableEq J] {k : Fin 4 → ℕ}
    [∀ i, NeZero (k i)] {δ : C ≃ J × (∀ i, ZMod (k i))} {tr : Axis → C} {B : J → ZMod 2} {A : History (pairGroup C)} (hA : A.Selected)
    {N p : ℕ} {Cl : Clip} {σ c θ₀ η c0 Cf Cb Cn κ : ℝ} {kf kb kn l0 : ℕ} (W : SharpAt A N p Cl σ c θ₀ η c0 Cf Cb Cn κ kf kb kn l0)
    (h1 : C1 δ tr) (h3 : C3 δ) (hB : ∀ j, B j = 0) :
    14 * ((A.S.period p).val : ℝ) ^ 4 * Real.exp (-(A.levels.clock.bar / 2)) ≤ Real.exp (-κ) * P (comp C) A N p 0 {cov δ tr B} := by
  have hZ : 0 < partition (pairGroup C) (A.S.side N p) (A.β N p N) := partition_pos _
  have hK : 0 < KK C (A.S.side 0 p) := KK_pos
  have hη1 := W.weak.eta1
  have hbig := W.big
  have hmass := W.nums.mass
  have hr := mul_le_mul_of_nonneg_left (pair_rough W.weak h1 h3 hB) (Real.exp_pos (-κ)).le
  rw [← Real.exp_add] at hr
  have hr' : Real.exp ((A.rep N p 0).v * ((A.S.side 0 p).val : ℝ) ^ 4 -
      (bigK (Fintype.card C) c0 c A.levels.clock.bar (A.S.side 0 p).val + κ)) ≤ Real.exp (-κ) * WW δ tr B (A.rep N p 0).eval :=
    le_trans (Real.exp_le_exp.2 (by linarith)) hr
  have hZ1 := (part_le hA W.weak).trans (mul_le_mul_of_nonneg_left (Real.exp_le_exp.2
    (by linarith : (A.rep N p 0).v * ((A.S.side 0 p).val : ℝ) ^ 4 + 2 * η ≤
      (A.rep N p 0).v * ((A.S.side 0 p).val : ℝ) ^ 4 + 2 * (1 / 1000000))) (by norm_num : (0 : ℝ) ≤ 3))
  have hm : 23 + (1 + lab4 C) * ((A.S.side 0 p).val : ℝ) ^ 4 +
      (bigK (Fintype.card C) c0 c A.levels.clock.bar (A.S.side 0 p).val + κ) ≤ A.levels.clock.bar / 2 := by linarith
  rw [← A.side_zero p, prob_zero hA N p h1]
  have h := num_err hZ hK.le hZ1 (KK_low C (A.S.side 0 p)) hr' hm
  refine h.trans ?_
  have hW : 0 ≤ WW δ tr B (A.rep N p 0).eval := (Real.exp_pos _).le.trans (pair_rough W.weak h1 h3 hB)
  have e : KK C (A.S.side 0 p) * (Real.exp (-κ) * WW δ tr B (A.rep N p 0).eval) /
      partition (pairGroup C) (A.S.side N p) (A.β N p N) =
      Real.exp (-κ) * (KK C (A.S.side 0 p) * WW δ tr B (A.rep N p 0).eval / partition (pairGroup C) (A.S.side N p) (A.β N p N)) := by
    ring
  rw [e]
  exact div_le_self (mul_nonneg (Real.exp_pos _).le (div_nonneg (mul_nonneg hK.le hW) hZ.le)) (by norm_num)

/-! ### One cover on the finest lattice -/
section Rect
variable {m₀ m₁ k₀ k₁ q₀ q₁ : ℕ} [NeZero m₀] [NeZero m₁] [NeZero k₀] [NeZero k₁] [NeZero q₀] [NeZero q₁]

/-- The weight of the sector with `q₀ q₁` boxes of `k₀` by `k₁` cubes, all in class a. -/
theorem rect_a (h₀ : m₀ = k₀ * q₀) (h₁ : m₁ = k₁ * q₁) (n : Side) (β : ℝ) :
    (∫ U in Good (comp (ZMod m₀ × ZMod m₁)) n {cov (dr h₀ h₁) (sr m₀ m₁ q₀ q₁) fun _ => 0}, bare β U
      ∂prior (pairGroup (ZMod m₀ × ZMod m₁)) n) =
      KK (ZMod m₀ × ZMod m₁) n * Z (bx (k₀ * n.val) (k₁ * n.val) n.val) false (β / (m₀ * m₁)) ^ (q₀ * q₁) := by
  have h := rect_formula h₀ h₁ (fun _ => 0) n β
  simp only [cls_zero, Finset.prod_const, Finset.card_univ, Fintype.card_prod, ZMod.card] at h
  rw [YMR110x.Z_congr (LL_bx k₀ k₁ n)] at h
  exact h

/-- The same boxes, the box number 0 in class b. -/
theorem rect_one (h₀ : m₀ = k₀ * q₀) (h₁ : m₁ = k₁ * q₁) (n : Side) (β : ℝ) :
    (∫ U in Good (comp (ZMod m₀ × ZMod m₁)) n {cov (dr h₀ h₁) (sr m₀ m₁ q₀ q₁) oneb}, bare β U
      ∂prior (pairGroup (ZMod m₀ × ZMod m₁)) n) =
      KK (ZMod m₀ × ZMod m₁) n * (Z (bx (k₀ * n.val) (k₁ * n.val) n.val) true (β / (m₀ * m₁)) *
        Z (bx (k₀ * n.val) (k₁ * n.val) n.val) false (β / (m₀ * m₁)) ^ (q₀ * q₁ - 1)) := by
  have h := rect_formula h₀ h₁ oneb n β
  rw [prod_oneb (J := ZMod q₀ × ZMod q₁) fun c => Z (LL n (kr k₀ k₁)) c (β / (m₀ * m₁)), Fintype.card_prod, ZMod.card, ZMod.card,
    YMR110x.Z_congr (LL_bx k₀ k₁ n), YMR110x.Z_congr (LL_bx k₀ k₁ n)] at h
  exact h

/-- The numbers behind the second part of `cover_finest`. -/
theorem num_b {y za zb p0 pb err x : ℝ} {s : ℕ} (hs : s ≠ 0) (hy : 0 < y) (ha : 0 < za) (hx : 0 ≤ x) (hx1 : x ≤ 1/4)
    (hn : Near (2 * x) p0 (y * za ^ s)) (hb : pb ≤ x * p0) (herr : err ≤ x * p0) (h : |pb - y * (zb * za ^ (s - 1))| ≤ err) :
    zb ≤ 4 * x * za := by
  have a := abs_le.1 h
  have e2 : Real.exp (2 * x) ≤ 2 := by
    have b1 : Real.exp (2 * x) ≤ Real.exp (1/2) := Real.exp_le_exp.2 (by linarith)
    have b2 : Real.exp (1/2) ^ 2 = Real.exp 1 := by rw [← Real.exp_nat_mul]; norm_num
    have b3 := Real.exp_one_lt_d9
    have b4 := Real.exp_pos (1/2)
    nlinarith
  have hz : 0 < za ^ (s - 1) := pow_pos ha _
  have es : za ^ s = za * za ^ (s - 1) := by rw [← pow_succ']; congr 1; omega
  have h1 : y * (zb * za ^ (s - 1)) ≤ 2 * x * p0 := by linarith [a.1]
  have h2 : 2 * x * p0 ≤ 2 * x * (2 * (y * za ^ s)) :=
    mul_le_mul_of_nonneg_left (hn.1.trans (mul_le_mul_of_nonneg_right e2 (by positivity))) (by linarith)
  have h3 : y * (zb * za ^ (s - 1)) ≤ y * (4 * x * za * za ^ (s - 1)) := by
    refine h1.trans (h2.trans (le_of_eq ?_))
    rw [es]; ring
  exact le_of_mul_le_mul_right (le_of_mul_le_mul_left h3 hy) hz

/-- **One cover by boxes of one kind, on the finest lattice**: the weight of the sector with all boxes in class a is its main term, and a box
of class b has a small weight. -/
theorem cover_finest (h₀ : m₀ = k₀ * q₀) (h₁ : m₁ = k₁ * q₁) {A : History (pairGroup (ZMod m₀ × ZMod m₁))} (hA : A.Selected) {N p : ℕ}
    {Cl : Clip} {σ c θ₀ η c0 Cf Cb Cn κ : ℝ} {kf kb kn l0 : ℕ} (W : SharpAt A N p Cl σ c θ₀ η c0 Cf Cb Cn κ kf kb kn l0)
    (hκ : Real.exp (-κ) ≤ 1/4)
    (keep : ∀ H : Set (Axis → Lab (ZMod m₀ × ZMod m₁)),
      |P (comp (ZMod m₀ × ZMod m₁)) A N p 0 H - P (comp (ZMod m₀ × ZMod m₁)) A N p N H| ≤
        14 * ((A.S.period p).val : ℝ) ^ 4 * Real.exp (-(A.levels.clock.bar / 2))) :
    Near (30 * η + 4 * Real.exp (-κ))
        (KK (ZMod m₀ × ZMod m₁) (A.S.side N p) / partition (pairGroup (ZMod m₀ × ZMod m₁)) (A.S.side N p) (A.β N p N) *
          Z (bx (k₀ * (A.S.side N p).val) (k₁ * (A.S.side N p).val) (A.S.side N p).val) false (A.β N p N / (m₀ * m₁)) ^ (q₀ * q₁))
        (KK (ZMod m₀ × ZMod m₁) (A.S.side 0 p) / partition (pairGroup (ZMod m₀ × ZMod m₁)) (A.S.side N p) (A.β N p N) *
          (2 ^ (q₀ * q₁) * (Real.exp ((A.rep N p 0).v * ((A.S.side 0 p).val : ℝ) ^ 4) *
            UK (Fintype.card (ZMod m₀ × ZMod m₁)) (A.S.side 0 p) (ZMod q₀ × ZMod q₁) (kr k₀ k₁) W.weak.rows c0 Cl.direct
              A.levels.clock.bar))) ∧
      Z (bx (k₀ * (A.S.side N p).val) (k₁ * (A.S.side N p).val) (A.S.side N p).val) true (A.β N p N / (m₀ * m₁)) ≤
        4 * Real.exp (-κ) *
          Z (bx (k₀ * (A.S.side N p).val) (k₁ * (A.S.side N p).val) (A.S.side N p).val) false (A.β N p N / (m₀ * m₁)) := by
  have x0 := Real.exp_pos (-κ)
  have hZ : 0 < partition (pairGroup (ZMod m₀ × ZMod m₁)) (A.S.side N p) (A.β N p N) := partition_pos _
  have hKN : 0 < KK (ZMod m₀ × ZMod m₁) (A.S.side N p) := KK_pos
  have hK0 : 0 < KK (ZMod m₀ × ZMod m₁) (A.S.side 0 p) := KK_pos
  have hy := div_pos hKN hZ
  have hu := div_pos hK0 hZ
  have hs : q₀ * q₁ ≠ 0 := mul_ne_zero (NeZero.ne q₀) (NeZero.ne q₁)
  have cd : Fintype.card (ZMod q₀ × ZMod q₁) = q₀ * q₁ := by rw [Fintype.card_prod, ZMod.card, ZMod.card]
  have wa := sharp_weight W (B := fun _ => 0) (hκ.trans (by norm_num)) (c1_r h₀ h₁) (c3_r h₀ h₁) fun _ => rfl
  rw [cd] at wa
  have pa := prob_zero hA N p (B := fun _ => 0) (c1_r h₀ h₁)
  have pb := prob_zero hA N p (B := oneb) (c1_r h₀ h₁)
  have far := (pair_far W.weak (B := oneb) (c1_r h₀ h₁) (c3_r h₀ h₁) oneb_zero).trans
    (sharp_small W (B := fun _ => 0) (c1_r h₀ h₁) (c3_r h₀ h₁) fun _ => rfl)
  have err := sharp_error hA W (B := fun _ => 0) (c1_r h₀ h₁) (c3_r h₀ h₁) fun _ => rfl
  have hWa := (Real.exp_pos _).le.trans (pair_rough W.weak (B := fun _ => 0) (c1_r h₀ h₁) (c3_r h₀ h₁) fun _ => rfl)
  have e : ∀ H, P (comp (ZMod m₀ × ZMod m₁)) A N p N H =
      (∫ U in Good (comp (ZMod m₀ × ZMod m₁)) (A.S.side N p) H, bare (A.β N p N) U
        ∂prior (pairGroup (ZMod m₀ × ZMod m₁)) (A.S.side N p)) /
        partition (pairGroup (ZMod m₀ × ZMod m₁)) (A.S.side N p) (A.β N p N) := by
    intro H
    unfold P
    rw [(hA.starts N p).2]
  have ka := keep {cov (dr h₀ h₁) (sr m₀ m₁ q₀ q₁) fun _ => 0}
  have kb := keep {cov (dr h₀ h₁) (sr m₀ m₁ q₀ q₁) oneb}
  rw [e, rect_a h₀ h₁, mul_div_right_comm] at ka
  rw [e, rect_one h₀ h₁, mul_div_right_comm] at kb
  rw [mul_div_right_comm] at pa pb
  have pa0 := mul_nonneg hu.le hWa
  rw [← pa] at pa0
  have na := near_of_abs pa0 x0.le (hκ.trans (by norm_num)) (ka.trans err)
  have hb : P (comp (ZMod m₀ × ZMod m₁)) A N p 0 {cov (dr h₀ h₁) (sr m₀ m₁ q₀ q₁) oneb} ≤
      Real.exp (-κ) * P (comp (ZMod m₀ × ZMod m₁)) A N p 0 {cov (dr h₀ h₁) (sr m₀ m₁ q₀ q₁) fun _ => 0} := by
    rw [pa, pb]
    refine (mul_le_mul_of_nonneg_left far hu.le).trans (le_of_eq ?_)
    ring
  refine ⟨?_, num_b hs hy (Z_pos _ _) x0.le hκ na hb err kb⟩
  rw [pa] at na
  have h := na.symm.trans (wa.scale hu.le)
  have e4 : 30 * η + 4 * Real.exp (-κ) = 2 * Real.exp (-κ) + (30 * η + 2 * Real.exp (-κ)) := by ring
  rw [e4]
  exact h
end Rect

/-! ### Two short boxes against one long box -/

/-- **The comparison on the finest lattice with the main term**, for every selected history with a large bar and a short period, for every
depth `N`, at the SU(2) coupling `β_N / (m₀ m₁)`. -/
theorem pair_sharp {m₀ m₁ a b' c' r s p q : ℕ} [NeZero m₀] [NeZero m₁] [NeZero a] [NeZero b'] [NeZero c'] [NeZero r] [NeZero s]
    (hp : 0 < p) (hq : 0 < q) (ha : a = 3 * q) (hb' : b' = 6 * q) (hc' : c' = 6 * p) (hS : m₀ = a * (2 * r)) (hL : m₀ = b' * r)
    (h₁ : m₁ = c' * s) (Cl : Clip) {σ c θ₀ : ℝ} (Cq : ℝ) (qq : ℕ) (hσ : 0 < σ) (hc : 0 < c) (hθ : θ₀ ≤ 1/4) (hd : Cl.direct ≤ 1)
    {d : ℝ} (hd0 : 0 < d) :
    ∃ β₁ : ℝ, ∀ (A : History (pairGroup (ZMod m₀ × ZMod m₁))) (i : ℕ), First A Cl σ c θ₀ Cq qq i → β₁ ≤ A.levels.clock.bar →
      ∀ (N l : ℕ) [NeZero l], l = (A.S.side N i).val →
        ∃ S : ℝ, 3 * Real.exp (-(3 * Real.pi * q)) ≤ S ∧ S ≤ 100 * p * Real.exp (-(3 * Real.pi * q)) ∧
          Near d (Z (bx (a * l) (c' * l) l) false (A.β N i N / (m₀ * m₁)) ^ 2)
            (2 * Real.exp S * Z (bx (b' * l) (c' * l) l) false (A.β N i N / (m₀ * m₁))) ∧
          Z (bx (a * l) (c' * l) l) true (A.β N i N / (m₀ * m₁)) ≤ d * Z (bx (a * l) (c' * l) l) false (A.β N i N / (m₀ * m₁)) ∧
          Z (bx (b' * l) (c' * l) l) true (A.β N i N / (m₀ * m₁)) ≤ d * Z (bx (b' * l) (c' * l) l) false (A.β N i N / (m₀ * m₁)) := by
  obtain ⟨l0, hR⟩ := ratioTwo_ex hσ Cl.quadratic_pos hd hc.le hp hq
  obtain ⟨x, hx0, hx1, hx2⟩ : ∃ x : ℝ, 0 < x ∧ x ≤ 1/4 ∧ 16 * x ≤ d :=
    ⟨min (1/4) (d/16), lt_min (by norm_num) (by linarith), min_le_left _ _, by linarith [min_le_right (1/4 : ℝ) (d/16)]⟩
  obtain ⟨κ, hκ0, hκ⟩ : ∃ κ : ℝ, 0 ≤ κ ∧ Real.exp (-κ) = x :=
    ⟨-Real.log x, by linarith [Real.log_nonpos hx0.le (by linarith)], by rw [neg_neg, Real.exp_log hx0]⟩
  obtain ⟨η, hη0, hη1, hη2⟩ : ∃ η : ℝ, 0 < η ∧ η ≤ 1/1000000 ∧ 120 * η ≤ d :=
    ⟨min (1/1000000) (d/120), lt_min (by norm_num) (by linarith), min_le_left _ _, by linarith [min_le_right (1/1000000 : ℝ) (d/120)]⟩
  obtain ⟨c0, Cf, Cb, Cn, kf, kb, kn, H⟩ := sharp_of (ZMod m₀ × ZMod m₁) Cl Cq qq hσ hc hθ hd hη0 hη1 hκ0
  obtain ⟨β₁, H1⟩ := H l0
  have h36 : 25 ≤ Fintype.card (ZMod m₀ × ZMod m₁) := by
    have a1 : 0 < r := Nat.pos_of_ne_zero (NeZero.ne r)
    have a2 : 0 < s := Nat.pos_of_ne_zero (NeZero.ne s)
    have a3 : 6 ≤ m₀ := by
      rw [hL, hb']
      calc 6 = 6 * 1 * 1 := rfl
        _ ≤ 6 * q * r := Nat.mul_le_mul (Nat.mul_le_mul le_rfl hq) a1
    have a4 : 6 ≤ m₁ := by
      rw [h₁, hc']
      calc 6 = 6 * 1 * 1 := rfl
        _ ≤ 6 * p * s := Nat.mul_le_mul (Nat.mul_le_mul le_rfl hp) a2
    rw [card_C]
    calc 25 ≤ 6 * 6 := by norm_num
      _ ≤ m₀ * m₁ := Nat.mul_le_mul a3 a4
  obtain ⟨β₂, keep⟩ := sectors_keep (π := comp (ZMod m₀ × ZMod m₁)) comp_price (pairGroup_nine h36)
  refine ⟨max β₁ β₂, fun A i F hb N l _ hl => ?_⟩
  subst hl
  have W := H1 A i F ((le_max_left _ _).trans hb) N
  have k := keep A F.selected F.penalty_eq F.frame_le F.predictor_le ((le_max_right _ _).trans hb) N i
  have hκ1 : Real.exp (-κ) ≤ 1/4 := by rw [hκ]; exact hx1
  obtain ⟨S, s1, s2, s3⟩ := hR (A.S.side 0 i) W.weak.nums.l_large a b' c' ha hb' hc' W.weak.rows (adm_of W.weak.dens.bounds)
  obtain ⟨n1, b1⟩ := cover_finest hS h₁ F.selected W hκ1 k
  obtain ⟨n2, b2⟩ := cover_finest hL h₁ F.selected W hκ1 k
  rw [Nat.mul_assoc 2 r s] at n1
  have hK := card_pos' (ZMod m₀ × ZMod m₁)
  have hbar := W.weak.b_pos
  have hβ : 0 < A.levels.clock.bar / (2 * (Fintype.card (ZMod m₀ × ZMod m₁) : ℝ)) := by positivity
  have c1 : Fintype.card (ZMod (2 * r) × ZMod s) = 2 * (r * s) := by rw [Fintype.card_prod, ZMod.card, ZMod.card, Nat.mul_assoc]
  have c2 : Fintype.card (ZMod r × ZMod s) = r * s := by rw [Fintype.card_prod, ZMod.card, ZMod.card]
  have hU := UK_two (P := ZMod (2 * r) × ZMod s) (P' := ZMod r × ZMod s) W.weak.rows (c0 := c0) hβ Cl.quadratic_pos hd (s3 _ hβ) c1 c2
  have hy : 0 < KK (ZMod m₀ × ZMod m₁) (A.S.side N i) /
      partition (pairGroup (ZMod m₀ × ZMod m₁)) (A.S.side N i) (A.β N i N) := div_pos KK_pos (partition_pos _)
  have x0 := Real.exp_pos (-κ)
  have h := root_two (mul_ne_zero (NeZero.ne r) (NeZero.ne s)) hy (by linarith) (Z_pos _ _).le hU n1 n2
  rw [hκ] at h b1 b2
  refine ⟨S, s1, s2, h.mono (by positivity) (mul_nonneg (by positivity) (Z_pos _ _).le) (by linarith), ?_, ?_⟩
  · exact b1.trans (mul_le_mul_of_nonneg_right (by linarith) (Z_pos _ _).le)
  · exact b2.trans (mul_le_mul_of_nonneg_right (by linarith) (Z_pos _ _).le)
end YM.Pairs
#print axioms YM.Pairs.sharp_of
#print axioms YM.Pairs.cover_finest
#print axioms YM.Pairs.pair_sharp
