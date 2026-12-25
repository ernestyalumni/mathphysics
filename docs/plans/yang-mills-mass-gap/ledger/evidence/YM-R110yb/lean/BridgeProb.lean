import PairRatios
import GridAny
/-!
# YM-R110yb, parts 3 and 4: the probability of the sector of long boxes, and the sector without holonomy

`C = Z_(m₀) × Z_(m₁)`, `m₀ = 6 q₀`, `m₁ = 6 q₁`, `κ = m₀ m₁` copies.  `holD` is the sector with `q₀ q₁` boxes (6n, 6n), and `pat B` the
sector without holonomy, `κ` boxes (n, n), in which the copies with `B = 1` have class b.

* `prob_low`: on the finest lattice the probability of `holD` is at least `exp (-(log bar)^(6q+2))`, for every depth `N`;
* `Z_true_le`: the box of class b has the smaller partition function (reflection positivity);
* `weight_compare`, `UK_any`: two covers with all components of class a on the coarsest lattice;
* **`trivial_le`**: `P (pat B) ≤ Cκ P holD` on the finest lattice, for all `B` and `N`, with a constant `Cκ`.  The way goes from (1, 1)
  to (6, 1) on the coarsest lattice, from (6, 1) to (1, 6) on the finest lattice, where the two directions can be exchanged, and from
  (1, 6) to (6, 6) on the coarsest lattice.
-/
set_option autoImplicit false
set_option maxHeartbeats 400000
set_option linter.unusedSectionVars false
noncomputable section
namespace YM.Pairs
open MeasureTheory Set Lattice Wilson Sectors RG
open YM.Sheets (LL)
open YMR110x (Z bx Z_pos)
open scoped BigOperators

/-! ### The class with a flux -/

/-- The box of class b has the smaller partition function. -/
theorem Z_true_le {β : ℝ} (hβ : 0 ≤ β) (x y l : ℕ) [NeZero x] [NeZero y] [NeZero l] (hx : 2 ≤ x) :
    Z (bx x y l) true β ≤ Z (bx x y l) false β := by
  obtain ⟨m, rfl⟩ := Nat.exists_eq_add_of_le' hx
  obtain ⟨ι, lam, h1, -, h3⟩ := YMR110x.spec_half (ε := -1) hβ (Or.inr rfl) y l
  have h := (h3 m).nonneg fun j => pow_nonneg (h1 j) _
  linarith

theorem LL_k1 (n : Side) : LL n k1 = bx n.val n.val n.val := by
  funext i
  match i with
  | 0 => exact Nat.one_mul _
  | 1 => exact Nat.one_mul _
  | 2 => exact Nat.one_mul _
  | 3 => exact Nat.one_mul _

section Finest
variable {C : Type} [AddCommGroup C] [Fintype C] [DecidableEq C]

/-- The probability of a sector on the finest lattice. -/
theorem prob_finest {A : History (pairGroup C)} (hA : A.Selected) (N p : ℕ) (H : Set (Axis → Lab C)) :
    P (comp C) A N p N H = (∫ U in Good (comp C) (A.S.side N p) H, bare (A.β N p N) U ∂prior (pairGroup C) (A.S.side N p)) /
      partition (pairGroup C) (A.S.side N p) (A.β N p N) := by
  unfold P
  rw [(hA.starts N p).2]

/-- Without holonomy the sector with all copies in class a is the largest one. -/
theorem pat_le {A : History (pairGroup C)} (hA : A.Selected) {N p : ℕ} (h2 : 2 ≤ (A.S.side N p).val) (B : C → ZMod 2) :
    P (comp C) A N p N {pat B} ≤ P (comp C) A N p N {pat fun _ => 0} := by
  have hZ : 0 < partition (pairGroup C) (A.S.side N p) (A.β N p N) := partition_pos _
  have hβ : 0 ≤ A.β N p N / Fintype.card C := div_nonneg (coupling_nonneg hA N p) (Nat.cast_nonneg _)
  rw [prob_finest hA, prob_finest hA, pat_formula, pat_formula]
  refine div_le_div_of_nonneg_right (mul_le_mul_of_nonneg_left ?_ KK_pos.le) hZ.le
  refine Finset.prod_le_prod (fun c _ => (Z_pos _ _).le) fun c _ => ?_
  rw [cls_zero]
  cases cls (B c)
  · exact le_rfl
  · rw [YMR110x.Z_congr (LL_k1 (A.S.side N p)), YMR110x.Z_congr (LL_k1 (A.S.side N p))]
    exact Z_true_le hβ _ _ _ h2
end Finest

/-! ### Two covers on the coarsest lattice -/

/-- The numbers behind `weight_compare`. -/
theorem num_compare {w w' X EE u u' η xk : ℝ} {r r' : ℕ} (hη : η ≤ 1 / 1000000) (hX : 0 ≤ X) (hu' : 0 ≤ u') (h1 : u ≤ X * u')
    (h2 : w ≤ 2 ^ r * (Real.exp (EE + 12 * η) * u) + xk) (h3 : 2 ^ r' * (Real.exp (EE - 30 * η) * u') ≤ w') (h4 : xk ≤ w' / 10 ^ 9) :
    w ≤ (2 ^ (r + 1) * X + 1) * w' := by
  have e1 : Real.exp (EE + 12 * η) = Real.exp (42 * η) * Real.exp (EE - 30 * η) := by rw [← Real.exp_add]; congr 1; ring
  have e2 : Real.exp (42 * η) ≤ 2 := by
    have b1 : Real.exp (42 * η) ≤ Real.exp (1/2) := Real.exp_le_exp.2 (by linarith)
    have b2 : Real.exp (1/2) ^ 2 = Real.exp 1 := by rw [← Real.exp_nat_mul]; norm_num
    have b3 := Real.exp_one_lt_d9
    have b4 := Real.exp_pos (1/2)
    nlinarith
  have a1 : 0 ≤ Real.exp (EE - 30 * η) * u' := mul_nonneg (Real.exp_pos _).le hu'
  have a0 : Real.exp (EE - 30 * η) * u' ≤ w' := (le_mul_of_one_le_left a1 (one_le_pow₀ one_le_two)).trans h3
  have hw' : 0 ≤ w' := a1.trans a0
  have hxk : xk ≤ w' := h4.trans (div_le_self hw' (by norm_num))
  have p2 : (0 : ℝ) ≤ 2 ^ r * X := mul_nonneg (by positivity) hX
  calc w ≤ 2 ^ r * (Real.exp (EE + 12 * η) * u) + xk := h2
    _ ≤ 2 ^ r * (Real.exp (EE + 12 * η) * (X * u')) + w' :=
        add_le_add (mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left h1 (Real.exp_pos _).le) (by positivity)) hxk
    _ = 2 ^ r * X * (Real.exp (42 * η) * (Real.exp (EE - 30 * η) * u')) + w' := by rw [e1]; ring
    _ ≤ 2 ^ r * X * (2 * w') + w' :=
        add_le_add (mul_le_mul_of_nonneg_left (mul_le_mul e2 a0 a1 zero_le_two) p2) le_rfl
    _ = (2 ^ (r + 1) * X + 1) * w' := by ring

section Compare
variable {C : Type} [AddCommGroup C] [Fintype C] [DecidableEq C] {n : Side}
variable {F : Config (pairGroup C) n → ℝ} {R : PathData (pairGroup C)} {Cl : Clip} {p : BudgetPoint}
  {b σ A θ E M η c0 Cf Cb Cn : ℝ} {kf kb kn l0 : ℕ} (W : Weak F R Cl p b σ A θ E M η c0 Cf Cb Cn kf kb kn l0)
variable {J J' : Type} [Fintype J] [DecidableEq J] [Fintype J'] [DecidableEq J'] {k k' : Fin 4 → ℕ} [∀ i, NeZero (k i)]
  [∀ i, NeZero (k' i)] {δ : C ≃ J × (∀ i, ZMod (k i))} {δ' : C ≃ J' × (∀ i, ZMod (k' i))} {tr tr' : Axis → C}

/-- The weights of two covers with all components of class a, if their Gaussian integrals can be compared. -/
theorem weight_compare (h1 : C1 δ tr) (h3 : C3 δ) (h1' : C1 δ' tr') (h3' : C3 δ') {X : ℝ} (hX : 0 ≤ X)
    (hu : UK (Fintype.card C) n J k W.rows c0 Cl.direct b ≤ X * UK (Fintype.card C) n J' k' W.rows c0 Cl.direct b) :
    WW δ tr (fun _ => 0) F ≤ (2 ^ (Fintype.card J + 1) * X + 1) * WW δ' tr' (fun _ => 0) F :=
  num_compare W.eta1 hX ((Real.exp_pos _).le.trans (UK_low W δ')) hu (pair_up W (B := fun _ => 0) h1 h3 fun _ => rfl)
    (pair_low W (B := fun _ => 0) h1' h3' fun _ => rfl) (pair_small W (B := fun _ => 0) h1' h3' fun _ => rfl)

/-- The main terms of `j r` boxes `(1, c)` and of `r` boxes `(j, c)`. -/
theorem UK_any {K₀ lam : ℝ} {K c j : ℕ} [NeZero c] [NeZero j] {R : YMR110x.Rows} (hc0 : 0 < c0) (hlam : 0 < lam) (hlam1 : lam ≤ 1)
    (hb : 0 < b / (2 * (K : ℝ))) (H : quo Unit (LL n (kr 1 c)) R lam (b / (2 * (K : ℝ))) ^ j ≤
      Real.exp (K₀ * j) * quo Unit (LL n (kr j c)) R lam (b / (2 * (K : ℝ)))) (hJ : Fintype.card J = j * Fintype.card J') :
    UK K n J (kr 1 c) R c0 lam b ≤ Real.exp (K₀ * j) ^ Fintype.card J' * UK K n J' (kr j c) R c0 lam b := by
  unfold UK
  have h0 : 0 < quo Unit (LL n (kr 1 c)) R lam (b / (2 * (K : ℝ))) := quo_pos R hb hlam hlam1
  have h := pow_le_pow_left₀ (pow_nonneg h0.le j) H (Fintype.card J')
  rw [mul_pow] at h
  rw [quo_pow (P := J) R hb hlam hlam1, quo_pow (P := J') R hb hlam hlam1, hJ,
    pow_mul (quo Unit (LL n (kr 1 c)) R lam (b / (2 * (K : ℝ)))) j (Fintype.card J')]
  refine (mul_le_mul_of_nonneg_left h (pow_pos hc0 _).le).trans (le_of_eq ?_)
  ring

/-- The probabilities of two sectors on the coarsest lattice. -/
theorem prob_compare {A : History (pairGroup C)} (hA : A.Selected) {N p : ℕ} (h1 : C1 δ tr) (h1' : C1 δ' tr') {Y : ℝ}
    (h : WW δ tr (fun _ => 0) (A.rep N p 0).eval ≤ Y * WW δ' tr' (fun _ => 0) (A.rep N p 0).eval) :
    P (comp C) A N p 0 {cov δ tr fun _ => 0} ≤ Y * P (comp C) A N p 0 {cov δ' tr' fun _ => 0} := by
  have hZ : 0 < partition (pairGroup C) (A.S.side N p) (A.β N p N) := partition_pos _
  have hK : 0 < KK C (A.S.side 0 p) := KK_pos
  rw [prob_zero hA N p h1, prob_zero hA N p h1']
  refine (div_le_div_of_nonneg_right (mul_le_mul_of_nonneg_left h hK.le) hZ.le).trans (le_of_eq (by ring))

/-- The holonomies of a cover with all components of class a depend on the translations only. -/
theorem cov_zero (h : tr = tr') : cov δ tr (fun _ => 0) = cov δ' tr' (fun _ => 0) := by
  subst h
  have e : ∀ (q : Prop) [Decidable q], (if q then (0 : ZMod 2) else 0) = 0 := fun q _ => ite_self _
  funext i
  match i with
  | 0 =>
    change (⟨tr 0, fun c => if (δ c).2 0 = -1 then 0 else 0, 0, 0, 0⟩ : Lab C) = ⟨tr 0, fun c => if (δ' c).2 0 = -1 then 0 else 0, 0, 0, 0⟩
    simp only [e]
  | 1 =>
    change (⟨tr 1, 0, fun c => if (δ c).2 1 = -1 then 0 else 0, 0, 0⟩ : Lab C) = ⟨tr 1, 0, fun c => if (δ' c).2 1 = -1 then 0 else 0, 0, 0⟩
    simp only [e]
  | 2 => rfl
  | 3 => rfl
end Compare

/-! ### The sectors of the group with `m₀ m₁` copies -/
section Rect
variable {m₀ m₁ q₀ q₁ : ℕ} [NeZero m₀] [NeZero m₁] [NeZero q₀] [NeZero q₁]

theorem one6 (m : ℕ) : m = 1 * m := (Nat.one_mul m).symm

/-- The holonomies of the sector with `q₀ m₁` boxes (6n, n). -/
abbrev hol61 (h₀ : m₀ = 6 * q₀) : Axis → Lab (ZMod m₀ × ZMod m₁) := cov (dr h₀ (one6 m₁)) (sr m₀ m₁ q₀ m₁) fun _ => 0

/-- The holonomies of the sector with `m₀ q₁` boxes (n, 6n). -/
abbrev hol16 (h₁ : m₁ = 6 * q₁) : Axis → Lab (ZMod m₀ × ZMod m₁) := cov (dr (one6 m₀) h₁) (sr m₀ m₁ m₀ q₁) fun _ => 0

/-- The sector without holonomy as a rectangular cover. -/
theorem pat_dr : (pat fun _ => 0 : Axis → Lab (ZMod m₀ × ZMod m₁)) = cov (dr (one6 m₀) (one6 m₁)) (sr m₀ m₁ m₀ m₁) fun _ => 0 := by
  rw [← cov_pat]
  refine cov_zero ?_
  funext i
  match i with
  | 0 =>
    have e : ((m₀ : ZMod m₀), (0 : ZMod m₁)) = 0 := Prod.ext (ZMod.natCast_self m₀) rfl
    exact e.symm
  | 1 =>
    have e : ((0 : ZMod m₀), (m₁ : ZMod m₁)) = 0 := Prod.ext rfl (ZMod.natCast_self m₁)
    exact e.symm
  | 2 => rfl
  | 3 => rfl

/-- **On the coarsest lattice**: the steps from (1, 1) to (6, 1) and from (1, 6) to (6, 6). -/
theorem coarse_steps (h₀ : m₀ = 6 * q₀) (h₁ : m₁ = 6 * q₁) (Cl : Clip) {σ c θ₀ : ℝ} (Cq : ℝ) (q : ℕ) (hσ : 0 < σ) (hc : 0 < c)
    (hθ : θ₀ ≤ 1/4) (hd : Cl.direct ≤ 1) :
    ∃ Y β₁ : ℝ, 1 ≤ Y ∧ ∀ (A : History (pairGroup (ZMod m₀ × ZMod m₁))) (p : ℕ), First A Cl σ c θ₀ Cq q p → β₁ ≤ A.levels.clock.bar →
      ∀ N : ℕ, P (comp (ZMod m₀ × ZMod m₁)) A N p 0 {pat fun _ => 0} ≤ Y * P (comp (ZMod m₀ × ZMod m₁)) A N p 0 {hol61 h₀} ∧
        P (comp (ZMod m₀ × ZMod m₁)) A N p 0 {hol16 h₁} ≤ Y * P (comp (ZMod m₀ × ZMod m₁)) A N p 0 {holD h₀ h₁} := by
  obtain ⟨c0, Cf, Cb, Cn, kf, kb, kn, l0, β₁, -, H⟩ := weak_of (ZMod m₀ × ZMod m₁) Cl Cq q hσ hc hθ hd
  obtain ⟨K₁, -, H1⟩ := YMR110x.quo_any hσ Cl.quadratic_pos hd hc.le 1
  obtain ⟨K₂, -, H2⟩ := YMR110x.quo_any hσ Cl.quadratic_pos hd hc.le 6
  obtain ⟨Y₁, hY₁⟩ : ∃ Y₁ : ℝ, Y₁ = 2 ^ (Fintype.card (ZMod m₀ × ZMod m₁) + 1) *
    Real.exp (K₁ * (6 : ℕ)) ^ Fintype.card (ZMod q₀ × ZMod m₁) + 1 := ⟨_, rfl⟩
  obtain ⟨Y₂, hY₂⟩ : ∃ Y₂ : ℝ, Y₂ = 2 ^ (Fintype.card (ZMod m₀ × ZMod q₁) + 1) *
    Real.exp (K₂ * (6 : ℕ)) ^ Fintype.card (ZMod q₀ × ZMod q₁) + 1 := ⟨_, rfl⟩
  have y1 : 1 ≤ Y₁ := by rw [hY₁]; exact le_add_of_nonneg_left (by positivity)
  have y2 : 0 ≤ Y₂ := by rw [hY₂]; positivity
  refine ⟨Y₁ + Y₂, β₁, by linarith, fun A p F hb N => ?_⟩
  have W := H A p F hb N
  have hb0 := W.b_pos
  have hK := card_pos' (ZMod m₀ × ZMod m₁)
  have hβ : 0 < A.levels.clock.bar / (2 * (Fintype.card (ZMod m₀ × ZMod m₁) : ℝ)) := by positivity
  have c1 : Fintype.card (ZMod m₀ × ZMod m₁) = 6 * Fintype.card (ZMod q₀ × ZMod m₁) := by
    rw [Fintype.card_prod, Fintype.card_prod, ZMod.card, ZMod.card, ZMod.card, h₀, Nat.mul_assoc]
  have c2 : Fintype.card (ZMod m₀ × ZMod q₁) = 6 * Fintype.card (ZMod q₀ × ZMod q₁) := by
    rw [Fintype.card_prod, Fintype.card_prod, ZMod.card, ZMod.card, ZMod.card, h₀, Nat.mul_assoc]
  have u1 := UK_any (J := ZMod m₀ × ZMod m₁) (J' := ZMod q₀ × ZMod m₁) W.consts.haar.1 Cl.quadratic_pos hd hβ
    (H1 (A.S.side 0 p) 6 W.rows (adm_of W.dens.bounds) _ hβ) c1
  have u2 := UK_any (J := ZMod m₀ × ZMod q₁) (J' := ZMod q₀ × ZMod q₁) W.consts.haar.1 Cl.quadratic_pos hd hβ
    (H2 (A.S.side 0 p) 6 W.rows (adm_of W.dens.bounds) _ hβ) c2
  have w1 := weight_compare W (c1_r (one6 m₀) (one6 m₁)) (c3_r (one6 m₀) (one6 m₁)) (c1_r h₀ (one6 m₁)) (c3_r h₀ (one6 m₁)) (by positivity) u1
  have w2 := weight_compare W (c1_r (one6 m₀) h₁) (c3_r (one6 m₀) h₁) (c1_r h₀ h₁) (c3_r h₀ h₁) (by positivity) u2
  rw [← hY₁] at w1
  rw [← hY₂] at w2
  have p1 := prob_compare F.selected (c1_r (one6 m₀) (one6 m₁)) (c1_r h₀ (one6 m₁)) w1
  have p2 := prob_compare F.selected (c1_r (one6 m₀) h₁) (c1_r h₀ h₁) w2
  have n1 : 0 ≤ P (comp (ZMod m₀ × ZMod m₁)) A N p 0 {hol61 h₀} := by
    have := coarse_error F.selected W (B := fun _ => 0) (c1_r h₀ (one6 m₁)) (c3_r h₀ (one6 m₁)) fun _ => rfl
    have h5 : 0 ≤ 14 * ((A.S.period p).val : ℝ) ^ 4 * Real.exp (-(A.levels.clock.bar / 2)) := by positivity
    linarith
  have n2 : 0 ≤ P (comp (ZMod m₀ × ZMod m₁)) A N p 0 {holD h₀ h₁} := by
    have := coarse_error F.selected W (B := fun _ => 0) (c1_r h₀ h₁) (c3_r h₀ h₁) fun _ => rfl
    have h5 : 0 ≤ 14 * ((A.S.period p).val : ℝ) ^ 4 * Real.exp (-(A.levels.clock.bar / 2)) := by positivity
    linarith
  refine ⟨?_, ?_⟩
  · rw [pat_dr]
    exact p1.trans (mul_le_mul_of_nonneg_right (by linarith) n1)
  · exact p2.trans (mul_le_mul_of_nonneg_right (by linarith) n2)

/-- **On the finest lattice** the boxes (6n, n) and (n, 6n) have the same weight. -/
theorem swap_61 (h₀ : m₀ = 6 * q₀) (h₁ : m₁ = 6 * q₁) {A : History (pairGroup (ZMod m₀ × ZMod m₁))} (hA : A.Selected) (N p : ℕ) :
    P (comp (ZMod m₀ × ZMod m₁)) A N p N {hol61 h₀} = P (comp (ZMod m₀ × ZMod m₁)) A N p N {hol16 h₁} := by
  have a1 := rect_formula h₀ (one6 m₁) (fun _ => 0) (A.S.side N p) (A.β N p N)
  have a2 := rect_formula (one6 m₀) h₁ (fun _ => 0) (A.S.side N p) (A.β N p N)
  simp only [cls_zero, Finset.prod_const, Finset.card_univ, Fintype.card_prod, ZMod.card] at a1 a2
  rw [YMR110x.Z_congr (LL_bx 6 1 (A.S.side N p)), YMR110x.Z_swap] at a1
  rw [YMR110x.Z_congr (LL_bx 1 6 (A.S.side N p))] at a2
  have e : q₀ * m₁ = m₀ * q₁ := by
    calc q₀ * m₁ = q₀ * (6 * q₁) := congrArg (q₀ * ·) h₁
      _ = 6 * q₀ * q₁ := by ring
      _ = m₀ * q₁ := congrArg (· * q₁) h₀.symm
  rw [e] at a1
  rw [prob_finest hA, prob_finest hA]
  exact congrArg (· / _) (a1.trans a2.symm)

/-- The probability of a sector with all components of class a is almost the same on the coarsest and on the finest lattice. -/
theorem keep_two (h₀ : m₀ = 6 * q₀) (h₁ : m₁ = 6 * q₁) (Cl : Clip) {σ c θ₀ : ℝ} (Cq : ℝ) (q : ℕ) (hσ : 0 < σ) (hc : 0 < c)
    (hθ : θ₀ ≤ 1/4) (hd : Cl.direct ≤ 1) :
    ∃ β₁ : ℝ, ∀ (A : History (pairGroup (ZMod m₀ × ZMod m₁))) (p : ℕ), First A Cl σ c θ₀ Cq q p → β₁ ≤ A.levels.clock.bar → ∀ N : ℕ,
      ∀ (J : Type) [Fintype J] [DecidableEq J] (k : Fin 4 → ℕ) [∀ i, NeZero (k i)] (δ : ZMod m₀ × ZMod m₁ ≃ J × (∀ i, ZMod (k i)))
        (tr : Axis → ZMod m₀ × ZMod m₁), C1 δ tr → C3 δ →
          P (comp (ZMod m₀ × ZMod m₁)) A N p N {cov δ tr fun _ => 0} ≤ 2 * P (comp (ZMod m₀ × ZMod m₁)) A N p 0 {cov δ tr fun _ => 0} ∧
            P (comp (ZMod m₀ × ZMod m₁)) A N p 0 {cov δ tr fun _ => 0} ≤ 2 * P (comp (ZMod m₀ × ZMod m₁)) A N p N {cov δ tr fun _ => 0} := by
  have h36 := card_rect h₀ h₁
  obtain ⟨β₂, keep⟩ := sectors_keep (π := comp (ZMod m₀ × ZMod m₁)) comp_price
    (pairGroup_nine (by rw [card_C]; exact le_trans (by norm_num) h36))
  obtain ⟨β₁, H⟩ := coarse_every (ZMod m₀ × ZMod m₁) Cl Cq q hσ hc hθ hd
  refine ⟨max β₁ β₂, fun A p F hb N J _ _ k _ δ tr h1 h3 => ?_⟩
  have a1 := H A p F ((le_max_left _ _).trans hb) N J k δ tr h1 h3
  have a2 := keep A F.selected F.penalty_eq F.frame_le F.predictor_le ((le_max_right _ _).trans hb) N p {cov δ tr fun _ => 0}
  have a3 := abs_le.1 (a2.trans a1)
  have a4 : 0 ≤ P (comp (ZMod m₀ × ZMod m₁)) A N p 0 {cov δ tr fun _ => 0} := by
    have h5 : 0 ≤ 14 * ((A.S.period p).val : ℝ) ^ 4 * Real.exp (-(A.levels.clock.bar / 2)) := by positivity
    linarith
  constructor <;> linarith [a3.1, a3.2]

/-- **The sector without holonomy against the sector of long boxes, on the finest lattice**: the quotient of the probabilities is at most a
constant, for every history with a large bar, for every depth and for all classes of the copies. -/
theorem trivial_le (h₀ : m₀ = 6 * q₀) (h₁ : m₁ = 6 * q₁) (Cl : Clip) {σ c θ₀ : ℝ} (Cq : ℝ) (q : ℕ) (hσ : 0 < σ) (hc : 0 < c)
    (hθ : θ₀ ≤ 1/4) (hd : Cl.direct ≤ 1) :
    ∃ Cκ β₁ : ℝ, 1 ≤ Cκ ∧ ∀ (A : History (pairGroup (ZMod m₀ × ZMod m₁))) (p : ℕ), First A Cl σ c θ₀ Cq q p → β₁ ≤ A.levels.clock.bar →
      ∀ (N : ℕ) (B : ZMod m₀ × ZMod m₁ → ZMod 2), 2 ≤ (A.S.side N p).val →
        P (comp (ZMod m₀ × ZMod m₁)) A N p N {pat B} ≤ Cκ * P (comp (ZMod m₀ × ZMod m₁)) A N p N {holD h₀ h₁} := by
  obtain ⟨Y, β₁, hY, H⟩ := coarse_steps h₀ h₁ Cl Cq q hσ hc hθ hd
  obtain ⟨β₂, G⟩ := keep_two h₀ h₁ Cl Cq q hσ hc hθ hd
  refine ⟨16 * Y * Y, max β₁ β₂, by nlinarith, fun A p F hb N B h2 => ?_⟩
  obtain ⟨s1, s2⟩ := H A p F ((le_max_left _ _).trans hb) N
  have g := G A p F ((le_max_right _ _).trans hb) N
  have g1 := (g _ _ _ _ (c1_r (one6 m₀) (one6 m₁)) (c3_r (one6 m₀) (one6 m₁))).1
  rw [← pat_dr] at g1
  have g2 := (g _ _ _ _ (c1_r h₀ (one6 m₁)) (c3_r h₀ (one6 m₁))).2
  have g3 := (g _ _ _ _ (c1_r (one6 m₀) h₁) (c3_r (one6 m₀) h₁)).1
  have g4 := (g _ _ _ _ (c1_r h₀ h₁) (c3_r h₀ h₁)).2
  have sw := swap_61 h₀ h₁ F.selected N p
  have hY0 : 0 ≤ Y := by linarith
  calc P (comp (ZMod m₀ × ZMod m₁)) A N p N {pat B} ≤ P (comp (ZMod m₀ × ZMod m₁)) A N p N {pat fun _ => 0} := pat_le F.selected h2 B
    _ ≤ 2 * P (comp (ZMod m₀ × ZMod m₁)) A N p 0 {pat fun _ => 0} := g1
    _ ≤ 2 * (Y * P (comp (ZMod m₀ × ZMod m₁)) A N p 0 {hol61 h₀}) := by linarith
    _ ≤ 2 * (Y * (2 * P (comp (ZMod m₀ × ZMod m₁)) A N p N {hol61 h₀})) := by gcongr
    _ = 2 * (Y * (2 * P (comp (ZMod m₀ × ZMod m₁)) A N p N {hol16 h₁})) := by rw [sw]
    _ ≤ 2 * (Y * (2 * (2 * P (comp (ZMod m₀ × ZMod m₁)) A N p 0 {hol16 h₁}))) := by gcongr
    _ ≤ 2 * (Y * (2 * (2 * (Y * P (comp (ZMod m₀ × ZMod m₁)) A N p 0 {holD h₀ h₁})))) := by gcongr
    _ ≤ 2 * (Y * (2 * (2 * (Y * (2 * P (comp (ZMod m₀ × ZMod m₁)) A N p N {holD h₀ h₁}))))) := by gcongr
    _ = 16 * Y * Y * P (comp (ZMod m₀ × ZMod m₁)) A N p N {holD h₀ h₁} := by ring

/-! ### A lower bound for the probability of the sector of long boxes -/

/-- The numbers behind `prob_low`: `L` is the logarithm of the bar, `l` the period. -/
theorem num_low {M₁ Cq L l big lb : ℝ} {q : ℕ} (hM : 0 ≤ M₁) (hl : 1 ≤ l) (hL : 1 ≤ L) (hlq : l ≤ Cq * L ^ q)
    (hL2 : 2 * (M₁ * |Cq| ^ 6) ≤ L) (hbig : lb * l ^ 4 + big + 4 ≤ M₁ * l ^ 6 * (1 + L)) : lb * l ^ 4 + big + 4 ≤ L ^ (6 * q + 2) := by
  have h1 : l ^ 6 ≤ |Cq| ^ 6 * L ^ (6 * q) := by
    have h2 : l ≤ |Cq| * L ^ q := hlq.trans (mul_le_mul_of_nonneg_right (le_abs_self Cq) (by positivity))
    refine (pow_le_pow_left₀ (by linarith) h2 6).trans (le_of_eq ?_)
    rw [mul_pow, ← pow_mul, Nat.mul_comm q 6]
  have hp : 0 ≤ L ^ (6 * q) := by positivity
  calc lb * l ^ 4 + big + 4 ≤ M₁ * l ^ 6 * (1 + L) := hbig
    _ ≤ M₁ * (|Cq| ^ 6 * L ^ (6 * q)) * (2 * L) :=
        mul_le_mul (mul_le_mul_of_nonneg_left h1 hM) (by linarith) (by linarith) (by positivity)
    _ = 2 * (M₁ * |Cq| ^ 6) * (L ^ (6 * q) * L) := by ring
    _ ≤ L * (L ^ (6 * q) * L) := mul_le_mul_of_nonneg_right hL2 (by positivity)
    _ = L ^ (6 * q + 2) := by ring

/-- **The sector of long boxes is not too rare**: its probability on the finest lattice is at least `exp (-(log bar)^(6q+2))`. -/
theorem prob_low (h₀ : m₀ = 6 * q₀) (h₁ : m₁ = 6 * q₁) (Cl : Clip) {σ c θ₀ : ℝ} (Cq : ℝ) (q : ℕ) (hσ : 0 < σ) (hc : 0 < c)
    (hθ : θ₀ ≤ 1/4) (hd : Cl.direct ≤ 1) :
    ∃ β₁ : ℝ, ∀ (A : History (pairGroup (ZMod m₀ × ZMod m₁))) (p : ℕ), First A Cl σ c θ₀ Cq q p → β₁ ≤ A.levels.clock.bar → ∀ N : ℕ,
      Real.exp (-Real.log A.levels.clock.bar ^ (6 * q + 2)) ≤ P (comp (ZMod m₀ × ZMod m₁)) A N p N {holD h₀ h₁} := by
  obtain ⟨c0, Cf, Cb, Cn, kf, kb, kn, l0, β₁, -, H⟩ := weak_of (ZMod m₀ × ZMod m₁) Cl Cq q hσ hc hθ hd
  obtain ⟨β₂, G⟩ := keep_two h₀ h₁ Cl Cq q hσ hc hθ hd
  obtain ⟨K, hK⟩ : ∃ K : ℝ, K = (Fintype.card (ZMod m₀ × ZMod m₁) : ℝ) := ⟨_, rfl⟩
  obtain ⟨M₂, hM₂⟩ : ∃ M₂ : ℝ, M₂ = K * (37 + 12 * K ^ 2 + 4 * c ^ 2 + 3 * |Real.log c0|) := ⟨_, rfl⟩
  obtain ⟨M₁, hM₁⟩ : ∃ M₁ : ℝ, M₁ = lab4 (ZMod m₀ × ZMod m₁) + M₂ + 4 := ⟨_, rfl⟩
  have hK0 : 0 ≤ K := by rw [hK]; positivity
  have hlab : 0 ≤ lab4 (ZMod m₀ × ZMod m₁) := mul_nonneg (by norm_num) (Real.log_natCast_nonneg _)
  have hM20 : 0 ≤ M₂ := by rw [hM₂]; positivity
  have hM10 : 0 ≤ M₁ := by rw [hM₁]; positivity
  refine ⟨max (max β₁ β₂) (Real.exp (max 1 (2 * (M₁ * |Cq| ^ 6)))), fun A p F hb N => ?_⟩
  have b1 : β₁ ≤ A.levels.clock.bar := ((le_max_left _ _).trans (le_max_left _ _)).trans hb
  have b2 : β₂ ≤ A.levels.clock.bar := ((le_max_right _ _).trans (le_max_left _ _)).trans hb
  have b3 : Real.exp (max 1 (2 * (M₁ * |Cq| ^ 6))) ≤ A.levels.clock.bar := (le_max_right _ _).trans hb
  have W := H A p F b1 N
  have hL : max 1 (2 * (M₁ * |Cq| ^ 6)) ≤ Real.log A.levels.clock.bar := by
    rw [Real.le_log_iff_exp_le (lt_of_lt_of_le (Real.exp_pos _) b3)]; exact b3
  have hL1 : 1 ≤ Real.log A.levels.clock.bar := (le_max_left _ _).trans hL
  have hside : (A.S.side 0 p).val = (A.S.period p).val := A.side_zero p
  have hl1 : (1 : ℝ) ≤ ((A.S.side 0 p).val : ℝ) := by exact_mod_cast (A.S.side 0 p).pos
  have hl6 : ((A.S.side 0 p).val : ℝ) ^ 4 ≤ ((A.S.side 0 p).val : ℝ) ^ 6 := pow_le_pow_right₀ hl1 (by norm_num)
  have hl60 : (1 : ℝ) ≤ ((A.S.side 0 p).val : ℝ) ^ 6 := one_le_pow₀ hl1
  have hbig := bigK_le (K := Fintype.card (ZMod m₀ × ZMod m₁)) (c0 := c0) (c := c) hl1 (by linarith : 0 ≤ Real.log A.levels.clock.bar)
  rw [← hK, ← hM₂] at hbig
  have h4 : lab4 (ZMod m₀ × ZMod m₁) * ((A.S.side 0 p).val : ℝ) ^ 4 +
      bigK (Fintype.card (ZMod m₀ × ZMod m₁)) c0 c A.levels.clock.bar (A.S.side 0 p).val + 4 ≤
      Real.log A.levels.clock.bar ^ (6 * q + 2) := by
    refine num_low hM10 hl1 hL1 (by rw [hside]; exact F.period_le) ((le_max_right _ _).trans hL) ?_
    have t1 := mul_le_mul_of_nonneg_left hl6 hlab
    have t2 : lab4 (ZMod m₀ × ZMod m₁) * ((A.S.side 0 p).val : ℝ) ^ 6 ≤
        lab4 (ZMod m₀ × ZMod m₁) * ((A.S.side 0 p).val : ℝ) ^ 6 * (1 + Real.log A.levels.clock.bar) :=
      le_mul_of_one_le_right (mul_nonneg hlab (by linarith)) (by linarith)
    have t3 : (4 : ℝ) ≤ 4 * ((A.S.side 0 p).val : ℝ) ^ 6 * (1 + Real.log A.levels.clock.bar) := by
      have t4 : (1 : ℝ) ≤ ((A.S.side 0 p).val : ℝ) ^ 6 * (1 + Real.log A.levels.clock.bar) :=
        one_le_mul_of_one_le_of_one_le hl60 (by linarith)
      linarith
    rw [hM₁]
    linarith
  have g4 := (G A p F b2 N _ _ _ _ (c1_r h₀ h₁) (c3_r h₀ h₁)).2
  have hZ : 0 < partition (pairGroup (ZMod m₀ × ZMod m₁)) (A.S.side N p) (A.β N p N) := partition_pos _
  have e0 := prob_zero F.selected N p (B := fun _ => 0) (c1_r h₀ h₁)
  have z1 := part_le F.selected W
  have z2 := KK_low (ZMod m₀ × ZMod m₁) (A.S.side 0 p)
  have z3 := pair_rough W (B := fun _ => 0) (c1_r h₀ h₁) (c3_r h₀ h₁) fun _ => rfl
  -- the bound on the coarsest lattice
  have low : 2 * Real.exp (-Real.log A.levels.clock.bar ^ (6 * q + 2)) ≤ P (comp (ZMod m₀ × ZMod m₁)) A N p 0 {holD h₀ h₁} := by
    rw [e0, le_div_iff₀ hZ]
    obtain ⟨E, hE⟩ : ∃ E : ℝ, E = (A.rep N p 0).v * ((A.S.side 0 p).val : ℝ) ^ 4 := ⟨_, rfl⟩
    rw [← hE] at z1 z3
    have s6 : (6 : ℝ) ≤ Real.exp 3 := by
      have h1 := Real.exp_one_gt_d9
      have h2 : Real.exp 3 = Real.exp 1 ^ 3 := by rw [← Real.exp_nat_mul]; norm_num
      have h3 : (2.7 : ℝ) ^ 3 ≤ Real.exp 1 ^ 3 := pow_le_pow_left₀ (by norm_num) (by linarith) 3
      rw [h2]; linarith [show (6 : ℝ) ≤ 2.7 ^ 3 by norm_num]
    calc 2 * Real.exp (-Real.log A.levels.clock.bar ^ (6 * q + 2)) *
          partition (pairGroup (ZMod m₀ × ZMod m₁)) (A.S.side N p) (A.β N p N)
        ≤ 2 * Real.exp (-Real.log A.levels.clock.bar ^ (6 * q + 2)) * (3 * Real.exp (E + 2 * (1 / 1000000))) :=
          mul_le_mul_of_nonneg_left z1 (by positivity)
      _ = 6 * (Real.exp (-Real.log A.levels.clock.bar ^ (6 * q + 2)) * Real.exp (E + 2 * (1 / 1000000))) := by ring
      _ ≤ Real.exp 3 * (Real.exp (-Real.log A.levels.clock.bar ^ (6 * q + 2)) * Real.exp (E + 2 * (1 / 1000000))) :=
          mul_le_mul_of_nonneg_right s6 (by positivity)
      _ = Real.exp (3 + (-Real.log A.levels.clock.bar ^ (6 * q + 2) + (E + 2 * (1 / 1000000)))) := by
          rw [Real.exp_add 3, Real.exp_add (-Real.log A.levels.clock.bar ^ (6 * q + 2))]
      _ ≤ Real.exp (-(lab4 (ZMod m₀ × ZMod m₁) * ((A.S.side 0 p).val : ℝ) ^ 4) +
            (E - bigK (Fintype.card (ZMod m₀ × ZMod m₁)) c0 c A.levels.clock.bar (A.S.side 0 p).val)) :=
          Real.exp_le_exp.2 (by linarith)
      _ = Real.exp (-(lab4 (ZMod m₀ × ZMod m₁) * ((A.S.side 0 p).val : ℝ) ^ 4)) *
            Real.exp (E - bigK (Fintype.card (ZMod m₀ × ZMod m₁)) c0 c A.levels.clock.bar (A.S.side 0 p).val) := Real.exp_add _ _
      _ ≤ KK (ZMod m₀ × ZMod m₁) (A.S.side 0 p) * WW (dr h₀ h₁) (sr m₀ m₁ q₀ q₁) (fun _ => 0) (A.rep N p 0).eval :=
          mul_le_mul z2 z3 (Real.exp_pos _).le KK_pos.le
  linarith
end Rect
end YM.Pairs
#print axioms YM.Pairs.pat_le
#print axioms YM.Pairs.trivial_le
#print axioms YM.Pairs.prob_low
