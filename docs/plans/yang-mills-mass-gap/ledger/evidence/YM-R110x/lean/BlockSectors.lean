import YM.RG.Block
/-!
# YM-R110x, Lemma 7: the block step keeps the components

`π : G.El →* Γ` is a homomorphism such that every element with `π u ≠ 1` has price 1.  (For the groups of the note `Γ`
is the group of components.)  The block step is the one of the source, `YM.RG.StepData`.

* `rigid`: a frame of least total price has the components of the transports.
* `prediction_component` (Lemma 7): if every plaquette of the fine field has component 1, then for **every** choice of the
  random tags the prediction of every coarse bond has the component of the straight transport along the bond.
-/
set_option autoImplicit false
noncomputable section
namespace YM.Sectors
open Lattice Wilson RG
open scoped BigOperators

/-! ### Fields with values in a group on the covering lattice -/
section Potential
variable {Γ : Type*} [Group Γ]

/-- The two ways around the corner of every plaquette give the same transport. -/
def Flat (A : Links ℤ Γ) : Prop := ∀ (x : Cover) (i j : Axis), A (x,i) * A (x + step i, j) = A (x,j) * A (x + step j, i)

/-- One step in the direction `i`, as a permutation of the pairs (value, site). -/
def move (A : Links ℤ Γ) (i : Axis) : Equiv.Perm (Γ × Cover) where
  toFun p := (p.1 * A (p.2,i), p.2 + step i)
  invFun p := (p.1 * (A (p.2 - step i, i))⁻¹, p.2 - step i)
  left_inv p := by simp
  right_inv p := by simp

theorem move_apply (A : Links ℤ Γ) (i : Axis) (p : Γ × Cover) : move A i p = (p.1 * A (p.2,i), p.2 + step i) := rfl

theorem move_comm {A : Links ℤ Γ} (h : Flat A) (i j : Axis) : Commute (move A i) (move A j) := by
  apply Equiv.ext
  intro p
  simp only [Equiv.Perm.mul_apply, move_apply, mul_assoc, h p.2 j i]
  rw [add_right_comm]

theorem move_zpow (A : Links ℤ Γ) (i : Axis) (k : ℤ) (p : Γ × Cover) : ((move A i ^ k) p).2 = p.2 + k • step i := by
  induction k using Int.induction_on generalizing p with
  | zero => simp
  | succ k ih =>
    rw [zpow_add_one, Equiv.Perm.mul_apply, ih, move_apply, add_smul, one_smul]
    change p.2 + step i + _ = _
    abel
  | pred k ih =>
    rw [zpow_sub_one, Equiv.Perm.mul_apply, ih, sub_smul, one_smul]
    change p.2 - step i + _ = _
    abel

/-- A flat field on the covering lattice is a pure gauge. -/
theorem exists_potential {A : Links ℤ Γ} (h : Flat A) : ∃ s : Cover → Γ, ∀ x i, s (x + step i) = s x * A (x,i) := by
  let F (x : Cover) : Equiv.Perm (Γ × Cover) :=
    move A 0 ^ (x 0) * (move A 1 ^ (x 1) * (move A 2 ^ (x 2) * move A 3 ^ (x 3)))
  have h2 : ∀ x, (F x (1,0)).2 = x := by
    intro x
    simp only [F, Equiv.Perm.mul_apply, move_zpow]
    funext i
    fin_cases i <;> simp [step_apply]
  have c (i j : Axis) (k : ℤ) : move A i ^ k * move A j = move A j * move A i ^ k :=
    ((move_comm h i j).zpow_left k).eq
  have h1 : ∀ x i, F (x + step i) = move A i * F x := by
    intro x i
    simp only [F, Pi.add_apply, step_apply]
    fin_cases i
    · simp only [Fin.zero_eta, if_true, Fin.isValue, one_ne_zero, if_false, add_zero, Fin.reduceEq]
      rw [add_comm (x 0) 1, zpow_one_add, mul_assoc]
    · simp only [Fin.mk_one, if_true, Fin.isValue, zero_ne_one, if_false, add_zero, Fin.reduceEq]
      rw [add_comm (x 1) 1, zpow_one_add, mul_assoc, ← mul_assoc (move A 0 ^ _) (move A 1), c 0 1, mul_assoc]
    · simp only [Fin.reduceFinMk, if_true, Fin.isValue, if_false, add_zero, Fin.reduceEq]
      rw [add_comm (x 2) 1, zpow_one_add, mul_assoc, ← mul_assoc (move A 1 ^ _) (move A 2), c 1 2, mul_assoc,
        ← mul_assoc (move A 0 ^ _) (move A 2), c 0 2, mul_assoc]
    · simp only [Fin.reduceFinMk, if_true, Fin.isValue, if_false, add_zero, Fin.reduceEq]
      rw [add_comm (x 3) 1, zpow_one_add, ← mul_assoc (move A 2 ^ _) (move A 3), c 2 3, mul_assoc,
        ← mul_assoc (move A 1 ^ _) (move A 3), c 1 3, mul_assoc, ← mul_assoc (move A 0 ^ _) (move A 3), c 0 3, mul_assoc]
  refine ⟨fun x => (F x (1,0)).1, fun x i => ?_⟩
  change (F (x + step i) (1,0)).1 = (F x (1,0)).1 * A (x,i)
  rw [h1, Equiv.Perm.mul_apply, move_apply, h2]

/-- With a potential every transport is a difference. -/
theorem travel_potential {A : Links ℤ Γ} {s : Cover → Γ} (h : ∀ x i, s (x + step i) = s x * A (x,i)) (x : Cover)
    (w : Walk) : travel A x w = (s x)⁻¹ * s (stop x w) := by
  induction w generalizing x with
  | nil => simp [travel, stop]
  | cons d w ih =>
    have h1 : d.read A x = (s x)⁻¹ * s (x + d.vec) := by
      rcases d with ⟨i, b | b⟩
      · change A (x,i) = (s x)⁻¹ * s (x + step i)
        rw [h, inv_mul_cancel_left]
      · change (A (x - step i, i))⁻¹ = (s x)⁻¹ * s (x + -step i)
        have h2 := h (x - step i) i
        rw [sub_add_cancel] at h2
        rw [h2, ← sub_eq_add_neg, mul_inv_rev, inv_mul_cancel_right]
    rw [travel, stop, ih, h1, mul_assoc, mul_inv_cancel_left]
end Potential

section Hom
variable {K Γ : Type*} [Group K] [Group Γ] (π : K →* Γ)

/-- The component field. -/
def comp {R : Type*} (U : Links R K) : Links R Γ := fun e => π (U e)

theorem map_travel {R : Type*} [AddCommGroup R] [One R] (U : Links R K) (x : Four R) (w : Walk) :
    π (travel U x w) = travel (comp π U) x w := by
  induction w generalizing x with
  | nil => simp [travel]
  | cons d w ih =>
    rw [travel, travel, map_mul, ih]
    congr 1
    rcases d with ⟨i, b | b⟩ <;> simp [Step.read, Step.used, comp]

/-- Every plaquette has component 1. -/
def FlatAt {n : Side} (U : Links (Per n) K) : Prop := ∀ p : Face (Per n), π (faceValue U p) = 1

theorem flat_cover {n : Side} {U : Links (Per n) K} (h : FlatAt π U) (b : Site n) : Flat (comp π (expandAt b U)) := by
  have key : ∀ (x : Cover) (i j : Axis), i < j →
      comp π (expandAt b U) (x,i) * comp π (expandAt b U) (x + step i, j) =
        comp π (expandAt b U) (x,j) * comp π (expandAt b U) (x + step j, i) := by
    intro x i j hij
    have h1 := h (wrap n x + b, ⟨(i,j),hij⟩)
    have h2 : faceValue U (wrap n x + b, ⟨(i,j),hij⟩) = travel (expandAt b U) x (square i j) := (travel_at b U x _).symm
    rw [h2, map_travel] at h1
    simp only [square, travel, Step.pos_read, Step.neg_read, Step.vec_pos, Step.vec_neg, mul_one] at h1
    have e1 : x + step i + step j - step i = x + step j := by abel
    have e2 : x + step i + step j + -step i - step j = x := by abel
    rw [e1, e2, ← mul_assoc, ← mul_assoc, mul_inv_eq_one, mul_inv_eq_iff_eq_mul] at h1
    exact h1
  intro x i j
  rcases lt_trichotomy i j with hij | hij | hij
  · exact key x i j hij
  · subst hij; rfl
  · exact (key x j i hij).symm
end Hom

/-! ### A frame of least price -/
section Rigid
variable {G : Gauge} {X L : Type*} [Fintype X] [Fintype L]

/-- The price of the pair `(x,y)` along the route `l` in the frame `h`. -/
def pairPrice (T : X → X → L → G.El) (h : X → G.El) (x y : X) (l : L) : ℝ := G.price (h x * T x y l * (h y)⁻¹)

def total (T : X → X → L → G.El) (h : X → G.El) : ℝ := ∑ x, ∑ y, ∑ l, pairPrice T h x y l

theorem total_left (T : X → X → L → G.El) (h : X → G.El) (k : G.El) : total T (fun x => k * h x) = total T h := by
  unfold total pairPrice
  refine Finset.sum_congr rfl fun x _ => Finset.sum_congr rfl fun y _ => Finset.sum_congr rfl fun l _ => ?_
  rw [mul_inv_rev, ← G.price_conj k (h x * T x y l * (h y)⁻¹)]
  simp only [mul_assoc]

/-- `price (u v) ≤ 4/25 + 2 price v` if `chord u ≤ 2/5` -/
theorem price_mul_le {u v : G.El} (hu : G.chord u ≤ 2/5) : G.price (u*v) ≤ 4/25 + 2 * G.price v := by
  have h1 := G.chord_triangle u v
  have h2 := G.chord_price (u*v)
  have h3 := G.chord_price v
  have h4 := G.chord_nonneg (u*v)
  have h5 := G.chord_nonneg v
  have h6 := G.chord_nonneg u
  nlinarith [sq_nonneg (G.chord u - G.chord v), pow_le_pow_left₀ h4 h1 2, pow_le_pow_left₀ h6 hu 2]

theorem rigid [Nonempty L] {Γ : Type*} (T : X → X → L → G.El) (h₀ h : X → G.El) (a : X → Γ)
    (h0 : ∀ x y l, G.chord (h₀ x * T x y l * (h₀ y)⁻¹) ≤ 1/5) (hmin : ∀ h', total T h ≤ total T h')
    (ha : ∀ x y l, a x ≠ a y → pairPrice T h x y l = 1) (x y : X) : a x = a y := by
  classical
  haveI : Nonempty X := ⟨x⟩
  have hK : (0:ℝ) < Fintype.card L := by exact_mod_cast Fintype.card_pos
  have hN : (0:ℝ) < Fintype.card X := by exact_mod_cast Fintype.card_pos
  set K : ℝ := (Fintype.card L : ℝ) with hKd
  set N : ℝ := (Fintype.card X : ℝ) with hNd
  have p0 : ∀ h x y l, 0 ≤ pairPrice T h x y l := fun h x y l => (G.price_range _).1
  have p2 : ∀ h x y l, pairPrice T h x y l ≤ 2 := fun h x y l => (G.price_range _).2
  have q0 : ∀ x y l, pairPrice T h₀ x y l ≤ 1/50 := by
    intro x y l
    have h1 := G.chord_price (h₀ x * T x y l * (h₀ y)⁻¹)
    have h2 := pow_le_pow_left₀ (G.chord_nonneg _) (h0 x y l) 2
    unfold pairPrice; linarith
  -- the total price is small
  have t0 : total T h ≤ N * (N * (K * (1/50))) := by
    refine (hmin h₀).trans ?_
    have h1 : total T h₀ ≤ ∑ _x : X, ∑ _y : X, ∑ _l : L, (1/50 : ℝ) :=
      Finset.sum_le_sum fun x _ => Finset.sum_le_sum fun y _ => Finset.sum_le_sum fun l _ => q0 x y l
    simpa only [Finset.sum_const, Finset.card_univ, nsmul_eq_mul] using h1
  have tn : 0 ≤ total T h := Finset.sum_nonneg fun x _ => Finset.sum_nonneg fun y _ => Finset.sum_nonneg fun l _ => p0 h x y l
  -- a value that almost all points have
  obtain ⟨x0, hx0⟩ : ∃ x0, ∑ y, ∑ l, pairPrice T h x0 y l ≤ N * (K * (1/50)) := by
    by_contra hcon
    push_neg at hcon
    have h1 := Finset.sum_lt_sum_of_nonempty (s := Finset.univ) Finset.univ_nonempty fun x _ => hcon x
    rw [Finset.sum_const, Finset.card_univ, nsmul_eq_mul] at h1
    exact absurd t0 (not_le.2 h1)
  suffices hall : ∀ y, a y = a x0 by rw [hall x, hall y]
  intro x1
  by_contra hx1
  set W := Finset.univ.filter fun y => a y = a x0 with hW
  set M := Finset.univ.filter fun y => ¬ a y = a x0 with hM
  have hcard : (W.card : ℝ) + M.card = N := by
    have := Finset.card_filter_add_card_filter_not (s := (Finset.univ : Finset X)) fun y => a y = a x0
    rw [hNd, ← Finset.card_univ]; exact_mod_cast this
  have hμ : (M.card : ℝ) * K ≤ N * (K * (1/50)) := by
    have h1 : (M.card : ℝ) * K = ∑ y ∈ M, ∑ l, pairPrice T h x0 y l := by
      have : ∀ y ∈ M, ∑ l, pairPrice T h x0 y l = K := by
        intro y hy
        have hy' : a x0 ≠ a y := fun e => (Finset.mem_filter.1 hy).2 e.symm
        rw [Finset.sum_congr rfl fun l _ => ha x0 y l hy']
        simp [hKd]
      rw [Finset.sum_congr rfl this, Finset.sum_const, nsmul_eq_mul]
    rw [h1]
    exact (Finset.sum_le_univ_sum_of_nonneg fun y => Finset.sum_nonneg fun l _ => p0 h x0 y l).trans hx0
  have hμ' : (M.card : ℝ) ≤ N * (1/50) := by
    have : (M.card : ℝ) * K ≤ N * (1/50) * K := by linarith
    exact le_of_mul_le_mul_right this hK
  have hν : 49/50 * N ≤ W.card := by linarith
  have hν0 : (0:ℝ) < W.card := by linarith
  have hx0W : x0 ∈ W := by simp [hW]
  -- a good reference point
  obtain ⟨y0, hy0, hE⟩ : ∃ y0 ∈ W, ∑ y ∈ W, ∑ l, (pairPrice T h y0 y l + pairPrice T h y y0 l) ≤
      2 * total T h / W.card := by
    apply Finset.exists_le_of_sum_le ⟨x0, hx0W⟩
    rw [Finset.sum_const, nsmul_eq_mul, mul_div_cancel₀ _ hν0.ne']
    have h1 : ∑ y0 ∈ W, ∑ y ∈ W, ∑ l, (pairPrice T h y0 y l + pairPrice T h y y0 l) ≤
        ∑ y0, ∑ y, ∑ l, (pairPrice T h y0 y l + pairPrice T h y y0 l) := by
      refine (Finset.sum_le_sum fun y0 _ => Finset.sum_le_univ_sum_of_nonneg fun y =>
        Finset.sum_nonneg fun l _ => add_nonneg (p0 ..) (p0 ..)).trans ?_
      exact Finset.sum_le_univ_sum_of_nonneg fun y0 => Finset.sum_nonneg fun y _ =>
        Finset.sum_nonneg fun l _ => add_nonneg (p0 ..) (p0 ..)
    have h2 : ∑ y0, ∑ y, ∑ l, (pairPrice T h y0 y l + pairPrice T h y y0 l) = 2 * total T h := by
      simp only [Finset.sum_add_distrib]
      rw [Finset.sum_comm (f := fun y0 y => ∑ l, pairPrice T h y y0 l)]
      unfold total; ring
    linarith
  -- move the one point x1
  set g := h y0 * (h₀ y0)⁻¹ * h₀ x1 with hg
  set h' := Function.update h x1 g with hh'
  have e1 : h' x1 = g := Function.update_self ..
  have e2 : ∀ x, x ≠ x1 → h' x = h x := fun x hx => Function.update_of_ne hx ..
  have hWx : ∀ y ∈ W, y ≠ x1 := fun y hy e => hx1 (e ▸ (Finset.mem_filter.1 hy).2)
  have loop : ∀ x y l, G.chord ((h₀ x * T x y l * (h₀ y)⁻¹)⁻¹) ≤ 1/5 := fun x y l => by rw [G.chord_inv]; exact h0 x y l
  -- the prices of the pairs with x1
  have c1 : ∀ y ∈ W, ∀ l, pairPrice T h' x1 y l ≤ 4/25 + 2 * pairPrice T h y0 y l := by
    intro y hy l
    unfold pairPrice
    rw [e1, e2 y (hWx y hy)]
    have e : g * T x1 y l * (h y)⁻¹ =
        (h y0 * (h₀ y0)⁻¹) * ((h₀ x1 * T x1 y l * (h₀ y)⁻¹) * (h₀ y0 * T y0 y l * (h₀ y)⁻¹)⁻¹) * (h y0 * (h₀ y0)⁻¹)⁻¹ *
          (h y0 * T y0 y l * (h y)⁻¹) := by rw [hg]; group
    rw [e]
    apply price_mul_le
    rw [G.chord_conj]
    refine (G.chord_triangle _ _).trans ?_
    have := h0 x1 y l; have := loop y0 y l; linarith
  have c2 : ∀ x ∈ W, ∀ l, pairPrice T h' x x1 l ≤ 4/25 + 2 * pairPrice T h x y0 l := by
    intro x hx l
    unfold pairPrice
    rw [e1, e2 x (hWx x hx)]
    have e : (h x * T x x1 l * g⁻¹)⁻¹ =
        (h y0 * (h₀ y0)⁻¹) * ((h₀ x * T x x1 l * (h₀ x1)⁻¹)⁻¹ * (h₀ x * T x y0 l * (h₀ y0)⁻¹)) * (h y0 * (h₀ y0)⁻¹)⁻¹ *
          (h x * T x y0 l * (h y0)⁻¹)⁻¹ := by rw [hg]; group
    rw [← G.price_inv, e, ← G.price_inv (h x * T x y0 l * (h y0)⁻¹)]
    apply price_mul_le
    rw [G.chord_conj]
    refine (G.chord_triangle _ _).trans ?_
    have := h0 x y0 l; have := loop x x1 l; linarith
  -- pointwise comparison
  let B1 (y : X) (l : L) : ℝ := if y ∈ W then 2 * pairPrice T h y0 y l - 21/25 else 2
  let B2 (x : X) (l : L) : ℝ := if x ∈ W then 2 * pairPrice T h x y0 l - 21/25 else 2
  have hx1W : x1 ∉ W := fun hw => hx1 (Finset.mem_filter.1 hw).2
  have hB : ∀ x y l, pairPrice T h' x y l ≤
      pairPrice T h x y l + ((if x = x1 then B1 y l else 0) + (if y = x1 then B2 x l else 0)) := by
    intro x y l
    by_cases hx : x = x1
    · subst hx
      by_cases hy : y = x
      · subst hy
        simp only [if_true, B1, B2, if_neg hx1W]
        have := p2 h' y y l; have := p0 h y y l; linarith
      · simp only [if_true, if_neg hy, add_zero, B1]
        by_cases hw : y ∈ W
        · rw [if_pos hw]
          have h1 := c1 y hw l
          have h2 : pairPrice T h x y l = 1 := ha x y l fun e => hx1 (e.trans (Finset.mem_filter.1 hw).2)
          linarith
        · rw [if_neg hw]; have := p2 h' x y l; have := p0 h x y l; linarith
    · by_cases hy : y = x1
      · subst hy
        simp only [if_true, if_neg hx, zero_add, B2]
        by_cases hw : x ∈ W
        · rw [if_pos hw]
          have h1 := c2 x hw l
          have h2 : pairPrice T h x y l = 1 := ha x y l fun e => hx1 (e.symm.trans (Finset.mem_filter.1 hw).2)
          linarith
        · rw [if_neg hw]; have := p2 h' x y l; have := p0 h x y l; linarith
      · simp only [if_neg hx, if_neg hy, add_zero]
        unfold pairPrice
        rw [e2 x hx, e2 y hy]
  -- the sums
  have s1 : ∀ B : X → L → ℝ, ∀ E : X → L → ℝ, (∀ y l, B y l = if y ∈ W then 2 * E y l - 21/25 else 2) →
      ∑ y, ∑ l, B y l = 2 * ∑ y ∈ W, ∑ l, E y l - 21/25 * (W.card * K) + 2 * (M.card * K) := by
    intro B E hBE
    rw [← Finset.sum_filter_add_sum_filter_not Finset.univ fun y => a y = a x0]
    have h1 : ∑ y ∈ W, ∑ l, B y l = 2 * ∑ y ∈ W, ∑ l, E y l - 21/25 * (W.card * K) := by
      have : ∀ y ∈ W, ∑ l, B y l = 2 * ∑ l, E y l - 21/25 * K := by
        intro y hy
        rw [Finset.sum_congr rfl fun l _ => (hBE y l).trans (if_pos hy), Finset.sum_sub_distrib, ← Finset.mul_sum]
        simp [hKd]; ring
      rw [Finset.sum_congr rfl this, Finset.sum_sub_distrib, ← Finset.mul_sum, Finset.sum_const, nsmul_eq_mul]
      ring
    have h2 : ∑ y ∈ M, ∑ l, B y l = 2 * (M.card * K) := by
      have : ∀ y ∈ M, ∑ l, B y l = 2 * K := by
        intro y hy
        have hn : y ∉ W := fun hw => (Finset.mem_filter.1 hy).2 (Finset.mem_filter.1 hw).2
        rw [Finset.sum_congr rfl fun l _ => (hBE y l).trans (if_neg hn)]
        simp [hKd]; ring
      rw [Finset.sum_congr rfl this, Finset.sum_const, nsmul_eq_mul]; ring
    change ∑ y ∈ W, _ + ∑ y ∈ M, _ = _
    rw [h1, h2]
  have s2 : total T h' ≤ total T h + (∑ y, ∑ l, B1 y l + ∑ x, ∑ l, B2 x l) := by
    have h1 : total T h' ≤ ∑ x, ∑ y, ∑ l, (pairPrice T h x y l +
        ((if x = x1 then B1 y l else 0) + (if y = x1 then B2 x l else 0))) :=
      Finset.sum_le_sum fun x _ => Finset.sum_le_sum fun y _ => Finset.sum_le_sum fun l _ => hB x y l
    refine h1.trans (le_of_eq ?_)
    simp only [Finset.sum_add_distrib]
    congr 1
    congr 1
    · rw [Finset.sum_eq_single x1]
      · simp
      · intro x _ hx; simp [hx]
      · simp
    · refine Finset.sum_congr rfl fun x _ => ?_
      rw [Finset.sum_eq_single x1]
      · simp
      · intro y _ hy; simp [hy]
      · simp
  rw [s1 B1 (fun y l => pairPrice T h y0 y l) (fun y l => rfl), s1 B2 (fun x l => pairPrice T h x y0 l) (fun x l => rfl)] at s2
  have s3 : ∑ y ∈ W, ∑ l, pairPrice T h y0 y l + ∑ y ∈ W, ∑ l, pairPrice T h y y0 l ≤ 2 * total T h / W.card := by
    rw [← Finset.sum_add_distrib]
    refine le_trans (le_of_eq (Finset.sum_congr rfl fun y _ => ?_)) hE
    rw [Finset.sum_add_distrib]
  have s4 : 2 * total T h / W.card ≤ 21/500 * (W.card * K) := by
    rw [div_le_iff₀ hν0]
    have h1 : N ^ 2 ≤ (50/49 * W.card) ^ 2 := pow_le_pow_left₀ hN.le (by linarith) 2
    have h2 := mul_le_mul_of_nonneg_right h1 hK.le
    nlinarith
  have s5 : (M.card : ℝ) * K ≤ 1/49 * (W.card * K) := by
    have : (M.card : ℝ) ≤ 1/49 * W.card := by linarith
    nlinarith
  have s6 : 0 < (W.card : ℝ) * K := mul_pos hν0 hK
  have := hmin h'
  linarith
end Rigid

/-! ### Lemma 7 -/
section Step
variable {G : Gauge} {Γ : Type*} [Group Γ] (π : G.El →* Γ)

theorem axial_component {V : CoverConfig G} {s : Cover → Γ} (hs : ∀ x i, s (x + step i) = s x * comp π V (x,i))
    (P : Patch) (t : P.FrameTag) (x : P.Points) : π (P.axial V t x) = (s t.1.val)⁻¹ * s x.val := by
  unfold Patch.axial
  rw [map_travel, travel_potential hs, route_end]

theorem route_component {V : CoverConfig G} {s : Cover → Γ} (hs : ∀ x i, s (x + step i) = s x * comp π V (x,i))
    (x y : Cover) (l : Order) : π (travel V x (route x y l)) = (s x)⁻¹ * s y := by
  rw [map_travel, travel_potential hs, route_end]

/-- Every frame has the component of the transport from the center. -/
theorem frame_component (hπ : ∀ u, π u ≠ 1 → G.price u = 1) {V : CoverConfig G} {s : Cover → Γ}
    (hs : ∀ x i, s (x + step i) = s x * comp π V (x,i)) (P : Patch) (C : KernelChoices) (hC : C.frame_cut ≤ 1/5)
    (t : P.FrameTag) (x : P.Points) : π (P.frame C V t x) = (s 0)⁻¹ * s x.val := by
  classical
  unfold Patch.frame
  split
  · rename_i hu
    -- the frame of least score
    set h := P.selected V with hh
    have hsel : P.minimizing V h := (P.min_exists V).choose_spec
    let T (x y : P.Points) (l : Order) : G.El := travel V x.val (route x.val y.val l)
    have hscore : ∀ k : P.Frame G, P.score V k = (Fintype.card P.Points : ℝ)⁻¹ * ((Fintype.card P.Points : ℝ)⁻¹ *
        ((Fintype.card Order : ℝ)⁻¹ * total T k)) := by
      intro k
      simp only [Patch.score, Patch.average, total, pairPrice, Patch.via, T, Finset.mul_sum]
    have hc1 : (0:ℝ) < (Fintype.card P.Points : ℝ)⁻¹ := inv_pos.2 (by exact_mod_cast Fintype.card_pos)
    have hc2 : (0:ℝ) < (Fintype.card Order : ℝ)⁻¹ := inv_pos.2 (by exact_mod_cast Fintype.card_pos)
    have hmin : ∀ h', total T h ≤ total T h' := by
      intro h'
      have h1 := hsel.2 (fun x => (h' P.center)⁻¹ * h' x) (by simp)
      rw [hscore, hscore, total_left] at h1
      exact le_of_mul_le_mul_left (le_of_mul_le_mul_left (le_of_mul_le_mul_left h1 hc1) hc1) hc2
    let a (x : P.Points) : Γ := π (h x) * (s x.val)⁻¹
    have ha : ∀ x y l, a x ≠ a y → pairPrice T h x y l = 1 := by
      intro x y l hxy
      apply hπ
      intro h1
      apply hxy
      simp only [map_mul, map_inv, T, route_component π hs] at h1
      have h2 : a x * (a y)⁻¹ = 1 := by rw [← h1]; simp only [a]; group
      exact mul_inv_eq_one.1 h2
    have h0 : ∀ x y l, G.chord (P.axial V (P.center,1) x * T x y l * (P.axial V (P.center,1) y)⁻¹) ≤ 1/5 :=
      fun x y l => (hu 1 l x y).le.trans hC
    have h1 := rigid T (P.axial V (P.center,1)) h a h0 hmin ha x P.center
    simp only [a, hsel.1, map_one, one_mul] at h1
    have h2 : π (h x) = (s P.center.val)⁻¹ * s x.val := mul_inv_eq_iff_eq_mul.1 h1
    exact h2
  · simp only [map_mul, map_inv, axial_component π hs]
    change ((s t.1.val)⁻¹ * s 0)⁻¹ * _ = _
    group

theorem stop_replicate (x : Cover) (i : Axis) (k : ℕ) : stop x (List.replicate k (posDir i)) = x + k • step i := by
  induction k generalizing x with
  | zero => simp [stop]
  | succ k ih => rw [List.replicate_succ, stop, ih, Step.vec_pos, succ_nsmul]; abel

variable {c f : Side} (S : StepData c f)

/-- The cover seen from the next coarse site is the shifted cover. -/
theorem expand_next (U : Config G f) (x : Site c) (i : Axis) (y : Cover) (j : Axis) :
    expandAt (S.ratio.embed (x + step i)) U (y,j) = expandAt (S.ratio.embed x) U (y + S.patch.L.val • step i, j) := by
  have h1 : S.ratio.embed (x + step i) = S.ratio.embed x + wrap f (S.patch.L.val • step i) := by
    rw [← Ratio.root_embed, map_add, Ratio.root_embed, Ratio.root_embed, ← wrap_step c i, Ratio.embed_wrap]; rfl
  unfold expandAt
  rw [h1, map_add]
  congr 2
  abel

/-- The component of the straight transport along the coarse bond `e`. -/
def straightComp (U : Config G f) (e : Edge (Site c)) : Γ :=
  π (travel U (S.ratio.embed e.1) (List.replicate S.patch.L.val (posDir e.2)))

/-- **Lemma 7.** -/
theorem prediction_component (hπ : ∀ u, π u ≠ 1 → G.price u = 1) (hC : S.kernel.frame_cut ≤ 1/5)
    (hD : S.kernel.predictor_cut ≤ 1) {U : Config G f} (hU : FlatAt π U) (t : S.Choices) (e : Edge (Site c)) :
    π (S.prediction U t e) = straightComp π S U e := by
  classical
  obtain ⟨x, i⟩ := e
  obtain ⟨s, hs⟩ := exists_potential (flat_cover π hU (S.ratio.embed x))
  set v : Cover := S.patch.L.val • step i with hv
  have hs' : ∀ y j, s (y + step j + v) = s (y + v) * comp π (expandAt (S.ratio.embed (x + step i)) U) (y,j) := by
    intro y j
    rw [add_right_comm, hs]
    unfold comp
    rw [expand_next S U x i y j]
  -- all the connectors have the same component
  have hY : ∀ y, π (S.connector U t.1 (x,i) y) = (s 0)⁻¹ * s v := by
    intro y
    unfold StepData.connector StepData.frames
    rw [map_mul, map_mul, map_inv, frame_component π hπ hs _ _ hC,
      frame_component π hπ (s := fun y => s (y + v)) hs' _ _ hC, map_travel, travel_potential hs, stop_replicate, ← hv]
    simp only [zero_add]
    group
  have hst : straightComp π S U (x,i) = (s 0)⁻¹ * s v := by
    unfold straightComp
    have h1 := travel_at (S.ratio.embed x) U 0 (List.replicate S.patch.L.val (posDir i))
    rw [map_zero, zero_add] at h1
    change π (travel U (S.ratio.embed x) _) = _
    rw [← h1, map_travel, travel_potential hs, stop_replicate, zero_add]
  rw [hst]
  unfold StepData.prediction Patch.predict
  split
  · rename_i hb
    set Y := S.connector U t.1 (x,i) with hYd
    by_contra hne
    have h1 : ∀ y, G.price (Y y * (S.patch.best Y)⁻¹) = 1 := by
      intro y
      apply hπ
      rw [map_mul, map_inv, hY]
      intro h2
      exact hne (mul_inv_eq_one.1 h2).symm
    have h2 : S.patch.bondCost Y (S.patch.best Y) = 1 := by
      unfold Patch.bondCost
      rw [Finset.sum_congr rfl fun y _ => by rw [h1 y, mul_one]]
      exact S.patch.weight_sum
    have h3 : S.patch.bondCost Y (S.patch.best Y) < S.kernel.predictor_cut := hb
    linarith
  · exact hY _
end Step
end YM.Sectors
#print axioms YM.Sectors.rigid
#print axioms YM.Sectors.prediction_component
