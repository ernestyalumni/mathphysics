import PairSector
import YM.Lattice.Support
/-!
# YM-R110sd, Section 4: a line of signs in one copy

`Conf (std n (pat A)) u` is the field of the copies `u` in the sector in which the copies `c` with `A c = 1` have the twist in the plane
of the directions 0 and 1.  `lam c₁ c₂` is the line of links from the plaquette at `(c₁, c₂)` up along the column `c₁` and then along the
last row to the corner of the torus.  `turn k σ u` multiplies the links `e` of the copy `k` by `(-1)^(σ e)`.

**`blind`**: a gauge invariant function that reads only the links in a rectangle (times the full torus in the directions 2 and 3) without
the plaquette at `(c₁, c₂)` has the same value on the field with the line in the sector `A` and on the field without the line in the
sector `A + 1_k`.  So the line moves the twist of the copy `k` from the corner to the plaquette at `(c₁, c₂)`.
-/
set_option autoImplicit false
set_option linter.unusedSectionVars false
noncomputable section
namespace YMR110sd
open YM YM.Lattice YM.Wilson YM.Pairs Set
open YM.Sheets (Q cen cen_zero cen_add cen_comm)
open YM.Flats (std)

/-! ### Steps on a circle -/
section Circle
variable {N : ℕ} [NeZero N]

/-- Seen from `a`: 1 after the link from `q` to `q + 1`, and 0 before it. -/
def jump (a q x : ZMod N) : ZMod 2 := if (q - a).val < (x - a).val then 1 else 0

/-- 1 at `q`. -/
def dl (x q : ZMod N) : ZMod 2 := if x = q then 1 else 0

theorem two (a : ZMod 2) : a + a = 0 := CharTwo.add_self_eq_zero a

theorem val_step {x a : ZMod N} (h : (x - a).val + 1 < N) : (x + 1 - a).val = (x - a).val + 1 := by
  have h1 : (1 : ZMod N).val = 1 := by rw [ZMod.val_one_eq_one_mod]; exact Nat.mod_eq_of_lt (by omega)
  rw [show x + 1 - a = (x - a) + 1 by ring, ZMod.val_add_of_lt (by rw [h1]; exact h), h1]

theorem jump_self (a q : ZMod N) : jump a q a = 0 := by unfold jump; rw [sub_self, ZMod.val_zero, if_neg (Nat.not_lt_zero _)]

theorem jump_step {a q x : ZMod N} (h : (x - a).val + 1 < N) : jump a q (x + 1) = jump a q x + dl x q := by
  have e : x = q ↔ (q - a).val = (x - a).val := by
    constructor
    · rintro rfl; rfl
    · intro h1
      have h2 : q - a = x - a := ZMod.val_injective N h1
      exact (sub_left_injective h2).symm
  unfold jump dl
  rw [val_step h]
  by_cases h1 : (q - a).val < (x - a).val
  · rw [if_pos (by omega), if_pos h1, if_neg (fun h2 => by have := e.1 h2; omega), add_zero]
  · by_cases h2 : x = q
    · have h3 := e.1 h2
      rw [if_pos (by omega), if_neg h1, if_pos h2, zero_add]
    · have h3 : ¬ (q - a).val = (x - a).val := fun h => h2 (e.2 h)
      rw [if_neg (by omega), if_neg h1, if_neg h2, add_zero]

theorem last_iff (x : ZMod N) : x = -1 ↔ x.val + 1 = N := by
  have hx := ZMod.val_lt x
  constructor
  · intro h
    by_contra h1
    have h2 := val_step (x := x) (a := 0) (by rw [sub_zero]; omega)
    rw [h, neg_add_cancel, sub_zero, ZMod.val_zero] at h2
    omega
  · intro h
    have h1 : ((x.val + 1 : ℕ) : ZMod N) = 0 := by rw [h]; exact ZMod.natCast_self N
    rw [Nat.cast_add, Nat.cast_one, ZMod.natCast_zmod_val] at h1
    exact eq_neg_of_add_eq_zero_left h1

/-- Around the whole circle the function that is 1 after `c` also jumps at the end. -/
theorem jump0_step (c x : ZMod N) : jump 0 c (x + 1) = jump 0 c x + (dl x c + dl x (-1)) := by
  by_cases h : x.val + 1 < N
  · have h1 : dl x (-1) = 0 := by unfold dl; rw [if_neg]; rw [last_iff]; omega
    rw [jump_step (by rw [sub_zero]; exact h), h1, add_zero]
  · have hx := ZMod.val_lt x
    have h1 : x = -1 := (last_iff x).2 (by omega)
    have h2 : x + 1 = 0 := by rw [h1]; exact neg_add_cancel 1
    have h3 : dl x (-1) = 1 := by unfold dl; rw [if_pos h1]
    rw [h2, jump_self, h3]
    unfold jump dl
    rw [sub_zero, sub_zero]
    by_cases h4 : x = c
    · rw [if_neg (by rw [h4]; omega), if_pos h4]; decide
    · have h5 : c.val ≠ x.val := fun h => h4 (ZMod.val_injective N h).symm
      have := ZMod.val_lt c
      rw [if_pos (by omega), if_neg h4]; decide

theorem const_on {α : Type*} {a : ZMod N} {l : ℕ} (hl : l < N) (f : ZMod N → α) (hf : ∀ x, (x - a).val + 1 ≤ l → f (x + 1) = f x)
    (x : ZMod N) (hx : (x - a).val ≤ l) : f x = f a := by
  have h : ∀ v : ℕ, v ≤ l → f (a + (v : ZMod N)) = f a := by
    intro v
    induction v with
    | zero => intro _; rw [Nat.cast_zero, add_zero]
    | succ v ih =>
      intro hv
      rw [Nat.cast_add, Nat.cast_one, ← add_assoc, hf _ ?_, ih (by omega)]
      rw [add_sub_cancel_left, ZMod.val_natCast_of_lt (by omega)]; exact hv
  have h1 := h _ hx
  rwa [ZMod.natCast_zmod_val, add_sub_cancel] at h1

/-- On an interval the function of the whole circle is the sum of the two jumps, up to a constant. -/
theorem jump0_eq {a : ZMod N} {l : ℕ} (hl : l < N) (c x : ZMod N) (hx : (x - a).val ≤ l) :
    jump 0 c x = jump 0 c a + (jump a c x + jump a (-1) x) := by
  have h := const_on hl (fun x => jump 0 c x + (jump a c x + jump a (-1) x)) (fun y hy => by
    show jump 0 c (y + 1) + (jump a c (y + 1) + jump a (-1) (y + 1)) = _
    rw [jump0_step, jump_step (by omega), jump_step (by omega)]
    linear_combination two (dl y c) + two (dl y (-1))) x hx
  simp only [jump_self, add_zero] at h
  linear_combination h - two (jump a c x + jump a (-1) x) + 0 * two (jump 0 c a)
end Circle

/-! ### The fields -/
section Fields
variable {C : Type} [AddCommGroup C] [Fintype C] [DecidableEq C] {n : Side}

/-- 1 in the copy `k`. -/
def dk (k c : C) : ZMod 2 := if c = k then 1 else 0

/-- The signs `(-1)^(σ e)` on the links `e` of the copy `k`. -/
def turn (k : C) (σ : Edge (Site n) → ZMod 2) (u : Edge (Site n) → C → Q) : Edge (Site n) → C → Q :=
  fun e c => cen (σ e * dk k c) * u e c

/-- The line of links from the plaquette at `(c₁, c₂)` up along the column `c₁` and along the last row to the corner. -/
def lam (c₁ c₂ : Per n) (e : Edge (Site n)) : ZMod 2 :=
  if e.2 = 0 then dl (e.1 0) c₁ * jump 0 c₂ (e.1 1) else if e.2 = 1 then dl (e.1 1) (-1) * jump 0 c₁ (e.1 0) else 0

/-- A rectangle in the directions 0 and 1, times the full torus in the directions 2 and 3. -/
def rect (a₁ : Per n) (l₁ : ℕ) (a₂ : Per n) (l₂ : ℕ) : Set (Site n) := {x | (x 0 - a₁).val ≤ l₁ ∧ (x 1 - a₂).val ≤ l₂}

/-- The pattern `A` with one more flux in the copy `k`. -/
def plus (A : C → ZMod 2) (k : C) : C → ZMod 2 := fun c => A c + dk k c

theorem std_0 (A : C → ZMod 2) (x : Site n) : std n (pat A) (x, 0) = ⟨0, fun c => dl (x 0) (-1) * A c, 0, 0, 0⟩ := by
  unfold std dl
  by_cases h : x 0 = -1
  · rw [if_pos h, if_pos h]; ext c <;> simp [pat]
  · rw [if_neg h, if_neg h]; ext c <;> simp [one_s, one_p1, one_p2, one_t3, one_t4]
theorem std_1 (A : C → ZMod 2) (x : Site n) : std n (pat A) (x, 1) = ⟨0, 0, fun c => dl (x 1) (-1) * A c, 0, 0⟩ := by
  unfold std dl
  by_cases h : x 1 = -1
  · rw [if_pos h, if_pos h]; ext c <;> simp [pat]
  · rw [if_neg h, if_neg h]; ext c <;> simp [one_s, one_p1, one_p2, one_t3, one_t4]
theorem std_2 (A : C → ZMod 2) (x : Site n) : std n (pat A) (x, 2) = ⟨0, 0, 0, dl (x 2) (-1), 0⟩ := by
  unfold std dl
  by_cases h : x 2 = -1
  · rw [if_pos h, if_pos h]; ext c <;> simp [pat]
  · rw [if_neg h, if_neg h]; ext c <;> simp [one_s, one_p1, one_p2, one_t3, one_t4]
theorem std_3 (A : C → ZMod 2) (x : Site n) : std n (pat A) (x, 3) = ⟨0, 0, 0, 0, dl (x 3) (-1)⟩ := by
  unfold std dl
  by_cases h : x 3 = -1
  · rw [if_pos h, if_pos h]; ext c <;> simp [pat]
  · rw [if_neg h, if_neg h]; ext c <;> simp [one_s, one_p1, one_p2, one_t3, one_t4]

/-- Four fields of labels and signs: the product rule for one link. -/
theorem link_rule {a b a' b' : Lab C} {s s' t : C → ZMod 2} (u : C → Q) (ha : a.s = 0) (hb' : b'.s = 0) (hl : a * b = b' * a')
    (h : ∀ c, om a b c + s c = om b' a' c + (t c + s' c)) :
    Phi (fun c => cen (s c)) a * Phi u b = Phi (fun c => cen (t c) * u c) b' * Phi (fun c => cen (s' c)) a' := by
  rw [Phi_mul, Phi_mul, hl]
  congr 1
  funext c
  unfold star2
  rw [ha, hb', sub_zero, ← cen_add, h, cen_add, cen_add]
  simp only [mul_assoc]
  rw [cen_comm (s' c) (u c)]

variable {a₁ a₂ c₁ c₂ : Per n} {l₁ l₂ : ℕ}

/-- The label of the gauge transformation. -/
def glab (a₁ a₂ : Per n) (k : C) (x : Site n) : Lab C :=
  ⟨0, fun c => jump a₁ (-1) (x 0) * dk k c, fun c => jump a₂ (-1) (x 1) * dk k c, 0, 0⟩

/-- The exponent of its sign. -/
def gsig (a₁ a₂ c₁ c₂ : Per n) (α : ZMod 2) (x : Site n) : ZMod 2 :=
  α * (jump a₁ (-1) (x 0) * jump a₂ (-1) (x 1)) + (jump a₂ (-1) (x 1) * (jump a₁ c₁ (x 0) + jump 0 c₁ a₁) + jump a₁ c₁ (x 0) * jump 0 c₂ a₂)

theorem dk_sq (k c : C) : dk k c * dk k c = dk k c := by unfold dk; split_ifs <;> decide
theorem dk_mul (A : C → ZMod 2) (k c : C) : A c * dk k c = A k * dk k c := by
  unfold dk; split_ifs with h
  · rw [h]
  · rw [mul_zero, mul_zero]

theorem step_same (x : Site n) (i : Axis) : (x + step i : Site n) i = x i + 1 := by
  rw [Pi.add_apply, step_apply, if_pos rfl]
theorem step_other (x : Site n) {i j : Axis} (h : j ≠ i) : (x + step i : Site n) j = x j := by
  rw [Pi.add_apply, step_apply, if_neg h, add_zero]

theorem h2 : (2 : ZMod 2) = 0 := by decide
theorem axes : ∀ i : Axis, i = 0 ∨ i = 1 ∨ i = 2 ∨ i = 3 := by decide

theorem om_mk (s s' : C) (p1 p2 p1' p2' : C → ZMod 2) (t3 t4 t3' t4' : ZMod 2) (c : C) :
    om (⟨s, p1, p2, t3, t4⟩ : Lab C) ⟨s', p1', p2', t3', t4'⟩ c = t4 * t3' + p1 c * p2' (c - s) := rfl

theorem mul_mk (p1 p2 p1' p2' : C → ZMod 2) (t3 t4 t3' t4' : ZMod 2) :
    (⟨0, p1, p2, t3, t4⟩ : Lab C) * ⟨0, p1', p2', t3', t4'⟩ =
      ⟨0, fun c => p1 c + p1' c, fun c => p2 c + p2' c, t3 + t3', t4 + t4'⟩ := by
  ext c
  · change (0:C) + 0 = 0; rw [add_zero]
  · change p1 c + p1' (c - 0) = _; rw [sub_zero]
  · change p2 c + p2' (c - 0) = _; rw [sub_zero]
  · rfl
  · rfl

/-- **The gauge transformation on a rectangle.** -/
theorem line_gauge (h1 : l₁ + 1 < n) (h2' : l₂ + 1 < n) (hc : (c₁ - a₁).val + 1 ≤ l₁ → l₂ ≤ (c₂ - a₂).val) (A : C → ZMod 2) (k : C)
    (u : Edge (Site n) → C → Q) (x : Site n) (i : Axis) (he : x ∈ rect a₁ l₁ a₂ l₂) (he' : x + step i ∈ rect a₁ l₁ a₂ l₂) :
    Phi (fun c => cen (gsig a₁ a₂ c₁ c₂ (A k) x * dk k c)) (glab a₁ a₂ k x) * Conf (std n (pat (plus A k))) u (x, i) =
      Conf (std n (pat A)) (turn k (lam c₁ c₂) u) (x, i) *
        Phi (fun c => cen (gsig a₁ a₂ c₁ c₂ (A k) (x + step i) * dk k c)) (glab a₁ a₂ k (x + step i)) := by
  obtain ⟨d1, d2⟩ := he
  obtain ⟨d1', d2'⟩ := he'
  have q0 := jump0_eq (a := a₁) (l := l₁) (by omega) c₁ (x 0) d1
  have q1 := jump0_eq (a := a₂) (l := l₂) (by omega) c₂ (x 1) d2
  unfold Conf turn
  obtain rfl | rfl | rfl | rfl := axes i
  · -- the direction 0
    have e0 : (x + step 0 : Site n) 0 = x 0 + 1 := step_same x 0
    have e1 : (x + step 0 : Site n) 1 = x 1 := step_other x (by decide)
    change ((x + step 0 : Site n) 0 - a₁).val ≤ l₁ at d1'
    rw [e0, val_step (by omega)] at d1'
    have J := jump_step (a := a₁) (q := -1) (x := x 0) (by omega)
    have J' := jump_step (a := a₁) (q := c₁) (x := x 0) (by omega)
    have hcore : dl (x 0) c₁ * jump a₂ c₂ (x 1) = 0 := by
      unfold dl jump
      by_cases h : x 0 = c₁
      · have h3 := hc (by rw [← h]; exact d1')
        rw [if_neg (show ¬ ((c₂ - a₂).val < (x 1 - a₂).val) by omega), mul_zero]
      · rw [if_neg h, zero_mul]
    change Phi _ (glab a₁ a₂ k x) * Phi _ (std n (pat (plus A k)) (x, 0)) = Phi _ (std n (pat A) (x, 0)) * Phi _ (glab a₁ a₂ k (x + step 0))
    have g : glab a₁ a₂ k (x + step 0) = ⟨0, fun c => (jump a₁ (-1) (x 0) + dl (x 0) (-1)) * dk k c, fun c => jump a₂ (-1) (x 1) * dk k c, 0, 0⟩ := by
      unfold glab; rw [e0, e1, J]
    rw [g, std_0, std_0]
    refine link_rule (u (x, 0)) rfl rfl ?_ fun c => ?_
    · unfold glab
      rw [mul_mk, mul_mk]
      ext c
      · rfl
      · change _ * dk k c + dl (x 0) (-1) * (A c + dk k c) = dl (x 0) (-1) * A c + (_ + _) * dk k c; ring
      · change _ * dk k c + 0 = 0 + _ * dk k c; ring
      · rfl
      · rfl
    · have hA := dk_mul A k c
      have l0 : lam c₁ c₂ ((x, 0) : Edge (Site n)) = dl (x 0) c₁ * jump 0 c₂ (x 1) := if_pos rfl
      unfold glab
      rw [om_mk, om_mk, l0, q1]
      unfold gsig
      rw [e0, e1, J, J', sub_zero]
      change 0 * 0 + _ * dk k c * 0 + _ = 0 * 0 + dl (x 0) (-1) * A c * (jump a₂ (-1) (x 1) * dk k c) + _
      linear_combination (-(A k * dl (x 0) (-1) * jump a₂ (-1) (x 1) * dk k c + dl (x 0) c₁ * jump 0 c₂ a₂ * dk k c
        + dl (x 0) c₁ * jump a₂ (-1) (x 1) * dk k c)) * h2 - dl (x 0) (-1) * jump a₂ (-1) (x 1) * hA - dk k c * hcore
  · -- the direction 1
    have e0 : (x + step 1 : Site n) 0 = x 0 := step_other x (by decide)
    have e1 : (x + step 1 : Site n) 1 = x 1 + 1 := step_same x 1
    change ((x + step 1 : Site n) 1 - a₂).val ≤ l₂ at d2'
    rw [e1, val_step (by omega)] at d2'
    have J := jump_step (a := a₂) (q := -1) (x := x 1) (by omega)
    change Phi _ (glab a₁ a₂ k x) * Phi _ (std n (pat (plus A k)) (x, 1)) = Phi _ (std n (pat A) (x, 1)) * Phi _ (glab a₁ a₂ k (x + step 1))
    have g : glab a₁ a₂ k (x + step 1) = ⟨0, fun c => jump a₁ (-1) (x 0) * dk k c, fun c => (jump a₂ (-1) (x 1) + dl (x 1) (-1)) * dk k c, 0, 0⟩ := by
      unfold glab; rw [e0, e1, J]
    rw [g, std_1, std_1]
    refine link_rule (u (x, 1)) rfl rfl ?_ fun c => ?_
    · unfold glab
      rw [mul_mk, mul_mk]
      ext c
      · rfl
      · change _ * dk k c + 0 = 0 + _ * dk k c; ring
      · change _ * dk k c + dl (x 1) (-1) * (A c + dk k c) = dl (x 1) (-1) * A c + (_ + _) * dk k c; ring
      · rfl
      · rfl
    · have hA := dk_mul A k c
      have hs := dk_sq k c
      have l0 : lam c₁ c₂ ((x, 1) : Edge (Site n)) = dl (x 1) (-1) * jump 0 c₁ (x 0) := by
        unfold lam; rw [if_neg (show ¬ (1 : Axis) = 0 by decide), if_pos rfl]
      unfold glab
      rw [om_mk, om_mk, l0, q0]
      unfold gsig
      rw [e0, e1, J, sub_zero]
      change 0 * 0 + _ * dk k c * (dl (x 1) (-1) * (A c + dk k c)) + _ = 0 * 0 + 0 * (_ * dk k c) + _
      linear_combination (-(dl (x 1) (-1) * (jump a₁ c₁ (x 0) + jump 0 c₁ a₁) * dk k c)) * h2
        + jump a₁ (-1) (x 0) * dl (x 1) (-1) * hA + jump a₁ (-1) (x 0) * dl (x 1) (-1) * hs
  · -- the direction 2
    have e0 : (x + step 2 : Site n) 0 = x 0 := step_other x (by decide)
    have e1 : (x + step 2 : Site n) 1 = x 1 := step_other x (by decide)
    change Phi _ (glab a₁ a₂ k x) * Phi _ (std n (pat (plus A k)) (x, 2)) = Phi _ (std n (pat A) (x, 2)) * Phi _ (glab a₁ a₂ k (x + step 2))
    have g : glab a₁ a₂ k (x + step 2) = glab a₁ a₂ k x := by unfold glab; rw [e0, e1]
    have g' : gsig a₁ a₂ c₁ c₂ (A k) (x + step 2) = gsig a₁ a₂ c₁ c₂ (A k) x := by unfold gsig; rw [e0, e1]
    have l0 : lam c₁ c₂ ((x, 2) : Edge (Site n)) = 0 := by
      unfold lam; rw [if_neg (show ¬ (2 : Axis) = 0 by decide), if_neg (show ¬ (2 : Axis) = 1 by decide)]
    rw [g, std_2, std_2]
    refine link_rule (u (x, 2)) rfl rfl (mul_of_s rfl rfl) fun c => ?_
    unfold glab
    rw [om_mk, om_mk, l0, g', sub_zero]
    change 0 * dl (x 2) (-1) + _ * dk k c * 0 + _ = 0 * 0 + 0 * (_ * dk k c) + (0 * dk k c + _)
    ring
  · -- the direction 3
    have e0 : (x + step 3 : Site n) 0 = x 0 := step_other x (by decide)
    have e1 : (x + step 3 : Site n) 1 = x 1 := step_other x (by decide)
    change Phi _ (glab a₁ a₂ k x) * Phi _ (std n (pat (plus A k)) (x, 3)) = Phi _ (std n (pat A) (x, 3)) * Phi _ (glab a₁ a₂ k (x + step 3))
    have g : glab a₁ a₂ k (x + step 3) = glab a₁ a₂ k x := by unfold glab; rw [e0, e1]
    have g' : gsig a₁ a₂ c₁ c₂ (A k) (x + step 3) = gsig a₁ a₂ c₁ c₂ (A k) x := by unfold gsig; rw [e0, e1]
    have l0 : lam c₁ c₂ ((x, 3) : Edge (Site n)) = 0 := by
      unfold lam; rw [if_neg (show ¬ (3 : Axis) = 0 by decide), if_neg (show ¬ (3 : Axis) = 1 by decide)]
    rw [g, std_3, std_3]
    refine link_rule (u (x, 3)) rfl rfl (mul_of_s rfl rfl) fun c => ?_
    unfold glab
    rw [om_mk, om_mk, l0, g', sub_zero]
    change 0 * 0 + _ * dk k c * 0 + _ = dl (x 3) (-1) * 0 + 0 * (_ * dk k c) + (0 * dk k c + _)
    ring

/-- **The line of signs moves the twist** (for functions that do not see the plaquette at its other end). -/
theorem blind {α : Type*} {f : Config (pairGroup C) n → α} (hg : GaugeInvariant f) (hl : LocalOn (rect a₁ l₁ a₂ l₂) f)
    (h1 : l₁ + 1 < n) (h2' : l₂ + 1 < n) (hc : (c₁ - a₁).val + 1 ≤ l₁ → l₂ ≤ (c₂ - a₂).val) (A : C → ZMod 2) (k : C)
    (u : Edge (Site n) → C → Q) :
    f (Conf (std n (pat A)) (turn k (lam c₁ c₂) u)) = f (Conf (std n (pat (plus A k))) u) := by
  rw [← hg (fun x => Phi (fun c => cen (gsig a₁ a₂ c₁ c₂ (A k) x * dk k c)) (glab a₁ a₂ k x)) (Conf (std n (pat (plus A k))) u)]
  refine hl _ _ ?_
  rintro ⟨x, i⟩ hx hx'
  exact eq_mul_inv_of_mul_eq (line_gauge h1 h2' hc A k u x i hx hx').symm

/-- Away from the last row and column the two fields differ by the signs of the line only. -/
theorem same_std (A B : C → ZMod 2) (e : Edge (Site n)) (h0 : e.1 0 ≠ -1) (h1 : e.1 1 ≠ -1) : std n (pat A) e = std n (pat B) e := by
  obtain ⟨x, i⟩ := e
  change x 0 ≠ -1 at h0
  change x 1 ≠ -1 at h1
  obtain rfl | rfl | rfl | rfl := axes i
  · change std n (pat A) (x, 0) = std n (pat B) (x, 0)
    unfold std; rw [if_neg h0, if_neg h0]
  · change std n (pat A) (x, 1) = std n (pat B) (x, 1)
    unfold std; rw [if_neg h1, if_neg h1]
  · change std n (pat A) (x, 2) = std n (pat B) (x, 2)
    rw [std_2, std_2]
  · change std n (pat A) (x, 3) = std n (pat B) (x, 3)
    rw [std_3, std_3]
end Fields
end YMR110sd
#print axioms YMR110sd.blind
