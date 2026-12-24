import Lift
import LiftSum
/-!
# YM-R110x, for Section 6: the expansion around a flat field

`V = ε · V₀` with a flat field `V₀ = flatF s` and `|gn ε| ≤ r`.  Everything is compared with the linear maps `cur` and `ellm`
of `Quad.lean`, applied to the coordinates `y = gn ε`.

* `walk_near`: transports along short walks;  `walk_far`: along all walks, only a bound for the distance from 1;
* `term_near`: the plaquettes, `term_row`: the rows;
* `EV_near`: the quadratic terms of the action, with an error of third order that is extensive.
-/
set_option autoImplicit false
set_option maxHeartbeats 400000
noncomputable section
namespace YMR110x
open YM (Signed)
open YM.Lattice (Step Walk PlaqAxes square)
open scoped BigOperators

section
variable {P : Type} {L : Fin 4 → ℕ}

/-- The coordinates of a field near 1. -/
def co (E : Fd P L) : Gf P L ℝ := fun i => gn (E i.1) i.2
/-- The field `ε V₀`. -/
def mulF (E V₀ : Fd P L) : Fd P L := fun i => E i * V₀ i
/-- The transport of `V` relative to `V₀`. -/
def rel (V₀ V : Fd P L) (y : Vx P L) (w : Walk) : SU2 := tv V y w * (tv V₀ y w)⁻¹

theorem rel_cons (V₀ V : Fd P L) (y : Vx P L) (d : Step) (w : Walk) :
    rel V₀ V y (d :: w) = rel V₀ V y [d] * (rd d V₀ y * rel V₀ V (mv d y) w * (rd d V₀ y)⁻¹) := by
  change rd d V y * tv V (mv d y) w * (rd d V₀ y * tv V₀ (mv d y) w)⁻¹ =
    rd d V y * 1 * (rd d V₀ y * 1)⁻¹ * (rd d V₀ y * (tv V (mv d y) w * (tv V₀ (mv d y) w)⁻¹) * (rd d V₀ y)⁻¹)
  group

theorem Signs.inv {g : SU2} {t : Fin 3 → ℝ} (h : Signs g t) (ht : ∀ a, t a * t a = 1) : Signs g⁻¹ t := by
  intro u a
  have h1 := h (g⁻¹ * u * g⁻¹⁻¹) a
  have e : g * (g⁻¹ * u * g⁻¹⁻¹) * g⁻¹ = u := by group
  rw [e] at h1
  rw [h1, ← mul_assoc, ht, one_mul]

/-- A step of a flat field changes the signs of the coordinates. -/
theorem signs_rd (s : P → Fin 2 → Bool) (d : Step) (y : Vx P L) : Signs (rd d (flatF s) y) (ds d y.2) := by
  obtain ⟨i, b⟩ := d
  cases b
  · exact signs_flat (s y.1) y.2 i
  · exact (signs_flat (s y.1) (y.2 - e i) i).inv (tsgn_sq _ _)

/-- One step. -/
theorem rel_one (s : P → Fin 2 → Bool) (E : Fd P L) (hE : ∀ i, 0 < a0 (E i)) (d : Step) (y : Vx P L) :
    0 < a0 (rel (flatF s) (mulF E (flatF s)) y [d]) ∧
      ∀ a, gn (rel (flatF s) (mulF E (flatF s)) y [d]) a = lin1 d (co E) (y, a) := by
  obtain ⟨i, b⟩ := d
  cases b
  · have h : rel (flatF s) (mulF E (flatF s)) y [⟨i, false⟩] = E (y, i) := by
      change E (y, i) * flatF s (y, i) * 1 * (flatF s (y, i) * 1)⁻¹ = _
      group
    rw [h]
    exact ⟨hE _, fun a => rfl⟩
  · set z : Lk P L := ((y.1, y.2 - e i), i) with hz
    have h : rel (flatF s) (mulF E (flatF s)) y [⟨i, true⟩] = (flatF s z)⁻¹ * (E z)⁻¹ * (flatF s z)⁻¹⁻¹ := by
      change (E z * flatF s z)⁻¹ * 1 * ((flatF s z)⁻¹ * 1)⁻¹ = _
      group
    have hs : Signs (flatF s z)⁻¹ (tsgn (y.2 - e i) i) := (signs_flat (s y.1) (y.2 - e i) i).inv (tsgn_sq _ _)
    rw [h]
    refine ⟨by rw [re_conj, re_inv]; exact hE _, fun a => ?_⟩
    rw [hs.gn, gn_inv]
    have e1 : (y.2 + dv ⟨i, true⟩ : Box L) = y.2 - e i := (sub_eq_add_neg _ _).symm
    have e2 : lin1 ⟨i, true⟩ (co E) (y, a) = -(ds ⟨i, true⟩ y.2 a * co E (((y.1, y.2 + dv ⟨i, true⟩), i), a)) := rfl
    rw [e2, e1]
    change _ = -(tsgn (y.2 - e i) i a * gn (E z) a)
    ring

theorem lin1_sm {E : Fd P L} {r : ℝ} (hr : ∀ i a, |gn (E i) a| ≤ r) (d : Step) (q) : |lin1 d (co E) q| ≤ r :=
  lin1_le (𝕜 := ℝ) (y := co E) (B := r) d (fun i => hr i.1 i.2) q

/-- **Short walks.** -/
theorem walk_near (s : P → Fin 2 → Bool) {E : Fd P L} {r : ℝ} (hE : ∀ i, 0 < a0 (E i)) (hr : ∀ i a, |gn (E i) a| ≤ r)
    (r1 : r ≤ 1/40) (w : Walk) (hw : w.length ≤ 4) : ∀ y : Vx P L, 0 < a0 (rel (flatF s) (mulF E (flatF s)) y w) ∧
      ∀ a, |gn (rel (flatF s) (mulF E (flatF s)) y w) a| ≤ 2 * w.length * r ∧
        |gn (rel (flatF s) (mulF E (flatF s)) y w) a - linw w (co E) (y, a)| ≤ 10 * w.length ^ 2 * r ^ 2 := by
  induction w with
  | nil =>
    intro y
    have h : rel (flatF s) (mulF E (flatF s)) y [] = 1 := by change (1 : SU2) * 1⁻¹ = 1; group
    rw [h, re_one]
    refine ⟨one_pos, fun a => ?_⟩
    have h2 : linw [] (co E) (y, a) = 0 := rfl
    rw [gn_one, h2]; simp
  | cons d w ih =>
    intro y
    rw [List.length_cons] at hw
    have hw4 : w.length ≤ 3 := by omega
    have hm : (w.length : ℝ) ≤ 3 := by exact_mod_cast hw4
    have hm0 : (0:ℝ) ≤ w.length := Nat.cast_nonneg _
    obtain ⟨h1, h2⟩ := ih (by omega) (mv d y)
    obtain ⟨h3, h4⟩ := rel_one s E hE d y
    have r0 : 0 ≤ r := (abs_nonneg _).trans (lin1_sm hr d (y, 0))
    have hs := signs_rd s d y
    set u := rel (flatF s) (mulF E (flatF s)) y [d] with hu
    set v := rel (flatF s) (mulF E (flatF s)) (mv d y) w with hv
    set g := rd d (flatF s) y with hg
    have e2 : ∀ a, gn (g * v * g⁻¹) a = ds d y.2 a * gn v a := fun a => hs.gn v a
    have b1 : ∀ a, |gn u a| ≤ r := fun a => by rw [h4]; exact lin1_sm hr d _
    have b2 : ∀ a, |gn (g * v * g⁻¹) a| ≤ 2 * w.length * r := fun a => by
      rw [e2, abs_mul, abs_ds, one_mul]; exact (h2 a).1
    obtain ⟨p1, p2⟩ := gn_mul (r := r) (s := 2 * w.length * r) h3 (by rw [re_conj]; exact h1) b1 b2 (by linarith)
      (by nlinarith)
    rw [rel_cons]
    refine ⟨p1, fun a => ?_⟩
    have q1 := p2 a
    have q3 : linw (d :: w) (co E) (y, a) = lin1 d (co E) (y, a) + ds d y.2 a * linw w (co E) (mv d y, a) := rfl
    rw [List.length_cons]; push_cast
    constructor
    · have q2 := abs_add_three (gn (u * (g * v * g⁻¹)) a - gn u a - gn (g * v * g⁻¹) a) (gn u a) (gn (g * v * g⁻¹) a)
      have e3 : gn (u * (g * v * g⁻¹)) a - gn u a - gn (g * v * g⁻¹) a + gn u a + gn (g * v * g⁻¹) a = gn (u * (g * v * g⁻¹)) a := by ring
      rw [e3] at q2
      have q4 : 5 * r * (2 * w.length * r) ≤ r := by nlinarith [mul_nonneg hm0 r0]
      linarith [b1 a, b2 a]
    · rw [q3]
      have e3 : gn (u * (g * v * g⁻¹)) a - (lin1 d (co E) (y, a) + ds d y.2 a * linw w (co E) (mv d y, a)) =
          (gn (u * (g * v * g⁻¹)) a - gn u a - gn (g * v * g⁻¹) a) + ds d y.2 a * (gn v a - linw w (co E) (mv d y, a)) := by
        rw [e2, ← h4]; ring
      rw [e3]
      refine (abs_add_le _ _).trans ?_
      have q5 : |ds d y.2 a * (gn v a - linw w (co E) (mv d y, a))| ≤ 10 * w.length ^ 2 * r ^ 2 := by
        rw [abs_mul, abs_ds, one_mul]; exact (h2 a).2
      nlinarith [mul_nonneg hm0 (sq_nonneg r), sq_nonneg r]

/-! ### Long walks -/

/-- `1 - a0` of a product. -/
theorem im_sq_mul {u v : SU2} {A B : ℝ} (hA : 0 ≤ A) (hB : 0 ≤ B) (h1 : sq2 (im u) ≤ A ^ 2) (h2 : sq2 (im v) ≤ B ^ 2) :
    sq2 (im (u * v)) ≤ (A + B) ^ 2 := by
  -- |im (uv)|² = |im u|² + |im v|² - ... ; use the Cauchy-Schwarz inequality in the form of a sum of squares
  have hu := sphere3 u
  have hv := sphere3 v
  rw [sq2_three] at h1 h2 ⊢
  rw [im_mul0, im_mul1, im_mul2]
  set x0 := im u 0; set x1 := im u 1; set x2 := im u 2
  set y0 := im v 0; set y1 := im v 1; set y2 := im v 2
  set p := a0 u; set q := a0 v
  set X := x0 ^ 2 + x1 ^ 2 + x2 ^ 2 with hX
  set Y := y0 ^ 2 + y1 ^ 2 + y2 ^ 2 with hY
  set D := x0 * y0 + x1 * y1 + x2 * y2 with hD
  have hXX : 0 ≤ X := by positivity
  have hYY : 0 ≤ Y := by positivity
  -- the norm of the vector part of the product
  have e1 : (p * y0 + q * x0 - (x1 * y2 - x2 * y1)) ^ 2 + (p * y1 + q * x1 - (x2 * y0 - x0 * y2)) ^ 2 +
      (p * y2 + q * x2 - (x0 * y1 - x1 * y0)) ^ 2 = p ^ 2 * Y + q ^ 2 * X + 2 * p * q * D + (X * Y - D ^ 2) := by
    rw [hX, hY, hD]; ring
  rw [e1]
  have hp : p ^ 2 = 1 - X := by linarith
  have hq : q ^ 2 = 1 - Y := by linarith
  have hD2 : D ^ 2 ≤ X * Y := by
    rw [hX, hY, hD]
    nlinarith [sq_nonneg (x0 * y1 - x1 * y0), sq_nonneg (x0 * y2 - x2 * y0), sq_nonneg (x1 * y2 - x2 * y1)]
  have hXY : X * Y ≤ (A * B) ^ 2 := by rw [mul_pow]; exact mul_le_mul h1 h2 hYY (sq_nonneg _)
  have hDA : |D| ≤ A * B := abs_le_of_sq_le_sq' (hD2.trans hXY) (mul_nonneg hA hB) |> abs_le.2
  have hpq : |p * q| ≤ 1 := by
    rw [abs_mul]; exact mul_le_one₀ (abs_re_le u) (abs_nonneg _) (abs_re_le v)
  have h5 : 2 * p * q * D ≤ 2 * (A * B) := by
    have h6 : p * q * D ≤ |p * q| * |D| := by rw [← abs_mul]; exact le_abs_self _
    have h7 : |p * q| * |D| ≤ 1 * (A * B) := mul_le_mul hpq hDA (abs_nonneg _) zero_le_one
    linarith
  have h8 : p ^ 2 * Y + q ^ 2 * X + (X * Y - D ^ 2) ≤ X + Y := by
    rw [hp, hq]; nlinarith [mul_nonneg hXX hYY, sq_nonneg D]
  nlinarith

/-- **All walks**: the distance of the relative transport from 1. -/
theorem walk_far (s : P → Fin 2 → Bool) {E : Fd P L} {r : ℝ} (hE : ∀ i, 0 < a0 (E i)) (hr : ∀ i a, |gn (E i) a| ≤ r)
    (w : Walk) : ∀ y : Vx P L, sq2 (im (rel (flatF s) (mulF E (flatF s)) y w)) ≤ (w.length * (2 * r)) ^ 2 := by
  induction w with
  | nil =>
    intro y
    have h : rel (flatF s) (mulF E (flatF s)) y [] = 1 := by change (1 : SU2) * 1⁻¹ = 1; group
    have h2 : sq2 (im (1 : SU2)) = 0 := by unfold sq2; simp [im_one]
    rw [h, h2]; positivity
  | cons d w ih =>
    intro y
    have r0 : 0 ≤ r := (abs_nonneg _).trans (lin1_sm hr d (y, 0))
    obtain ⟨h3, h4⟩ := rel_one s E hE d y
    have hs := signs_rd s d y
    rw [rel_cons, List.length_cons]
    have b1 : sq2 (im (rel (flatF s) (mulF E (flatF s)) y [d])) ≤ (2 * r) ^ 2 := by
      set u := rel (flatF s) (mulF E (flatF s)) y [d] with hu
      have h5 : ∀ a, |gn u a| ≤ r := fun a => by rw [h4]; exact lin1_sm hr d _
      have h6 := sq2_le h5
      have h7 : sq2 (im u) = a0 u ^ 2 * sq2 (gn u) := by
        unfold sq2 gn
        rw [Finset.mul_sum]
        refine Finset.sum_congr rfl fun a _ => ?_
        have := h3.ne'
        field_simp
      have h8 : a0 u ^ 2 ≤ 1 := by nlinarith [sphere u, sq2_nonneg (im u)]
      simp only [Fintype.card_fin, Nat.cast_ofNat] at h6
      rw [h7]
      calc a0 u ^ 2 * sq2 (gn u) ≤ 1 * (3 * r ^ 2) := mul_le_mul h8 h6 (sq2_nonneg _) zero_le_one
        _ ≤ (2 * r) ^ 2 := by nlinarith [sq_nonneg r]
    have b2 : sq2 (im (rd d (flatF s) y * rel (flatF s) (mulF E (flatF s)) (mv d y) w * (rd d (flatF s) y)⁻¹)) ≤
        (w.length * (2 * r)) ^ 2 := by
      rw [im_conj, sq2_Ad]; exact ih _
    have := im_sq_mul (by positivity) (by positivity) b1 b2
    refine this.trans (le_of_eq ?_)
    push_cast; ring

/-- The transport of a flat field on vectors is the shift `sfw`. -/
theorem Ad_flat (s : P → Fin 2 → Bool) (f : Fn P L ℝ) (w : Walk) : ∀ (y : Vx P L) (a : Fin 3),
    Ad (tv (flatF s) y w) (fun b => f (mvw y w, b)) a = sfw w f (y, a) := by
  induction w with
  | nil => intro y a; exact congrFun (Ad_one _) a
  | cons d w ih =>
    intro y a
    change Ad (rd d (flatF s) y * tv (flatF s) (mv d y) w) _ a = _
    rw [Ad_mul, Ad_signs (signs_rd s d y)]
    exact congrArg (ds d y.2 a * ·) (ih (mv d y) a)

/-! ### The plaquettes -/
theorem rot_square (σ : Signed) (Q : PlaqAxes) : (rot σ (square Q.1.1 Q.1.2)).length = 4 := by simp [rot, square]

/-- The transport of the flat field around a plaquette is central. -/
def Cen (s : P → Fin 2 → Bool) : Prop := ∀ (σ : Signed) (Q : PlaqAxes) (y : Vx P L) (u : SU2),
  tv (flatF s) y (rot σ (square Q.1.1 Q.1.2)) * u = u * tv (flatF s) y (rot σ (square Q.1.1 Q.1.2))

theorem fcv_rel {s : P → Fin 2 → Bool} (hc : Cen (L := L) s) (V : Fd P L) (σ : Signed) (Q : PlaqAxes) (y : Vx P L) :
    fcv (flatF s) V σ Q y = rel (flatF s) V y (rot σ (square Q.1.1 Q.1.2)) := by
  unfold fcv rel
  set g := tv (flatF s) y (rot σ (square Q.1.1 Q.1.2)) with hg
  have h := hc σ Q y (g⁻¹ * tv V y (rot σ (square Q.1.1 Q.1.2)))
  rw [← hg, mul_inv_cancel_left] at h
  rw [eq_mul_inv_iff_mul_eq]
  exact h.symm

theorem face_near {s : P → Fin 2 → Bool} (hc : Cen (L := L) s) {E : Fd P L} {r : ℝ} (hE : ∀ i, 0 < a0 (E i))
    (hr : ∀ i a, |gn (E i) a| ≤ r) (r1 : r ≤ 1/40) (σ : Signed) (Q : PlaqAxes) (y : Vx P L) :
    0 < a0 (fcv (flatF s) (mulF E (flatF s)) σ Q y) ∧ ∀ a, |gn (fcv (flatF s) (mulF E (flatF s)) σ Q y) a| ≤ 8 * r ∧
      |gn (fcv (flatF s) (mulF E (flatF s)) σ Q y) a - cur σ Q (co E) (y, a)| ≤ 160 * r ^ 2 := by
  have h := walk_near s hE hr r1 (rot σ (square Q.1.1 Q.1.2)) (rot_square σ Q).le y
  rw [rot_square] at h
  rw [fcv_rel hc]
  refine ⟨h.1, fun a => ⟨(h.2 a).1.trans (le_of_eq (by push_cast; ring)), (h.2 a).2.trans (le_of_eq (by push_cast; ring))⟩⟩

/-- `2 (1 - a0)` and the square of the coordinate. -/
theorem price_sq {u : SU2} (h0 : 0 < a0 u) : |2 * (1 - a0 u) - sq2 (gn u)| ≤ 3 / 2 * sq2 (gn u) ^ 2 := by
  have h1 := gn_sq u h0
  have h3 := (abs_le.1 (abs_re_le u)).2
  set c := a0 u with hc
  set S := sq2 (gn u) with hS
  have hS0 : 0 ≤ S := sq2_nonneg _
  have h4 : c ^ 2 * S = (1 - c) * (1 + c) := by nlinarith
  have h5 : 1 - c ≤ S := by nlinarith [mul_nonneg hS0 (sub_nonneg.2 h3), sq_nonneg c, mul_nonneg hS0 (sub_nonneg.2 (show c ^ 2 ≤ 1 by nlinarith))]
  -- (2 (1 - c) - S) (1 + c) = -(1 - c)(1 + 2 c) S
  have h6 : (2 * (1 - c) - S) * (1 + c) = -((1 - c) * (1 + 2 * c) * S) := by nlinarith
  have h7 : 0 ≤ (1 - c) * (1 + 2 * c) * S := by
    have := sub_nonneg.2 h3
    positivity
  have h8 : 2 * (1 - c) - S ≤ 0 := by
    by_contra hn
    rw [not_le] at hn
    have : 0 < (2 * (1 - c) - S) * (1 + c) := by positivity
    linarith
  rw [abs_of_nonpos h8]
  have h9 : (1 - c) * (1 + 2 * c) * S ≤ 3 / 2 * S ^ 2 * (1 + c) := by
    have h10 : (1 - c) * (1 + 2 * c) ≤ S * (3 / 2 * (1 + c)) :=
      mul_le_mul h5 (by linarith) (by positivity) hS0
    calc (1 - c) * (1 + 2 * c) * S ≤ S * (3 / 2 * (1 + c)) * S := mul_le_mul_of_nonneg_right h10 hS0
      _ = _ := by ring
  have h11 : -(2 * (1 - c) - S) * (1 + c) ≤ 3 / 2 * S ^ 2 * (1 + c) := by nlinarith
  exact le_of_mul_le_mul_right h11 (by linarith)

/-- Squares of nearby vectors. -/
theorem sq2_near {ι : Type} [Fintype ι] {u v : ι → ℝ} {A B : ℝ} (hA : ∀ a, |u a| ≤ A) (hB : ∀ a, |u a - v a| ≤ B) :
    |sq2 u - sq2 v| ≤ Fintype.card ι * (B * (2 * A + B)) := by
  have e : sq2 u - sq2 v = ∑ a, (u a - v a) * (2 * u a - (u a - v a)) := by
    unfold sq2
    rw [← Finset.sum_sub_distrib]
    exact Finset.sum_congr rfl fun a _ => by ring
  rw [e]
  refine (Finset.abs_sum_le_sum_abs _ _).trans ?_
  calc ∑ a, |(u a - v a) * (2 * u a - (u a - v a))| ≤ ∑ _a : ι, B * (2 * A + B) := by
        refine Finset.sum_le_sum fun a _ => ?_
        rw [abs_mul]
        have h1 : |2 * u a - (u a - v a)| ≤ 2 * A + B := by
          refine (abs_sub _ _).trans (add_le_add ?_ (hB a))
          rw [abs_mul, abs_two]; linarith [hA a]
        exact mul_le_mul (hB a) h1 (abs_nonneg _) ((abs_nonneg _).trans (hB a))
    _ = _ := by rw [Finset.sum_const, Finset.card_univ, nsmul_eq_mul]

theorem term_near {s : P → Fin 2 → Bool} (hc : Cen (L := L) s) {E : Fd P L} {r : ℝ} (hE : ∀ i, 0 < a0 (E i))
    (hr : ∀ i a, |gn (E i) a| ≤ r) (r1 : r ≤ 1/40) (σ : Signed) (Q : PlaqAxes) (y : Vx P L) :
    |2 * (1 - a0 (fcv (flatF s) (mulF E (flatF s)) σ Q y)) - sq2 fun a => cur σ Q (co E) (y, a)| ≤ 12000 * r ^ 3 := by
  obtain ⟨h1, h2⟩ := face_near hc hE hr r1 σ Q y
  set u := fcv (flatF s) (mulF E (flatF s)) σ Q y with hu
  have r0 : 0 ≤ r := by linarith [(abs_nonneg _).trans (h2 0).1]
  have h3 := price_sq h1
  have h4 := sq2_le fun a => (h2 a).1
  have h5 := sq2_near (fun a => (h2 a).1) (fun a => (h2 a).2)
  simp only [Fintype.card_fin, Nat.cast_ofNat] at h4 h5
  have h6 : sq2 (gn u) ^ 2 ≤ (3 * (8 * r) ^ 2) ^ 2 := pow_le_pow_left₀ (sq2_nonneg _) h4 2
  have h8 : |2 * (1 - a0 u) - sq2 fun a => cur σ Q (co E) (y, a)| ≤
      |2 * (1 - a0 u) - sq2 (gn u)| + |sq2 (gn u) - sq2 fun a => cur σ Q (co E) (y, a)| := by
    have := abs_add_le (2 * (1 - a0 u) - sq2 (gn u)) (sq2 (gn u) - sq2 fun a => cur σ Q (co E) (y, a))
    rwa [sub_add_sub_cancel] at this
  have r3 : 0 ≤ r ^ 3 := by positivity
  have r4 : r ^ 4 ≤ 1/40 * r ^ 3 := by nlinarith
  nlinarith

/-! ### The rows -/
/-- The budget of the rows. -/
structure RowB (R : Rows) (σ C : ℝ) : Prop where
  pos : 0 < σ
  sum : ∀ Q, Summable fun k => |R.c Q k| * Real.exp (σ * (((R.w Q k).length : ℝ) + 4))
  le : ∀ Q, ∑' k, |R.c Q k| * Real.exp (σ * (((R.w Q k).length : ℝ) + 4)) ≤ C

/-- The constant of the error of a row. -/
def KR1 (σ : ℝ) : ℝ := 400 + 56 / σ

theorem abs_of_sq2 {v : Fin 3 → ℝ} {B : ℝ} (hB : 0 ≤ B) (h : sq2 v ≤ B ^ 2) (a : Fin 3) : |v a| ≤ B :=
  abs_le_of_sq_le_sq' ((sq2_coord v a).trans h) hB |> abs_le.2

theorem im_face {u : SU2} {r : ℝ} (h0 : 0 < a0 u) (h : ∀ a, |gn u a| ≤ 8 * r) : sq2 (im u) ≤ 192 * r ^ 2 := by
  have h6 := sq2_le h
  have h7 : sq2 (im u) = a0 u ^ 2 * sq2 (gn u) := by
    unfold sq2 gn
    rw [Finset.mul_sum]
    refine Finset.sum_congr rfl fun a _ => ?_
    have := h0.ne'
    field_simp
  have h8 : a0 u ^ 2 ≤ 1 := by nlinarith [sphere u, sq2_nonneg (im u)]
  simp only [Fintype.card_fin, Nat.cast_ofNat] at h6
  rw [h7]
  calc a0 u ^ 2 * sq2 (gn u) ≤ 1 * (3 * (8 * r) ^ 2) := mul_le_mul h8 h6 (sq2_nonneg _) zero_le_one
    _ = 192 * r ^ 2 := by ring

theorem row_term {s : P → Fin 2 → Bool} (hc : Cen (L := L) s) {E : Fd P L} {r : ℝ} (hE : ∀ i, 0 < a0 (E i))
    (hr : ∀ i a, |gn (E i) a| ≤ r) (r1 : r ≤ 1/40) (σ : Signed) (Q : PlaqAxes) (w : Walk) (y : Vx P L) (a : Fin 3) :
    |Ad (tv (mulF E (flatF s)) y w) (im (fcv (flatF s) (mulF E (flatF s)) σ Q (mvw y w))) a| ≤ 14 * r ∧
    |Ad (tv (mulF E (flatF s)) y w) (im (fcv (flatF s) (mulF E (flatF s)) σ Q (mvw y w))) a - sfw w (cur σ Q (co E)) (y, a)| ≤
      (400 + 56 * w.length) * r ^ 2 := by
  obtain ⟨h1, h2⟩ := face_near hc hE hr r1 σ Q (mvw y w)
  set u := fcv (flatF s) (mulF E (flatF s)) σ Q (mvw y w) with hu
  have r0 : 0 ≤ r := by linarith [(abs_nonneg _).trans (h2 0).1]
  have hm : (0:ℝ) ≤ w.length := Nat.cast_nonneg _
  have h3 := im_face h1 fun a => (h2 a).1
  refine ⟨abs_of_sq2 (by positivity) ?_ a, ?_⟩
  · rw [sq2_Ad]; nlinarith [sq_nonneg r]
  set g := tv (flatF s) y w with hg
  have e1 : tv (mulF E (flatF s)) y w = rel (flatF s) (mulF E (flatF s)) y w * g := by
    unfold rel; rw [inv_mul_cancel_right]
  have e2 := Ad_flat s (cur σ Q (co E)) w y a
  rw [e1, Ad_mul, ← e2, ← hg]
  set c : Fin 3 → ℝ := fun b => cur σ Q (co E) (mvw y w, b) with hcc
  have e3 : Ad (rel (flatF s) (mulF E (flatF s)) y w) (Ad g (im u)) a - Ad g c a =
      (Ad (rel (flatF s) (mulF E (flatF s)) y w) (Ad g (im u)) - Ad g (im u)) a + Ad g (im u - c) a := by
    rw [map_sub, Pi.sub_apply, Pi.sub_apply]; ring
  rw [e3]
  refine (abs_add_le _ _).trans ?_
  have b1 : |(Ad (rel (flatF s) (mulF E (flatF s)) y w) (Ad g (im u)) - Ad g (im u)) a| ≤ 56 * w.length * r ^ 2 := by
    refine abs_of_sq2 (by positivity) ((Ad_near _ _).trans ?_) a
    rw [sq2_Ad]
    have h5 := walk_far s hE hr w y
    have h6 := mul_le_mul h5 h3 (sq2_nonneg _) (sq_nonneg _)
    have h7 : 0 ≤ (w.length:ℝ) ^ 2 * r ^ 4 := by positivity
    nlinarith
  have b2 : |Ad g (im u - c) a| ≤ 400 * r ^ 2 := by
    refine abs_of_sq2 (by positivity) ?_ a
    rw [sq2_Ad]
    have h8 : ∀ b, |(im u - c) b| ≤ 224 * r ^ 2 := fun b => by
      have h9 := im_gn h1 (fun a => (h2 a).1) (by linarith) b
      have h10 := (h2 b).2
      have e4 : (im u - c) b = (im u b - gn u b) + (gn u b - cur σ Q (co E) (mvw y w, b)) := by
        rw [Pi.sub_apply]; ring
      rw [e4]
      refine (abs_add_le _ _).trans ?_
      nlinarith
    have h11 := sq2_le h8
    simp only [Fintype.card_fin, Nat.cast_ofNat] at h11
    have h7 : 0 ≤ r ^ 4 := by positivity
    nlinarith
  linarith

theorem len_exp {σ : ℝ} (hσ : 0 < σ) (m : ℕ) : 400 + 56 * (m : ℝ) ≤ KR1 σ * Real.exp (σ * ((m : ℝ) + 4)) := by
  have h1 := Real.add_one_le_exp (σ * ((m : ℝ) + 4))
  have h2 : (0:ℝ) ≤ m := Nat.cast_nonneg _
  have h3 : 1 ≤ Real.exp (σ * ((m : ℝ) + 4)) := Real.one_le_exp (by positivity)
  have h4 : 56 * (m : ℝ) ≤ 56 / σ * Real.exp (σ * ((m : ℝ) + 4)) := by
    rw [div_mul_eq_mul_div, le_div_iff₀ hσ]
    nlinarith
  unfold KR1
  rw [add_mul]
  linarith

theorem rot_length (σ : Signed) (w : Walk) : (rot σ w).length = w.length := by simp [rot]

theorem term_row {R : Rows} {σ₀ C : ℝ} (hR : RowB R σ₀ C) {s : P → Fin 2 → Bool} (hc : Cen (L := L) s) {E : Fd P L} {r : ℝ}
    (hE : ∀ i, 0 < a0 (E i)) (hr : ∀ i a, |gn (E i) a| ≤ r) (r0 : 0 ≤ r) (r1 : r ≤ 1/40) (σ : Signed) (Q : PlaqAxes) (y : Vx P L)
    (a : Fin 3) : |LV R (flatF s) (mulF E (flatF s)) σ Q y a| ≤ C * (14 * r) ∧
      |LV R (flatF s) (mulF E (flatF s)) σ Q y a - ∑' k, R.c Q k * sfw (rot σ (R.w Q k)) (cur σ (R.q Q k) (co E)) (y, a)| ≤
        C * (KR1 σ₀ * r ^ 2) := by
  have hσ := hR.pos
  let f : ℕ → ℝ := fun k => Ad (tv (mulF E (flatF s)) y (rot σ (R.w Q k)))
    (im (fcv (flatF s) (mulF E (flatF s)) σ (R.q Q k) (mvw y (rot σ (R.w Q k))))) a
  let g : ℕ → ℝ := fun k => sfw (rot σ (R.w Q k)) (cur σ (R.q Q k) (co E)) (y, a)
  have h : ∀ k, |f k| ≤ 14 * r ∧ |f k - g k| ≤ (400 + 56 * (R.w Q k).length) * r ^ 2 := fun k => by
    have := row_term hc hE hr r1 σ (R.q Q k) (rot σ (R.w Q k)) y a
    rwa [rot_length] at this
  have hx : ∀ k, 1 ≤ Real.exp (σ₀ * (((R.w Q k).length : ℝ) + 4)) := fun k => Real.one_le_exp (by positivity)
  have hf : ∀ k, |R.c Q k * f k| ≤ |R.c Q k| * Real.exp (σ₀ * (((R.w Q k).length : ℝ) + 4)) * (14 * r) := fun k => by
    rw [abs_mul, mul_assoc]
    refine mul_le_mul_of_nonneg_left ((h k).1.trans ?_) (abs_nonneg _)
    exact le_mul_of_one_le_left (by positivity) (hx k)
  have hd : ∀ k, |R.c Q k * f k - R.c Q k * g k| ≤ |R.c Q k| * Real.exp (σ₀ * (((R.w Q k).length : ℝ) + 4)) * (KR1 σ₀ * r ^ 2) := fun k => by
    rw [← mul_sub, abs_mul, mul_assoc]
    refine mul_le_mul_of_nonneg_left ((h k).2.trans ?_) (abs_nonneg _)
    have := mul_le_mul_of_nonneg_right (len_exp hσ (R.w Q k).length) (sq_nonneg r)
    linarith
  have sf : Summable fun k => R.c Q k * f k := Summable.of_norm_bounded ((hR.sum Q).mul_right _) hf
  have sd : Summable fun k => R.c Q k * f k - R.c Q k * g k := Summable.of_norm_bounded ((hR.sum Q).mul_right _) hd
  have sg : Summable fun k => R.c Q k * g k := by
    have := sf.sub sd
    simpa only [sub_sub_cancel] using this
  have K0 : 0 ≤ KR1 σ₀ * r ^ 2 := by unfold KR1; positivity
  constructor
  · have h1 := tsum_of_norm_bounded (f := fun k => R.c Q k * f k) ((hR.sum Q).mul_right (14 * r)).hasSum hf
    rw [tsum_mul_right] at h1
    exact h1.trans (mul_le_mul_of_nonneg_right (hR.le Q) (by positivity))
  · have h1 := tsum_of_norm_bounded (f := fun k => R.c Q k * f k - R.c Q k * g k) ((hR.sum Q).mul_right (KR1 σ₀ * r ^ 2)).hasSum hd
    rw [tsum_mul_right, sf.tsum_sub sg] at h1
    exact h1.trans (mul_le_mul_of_nonneg_right (hR.le Q) K0)

/-! ### The sum -/
/-- The constant of the third order. -/
def KE (σ C : ℝ) : ℝ := Fintype.card PlaqAxes * (12000 + 3 * (C * KR1 σ * (C * (28 + KR1 σ))))

theorem EV_near [Fintype P] [∀ i, NeZero (L i)] {R : Rows} {σ₀ C : ℝ} (hR : RowB R σ₀ C) (hC : 0 ≤ C) {lam : ℝ} (l0 : 0 ≤ lam)
    (l1 : lam ≤ 1) {s : P → Fin 2 → Bool} (hc : Cen (L := L) s) {E : Fd P L} {r : ℝ} (hE : ∀ i, 0 < a0 (E i))
    (hr : ∀ i a, |gn (E i) a| ≤ r) (r0 : 0 ≤ r) (r1 : r ≤ 1/40) (σ : Signed) :
    |EV R lam (flatF s) (mulF E (flatF s)) σ - ∑ Q : PlaqAxes, (lam * sq2 (cur σ Q (co E)) + sq2 (ellm R σ Q (co E)))| ≤
      KE σ₀ C * Fintype.card (Vx P L) * r ^ 3 := by
  have hσ := hR.pos
  have K0 : 0 ≤ KR1 σ₀ := by unfold KR1; positivity
  have e1 : ∀ v : Fn P L ℝ, sq2 v = ∑ y : Vx P L, sq2 fun a => v (y, a) := fun v => Fintype.sum_prod_type _
  have e2 : EV R lam (flatF s) (mulF E (flatF s)) σ - ∑ Q : PlaqAxes, (lam * sq2 (cur σ Q (co E)) + sq2 (ellm R σ Q (co E))) =
      ∑ Q : PlaqAxes, ∑ y : Vx P L, (lam * (2 * (1 - a0 (fcv (flatF s) (mulF E (flatF s)) σ Q y)) - sq2 fun a => cur σ Q (co E) (y, a)) +
        (sq2 (LV R (flatF s) (mulF E (flatF s)) σ Q y) - sq2 fun a => ellm R σ Q (co E) (y, a))) := by
    unfold EV
    rw [← Finset.sum_sub_distrib]
    refine Finset.sum_congr rfl fun Q _ => ?_
    rw [e1, e1, Finset.mul_sum, ← Finset.sum_add_distrib, ← Finset.sum_sub_distrib]
    exact Finset.sum_congr rfl fun y _ => by ring
  have h3 : ∀ (Q : PlaqAxes) (y : Vx P L), |lam * (2 * (1 - a0 (fcv (flatF s) (mulF E (flatF s)) σ Q y)) - sq2 fun a => cur σ Q (co E) (y, a)) +
        (sq2 (LV R (flatF s) (mulF E (flatF s)) σ Q y) - sq2 fun a => ellm R σ Q (co E) (y, a))| ≤
      (12000 + 3 * (C * KR1 σ₀ * (C * (28 + KR1 σ₀)))) * r ^ 3 := by
    intro Q y
    refine (abs_add_le _ _).trans ?_
    have h4 : |lam * (2 * (1 - a0 (fcv (flatF s) (mulF E (flatF s)) σ Q y)) - sq2 fun a => cur σ Q (co E) (y, a))| ≤ 12000 * r ^ 3 := by
      rw [abs_mul, abs_of_nonneg l0]
      exact (mul_le_of_le_one_left (abs_nonneg _) l1).trans (term_near hc hE hr r1 σ Q y)
    have h5 := sq2_near (fun a => (term_row hR hc hE hr r0 r1 σ Q y a).1) (fun a => (term_row hR hc hE hr r0 r1 σ Q y a).2)
    simp only [Fintype.card_fin, Nat.cast_ofNat] at h5
    have h6 : C * (KR1 σ₀ * r ^ 2) * (2 * (C * (14 * r)) + C * (KR1 σ₀ * r ^ 2)) ≤ C * KR1 σ₀ * (C * (28 + KR1 σ₀)) * r ^ 3 := by
      have h7 : 2 * (C * (14 * r)) + C * (KR1 σ₀ * r ^ 2) ≤ C * (28 + KR1 σ₀) * r := by
        have h8 : r ^ 2 ≤ r := by nlinarith
        have h9 := mul_le_mul_of_nonneg_left h8 (mul_nonneg hC K0)
        nlinarith
      calc _ ≤ C * (KR1 σ₀ * r ^ 2) * (C * (28 + KR1 σ₀) * r) := mul_le_mul_of_nonneg_left h7 (by positivity)
        _ = _ := by ring
    have h8 : |sq2 (LV R (flatF s) (mulF E (flatF s)) σ Q y) - sq2 fun a => ellm R σ Q (co E) (y, a)| ≤
        3 * (C * (KR1 σ₀ * r ^ 2) * (2 * (C * (14 * r)) + C * (KR1 σ₀ * r ^ 2))) := h5
    nlinarith
  rw [e2]
  refine (Finset.abs_sum_le_sum_abs _ _).trans ((Finset.sum_le_sum fun Q _ => (Finset.abs_sum_le_sum_abs _ _).trans
    (Finset.sum_le_sum fun y _ => h3 Q y)).trans (le_of_eq ?_))
  simp only [Finset.sum_const, Finset.card_univ, nsmul_eq_mul]
  unfold KE; ring

/-- **The quadratic terms of the averaged action near a flat field.** -/
theorem mean_near [Fintype P] [∀ i, NeZero (L i)] {R : Rows} {σ₀ C : ℝ} (hR : RowB R σ₀ C) (hC : 0 ≤ C) {lam : ℝ} (l0 : 0 ≤ lam)
    (l1 : lam ≤ 1) {s : P → Fin 2 → Bool} (hc : Cen (L := L) s) {E : Fd P L} {r : ℝ} (hE : ∀ i, 0 < a0 (E i))
    (hr : ∀ i a, |gn (E i) a| ≤ r) (r0 : 0 ≤ r) (r1 : r ≤ 1/40) :
    |NS⁻¹ * ∑ σ : Signed, EV R lam (flatF s) (mulF E (flatF s)) σ - (sq2 (TT R lam (co E)) - sq2 (dst (co E)))| ≤
      KE σ₀ C * Fintype.card (Vx P L) * r ^ 3 := by
  have hN := NS_pos
  rw [sq2_TT R l0, add_sub_cancel_right, ← mul_sub, ← Finset.sum_sub_distrib, abs_mul, abs_of_pos (inv_pos.2 hN), inv_mul_le_iff₀ hN]
  refine (Finset.abs_sum_le_sum_abs _ _).trans ((Finset.sum_le_sum fun σ _ => EV_near hR hC l0 l1 hc hE hr r0 r1 σ).trans (le_of_eq ?_))
  rw [Finset.sum_const, Finset.card_univ, nsmul_eq_mul]; rfl
end
end YMR110x
#print axioms YMR110x.walk_near
#print axioms YMR110x.walk_far
#print axioms YMR110x.term_near
#print axioms YMR110x.term_row
#print axioms YMR110x.mean_near
