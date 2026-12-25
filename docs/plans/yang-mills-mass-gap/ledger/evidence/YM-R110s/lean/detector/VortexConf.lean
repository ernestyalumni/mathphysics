import Marks
import QuadForm
import VortexField
/-!
# YM-R110sd, Lemma 2, third part: from the fields of the copies to the field of the group

`u` is a field of the copies; `cp u c` is the SU(2) field of the copy `c`, in the sense of the vortex lemma.  `Conf (std n (pat B)) u` is the
field of the group in the sector `B`.  On a window that does not meet the last value of the coordinates 0 and 1:

* `face_copies`: a plaquette of the group has in the copy `c` the value `± plaq (cp u c)`, with the sign of the twist in the plane (2,3);
* `Copies`: the plaquettes of all copies but one are near 1, and in the copy `k` they have a slowly changing curvature `M`;
* `Copies.move`: this survives a small change of the links;
* **`Copies.small_on`**, **`Copies.slow_field`**: then the field of the group is small in the window and its curvature changes slowly, with the
  curvature `M` divided by the root of the number of copies.
-/
set_option autoImplicit false
set_option maxHeartbeats 400000
set_option linter.unusedSectionVars false
noncomputable section
namespace YMR110sd
open YM YM.RG YM.Lattice YM.Wilson YM.Pairs MeasureTheory Set Function
open YM.Sheets (Q cen cen_zero cen_add cen_comm cen_sq a0_cen two_cases)
open YM.Flats (std)
open YMR110x (a0 im sq2 Ad qt plaq norm_qt qt_mul qt_one dq one_sub_a0 one_add_a0 re_one Ad_apply cr dt)
open scoped BigOperators Classical Quaternion

variable {C : Type} [AddCommGroup C] [Fintype C] [DecidableEq C] {n : Side}

/-- The sides of the box. -/
abbrev Lc (n : Side) : Fin 4 → ℕ := fun _ => n.val

/-- The field of the copy `c`. -/
def cp (u : Edge (Site n) → C → Q) (c : C) : YMR110x.Field (Lc n) := fun e => u e c

/-! ### Plaquettes -/

theorem loop_eq {G : Gauge} (U : Config G n) (z : Site n) (i j : Axis) :
    travel U z (square i j) = U (z, i) * U (z + step i, j) * (U (z, j) * U (z + step j, i))⁻¹ := by
  simp only [square, travel, Step.pos_read, Step.neg_read, Step.vec_pos, Step.vec_neg, mul_one, mul_inv_rev]
  have e1 : z + step i + step j + -step i = z + step j := by abel
  have e3 : z + step i + step j - step i = z + step j := by abel
  have e4 : z + step j - step j = z := by abel
  simp only [e1, e3, e4, mul_assoc]

/-- The twist in the plane (2,3), for both orders of the directions. -/
def tt (z : Site n) (i j : Axis) : ZMod 2 := if ((i = 2 ∧ j = 3) ∨ (i = 3 ∧ j = 2)) ∧ z 2 = -1 ∧ z 3 = -1 then 1 else 0

theorem tws (B : C → ZMod 2) (z : Site n) {i j : Axis} (hij : i ≠ j) (h0 : z 0 ≠ -1) (c : C) :
    om (std n (pat B) (z, i)) (std n (pat B) (z, j)) c + om (std n (pat B) (z, j)) (std n (pat B) (z, i)) c = tt z i j := by
  have e : ∀ k, std n (pat B) (z, k) = if z k = -1 then pat B k else 1 := fun k => rfl
  rw [e, e]
  by_cases hi : z i = -1
  · by_cases hj : z j = -1
    · rw [if_pos hi, if_pos hj]
      have i0 : i ≠ 0 := fun h => h0 (h ▸ hi)
      have j0 : j ≠ 0 := fun h => h0 (h ▸ hj)
      unfold tt
      fin_cases i <;> fin_cases j <;> simp_all [pat, om]
    · rw [if_pos hi, if_neg hj, om_one_right, om_one_left, add_zero]
      symm; unfold tt; rw [if_neg]
      rintro ⟨h | h, h2, h3⟩
      · exact hj (h.2 ▸ h3)
      · exact hj (h.2 ▸ h2)
  · rw [if_neg hi, om_one_right, om_one_left, add_zero]
    symm; unfold tt; rw [if_neg]
    rintro ⟨h | h, h2, h3⟩
    · exact hi (h.1 ▸ h2)
    · exact hi (h.1 ▸ h3)

theorem quad_alg (t o : ZMod 2) (a b d e : Q) : cen t * cen o * a * b = cen t * (a * b * d⁻¹ * e⁻¹) * (cen o * e * d) := by
  have h3 := cen_comm o (a * b * d⁻¹ * e⁻¹)
  have h4 : cen t * cen o * a * b = cen t * ((cen o * (a * b * d⁻¹ * e⁻¹)) * (e * d)) := by
    simp only [mul_assoc, inv_mul_cancel_left, inv_mul_cancel, mul_one]
  rw [h4, h3]; simp only [mul_assoc]

/-- The product around a square, for elements whose labels do not translate the copies. -/
theorem square_Phi {x y : Lab C} (hx : x.s = 0) (hy : y.s = 0) {t : ZMod 2} (h : ∀ c, om x y c + om y x c = t) (a b d e : C → Q) :
    Phi a x * Phi b y * (Phi e y * Phi d x)⁻¹ = Phi (fun c => cen t * (a c * b c * (d c)⁻¹ * (e c)⁻¹)) 1 := by
  rw [mul_inv_eq_iff_eq_mul, Phi_mul, Phi_mul, Phi_one_mul, mul_of_s hx hy]
  congr 1
  funext c
  have h2 : om x y c = t + om y x c := by rw [← h c, add_assoc, two, add_zero]
  simp only [star2, hx, hy, sub_zero]
  rw [h2, cen_add]
  exact quad_alg t (om y x c) (a c) (b c) (d c) (e c)

theorem plaq_cp (u : Edge (Site n) → C → Q) (c : C) (x : Site n) (i j : Axis) :
    plaq (cp u c) x i j = u (x, i) c * u (x + step i, j) c * (u (x + step j, i) c)⁻¹ * (u (x, j) c)⁻¹ := rfl

theorem std_side (B : C → ZMod 2) (z : Site n) {i j : Axis} (hij : i ≠ j) : std n (pat B) (z + step j, i) = std n (pat B) (z, i) := by
  unfold std; simp [step, Pi.single_eq_of_ne hij]

/-- The plaquettes of the group in the copies. -/
theorem face_copies (B : C → ZMod 2) (u : Edge (Site n) → C → Q) (z : Site n) {i j : Axis} (hij : i ≠ j) (h0 : z 0 ≠ -1) :
    travel (Conf (std n (pat B)) u) z (square i j) = Phi (fun c => cen (tt z i j) * plaq (cp u c) z i j) 1 := by
  rw [loop_eq]
  unfold Conf
  rw [std_side B z hij, std_side B z hij.symm, square_Phi (std_s B (z, i)) (std_s B (z, j)) (tws B z hij h0)]
  congr 1

/-! ### Quaternions and colors -/

theorem cen_mone : (cen 1 : Q) = YMR110x.mone := by
  have h1 : a0 (cen 1 : Q) = -1 := by
    have h := a0_cen 1 (1 : Q)
    rw [mul_one, YM.Sheets.sg_one, re_one] at h
    linarith
  have h2 := one_add_a0 (cen 1 : Q)
  rw [h1] at h2
  have h3 : dq (cen 1 : Q) YMR110x.mone = 0 := by
    have : dq (cen 1 : Q) YMR110x.mone ^ 2 = 0 := by linarith
    exact pow_eq_zero_iff (two_ne_zero) |>.1 this
  exact YMR110x.qt_injective (sub_eq_zero.1 (norm_eq_zero.1 h3))

theorem qt_cen (z : Site n) (i j : Axis) (g : Q) : qt (cen (tt z i j) * g) = tw (L := Lc n) z i j • qt g := by
  unfold tt tw
  by_cases h : ((i = 2 ∧ j = 3) ∨ (i = 3 ∧ j = 2)) ∧ z 2 = -1 ∧ z 3 = -1
  · rw [if_pos h, if_pos h, qt_mul, cen_mone, YMR110x.qt_mone, neg_one_mul, neg_one_smul]
  · rw [if_neg h, if_neg h, cen_zero, one_mul, one_smul]

/-- The three components of the imaginary part, with the signs of `qt`. -/
def vec (q : ℍ[ℝ]) : Fin 3 → ℝ := ![-q.imI, -q.imJ, -q.imK]

theorem vec_sub (p q : ℍ[ℝ]) : vec (p - q) = vec p - vec q := by
  funext a; fin_cases a <;> simp [vec] <;> ring
theorem vec_neg (q : ℍ[ℝ]) : vec (-q) = -vec q := by
  funext a; fin_cases a <;> simp [vec]
theorem vec_Im (q : ℍ[ℝ]) : vec (Im q) = vec q := by
  funext a; fin_cases a <;> simp [vec, Im] <;> ring
theorem im_vec (g : Q) : im g = vec (qt g) := by
  funext a; fin_cases a <;> simp [vec, qt]

theorem vec_norm (q : ℍ[ℝ]) : sq2 (vec q) ≤ ‖q‖ ^ 2 := by
  have h : ‖q‖ ^ 2 = q.re ^ 2 + q.imI ^ 2 + q.imJ ^ 2 + q.imK ^ 2 := by
    rw [sq, ← Quaternion.normSq_eq_norm_mul_self, Quaternion.normSq_def']
  rw [h]
  unfold sq2 vec
  rw [Fin.sum_univ_three]
  simp only [Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val]
  nlinarith [sq_nonneg q.re]

/-- Conjugation in both forms. -/
theorem Ad_vec (g : Q) (q : ℍ[ℝ]) : Ad g (vec q) = vec (qt g * q * qt g⁻¹) := by
  rw [qt_inv]
  funext a
  rw [Ad_apply]
  fin_cases a <;> simp [vec, qt, cr, dt] <;> ring

/-- The color with the vector `v` in the copy `k`. -/
def one (k : C) (v : Fin 3 → ℝ) : (pairGroup C).Color := iota C (Pi.single k v)

theorem one_norm (k : C) (v : Fin 3 → ℝ) : ‖one k v‖ ^ 2 = sq2 v / Fintype.card C := by
  unfold one
  rw [iota_norm, Finset.sum_eq_single k]
  · rw [Pi.single_eq_same]
  · intro c _ hc; rw [Pi.single_eq_of_ne hc]; simp [sq2]
  · intro h; exact absurd (Finset.mem_univ _) h

theorem one_sub (k : C) (v w : Fin 3 → ℝ) : one k (v - w) = one k v - one k w := by
  unfold one; rw [Pi.single_sub, map_sub]
theorem one_neg (k : C) (v : Fin 3 → ℝ) : one k (-v) = -one k v := by
  unfold one; rw [Pi.single_neg, map_neg]

theorem one_adj (k : C) (v : Fin 3 → ℝ) (w : C → Q) {x : Lab C} (hx : x.s = 0) :
    (pairGroup C).adjoint (Phi w x) (one k v) = one k (Ad (w k) v) := by
  unfold one
  rw [adj_Phi, hx]
  congr 1
  funext c
  rw [sub_zero]
  by_cases h : c = k
  · subst h; rw [Pi.single_eq_same, Pi.single_eq_same]
  · rw [Pi.single_eq_of_ne h, Pi.single_eq_of_ne h, map_zero]

/-! ### The estimate in the copies -/

/-- The plaquettes of the copies other than `k` are within `a` of 1, those of the copy `k` within `K₂`; the curvature of the copy `k` is within
`K₃` of `M`, and `M` changes by at most `K₃` from site to site. -/
structure Copies (X : Set (Site n)) (u : Edge (Site n) → C → Q) (k : C) (M : Site n → Axis → Axis → ℍ[ℝ]) (a K₂ K₃ : ℝ) : Prop where
  other : ∀ c, c ≠ k → ∀ (x : Site n) (i j : Axis), i ≠ j → x ∈ X → x + step i ∈ X → x + step j ∈ X →
    ‖tw (L := Lc n) x i j • qt (plaq (cp u c) x i j) - 1‖ ≤ a
  main : ∀ (x : Site n) (i j : Axis), i ≠ j → x ∈ X → x + step i ∈ X → x + step j ∈ X →
    ‖tw (L := Lc n) x i j • qt (plaq (cp u k) x i j) - 1‖ ≤ K₂ ∧ ‖Im (tw (L := Lc n) x i j • qt (plaq (cp u k) x i j)) - M x i j‖ ≤ K₃ ∧
      ‖M x i j‖ ≤ K₂
  slow : ∀ (x : Site n) (i j l : Axis), i ≠ j → x ∈ X → x + step i ∈ X → x + step j ∈ X → x + step l ∈ X → x + step l + step i ∈ X →
    x + step l + step j ∈ X → ‖tr (cp u k) x l (M (x + step l) i j) - M x i j‖ ≤ K₃

variable {X : Set (Site n)} {u : Edge (Site n) → C → Q} {k : C} {M : Site n → Axis → Axis → ℍ[ℝ]} {a K₂ K₃ : ℝ} {B : C → ZMod 2}

theorem tw_comm (x : Site n) (i j : Axis) : tw (L := Lc n) x j i = tw (L := Lc n) x i j := by
  unfold tw
  congr 1
  apply propext
  constructor <;> rintro ⟨h | h, h2⟩
  · exact ⟨Or.inr ⟨h.2, h.1⟩, h2⟩
  · exact ⟨Or.inl ⟨h.2, h.1⟩, h2⟩
  · exact ⟨Or.inr ⟨h.2, h.1⟩, h2⟩
  · exact ⟨Or.inl ⟨h.2, h.1⟩, h2⟩

theorem plaq_swap (U : YMR110x.Field (Lc n)) (x : Site n) (i j : Axis) : plaq U x j i = (plaq U x i j)⁻¹ := by
  unfold plaq; group

theorem qt_swap (U : YMR110x.Field (Lc n)) (x : Site n) (i j : Axis) :
    tw (L := Lc n) x j i • qt (plaq U x j i) = star (tw (L := Lc n) x i j • qt (plaq U x i j)) := by
  rw [tw_comm, plaq_swap, qt_inv, Quaternion.star_smul]

/-- The curvature, antisymmetric in the two directions. -/
def half (M : Site n → Axis → Axis → ℍ[ℝ]) (x : Site n) (i j : Axis) : ℍ[ℝ] := (2:ℝ)⁻¹ • (M x i j - M x j i)

theorem half_anti (x : Site n) (i j : Axis) : half M x j i = -half M x i j := by
  unfold half; rw [← smul_neg, neg_sub]

theorem half_le {p q : ℍ[ℝ]} {K : ℝ} (h1 : ‖p‖ ≤ K) (h2 : ‖q‖ ≤ K) : ‖(2:ℝ)⁻¹ • (p - q)‖ ≤ K := by
  rw [norm_smul, Real.norm_eq_abs, abs_of_pos (by norm_num)]
  have := norm_sub_le p q
  linarith

theorem Copies.halves (h : Copies X u k M a K₂ K₃) {x : Site n} {i j : Axis} (hij : i ≠ j) (hx : x ∈ X) (hi : x + step i ∈ X) (hj : x + step j ∈ X) :
    ‖Im (tw (L := Lc n) x i j • qt (plaq (cp u k) x i j)) - half M x i j‖ ≤ K₃ ∧ ‖half M x i j‖ ≤ K₂ := by
  obtain ⟨_, a2, a3⟩ := h.main x i j hij hx hi hj
  obtain ⟨_, b2, b3⟩ := h.main x j i hij.symm hx hj hi
  refine ⟨?_, half_le a3 b3⟩
  rw [qt_swap, Im_star] at b2
  obtain ⟨p, hp⟩ : ∃ p, p = Im (tw (L := Lc n) x i j • qt (plaq (cp u k) x i j)) := ⟨_, rfl⟩
  rw [← hp] at a2 b2 ⊢
  have e : p - half M x i j = (2:ℝ)⁻¹ • ((p - M x i j) - (-p - M x j i)) := by unfold half; module
  rw [e]
  exact half_le a2 b2

theorem face_in {x : Site n} {i j : Axis} (hij : i < j) (h : (touched ((x, ⟨(i, j), hij⟩) : Face (Per n)) : Set (Site n)) ⊆ X) :
    x ∈ X ∧ x + step i ∈ X ∧ x + step j ∈ X := by
  have hm : ∀ y, y ∈ visits x (square i j) → y ∈ X := fun y hy => h (List.mem_toFinset.2 hy)
  refine ⟨hm _ (by simp [square, visits]), hm _ (by simp [square, visits]), hm _ ?_⟩
  simp only [square, visits, Step.vec_pos, Step.vec_neg, List.mem_cons, List.not_mem_nil, or_false]
  right; right; right; left; abel

/-- The norm of a plaquette of the group. -/
theorem chord_copies (hX : ∀ x ∈ X, x 0 ≠ -1) (h : Copies X u k M a K₂ K₃) (a0' : 0 ≤ a) {x : Site n} {i j : Axis} (hij : i ≠ j) (hx : x ∈ X)
    (hi : x + step i ∈ X) (hj : x + step j ∈ X) {t : ℝ} (t0 : 0 ≤ t) (ht : a ^ 2 + K₂ ^ 2 / Fintype.card C ≤ t ^ 2) :
    (pairGroup C).chord (travel (Conf (std n (pat B)) u) x (square i j)) ≤ t := by
  rw [face_copies B u x hij (hX x hx)]
  refine le_of_sq_le_sq ?_ t0
  rw [chord_Phi]
  have hK : (0:ℝ) < Fintype.card C := by exact_mod_cast Fintype.card_pos
  have h1 : ∀ c, 1 - a0 (cen (tt x i j) * plaq (cp u c) x i j) ≤ (if c = k then K₂ ^ 2 else a ^ 2) / 2 := by
    intro c
    rw [one_sub_a0]
    unfold dq
    rw [qt_cen, qt_one]
    split_ifs with hc
    · subst hc
      have := pow_le_pow_left₀ (norm_nonneg _) (h.main x i j hij hx hi hj).1 2
      linarith
    · have := pow_le_pow_left₀ (norm_nonneg _) (h.other c hc x i j hij hx hi hj) 2
      linarith
  have h2 : ∑ c, (if c = k then K₂ ^ 2 else a ^ 2) / 2 ≤ (K₂ ^ 2 + Fintype.card C * a ^ 2) / 2 := by
    rw [← Finset.sum_div]
    refine div_le_div_of_nonneg_right ?_ (by norm_num)
    calc ∑ c, (if c = k then K₂ ^ 2 else a ^ 2) ≤ ∑ c, ((if c = k then K₂ ^ 2 else 0) + a ^ 2) :=
          Finset.sum_le_sum fun c _ => by split_ifs <;> nlinarith [sq_nonneg a]
      _ = _ := by rw [Finset.sum_add_distrib, Finset.sum_ite_eq' Finset.univ k, if_pos (Finset.mem_univ _), Finset.sum_const, Finset.card_univ, nsmul_eq_mul]
  calc 2 / (Fintype.card C : ℝ) * ∑ c, (1 - a0 (cen (tt x i j) * plaq (cp u c) x i j))
      ≤ 2 / (Fintype.card C : ℝ) * ((K₂ ^ 2 + Fintype.card C * a ^ 2) / 2) :=
        mul_le_mul_of_nonneg_left ((Finset.sum_le_sum fun c _ => h1 c).trans h2) (by positivity)
    _ = a ^ 2 + K₂ ^ 2 / Fintype.card C := by field_simp; ring
    _ ≤ t ^ 2 := ht

/-- **The field of the group is small in the window.** -/
theorem Copies.small_on (h : Copies X u k M a K₂ K₃) (hX : ∀ x ∈ X, x 0 ≠ -1) (a0' : 0 ≤ a) {t : ℝ} (t0 : 0 ≤ t)
    (ht : a ^ 2 + K₂ ^ 2 / Fintype.card C ≤ t ^ 2) : SmallOn X (Conf (std n (pat B)) u) t := by
  rintro ⟨x, ⟨⟨i, j⟩, hij⟩⟩ hf
  obtain ⟨hx, hi, hj⟩ := face_in hij hf
  exact chord_copies hX h a0' (ne_of_lt hij) hx hi hj t0 ht

/-- The curvature of the group. -/
def Mh (X : Set (Site n)) (k : C) (M : Site n → Axis → Axis → ℍ[ℝ]) (x : Site n) (i j : Axis) : (pairGroup C).Color :=
  if i ≠ j ∧ x ∈ X ∧ x + step i ∈ X ∧ x + step j ∈ X then one k (vec (half M x i j)) else 0

theorem one_le (k : C) {q : ℍ[ℝ]} {K m : ℝ} (h : ‖q‖ ≤ K) (m0 : 0 ≤ m) (hm : K ^ 2 / Fintype.card C ≤ m ^ 2) : ‖one k (vec q)‖ ≤ m := by
  refine le_of_sq_le_sq ?_ m0
  rw [one_norm]
  refine le_trans (div_le_div_of_nonneg_right ?_ (Nat.cast_nonneg _)) hm
  exact (vec_norm q).trans (pow_le_pow_left₀ (norm_nonneg _) h 2)

/-- The curvature of a plaquette of the group. -/
theorem curv_copies (hX : ∀ x ∈ X, x 0 ≠ -1) (h : Copies X u k M a K₂ K₃) {x : Site n} {i j : Axis} (hij : i ≠ j) (hx : x ∈ X)
    (hi : x + step i ∈ X) (hj : x + step j ∈ X) {δ : ℝ} (d0 : 0 ≤ δ) (hδ : a ^ 2 + K₃ ^ 2 / Fintype.card C ≤ δ ^ 2) :
    ‖(pairGroup C).curvature (travel (Conf (std n (pat B)) u) x (square i j)) - one k (vec (half M x i j))‖ ≤ δ := by
  rw [face_copies B u x hij (hX x hx), curv_Phi]
  unfold one
  rw [← map_sub]
  refine le_of_sq_le_sq ?_ d0
  rw [iota_norm]
  have hK : (0:ℝ) < Fintype.card C := by exact_mod_cast Fintype.card_pos
  have h1 : ∀ c, sq2 (((fun c => im (cen (tt x i j) * plaq (cp u c) x i j)) - Pi.single k (vec (half M x i j)) : C → Fin 3 → ℝ) c) ≤
      (if c = k then K₃ ^ 2 else 0) + a ^ 2 := by
    intro c
    rw [Pi.sub_apply]
    by_cases hc : c = k
    · subst hc
      rw [if_pos rfl, Pi.single_eq_same, im_vec, qt_cen, ← vec_Im, ← vec_sub]
      have := (vec_norm _).trans (pow_le_pow_left₀ (norm_nonneg _) (h.halves hij hx hi hj).1 2)
      nlinarith [sq_nonneg a]
    · rw [if_neg hc, Pi.single_eq_of_ne hc, sub_zero, zero_add, im_vec, qt_cen, ← vec_Im]
      refine (vec_norm _).trans (pow_le_pow_left₀ (norm_nonneg _) ?_ 2)
      exact (norm_Im_le_one _).trans (h.other c hc x i j hij hx hi hj)
  have h2 : ∑ c, ((if c = k then K₃ ^ 2 else 0) + a ^ 2) = K₃ ^ 2 + Fintype.card C * a ^ 2 := by
    rw [Finset.sum_add_distrib, Finset.sum_ite_eq' Finset.univ k, if_pos (Finset.mem_univ _), Finset.sum_const, Finset.card_univ, nsmul_eq_mul]
  refine (div_le_div_of_nonneg_right ((Finset.sum_le_sum fun c _ => h1 c).trans_eq h2) hK.le).trans ?_
  rw [show (K₃ ^ 2 + Fintype.card C * a ^ 2) / (Fintype.card C : ℝ) = a ^ 2 + K₃ ^ 2 / Fintype.card C by field_simp; ring]
  exact hδ

theorem sep_step (x : Site n) (i : Axis) : separation x (x + step i) ≤ 1 := step_sep x (posDir i)

/-- **The curvature of the group changes slowly.** -/
theorem Copies.slow_field (h : Copies X u k M a K₂ K₃) (hX : ∀ x ∈ X, x 0 ≠ -1) {m δ : ℝ} (m0 : 0 ≤ m) (d0 : 0 ≤ δ)
    (hm : K₂ ^ 2 / Fintype.card C ≤ m ^ 2) (hδ : a ^ 2 + K₃ ^ 2 / Fintype.card C ≤ δ ^ 2) :
    Slow X (Conf (std n (pat B)) u) (Mh X k M) m δ := by
  have hb : ∀ {x : Site n}, (ball x 3 : Set (Site n)) ⊆ X → x ∈ X ∧ (∀ i, x + step i ∈ X) ∧ ∀ i j, x + step i + step j ∈ X := by
    intro x hx
    refine ⟨self_mem hx, fun i => hx (mem_ball.2 ((sep_step x i).trans (by omega))), fun i j => hx (mem_ball.2 ?_)⟩
    have h1 := sep_step x i
    have h2 := sep_step (x + step i) j
    have h3 := separation_triangle x (x + step i) (x + step i + step j)
    omega
  refine ⟨d0, fun x i j => ?_, fun x i j hij hx => ?_, fun x _ i j => ?_, fun x i j l hij hx => ?_⟩
  · unfold Mh
    by_cases hh : i ≠ j ∧ x ∈ X ∧ x + step i ∈ X ∧ x + step j ∈ X
    · rw [if_pos hh, if_pos ⟨hh.1.symm, hh.2.1, hh.2.2.2, hh.2.2.1⟩, half_anti, vec_neg, one_neg]
    · rw [if_neg hh, if_neg fun h' => hh ⟨h'.1.symm, h'.2.1, h'.2.2.2, h'.2.2.1⟩, neg_zero]
  · obtain ⟨b1, b2, _⟩ := hb hx
    unfold Mh
    rw [if_pos ⟨hij, b1, b2 i, b2 j⟩]
    exact curv_copies hX h hij b1 (b2 i) (b2 j) d0 hδ
  · unfold Mh
    split_ifs with hh
    · exact one_le k (h.halves hh.1 hh.2.1 hh.2.2.1 hh.2.2.2).2 m0 hm
    · rw [norm_zero]; exact m0
  · obtain ⟨b1, b2, b3⟩ := hb hx
    unfold Mh
    rw [if_pos ⟨hij, b2 l, b3 l i, b3 l j⟩, if_pos ⟨hij, b1, b2 i, b2 j⟩]
    change ‖(pairGroup C).adjoint (Phi (u (x, l)) (std n (pat B) (x, l))) _ - _‖ ≤ δ
    rw [one_adj k _ _ (std_s B (x, l)), Ad_vec, ← one_sub, ← vec_sub]
    refine one_le k (K := K₃) ?_ d0 (le_trans (by nlinarith [sq_nonneg a]) hδ)
    have e : qt (u (x, l) k) * half M (x + step l) i j * qt (u (x, l) k)⁻¹ - half M x i j =
        (2:ℝ)⁻¹ • ((tr (cp u k) x l (M (x + step l) i j) - M x i j) - (tr (cp u k) x l (M (x + step l) j i) - M x j i)) := by
      change tr (cp u k) x l (half M (x + step l) i j) - half M x i j = _
      unfold half
      rw [tr_smul, tr_sub, ← smul_sub]
      congr 1; abel
    rw [e]
    exact half_le (h.slow x i j l hij b1 (b2 i) (b2 j) (b2 l) (b3 l i) (b3 l j)) (h.slow x j i l hij.symm b1 (b2 j) (b2 i) (b2 l) (b3 l j) (b3 l i))

/-! ### A small change of the links -/

theorem mul_near (g v : Q) {ε : ℝ} (h : ‖qt g - 1‖ ≤ ε) : ‖qt (g * v) - qt v‖ ≤ ε := by
  rw [qt_mul, show qt g * qt v - qt v = (qt g - 1) * qt v by rw [sub_mul, one_mul], norm_mul, norm_qt, mul_one]; exact h

theorem prod_near {p p' q q' : ℍ[ℝ]} {x y : ℝ} (hp' : ‖p'‖ = 1) (hq : ‖q‖ = 1) (h1 : ‖p' - p‖ ≤ x) (h2 : ‖q' - q‖ ≤ y) : ‖p' * q' - p * q‖ ≤ x + y := by
  rw [show p' * q' - p * q = (p' - p) * q + p' * (q' - q) by noncomm_ring]
  refine (norm_add_le _ _).trans ?_
  rw [norm_mul, norm_mul, hp', hq, mul_one, one_mul]
  exact add_le_add h1 h2

theorem inv_near {g g' : Q} {ε : ℝ} (h : ‖qt g' - qt g‖ ≤ ε) : ‖qt g'⁻¹ - qt g⁻¹‖ ≤ ε := by
  rw [qt_inv, qt_inv, ← star_sub, Quaternion.norm_star]; exact h

/-- The links of `u'` in the window differ from those of `u` by at most `ε`. -/
def Close (X : Set (Site n)) (u u' : Edge (Site n) → C → Q) (ε : ℝ) : Prop :=
  ∀ (x : Site n) (i : Axis), x ∈ X → x + step i ∈ X → ∀ c, ‖qt (u' (x, i) c) - qt (u (x, i) c)‖ ≤ ε

theorem plaq_near {u' : Edge (Site n) → C → Q} {ε : ℝ} (h : Close X u u' ε)
    (hc : ∀ (x : Site n) (i j : Axis), i ≠ j → x ∈ X → x + step i ∈ X → x + step j ∈ X → x + step i + step j ∈ X)
    {x : Site n} {i j : Axis} (hij : i ≠ j) (hx : x ∈ X) (hi : x + step i ∈ X) (hj : x + step j ∈ X) (c : C) :
    ‖tw (L := Lc n) x i j • qt (plaq (cp u' c) x i j) - tw (L := Lc n) x i j • qt (plaq (cp u c) x i j)‖ ≤ 4 * ε := by
  rw [← smul_sub, norm_smul, Real.norm_eq_abs, tw_abs, one_mul]
  have h1 := h x i hx hi c
  have h2 := h (x + step i) j hi (hc x i j hij hx hi hj) c
  have h3 := inv_near (h (x + step j) i hj (hc x j i hij.symm hx hj hi) c)
  have h4 := inv_near (h x j hx hj c)
  rw [plaq_cp, plaq_cp]
  have e1 := prod_near (norm_qt _) (norm_qt _) h1 h2
  rw [← qt_mul, ← qt_mul] at e1
  have e2 := prod_near (norm_qt _) (norm_qt _) e1 h3
  rw [← qt_mul, ← qt_mul] at e2
  have e3 := prod_near (norm_qt _) (norm_qt _) e2 h4
  rw [← qt_mul, ← qt_mul] at e3
  linarith

/-- **A small change of the links.** -/
theorem Copies.move {u' : Edge (Site n) → C → Q} {ε : ℝ} (h : Copies X u k M a K₂ K₃) (hu : Close X u u' ε) (e0 : 0 ≤ ε)
    (hc : ∀ (x : Site n) (i j : Axis), i ≠ j → x ∈ X → x + step i ∈ X → x + step j ∈ X → x + step i + step j ∈ X) (hK : 2 * K₂ ≤ 4) :
    Copies X u' k M (a + 4 * ε) (K₂ + 4 * ε) (K₃ + 4 * ε) := by
  refine ⟨fun c hck x i j hij hx hi hj => ?_, fun x i j hij hx hi hj => ?_, fun x i j l hij hx hi hj hl hli hlj => ?_⟩
  · have h1 := plaq_near hu hc hij hx hi hj c
    have h2 := h.other c hck x i j hij hx hi hj
    have h3 := norm_sub_le_norm_sub_add_norm_sub (tw (L := Lc n) x i j • qt (plaq (cp u' c) x i j)) (tw (L := Lc n) x i j • qt (plaq (cp u c) x i j)) 1
    linarith
  · have h1 := plaq_near hu hc hij hx hi hj k
    obtain ⟨h2, h4, h5⟩ := h.main x i j hij hx hi hj
    have h3 := norm_sub_le_norm_sub_add_norm_sub (tw (L := Lc n) x i j • qt (plaq (cp u' k) x i j)) (tw (L := Lc n) x i j • qt (plaq (cp u k) x i j)) 1
    have h6 := (norm_Im_sub (tw (L := Lc n) x i j • qt (plaq (cp u' k) x i j)) (tw (L := Lc n) x i j • qt (plaq (cp u k) x i j))).trans h1
    have h7 := norm_sub_le_norm_sub_add_norm_sub (Im (tw (L := Lc n) x i j • qt (plaq (cp u' k) x i j))) (Im (tw (L := Lc n) x i j • qt (plaq (cp u k) x i j))) (M x i j)
    exact ⟨by linarith, by linarith, by linarith⟩
  · have h1 := hu x l hx hl k
    have h2 := inv_near h1
    have h3 := h.slow x i j l hij hx hi hj hl hli hlj
    have h4 := (h.main (x + step l) i j hij hl hli hlj).2.2
    have h5 : ‖tr (cp u' k) x l (M (x + step l) i j) - tr (cp u k) x l (M (x + step l) i j)‖ ≤ 2 * K₂ * ε := by
      change ‖qt (u' (x, l) k) * M (x + step l) i j * qt (u' (x, l) k)⁻¹ - qt (u (x, l) k) * M (x + step l) i j * qt (u (x, l) k)⁻¹‖ ≤ _
      obtain ⟨m, hm⟩ : ∃ m, m = M (x + step l) i j := ⟨_, rfl⟩
      rw [← hm] at h4 ⊢
      rw [show qt (u' (x, l) k) * m * qt (u' (x, l) k)⁻¹ - qt (u (x, l) k) * m * qt (u (x, l) k)⁻¹ =
        (qt (u' (x, l) k) - qt (u (x, l) k)) * m * qt (u' (x, l) k)⁻¹ + qt (u (x, l) k) * m * (qt (u' (x, l) k)⁻¹ - qt (u (x, l) k)⁻¹) by noncomm_ring]
      refine (norm_add_le _ _).trans ?_
      rw [norm_mul, norm_mul, norm_mul, norm_mul, norm_qt, norm_qt, mul_one, one_mul]
      have m1 := mul_le_mul h1 h4 (norm_nonneg _) e0
      have m2 := mul_le_mul h4 h2 (norm_nonneg _) ((norm_nonneg _).trans h4)
      linarith
    have h6 := norm_sub_le_norm_sub_add_norm_sub (tr (cp u' k) x l (M (x + step l) i j)) (tr (cp u k) x l (M (x + step l) i j)) (M x i j)
    have h7 : 2 * K₂ * ε ≤ 4 * ε := mul_le_mul_of_nonneg_right hK e0
    linarith
end YMR110sd
#print axioms YMR110sd.Copies.small_on
#print axioms YMR110sd.Copies.slow_field
#print axioms YMR110sd.Copies.move
