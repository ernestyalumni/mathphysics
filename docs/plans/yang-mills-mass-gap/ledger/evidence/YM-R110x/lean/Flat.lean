import Quat
/-!
# YM-R110x, for Section 6: the flat fields of the class a

`flat s`: the four flat fields (up to gauge transformations) on a box with the twist of the class a.  All links are 1,
except on the last layers: the sign `s 0`, `s 1` on the links of the directions 0 and 1, and the unit quaternions `q1`,
`q2` on the links of the directions 2 and 3.  `sign * a0 = 1` for all plaquettes (`plaq_flat`).

Conjugation by a link of a flat field multiplies the coordinate `a` by `tsgn x i a`; this does not depend on `s`.
-/
set_option autoImplicit false
set_option maxHeartbeats 400000
noncomputable section
namespace YMR110x
open Matrix
open scoped BigOperators

/-- The central element -1. -/
def mone : SU2 := mkq (-1) 0 (by simp [sq2])
theorem re_mone : a0 mone = -1 := re_mkq _ _ _
theorem im_mone (a : Fin 3) : im mone a = 0 := by unfold mone; rw [im_mkq]; rfl
theorem mone_comm (u : SU2) : mone * u = u * mone := by
  refine ext_q ?_ (funext fun a => ?_)
  · rw [re_mul, re_mul]; simp only [im_mone, re_mone]; ring
  · fin_cases a
    · change im _ 0 = im _ 0; rw [im_mul0, im_mul0]; simp only [im_mone, re_mone]; ring
    · change im _ 1 = im _ 1; rw [im_mul1, im_mul1]; simp only [im_mone, re_mone]; ring
    · change im _ 2 = im _ 2; rw [im_mul2, im_mul2]; simp only [im_mone, re_mone]; ring
theorem mone_sq : mone * mone = 1 := by
  refine ext_q ?_ (funext fun a => ?_)
  · rw [re_mul]; simp only [im_mone, re_mone, re_one]; ring
  · rw [im_one]
    fin_cases a
    · change im _ 0 = 0; rw [im_mul0]; simp only [im_mone, re_mone]; ring
    · change im _ 1 = 0; rw [im_mul1]; simp only [im_mone, re_mone]; ring
    · change im _ 2 = 0; rw [im_mul2]; simp only [im_mone, re_mone]; ring
theorem mone_inv : mone⁻¹ = mone := inv_eq_of_mul_eq_one_right mone_sq
theorem re_mone_mul (u : SU2) : a0 (mone * u) = -a0 u := by rw [re_mul]; simp only [im_mone, re_mone]; ring
theorem signs_mone : Signs mone fun _ => 1 := fun u a => by
  rw [mone_comm, mul_assoc, mul_inv_cancel, mul_one, one_mul]

/-- `q1` and `q2` anticommute. -/
theorem q12 : q1 * q2 = mone * (q2 * q1) := by
  have r1 : a0 q1 = 0 := re_mkq _ _ _
  have i1 : im q1 = ![1, 0, 0] := im_mkq _ _ _
  have r2 : a0 q2 = 0 := re_mkq _ _ _
  have i2 : im q2 = ![0, 1, 0] := im_mkq _ _ _
  have j0 : im q1 0 = 1 := by rw [i1]; rfl
  have j1 : im q1 1 = 0 := by rw [i1]; rfl
  have j2 : im q1 2 = 0 := by rw [i1]; rfl
  have k0 : im q2 0 = 0 := by rw [i2]; rfl
  have k1 : im q2 1 = 1 := by rw [i2]; rfl
  have k2 : im q2 2 = 0 := by rw [i2]; rfl
  refine ext_q ?_ (funext fun a => ?_)
  · rw [re_mone_mul, re_mul, re_mul, r1, r2, j0, j1, j2, k0, k1, k2]; ring
  · have h : ∀ a, im (mone * (q2 * q1)) a = -im (q2 * q1) a := fun a => by
      fin_cases a
      · change im _ 0 = -im _ 0; rw [im_mul0]; simp only [im_mone, re_mone]; ring
      · change im _ 1 = -im _ 1; rw [im_mul1]; simp only [im_mone, re_mone]; ring
      · change im _ 2 = -im _ 2; rw [im_mul2]; simp only [im_mone, re_mone]; ring
    rw [h]
    fin_cases a
    · change im _ 0 = -im _ 0; rw [im_mul0, im_mul0, r1, r2, j0, j1, j2, k0, k1, k2]; ring
    · change im _ 1 = -im _ 1; rw [im_mul1, im_mul1, r1, r2, j0, j1, j2, k0, k1, k2]; ring
    · change im _ 2 = -im _ 2; rw [im_mul2, im_mul2, r1, r2, j0, j1, j2, k0, k1, k2]; ring

variable {L : Fin 4 → ℕ}

/-- The links of the last layers. -/
def wall (s : Fin 2 → Bool) : Fin 4 → SU2 := ![if s 0 then mone else 1, if s 1 then mone else 1, q1, q2]

/-- The flat fields of the class a. -/
def flat (s : Fin 2 → Bool) : Field L := fun y => if y.1 y.2 = -1 then wall s y.2 else 1

/-- The signs of the coordinates. -/
def wsgn : Fin 4 → Fin 3 → ℝ := ![fun _ => 1, fun _ => 1, ![1, -1, -1], ![-1, 1, -1]]
def tsgn (x : Box L) (i : Fin 4) (a : Fin 3) : ℝ := if x i = -1 then wsgn i a else 1

theorem signs_wall (s : Fin 2 → Bool) (i : Fin 4) : Signs (wall s i) (wsgn i) := by
  have h : ∀ b : Bool, Signs (if b then mone else 1) fun _ => 1 := by
    intro b; cases b
    · exact signs_one
    · exact signs_mone
  fin_cases i
  · exact h (s 0)
  · exact h (s 1)
  · exact signs_q1
  · exact signs_q2

theorem signs_flat (s : Fin 2 → Bool) (x : Box L) (i : Fin 4) : Signs (flat s (x, i)) (tsgn x i) := by
  unfold flat tsgn
  by_cases h : x i = -1
  · simp only [h, if_true]; exact signs_wall s i
  · simp only [h, if_false]; exact signs_one

theorem wsgn_sq (i : Fin 4) (a : Fin 3) : wsgn i a * wsgn i a = 1 := by
  fin_cases i <;> fin_cases a <;> simp [wsgn]
theorem tsgn_sq (x : Box L) (i : Fin 4) (a : Fin 3) : tsgn x i a * tsgn x i a = 1 := by
  unfold tsgn; split_ifs
  · exact wsgn_sq i a
  · ring
theorem abs_tsgn (x : Box L) (i : Fin 4) (a : Fin 3) : |tsgn x i a| = 1 := by
  have h : |tsgn x i a| * |tsgn x i a| = 1 := by rw [← abs_mul, tsgn_sq, abs_one]
  nlinarith [abs_nonneg (tsgn x i a)]

theorem comm_plaq {A B : SU2} (h : A * B = B * A) : A * B * A⁻¹ * B⁻¹ = 1 := by
  rw [h]; group

theorem wall_central (s : Fin 2 → Bool) {i : Fin 4} (hi : i = 0 ∨ i = 1) (u : SU2) : wall s i * u = u * wall s i := by
  have h : ∀ b : Bool, (if b then mone else 1) * u = u * (if b then mone else 1) := by
    intro b; cases b
    · simp
    · exact mone_comm u
  rcases hi with rfl | rfl
  · exact h (s 0)
  · exact h (s 1)

theorem shift_ne {i j : Fin 4} (h : i ≠ j) (x : Box L) : (x + e j : Box L) i = x i := by
  simp [e, Pi.single_eq_of_ne h]

/-- The plaquettes of a flat field agree with the twist. -/
theorem plaq_flat (s : Fin 2 → Bool) (x : Box L) {i j : Fin 4} (hij : i < j) :
    sign false x i j * a0 (plaq (flat s) x i j) = 1 := by
  have hv : plaq (flat s) x i j = flat s (x, i) * flat s (x, j) * (flat s (x, i))⁻¹ * (flat s (x, j))⁻¹ := by
    unfold plaq flat
    simp only [shift_ne hij.ne, shift_ne hij.ne']
  rw [hv]
  by_cases hc : i = 2 ∧ j = 3 ∧ x 2 = -1 ∧ x 3 = -1
  · obtain ⟨rfl, rfl, h2, h3⟩ := hc
    have e1 : flat s (x, 2) = q1 := by unfold flat; simp only [h2, if_true]; rfl
    have e2 : flat s (x, 3) = q2 := by unfold flat; simp only [h3, if_true]; rfl
    have e3 : q1 * q2 * q1⁻¹ * q2⁻¹ = mone := by rw [q12]; group
    unfold sign
    rw [if_pos (Or.inl ⟨rfl, rfl, h2, h3⟩), e1, e2, e3, re_mone]; norm_num
  · have hs : sign false x i j = 1 := by
      unfold sign
      rw [if_neg]
      rintro (h | h)
      · exact hc h
      · exact absurd h.1 (by decide)
    have hcm : flat s (x, i) * flat s (x, j) = flat s (x, j) * flat s (x, i) := by
      unfold flat
      by_cases hi : x i = -1
      · by_cases hj : x j = -1
        · simp only [hi, hj, if_true]
          by_cases hi2 : i = 0 ∨ i = 1
          · exact wall_central s hi2 _
          · exfalso
            apply hc
            have h1 : ∀ i j : Fin 4, i < j → ¬(i = 0 ∨ i = 1) → i = 2 ∧ j = 3 := by decide
            obtain ⟨rfl, rfl⟩ := h1 i j hij hi2
            exact ⟨rfl, rfl, hi, hj⟩
        · simp only [hj, if_false, mul_one, one_mul]
      · simp only [hi, if_false, mul_one, one_mul]
    rw [hs, comm_plaq hcm, re_one]; norm_num
end YMR110x
#print axioms YMR110x.plaq_flat
