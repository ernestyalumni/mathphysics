import Box
import Gauss
/-!
# YM-R110x, for Section 6: SU(2) in gnomonic coordinates

`u = a0 u + i (im u 0 σ₁ + im u 1 σ₂ + im u 2 σ₃)` with `a0² + |im|² = 1`.  The gnomonic coordinate of an element with
`a0 u > 0` is `gn u = im u / a0 u`; its inverse is `nn y = (1 + y) / √(1 + |y|²)`.

* `re_mul`, `im_mul`, `im_inv`: the product and the inverse;
* `gn_mul`: `gn (u v) = gn u + gn v` up to `5 r s`;
* `gn_small`, `price_small`: the comparison of `gn u` with `1 - a0 u`;
* `q1`, `q2`: the two unit quaternions of the twisted background; conjugation by them changes signs of coordinates.
-/
set_option autoImplicit false
set_option maxHeartbeats 400000
noncomputable section
namespace YMR110x
open Matrix
open scoped BigOperators

/-- The imaginary part. -/
def im (u : SU2) : Fin 3 → ℝ := ![(u.1 0 1).im, (u.1 0 1).re, (u.1 0 0).im]

theorem im0 (u : SU2) : im u 0 = (u.1 0 1).im := rfl
theorem im1 (u : SU2) : im u 1 = (u.1 0 1).re := rfl
theorem im2 (u : SU2) : im u 2 = (u.1 0 0).im := rfl

theorem entries (u : SU2) : u.1 1 1 = star (u.1 0 0) ∧ u.1 1 0 = -star (u.1 0 1) := by
  have h1 := (Matrix.mem_specialUnitaryGroup_iff.1 u.2)
  have h2 : star u.1 * u.1 = 1 := Matrix.mem_unitaryGroup_iff'.1 h1.1
  have h3 : star u.1 = Matrix.adjugate u.1 := by
    calc star u.1 = star u.1 * (u.1 * Matrix.adjugate u.1) := by rw [Matrix.mul_adjugate, h1.2, one_smul, mul_one]
      _ = Matrix.adjugate u.1 := by rw [← mul_assoc, h2, one_mul]
  rw [Matrix.adjugate_fin_two] at h3
  have h4 := congrFun (congrFun h3 0) 0
  have h5 := congrFun (congrFun h3 0) 1
  simp only [Matrix.star_apply, Matrix.of_apply, Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val',
    Matrix.cons_val_fin_one] at h4 h5
  refine ⟨h4.symm, ?_⟩
  rw [← star_star (u.1 1 0), h5, star_neg]

theorem re_eq (u : SU2) : a0 u = (u.1 0 0).re := by
  unfold a0
  rw [Matrix.trace_fin_two, (entries u).1]
  simp

theorem ext_q {u v : SU2} (h0 : a0 u = a0 v) (h : im u = im v) : u = v := by
  have a1 := congrFun h 0
  have a2 := congrFun h 1
  have a3 := congrFun h 2
  rw [im0, im0] at a1; rw [im1, im1] at a2; rw [im2, im2] at a3
  rw [re_eq, re_eq] at h0
  have e0 : u.1 0 0 = v.1 0 0 := Complex.ext h0 a3
  have e1 : u.1 0 1 = v.1 0 1 := Complex.ext a2 a1
  apply Subtype.ext
  ext i j
  fin_cases i <;> fin_cases j
  · exact e0
  · exact e1
  · change u.1 1 0 = v.1 1 0; rw [(entries u).2, (entries v).2, e1]
  · change u.1 1 1 = v.1 1 1; rw [(entries u).1, (entries v).1, e0]

theorem sphere (u : SU2) : a0 u ^ 2 + sq2 (im u) = 1 := by
  have h1 := (Matrix.mem_specialUnitaryGroup_iff.1 u.2).2
  rw [Matrix.det_fin_two, (entries u).1, (entries u).2] at h1
  have h2 := congrArg Complex.re h1
  unfold sq2
  rw [Fin.sum_univ_three, im0, im1, im2, re_eq]
  simp [Complex.mul_re] at h2
  linarith

theorem mul00 (u v : SU2) : (u * v).1 0 0 = u.1 0 0 * v.1 0 0 - u.1 0 1 * star (v.1 0 1) := by
  change (u.1 * v.1) 0 0 = _
  rw [Matrix.mul_apply, Fin.sum_univ_two, (entries v).2]; ring
theorem mul01 (u v : SU2) : (u * v).1 0 1 = u.1 0 0 * v.1 0 1 + u.1 0 1 * star (v.1 0 0) := by
  change (u.1 * v.1) 0 1 = _
  rw [Matrix.mul_apply, Fin.sum_univ_two, (entries v).1]

theorem re_mul (u v : SU2) :
    a0 (u * v) = a0 u * a0 v - (im u 0 * im v 0 + im u 1 * im v 1 + im u 2 * im v 2) := by
  simp only [re_eq, mul00, im0, im1, im2]
  simp [Complex.mul_re]; ring
theorem im_mul0 (u v : SU2) :
    im (u * v) 0 = a0 u * im v 0 + a0 v * im u 0 - (im u 1 * im v 2 - im u 2 * im v 1) := by
  simp only [re_eq, mul01, im0, im1, im2]
  simp [Complex.mul_im]; ring
theorem im_mul1 (u v : SU2) :
    im (u * v) 1 = a0 u * im v 1 + a0 v * im u 1 - (im u 2 * im v 0 - im u 0 * im v 2) := by
  simp only [re_eq, mul01, im0, im1, im2]
  simp [Complex.mul_re]; ring
theorem im_mul2 (u v : SU2) :
    im (u * v) 2 = a0 u * im v 2 + a0 v * im u 2 - (im u 0 * im v 1 - im u 1 * im v 0) := by
  simp only [re_eq, mul00, im0, im1, im2]
  simp [Complex.mul_im]; ring

theorem inv_val (u : SU2) : (u⁻¹).1 = star u.1 := rfl
theorem re_inv (u : SU2) : a0 u⁻¹ = a0 u := by
  rw [re_eq, re_eq, inv_val, Matrix.star_apply]; simp
theorem im_inv (u : SU2) (a : Fin 3) : im u⁻¹ a = -im u a := by
  have h : (u⁻¹).1 0 1 = -u.1 0 1 := by
    rw [inv_val, Matrix.star_apply, (entries u).2, star_neg, star_star]
  have h' : (u⁻¹).1 0 0 = star (u.1 0 0) := by rw [inv_val, Matrix.star_apply]
  fin_cases a
  · change im u⁻¹ 0 = -im u 0; rw [im0, im0, h]; simp
  · change im u⁻¹ 1 = -im u 1; rw [im1, im1, h]; simp
  · change im u⁻¹ 2 = -im u 2; rw [im2, im2, h']; simp

theorem re_one : a0 1 = 1 := by rw [re_eq]; simp
theorem im_one (a : Fin 3) : im 1 a = 0 := by
  fin_cases a
  · change im 1 0 = 0; rw [im0]; simp
  · change im 1 1 = 0; rw [im1]; simp
  · change im 1 2 = 0; rw [im2]; simp

@[fun_prop] theorem im_cont : Continuous im := by
  have h : ∀ i j, Continuous fun u : SU2 => u.1 i j := fun i j => continuous_subtype_val.matrix_elem i j
  refine continuous_pi fun a => ?_
  fin_cases a
  · exact Complex.continuous_im.comp (h 0 1)
  · exact Complex.continuous_re.comp (h 0 1)
  · exact Complex.continuous_im.comp (h 0 0)

/-- The element with the given real and imaginary part. -/
def mkq (a : ℝ) (x : Fin 3 → ℝ) (h : a ^ 2 + sq2 x = 1) : SU2 :=
  ⟨!![⟨a, x 2⟩, ⟨x 1, x 0⟩; ⟨-x 1, x 0⟩, ⟨a, -x 2⟩], by
    unfold sq2 at h
    rw [Fin.sum_univ_three] at h
    rw [Matrix.mem_specialUnitaryGroup_iff, Matrix.mem_unitaryGroup_iff]
    constructor
    · ext i j
      fin_cases i <;> fin_cases j <;>
        simp [Matrix.mul_apply, Fin.sum_univ_two, Complex.ext_iff] <;>
        (try constructor) <;> (try linarith)
    · rw [Matrix.det_fin_two_of]
      apply Complex.ext
      · simp [Complex.mul_re]; linarith
      · simp [Complex.mul_im]; ring⟩

theorem re_mkq (a : ℝ) (x : Fin 3 → ℝ) (h) : a0 (mkq a x h) = a := by rw [re_eq]; simp [mkq]
theorem im_mkq (a : ℝ) (x : Fin 3 → ℝ) (h) : im (mkq a x h) = x := by
  funext i
  fin_cases i
  · change im _ 0 = x 0; rw [im0]; simp [mkq]
  · change im _ 1 = x 1; rw [im1]; simp [mkq]
  · change im _ 2 = x 2; rw [im2]; simp [mkq]

/-! ### Gnomonic coordinates -/

def gn (u : SU2) : Fin 3 → ℝ := fun a => im u a / a0 u

/-- The length of `(1, y)`. -/
def len (y : Fin 3 → ℝ) : ℝ := √(1 + sq2 y)
theorem len_pos (y : Fin 3 → ℝ) : 0 < len y := Real.sqrt_pos.2 (by linarith [sq2_nonneg y])
theorem len_sq (y : Fin 3 → ℝ) : len y ^ 2 = 1 + sq2 y := Real.sq_sqrt (by linarith [sq2_nonneg y])
@[fun_prop] theorem len_cont : Continuous len := by unfold len; fun_prop

def nn (y : Fin 3 → ℝ) : SU2 := mkq (len y)⁻¹ ((len y)⁻¹ • y) (by
  rw [sq2_smul, inv_pow, ← mul_one_add, ← len_sq y]
  exact inv_mul_cancel₀ (pow_ne_zero 2 (len_pos y).ne'))

theorem re_nn (y : Fin 3 → ℝ) : a0 (nn y) = (len y)⁻¹ := re_mkq _ _ _
theorem re_nn_pos (y : Fin 3 → ℝ) : 0 < a0 (nn y) := by rw [re_nn]; exact inv_pos.2 (len_pos y)
theorem im_nn (y : Fin 3 → ℝ) : im (nn y) = (len y)⁻¹ • y := im_mkq _ _ _
theorem gn_nn (y : Fin 3 → ℝ) : gn (nn y) = y := by
  funext a
  unfold gn
  rw [re_nn, im_nn, Pi.smul_apply, smul_eq_mul]
  have := (len_pos y).ne'
  field_simp

theorem gn_sq (u : SU2) (h : 0 < a0 u) : a0 u ^ 2 * (1 + sq2 (gn u)) = 1 := by
  have h1 := sphere u
  have h2 : a0 u ^ 2 * sq2 (gn u) = sq2 (im u) := by
    unfold sq2 gn
    rw [Finset.mul_sum]
    refine Finset.sum_congr rfl fun a _ => ?_
    have := h.ne'
    field_simp
  rw [mul_one_add, h2, h1]

theorem len_gn (u : SU2) (h : 0 < a0 u) : len (gn u) = (a0 u)⁻¹ := by
  have h1 := gn_sq u h
  rw [← len_sq] at h1
  have h2 : (a0 u * len (gn u)) ^ 2 = 1 := by rw [mul_pow, h1]
  have h3 : a0 u * len (gn u) = 1 := by
    have h4 : 0 < a0 u * len (gn u) := mul_pos h (len_pos _)
    nlinarith
  exact eq_inv_of_mul_eq_one_right h3

theorem nn_gn (u : SU2) (h : 0 < a0 u) : nn (gn u) = u := by
  refine ext_q (by rw [re_nn, len_gn u h, inv_inv]) ?_
  rw [im_nn, len_gn u h, inv_inv]
  funext a
  have := h.ne'
  simp only [Pi.smul_apply, smul_eq_mul, gn]
  field_simp

theorem nn_cont : Continuous nn := by
  unfold nn mkq
  refine Continuous.subtype_mk ?_ _
  have h : ∀ a, Continuous fun y : Fin 3 → ℝ => ((len y)⁻¹ • y) a := fun a =>
    (len_cont.inv₀ fun y => (len_pos y).ne').mul (continuous_apply a)
  have h0 : Continuous fun y : Fin 3 → ℝ => (len y)⁻¹ := len_cont.inv₀ fun y => (len_pos y).ne'
  have c : ∀ f g : (Fin 3 → ℝ) → ℝ, Continuous f → Continuous g → Continuous fun y => (⟨f y, g y⟩ : ℂ) := by
    intro f g hf hg
    have e : (fun y => (⟨f y, g y⟩ : ℂ)) = fun y => (f y : ℂ) + (g y : ℂ) * Complex.I := by
      funext y; apply Complex.ext <;> simp
    rw [e]; fun_prop
  refine continuous_matrix fun i j => ?_
  fin_cases i <;> fin_cases j
  · exact c _ _ h0 (h 2)
  · exact c _ _ (h 1) (h 0)
  · exact c _ _ (h 1).neg (h 0)
  · exact c _ _ h0 (h 2).neg

theorem gn_meas : Measurable gn :=
  measurable_pi_lambda _ fun a => ((continuous_apply a).comp im_cont).measurable.div continuous_a0.measurable

theorem gn_inv (u : SU2) (a : Fin 3) : gn u⁻¹ a = -gn u a := by unfold gn; rw [im_inv, re_inv, neg_div]
theorem gn_one (a : Fin 3) : gn 1 a = 0 := by unfold gn; rw [im_one, zero_div]

/-- The product in gnomonic coordinates. -/
theorem gn_mul {u v : SU2} {r s : ℝ} (hu : 0 < a0 u) (hv : 0 < a0 v) (h1 : ∀ a, |gn u a| ≤ r) (h2 : ∀ a, |gn v a| ≤ s)
    (hr : r ≤ 1/4) (hs : s ≤ 1/4) : 0 < a0 (u * v) ∧ ∀ a, |gn (u * v) a - gn u a - gn v a| ≤ 5 * r * s := by
  have r0 : 0 ≤ r := (abs_nonneg _).trans (h1 0)
  have s0 : 0 ≤ s := (abs_nonneg _).trans (h2 0)
  have e : ∀ (w : SU2), 0 < a0 w → ∀ a, im w a = a0 w * gn w a := fun w hw a => by
    unfold gn; have := hw.ne'; field_simp
  set y := gn u with hy
  set z := gn v with hz
  have p : ∀ a b, |y a * z b| ≤ r * s := fun a b => by
    rw [abs_mul]; exact mul_le_mul (h1 a) (h2 b) (abs_nonneg _) r0
  set d := y 0 * z 0 + y 1 * z 1 + y 2 * z 2 with hd
  have hrs : r * s ≤ 1/16 := by nlinarith
  have hd1 : |d| ≤ 3 * (r * s) := by
    have := abs_add_three (y 0 * z 0) (y 1 * z 1) (y 2 * z 2)
    linarith [p 0 0, p 1 1, p 2 2]
  have hd2 := abs_le.1 hd1
  have hre : a0 (u * v) = a0 u * a0 v * (1 - d) := by
    rw [re_mul, e u hu, e u hu, e u hu, e v hv, e v hv, e v hv, hd]; ring
  have hpos : 0 < 1 - d := by linarith
  have h0 : 0 < a0 (u * v) := by rw [hre]; positivity
  refine ⟨h0, ?_⟩
  -- the numerators
  have key : ∀ (a : Fin 3) (c : ℝ), im (u * v) a = a0 u * a0 v * (y a + z a - c) → |c| ≤ 2 * (r * s) →
      |gn (u * v) a - y a - z a| ≤ 5 * r * s := by
    intro a c hc hc1
    have h3 : gn (u * v) a = (y a + z a - c) / (1 - d) := by
      unfold gn; rw [hc, hre]
      have := hu.ne'; have := hv.ne'; have := hpos.ne'
      field_simp
    have h4 : gn (u * v) a - y a - z a = ((y a + z a) * d - c) / (1 - d) := by
      rw [h3]; have := hpos.ne'; field_simp; ring
    rw [h4, abs_div, abs_of_pos hpos, div_le_iff₀ hpos]
    have h5 : |(y a + z a) * d| ≤ (r + s) * (3 * (r * s)) := by
      rw [abs_mul]
      exact mul_le_mul ((abs_add_le _ _).trans (add_le_add (h1 a) (h2 a))) hd1 (abs_nonneg _) (by positivity)
    have h6 : |(y a + z a) * d - c| ≤ (r + s) * (3 * (r * s)) + 2 * (r * s) := (abs_sub _ _).trans (add_le_add h5 hc1)
    have h7 : (r + s) * (3 * (r * s)) ≤ 3/2 * (r * s) := by nlinarith [mul_nonneg r0 s0]
    nlinarith [mul_nonneg r0 s0]
  have c2 : ∀ a b a' b', |y a * z b - y a' * z b'| ≤ 2 * (r * s) := fun a b a' b' =>
    (abs_sub _ _).trans (by linarith [p a b, p a' b'])
  intro a
  fin_cases a
  · refine key 0 (y 1 * z 2 - y 2 * z 1) ?_ (c2 _ _ _ _)
    rw [im_mul0, e u hu, e u hu, e u hu, e v hv, e v hv, e v hv]; ring
  · refine key 1 (y 2 * z 0 - y 0 * z 2) ?_ (c2 _ _ _ _)
    rw [im_mul1, e u hu, e u hu, e u hu, e v hv, e v hv, e v hv]; ring
  · refine key 2 (y 0 * z 1 - y 1 * z 0) ?_ (c2 _ _ _ _)
    rw [im_mul2, e u hu, e u hu, e u hu, e v hv, e v hv, e v hv]; ring

/-! ### The trace and the coordinates -/

theorem abs_re_le (u : SU2) : |a0 u| ≤ 1 := by
  have h := sphere u
  exact abs_le_of_sq_le_sq' (by nlinarith [sq2_nonneg (im u)]) (by norm_num) |> abs_le.2

theorem gn_small {u : SU2} {δ : ℝ} (h0 : 0 ≤ δ) (h1 : δ ≤ 1/2) (h : 1 - a0 u ≤ δ ^ 2) :
    0 < a0 u ∧ ∀ a, |gn u a| ≤ 2 * δ := by
  have h2 : 3/4 ≤ a0 u := by nlinarith
  have h3 : 0 < a0 u := by linarith
  refine ⟨h3, fun a => ?_⟩
  have h4 := sphere u
  have h5 := sq2_coord (im u) a
  have h6 := (abs_le.1 (abs_re_le u)).2
  unfold gn
  rw [abs_div, abs_of_pos h3, div_le_iff₀ h3]
  refine abs_le_of_sq_le_sq' ?_ (by positivity) |> abs_le.2
  nlinarith

theorem price_small {u : SU2} {r : ℝ} (h0 : 0 < a0 u) (h : ∀ a, |gn u a| ≤ r) : 1 - a0 u ≤ 3/2 * r ^ 2 := by
  have h1 := gn_sq u h0
  have h2 := sq2_le h
  have h3 := (abs_le.1 (abs_re_le u)).2
  have h4 : sq2 (gn u) * a0 u ^ 2 = (1 - a0 u) * (1 + a0 u) := by nlinarith
  have h5 : 2 * (1 - a0 u) ≤ sq2 (gn u) := by
    by_contra hn
    rw [not_le] at hn
    have h6 : sq2 (gn u) * a0 u ^ 2 < 2 * (1 - a0 u) * a0 u ^ 2 := mul_lt_mul_of_pos_right hn (by positivity)
    nlinarith [mul_nonneg (sub_nonneg.2 h3) (sub_nonneg.2 h3), mul_nonneg (mul_nonneg (sub_nonneg.2 h3) (sub_nonneg.2 h3)) h0.le]
  simp only [Fintype.card_fin, Nat.cast_ofNat] at h2
  linarith

theorem im_gn {u : SU2} {r : ℝ} (h0 : 0 < a0 u) (h : ∀ a, |gn u a| ≤ r) (hr : r ≤ 1/2) (a : Fin 3) :
    |im u a - gn u a| ≤ r ^ 2 := by
  have r0 : 0 ≤ r := (abs_nonneg _).trans (h 0)
  have h1 := price_small h0 h
  have h3 := (abs_le.1 (abs_re_le u)).2
  have e : im u a - gn u a = -(gn u a * (1 - a0 u)) := by unfold gn; have := h0.ne'; field_simp; ring
  rw [e, abs_neg, abs_mul, abs_of_nonneg (sub_nonneg.2 h3)]
  calc |gn u a| * (1 - a0 u) ≤ r * (3/2 * r^2) := mul_le_mul (h a) h1 (sub_nonneg.2 h3) r0
    _ ≤ r^2 := by nlinarith [sq_nonneg r]

/-! ### The background -/

/-- Conjugation by `g` multiplies the coordinate `a` by `t a`. -/
def Signs (g : SU2) (t : Fin 3 → ℝ) : Prop := ∀ u a, im (g * u * g⁻¹) a = t a * im u a

theorem re_conj (g u : SU2) : a0 (g * u * g⁻¹) = a0 u := by
  have h := sphere g
  unfold sq2 at h
  rw [Fin.sum_univ_three] at h
  rw [re_mul, re_mul, re_inv, im_inv, im_inv, im_inv, im_mul0, im_mul1, im_mul2]
  linear_combination a0 u * h

theorem Signs.gn {g : SU2} {t : Fin 3 → ℝ} (h : Signs g t) (u : SU2) (a : Fin 3) :
    gn (g * u * g⁻¹) a = t a * YMR110x.gn u a := by
  unfold YMR110x.gn; rw [h, re_conj, mul_div_assoc]

theorem signs_one : Signs 1 fun _ => 1 := fun u a => by simp
theorem Signs.mul {g g' : SU2} {t t' : Fin 3 → ℝ} (h : Signs g t) (h' : Signs g' t') : Signs (g * g') (t * t') := by
  intro u a
  have e : g * g' * u * (g * g')⁻¹ = g * (g' * u * g'⁻¹) * g⁻¹ := by group
  rw [e, h, h', Pi.mul_apply]; ring

/-- The two unit quaternions of the twisted background. -/
def q1 : SU2 := mkq 0 ![1, 0, 0] (by simp [sq2, Fin.sum_univ_three])
def q2 : SU2 := mkq 0 ![0, 1, 0] (by simp [sq2, Fin.sum_univ_three])

theorem signs_q1 : Signs q1 ![1, -1, -1] := by
  intro u a
  have r1 : a0 q1 = 0 := re_mkq _ _ _
  have i1 : im q1 = ![1, 0, 0] := im_mkq _ _ _
  have j0 : im q1 0 = 1 := by rw [i1]; rfl
  have j1 : im q1 1 = 0 := by rw [i1]; rfl
  have j2 : im q1 2 = 0 := by rw [i1]; rfl
  fin_cases a
  · change im _ 0 = 1 * im u 0
    rw [im_mul0, im_mul1, im_mul2, im_mul0, re_mul, re_inv, im_inv, im_inv, im_inv, r1, j0, j1, j2]; ring
  · change im _ 1 = -1 * im u 1
    rw [im_mul1, im_mul1, im_mul2, im_mul0, re_mul, re_inv, im_inv, im_inv, im_inv, r1, j0, j1, j2]; ring
  · change im _ 2 = -1 * im u 2
    rw [im_mul2, im_mul1, im_mul2, im_mul0, re_mul, re_inv, im_inv, im_inv, im_inv, r1, j0, j1, j2]; ring
theorem signs_q2 : Signs q2 ![-1, 1, -1] := by
  intro u a
  have r1 : a0 q2 = 0 := re_mkq _ _ _
  have i1 : im q2 = ![0, 1, 0] := im_mkq _ _ _
  have j0 : im q2 0 = 0 := by rw [i1]; rfl
  have j1 : im q2 1 = 1 := by rw [i1]; rfl
  have j2 : im q2 2 = 0 := by rw [i1]; rfl
  fin_cases a
  · change im _ 0 = -1 * im u 0
    rw [im_mul0, im_mul1, im_mul2, im_mul0, re_mul, re_inv, im_inv, im_inv, im_inv, r1, j0, j1, j2]; ring
  · change im _ 1 = 1 * im u 1
    rw [im_mul1, im_mul1, im_mul2, im_mul0, re_mul, re_inv, im_inv, im_inv, im_inv, r1, j0, j1, j2]; ring
  · change im _ 2 = -1 * im u 2
    rw [im_mul2, im_mul1, im_mul2, im_mul0, re_mul, re_inv, im_inv, im_inv, im_inv, r1, j0, j1, j2]; ring
end YMR110x
#print axioms YMR110x.gn_mul
#print axioms YMR110x.nn_gn
#print axioms YMR110x.signs_q2
