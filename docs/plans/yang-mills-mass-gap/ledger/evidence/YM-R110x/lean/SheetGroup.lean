import Copies
import Box
/-!
# YM-R110x: the group of Section 4, in a form that is easy to compute with

`Comp = Z_6 × Z_12 × Z_2 × Z_2 × Z_2` is the group of components, with the generators S, T, q₁, q₃, q₄, and
`Copy = Z_6 × Z_6` the set of the copies of SU(2), on which `Comp` acts by translations.  The group acts on
`ℂ^Comp ⊗ ℂ²`.  The element `Phi u x`, for `x` in `Comp` and `u` in `SU(2)^Copy`, sends the basis vector `|y, j⟩` to
`± |x + y⟩ ⊗ u_c |j⟩`, where `c` is the copy of the label `x + y`.  The sign is `(-1)^(th x y)`; it makes `q₁` anticommute
with `T^6` and `q₃` with `q₄` (up to signs that depend only on the copy, and those belong to `SU(2)^Copy`).

The text describes the same group on `ℂ^Copy ⊗ ℂ² ⊗ (ℂ² ⊗ ℂ²)`, with `σ₃`, `σ₁` for the q's, instead of the (twisted) regular
representation of the finite part; the relations of the generators and the normalized trace agree.  (With quaternion units
for the q's, as in `TubeGroup.lean`, one gets a different group: there `q² = -1`, here `q² = 1`.)  Here every element
outside the identity component moves all labels, so its trace is zero for a trivial reason.

* `Phi_mul`: the product in coordinates;  `Phi_surj`, `Phi_inj`;  `comp`: the homomorphism to the components;
* `price_Phi`: formula (3) of the text;  `sheetGroup_simple`: the hypothesis on the group in the patched source.
-/
set_option autoImplicit false
noncomputable section
namespace YM.Sheets
open Matrix MeasureTheory Set
open YM.Gauge (M2 copies copies_apply ext_copies)
open YMR110x (a0 haar)
open scoped BigOperators

/-- SU(2) as a group. -/
abbrev Q := YMR110x.SU2

abbrev Comp := ZMod 6 × ZMod 12 × ZMod 2 × ZMod 2 × ZMod 2
abbrev Copy := ZMod 6 × ZMod 6
abbrev Mult := ZMod 2 × ZMod 2 × ZMod 2 × ZMod 2

/-! ### Digits -/

/-- The digits of an element of `Z_12`: `a = low a + 6 dig a`. -/
def dig (a : ZMod 12) : ZMod 2 := ((a.val / 6 : ℕ) : ZMod 2)
def low (a : ZMod 12) : ZMod 6 := (a.val : ZMod 6)
def up (a : ZMod 6) : ZMod 12 := (a.val : ZMod 12)
/-- The change of the second digit when `b` is added; it depends only on the first digit. -/
def carry (a : ZMod 6) (b : ZMod 12) : ZMod 2 := dig (up a + b) - dig (up a)

theorem dig_add : ∀ a b : ZMod 12, dig (a + b) = carry (low a) b + dig a := by decide
theorem low_add : ∀ a b : ZMod 12, low (a + b) = low a + low b := by decide
theorem low_up : ∀ a : ZMod 6, low (up a) = a := by decide

def digits : ZMod 6 × ZMod 2 ≃ ZMod 12 where
  toFun p := up p.1 + (6 * p.2.val : ℕ)
  invFun a := (low a, dig a)
  left_inv := by unfold Function.LeftInverse; decide
  right_inv := by unfold Function.RightInverse Function.LeftInverse; decide

/-- The copy of a label. -/
def copy : Comp →+ Copy where
  toFun x := (x.1, low x.2.1)
  map_zero' := by decide
  map_add' x y := by ext <;> simp [low_add]

theorem copy_apply (x : Comp) : copy x = (x.1, low x.2.1) := rfl

/-- Labels as pairs: a copy and a vector of the multiplicity space. -/
def label : Copy × Mult ≃ Comp where
  toFun p := (p.1.1, digits (p.1.2, p.2.1), p.2.2)
  invFun x := ((x.1, (digits.symm x.2.1).1), ((digits.symm x.2.1).2, x.2.2))
  left_inv p := by simp
  right_inv x := by simp

theorem copy_label (p : Copy × Mult) : copy (label p) = p.1 := by
  have h : low (digits (p.1.2, p.2.1)) = p.1.2 := congrArg Prod.fst (digits.symm_apply_apply (p.1.2, p.2.1))
  change (p.1.1, low (digits (p.1.2, p.2.1))) = p.1
  rw [h]

theorem copy_surj (c : Copy) : ∃ x : Comp, copy x = c := ⟨label (c, 0), copy_label _⟩

/-! ### Signs -/

/-- The exponent of the sign of `Phi u x` at the label `y`. -/
def th (x y : Comp) : ZMod 2 := x.2.2.1 * dig y.2.1 + x.2.2.2.2 * y.2.2.2.1

/-- The exponent of the sign in the product of `Phi u x` and `Phi v y`, in the copy `c`. -/
def om (x y : Comp) (c : Copy) : ZMod 2 := x.2.2.1 * carry (c.2 - low (x.2.1 + y.2.1)) y.2.1 + x.2.2.2.2 * y.2.2.2.1

theorem cocycle (x y z : Comp) : th x (y + z) + th y z = om x y (copy (x + y + z)) + th (x + y) z := by
  have h1 : (copy (x + y + z)).2 - low (x.2.1 + y.2.1) = low z.2.1 := by
    change low (x.2.1 + y.2.1 + z.2.1) - low (x.2.1 + y.2.1) = _
    rw [low_add (x.2.1 + y.2.1)]; abel
  unfold om
  rw [h1]
  simp only [th, Prod.snd_add, Prod.fst_add]
  rw [add_comm y.2.1 z.2.1, dig_add]
  ring

theorem th_zero (y : Comp) : th 0 y = 0 := by simp [th]
theorem carry_zero : ∀ a : ZMod 6, carry a 0 = 0 := by decide
theorem om_zero_left (y : Comp) (c : Copy) : om 0 y c = 0 := by simp [om]
theorem om_zero_right (x : Comp) (c : Copy) : om x 0 c = 0 := by simp [om, carry_zero]

def sg (a : ZMod 2) : ℝ := if a = 0 then 1 else -1

theorem two_cases : ∀ a : ZMod 2, a = 0 ∨ a = 1 := by decide
theorem sg_zero : sg 0 = 1 := by simp [sg]
theorem sg_one : sg 1 = -1 := by simp [sg]
theorem sg_add (a b : ZMod 2) : sg (a + b) = sg a * sg b := by
  have h : (1 : ZMod 2) + 1 = 0 := by decide
  rcases two_cases a with rfl | rfl <;> rcases two_cases b with rfl | rfl <;> simp [sg_zero, sg_one, h]
theorem sg_sq (a : ZMod 2) : sg a * sg a = 1 := by
  rcases two_cases a with rfl | rfl <;> simp [sg_zero, sg_one]

/-- The center of SU(2). -/
def cen (a : ZMod 2) : Q := ⟨((sg a : ℝ) : ℂ) • (1 : M2), by
  rw [Matrix.mem_specialUnitaryGroup_iff, Matrix.mem_unitaryGroup_iff]
  rcases two_cases a with rfl | rfl <;> simp [sg_zero, sg_one, Matrix.det_fin_two]⟩

theorem cen_val (a : ZMod 2) : (cen a).1 = ((sg a : ℝ) : ℂ) • (1 : M2) := rfl
theorem cen_zero : cen 0 = 1 := Subtype.ext (by simp [cen_val, sg_zero])
theorem cen_add (a b : ZMod 2) : cen (a + b) = cen a * cen b := by
  apply Subtype.ext
  change (cen (a+b)).1 = (cen a).1 * (cen b).1
  rw [cen_val, cen_val, cen_val, sg_add, Complex.ofReal_mul, Matrix.smul_mul, Matrix.mul_smul, one_mul, smul_smul]
theorem cen_comm (a : ZMod 2) (u : Q) : cen a * u = u * cen a := by
  apply Subtype.ext
  change (cen a).1 * u.1 = u.1 * (cen a).1
  simp [cen_val]
theorem cen_sq (a : ZMod 2) : cen a * cen a = 1 := by
  rw [← cen_add, show a + a = 0 from (by revert a; decide : ∀ a : ZMod 2, a + a = 0) a, cen_zero]
theorem cen_inv (a : ZMod 2) : (cen a)⁻¹ = cen a := inv_eq_of_mul_eq_one_right (cen_sq a)
theorem a0_cen (a : ZMod 2) (u : Q) : a0 (cen a * u) = sg a * a0 u := by
  unfold YMR110x.a0
  change (((cen a).1 * u.1).trace).re / 2 = _
  rw [cen_val, Matrix.smul_mul, one_mul, Matrix.trace_smul, smul_eq_mul, Complex.re_ofReal_mul]
  ring

/-! ### The matrices -/

/-- A numbering of the basis of `ℂ^Comp ⊗ ℂ²`. -/
def num : Comp × Fin 2 ≃ Fin (1151 + 1) := Fintype.equivFinOfCardEq (by simp [ZMod.card])

def smat (u : Copy → M2) (x : Comp) : Matrix (Fin (1151 + 1)) (Fin (1151 + 1)) ℂ :=
  Matrix.of fun a b => if (num.symm a).1 = x + (num.symm b).1
    then ((sg (th x (num.symm b).1) : ℝ) : ℂ) * u (copy (num.symm a).1) (num.symm a).2 (num.symm b).2 else 0

theorem smat_apply (u : Copy → M2) (x : Comp) (p q : Comp × Fin 2) : smat u x (num p) (num q) =
    if p.1 = x + q.1 then ((sg (th x q.1) : ℝ) : ℂ) * u (copy p.1) p.2 q.2 else 0 := by simp [smat]

theorem ext_num {A B : Matrix (Fin (1151 + 1)) (Fin (1151 + 1)) ℂ} (h : ∀ p q, A (num p) (num q) = B (num p) (num q)) :
    A = B := by
  ext a b
  simpa using h (num.symm a) (num.symm b)

theorem smat_mul (u v : Copy → M2) (x y : Comp) : smat u x * smat v y =
    smat (fun c => ((sg (om x y c) : ℝ) : ℂ) • (u c * v (c - copy x))) (x + y) := by
  apply ext_num
  rintro ⟨p, i⟩ ⟨q, j⟩
  rw [Matrix.mul_apply, ← num.sum_comp, Fintype.sum_prod_type, Finset.sum_eq_single (y + q)]
  · simp only [smat_apply, if_true]
    by_cases h : p = x + y + q
    · subst h
      have h1 : copy (x + y + q) - copy x = copy (y + q) := by
        rw [← map_sub]; congr 1; abel
      have h2 : ((sg (th x (y + q)) : ℝ) : ℂ) * ((sg (th y q) : ℝ) : ℂ) =
          ((sg (th (x + y) q) : ℝ) : ℂ) * ((sg (om x y (copy (x + y + q))) : ℝ) : ℂ) := by
        rw [← Complex.ofReal_mul, ← Complex.ofReal_mul, ← sg_add, ← sg_add, cocycle, add_comm]
      rw [if_pos rfl, h1, Matrix.smul_apply, Matrix.mul_apply, smul_eq_mul, ← mul_assoc, ← h2, Finset.mul_sum]
      refine Finset.sum_congr rfl fun k _ => ?_
      rw [if_pos (add_assoc x y q)]
      ring
    · rw [if_neg h]
      refine Finset.sum_eq_zero fun k _ => ?_
      rw [if_neg (by rw [← add_assoc]; exact h), zero_mul]
  · intro r _ hr
    refine Finset.sum_eq_zero fun k _ => ?_
    rw [smat_apply v, if_neg hr, mul_zero]
  · intro h; exact absurd (Finset.mem_univ _) h

theorem smat_one : smat (fun _ => 1) 0 = 1 := by
  apply ext_num
  rintro ⟨p, i⟩ ⟨q, j⟩
  rw [smat_apply, Matrix.one_apply]
  simp only [zero_add, th_zero, sg_zero, Complex.ofReal_one, one_mul, num.injective.eq_iff, Prod.mk.injEq,
    Matrix.one_apply]
  split_ifs <;> simp_all

theorem smat_unitary {u : Copy → M2} (hu : ∀ c, u c * star (u c) = 1) (x : Comp) :
    smat u x * star (smat u x) = 1 := by
  apply ext_num
  rintro ⟨p, i⟩ ⟨q, j⟩
  rw [Matrix.mul_apply, ← num.sum_comp, Fintype.sum_prod_type, Finset.sum_eq_single (p - x)]
  · simp only [Matrix.star_apply, smat_apply, add_sub_cancel, if_true]
    by_cases h : q = p
    · subst h
      have h1 := congrFun (congrFun (hu (copy q)) i) j
      rw [Matrix.mul_apply] at h1
      simp only [Matrix.star_apply] at h1
      have h2 : (1 : Matrix (Fin (1151 + 1)) (Fin (1151 + 1)) ℂ) (num (q, i)) (num (q, j)) = (1 : M2) i j := by
        simp [Matrix.one_apply]
      rw [h2, ← h1]
      refine Finset.sum_congr rfl fun k _ => ?_
      rw [if_pos rfl, star_mul', Complex.star_def, Complex.conj_ofReal]
      have h3 : ((sg (th x (q - x)) : ℝ) : ℂ) * ((sg (th x (q - x)) : ℝ) : ℂ) = 1 := by
        rw [← Complex.ofReal_mul, sg_sq, Complex.ofReal_one]
      linear_combination (u (copy q) i k * star (u (copy q) j k)) * h3
    · have h2 : (1 : Matrix (Fin (1151 + 1)) (Fin (1151 + 1)) ℂ) (num (p, i)) (num (q, j)) = 0 := by
        rw [Matrix.one_apply_ne]
        intro h3
        exact h (congrArg Prod.fst (num.injective h3)).symm
      rw [h2]
      refine Finset.sum_eq_zero fun k _ => ?_
      rw [if_neg h, star_zero, mul_zero]
  · intro r _ hr
    refine Finset.sum_eq_zero fun k _ => ?_
    rw [smat_apply u x (p, i), if_neg, zero_mul]
    intro h
    exact hr (by change p = x + r at h; rw [h]; abel)
  · intro h; exact absurd (Finset.mem_univ _) h

theorem Q_unitary (u : Q) : u.1 * star u.1 = 1 := Matrix.mem_unitaryGroup_iff.1 (Matrix.mem_specialUnitaryGroup_iff.1 u.2).1

def uni (u : Copy → Q) (x : Comp) : GaugeU 1151 :=
  ⟨smat (fun c => (u c).1) x, Matrix.mem_unitaryGroup_iff.2 (smat_unitary (fun c => Q_unitary (u c)) x)⟩

/-- The product in coordinates. -/
def star2 (x y : Comp) (u v : Copy → Q) : Copy → Q := fun c => cen (om x y c) * u c * v (c - copy x)

theorem uni_mul (u v : Copy → Q) (x y : Comp) : uni u x * uni v y = uni (star2 x y u v) (x + y) := by
  apply Subtype.ext
  change smat (fun c => (u c).1) x * smat (fun c => (v c).1) y = smat (fun c => (star2 x y u v c).1) (x + y)
  rw [smat_mul]
  congr 1
  funext c
  change _ = ((cen (om x y c)).1 * (u c).1) * (v (c - copy x)).1
  rw [cen_val, Matrix.smul_mul, one_mul, Matrix.smul_mul]

theorem uni_one : uni (fun _ => 1) 0 = 1 := Subtype.ext smat_one

theorem uni_cont (x : Comp) : Continuous fun u : Copy → Q => uni u x := by
  refine Continuous.subtype_mk ?_ _
  refine continuous_matrix fun a b => ?_
  simp only [smat, Matrix.of_apply]
  split_ifs
  · refine continuous_const.mul ?_
    exact (continuous_subtype_val.comp (continuous_apply _)).matrix_elem _ _
  · exact continuous_const

/-- The group of Section 4. -/
def sheetGroup : Gauge where
  n := 1151
  imageGroup :=
    { carrier := {A | ∃ (x : Comp) (u : Copy → Q), uni u x = A}
      one_mem' := ⟨0, fun _ => 1, uni_one⟩
      mul_mem' := by
        rintro _ _ ⟨x, u, rfl⟩ ⟨y, v, rfl⟩
        exact ⟨x + y, _, (uni_mul u v x y).symm⟩
      inv_mem' := by
        rintro _ ⟨x, u, rfl⟩
        refine ⟨-x, fun c => cen (om x (-x) (c + copy x)) * (u (c + copy x))⁻¹, ?_⟩
        rw [eq_comm, inv_eq_iff_mul_eq_one, uni_mul, ← uni_one, add_neg_cancel]
        congr 1
        funext c
        simp only [star2, sub_add_cancel]
        rw [cen_comm, mul_assoc, ← mul_assoc (cen _) (cen _), cen_sq, one_mul, mul_inv_cancel] }
  closed_imageGroup := by
    have h : {A : GaugeU 1151 | ∃ (x : Comp) (u : Copy → Q), uni u x = A} = ⋃ x : Comp, range fun u => uni u x := by
      ext A; simp
    change IsClosed {A : GaugeU 1151 | ∃ (x : Comp) (u : Copy → Q), uni u x = A}
    rw [h]
    exact isClosed_iUnion_of_finite fun x => (isCompact_range (uni_cont x)).isClosed

/-- The element with the component `x` and the matrices `u`. -/
def Phi (u : Copy → Q) (x : Comp) : sheetGroup.El := ⟨uni u x, x, u, rfl⟩

theorem Phi_cont (x : Comp) : Continuous fun u => Phi u x := (uni_cont x).subtype_mk _
theorem mat_Phi (u : Copy → Q) (x : Comp) : sheetGroup.mat (Phi u x) = smat (fun c => (u c).1) x := rfl
theorem Phi_mul (u v : Copy → Q) (x y : Comp) : Phi u x * Phi v y = Phi (star2 x y u v) (x + y) :=
  Subtype.ext (uni_mul u v x y)
theorem Phi_one : Phi (fun _ => 1) 0 = 1 := Subtype.ext uni_one
theorem Phi_surj (g : sheetGroup.El) : ∃ x u, Phi u x = g := by
  obtain ⟨x, u, h⟩ := g.2
  exact ⟨x, u, Subtype.ext h⟩

theorem Phi_inj {u v : Copy → Q} {x y : Comp} (h : Phi u x = Phi v y) : x = y ∧ u = v := by
  have h0 : smat (fun c => (u c).1) x = smat (fun c => (v c).1) y := congrArg sheetGroup.mat h
  have hx : x = y := by
    by_contra hne
    have h1 : (u (copy x)).1 = 0 := by
      ext i j
      have h2 := congrFun (congrFun h0 (num (x, i))) (num (0, j))
      rw [smat_apply, smat_apply, if_pos (by simp), if_neg (by simpa using hne)] at h2
      rcases mul_eq_zero.1 h2 with h3 | h3
      · exfalso
        rcases two_cases (th x 0) with h4 | h4 <;> simp [h4, sg_zero, sg_one] at h3
      · exact h3
    have h2 := (Matrix.mem_specialUnitaryGroup_iff.1 (u (copy x)).2).2
    rw [h1, Matrix.det_zero] at h2
    exact zero_ne_one h2
  subst hx
  refine ⟨rfl, funext fun c => Subtype.ext ?_⟩
  obtain ⟨p, rfl⟩ := copy_surj c
  ext i j
  have h2 := congrFun (congrFun h0 (num (p, i))) (num (p - x, j))
  rw [smat_apply, smat_apply, if_pos (by simp), if_pos (by simp)] at h2
  refine mul_left_cancel₀ ?_ h2
  rcases two_cases (th x (p - x)) with h4 | h4 <;> simp [h4, sg_zero, sg_one]

/-- The homomorphism to the group of components. -/
def comp : sheetGroup.El →* Multiplicative Comp := MonoidHom.mk' (fun g => Multiplicative.ofAdd g.2.choose) fun a b => by
  obtain ⟨x, u, rfl⟩ := Phi_surj a
  obtain ⟨y, v, rfl⟩ := Phi_surj b
  have h : ∀ (w : Copy → Q) (z : Comp), (Phi w z).2.choose = z := by
    intro w z
    obtain ⟨w', hw⟩ := (Phi w z).2.choose_spec
    exact (Phi_inj (Subtype.ext hw : Phi w' _ = Phi w z)).1
  rw [Phi_mul, h, h, h]
  rfl

theorem comp_Phi (u : Copy → Q) (x : Comp) : comp (Phi u x) = Multiplicative.ofAdd x := by
  obtain ⟨w', hw⟩ := (Phi u x).2.choose_spec
  exact congrArg Multiplicative.ofAdd (Phi_inj (Subtype.ext hw : Phi w' _ = Phi u x)).1

/-- Formula (3) of the text. -/
theorem price_Phi (u : Copy → Q) (x : Comp) :
    sheetGroup.price (Phi u x) = if x = 0 then (1/36) * ∑ c, (1 - a0 (u c)) else 1 := by
  have h1 : (sheetGroup.mat (Phi u x)).trace = ∑ p : Comp, ∑ i, smat (fun c => (u c).1) x (num (p, i)) (num (p, i)) := by
    change (smat (fun c => (u c).1) x).trace = _
    rw [Matrix.trace, ← num.sum_comp, Fintype.sum_prod_type]; rfl
  have hd : (sheetGroup.repDim : ℝ) = 1152 := by
    change ((1151 + 1 : ℕ) : ℝ) = 1152
    norm_num
  unfold Gauge.price
  rw [h1, hd]
  split_ifs with hx
  · subst hx
    have h2 : ∀ p : Comp, ∑ i, smat (fun c => (u c).1) 0 (num (p, i)) (num (p, i)) = (u (copy p)).1.trace := by
      intro p
      refine Finset.sum_congr rfl fun i _ => ?_
      rw [smat_apply, if_pos (by simp), th_zero, sg_zero, Complex.ofReal_one, one_mul]
      rfl
    have h3 : ∑ p : Comp, (u (copy p)).1.trace = 16 * ∑ c, (u c).1.trace := by
      rw [← label.sum_comp, Fintype.sum_prod_type]
      simp only [copy_label, Finset.sum_const, Finset.card_univ, nsmul_eq_mul]
      rw [← Finset.mul_sum]
      congr 1
    rw [Finset.sum_congr rfl fun p _ => h2 p, h3]
    have h4 : (16 * ∑ c, (u c).1.trace : ℂ).re = 32 * ∑ c, a0 (u c) := by
      rw [show (16 : ℂ) = ((16 : ℝ) : ℂ) by norm_num, Complex.re_ofReal_mul, Complex.re_sum, Finset.mul_sum, Finset.mul_sum]
      refine Finset.sum_congr rfl fun c _ => ?_
      unfold YMR110x.a0; ring
    have h5 : ((Finset.univ : Finset Copy).card : ℝ) = 36 := by
      rw [Finset.card_univ]; simp [ZMod.card]
    rw [h4, Finset.sum_sub_distrib, Finset.sum_const, nsmul_eq_mul, h5]
    ring
  · have h2 : ∑ p : Comp, ∑ i, smat (fun c => (u c).1) x (num (p, i)) (num (p, i)) = 0 := by
      refine Finset.sum_eq_zero fun p _ => Finset.sum_eq_zero fun i _ => ?_
      rw [smat_apply, if_neg]
      simpa using hx
    rw [h2]; simp

theorem comp_price (g : sheetGroup.El) (h : comp g ≠ 1) : sheetGroup.price g = 1 := by
  obtain ⟨x, u, rfl⟩ := Phi_surj g
  rw [price_Phi, if_neg]
  rintro rfl
  exact h (by rw [comp_Phi]; rfl)
end YM.Sheets
#print axioms YM.Sheets.comp_price
