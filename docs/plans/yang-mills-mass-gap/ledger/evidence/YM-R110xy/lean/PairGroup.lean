import SheetSimple
/-!
# YM-R110xy: copies of SU(2) with one pair of signs for every copy

`C` is a finite abelian group; its elements number the copies of SU(2).  An element of the group of components `Lab C` is a
translation `s` of the copies, for every copy `a` the exponents `p1 a`, `p2 a` of its pair `r₁ᵃ`, `r₂ᵃ`, and the exponents
`t3`, `t4` of `q₃`, `q₄`.  The group acts on `ℂ^(Lab C) ⊗ ℂ²`: `Phi u x` sends the basis vector `|y, j⟩` to
`± |x y⟩ ⊗ u_c |j⟩`, where `c` is the copy of the label `x y`; the sign is `(-1)^(th x y)`.  It makes `r₁ᵃ` and `r₂ᵃ` anticommute
in the copy `a` and commute in all others, and `q₃` and `q₄` anticommute in every copy.

This is the group of Section 2 of the note YM-R110xv without `q₁` and with `T` of order `2c`: the products of the pairs replace
`q₁` and `q₂`.  The number of copies is arbitrary; nothing is enumerated.

* `Phi_mul`, `Phi_surj`, `Phi_inj`, `comp`: the product in coordinates and the homomorphism to the components;
* `price_Phi`: the price is the mean of the SU(2) prices on the identity component and 1 on every other component;
* `pairGroup_simple`: the hypothesis on the group in the patched source;
* `pat_comm`, `pat_twist`: for every set `A` of copies there are commuting holonomies that put exactly the copies in `A` into
  class b and all others into class a.
-/
set_option autoImplicit false
set_option linter.unusedSectionVars false
noncomputable section
namespace YM.Pairs
open Matrix Set
open YM.Gauge (M2 copies copies_apply ext_copies simple_of_copies)
open YM.Sheets (Q sg sg_zero sg_one sg_add sg_sq two_cases cen cen_val cen_zero cen_add cen_comm cen_sq Q_unitary Q_mem)
open YMR110x (a0)
open scoped BigOperators

/-! ### The group of components -/

@[ext] structure Lab (C : Type) where
  s : C
  p1 : C → ZMod 2
  p2 : C → ZMod 2
  t3 : ZMod 2
  t4 : ZMod 2

section Labels
variable {C : Type} [AddCommGroup C]

instance : Mul (Lab C) := ⟨fun x y => ⟨x.s + y.s, fun a => x.p1 a + y.p1 (a - x.s), fun a => x.p2 a + y.p2 (a - x.s),
  x.t3 + y.t3, x.t4 + y.t4⟩⟩
instance : One (Lab C) := ⟨⟨0, 0, 0, 0, 0⟩⟩
instance : Inv (Lab C) := ⟨fun x => ⟨-x.s, fun a => -x.p1 (a + x.s), fun a => -x.p2 (a + x.s), -x.t3, -x.t4⟩⟩

theorem mul_s (x y : Lab C) : (x * y).s = x.s + y.s := rfl
theorem mul_p1 (x y : Lab C) (a : C) : (x * y).p1 a = x.p1 a + y.p1 (a - x.s) := rfl
theorem mul_p2 (x y : Lab C) (a : C) : (x * y).p2 a = x.p2 a + y.p2 (a - x.s) := rfl
theorem mul_t3 (x y : Lab C) : (x * y).t3 = x.t3 + y.t3 := rfl
theorem mul_t4 (x y : Lab C) : (x * y).t4 = x.t4 + y.t4 := rfl
theorem one_s : (1 : Lab C).s = 0 := rfl
theorem one_p1 (a : C) : (1 : Lab C).p1 a = 0 := rfl
theorem one_p2 (a : C) : (1 : Lab C).p2 a = 0 := rfl
theorem one_t3 : (1 : Lab C).t3 = 0 := rfl
theorem one_t4 : (1 : Lab C).t4 = 0 := rfl

instance : Group (Lab C) where
  mul_assoc x y z := by
    ext a
    · simp only [mul_s, add_assoc]
    · simp only [mul_p1, mul_s, add_assoc, sub_sub]
    · simp only [mul_p2, mul_s, add_assoc, sub_sub]
    · simp only [mul_t3, add_assoc]
    · simp only [mul_t4, add_assoc]
  one_mul x := by
    ext a
    · rw [mul_s, one_s, zero_add]
    · rw [mul_p1, one_p1, one_s, zero_add, sub_zero]
    · rw [mul_p2, one_p2, one_s, zero_add, sub_zero]
    · rw [mul_t3, one_t3, zero_add]
    · rw [mul_t4, one_t4, zero_add]
  mul_one x := by
    ext a
    · rw [mul_s, one_s, add_zero]
    · rw [mul_p1, one_p1, add_zero]
    · rw [mul_p2, one_p2, add_zero]
    · rw [mul_t3, one_t3, add_zero]
    · rw [mul_t4, one_t4, add_zero]
  inv_mul_cancel x := by
    ext a
    · change -x.s + x.s = 0; exact neg_add_cancel _
    · change -x.p1 (a + x.s) + x.p1 (a - -x.s) = 0; rw [sub_neg_eq_add]; exact neg_add_cancel _
    · change -x.p2 (a + x.s) + x.p2 (a - -x.s) = 0; rw [sub_neg_eq_add]; exact neg_add_cancel _
    · change -x.t3 + x.t3 = 0; exact neg_add_cancel _
    · change -x.t4 + x.t4 = 0; exact neg_add_cancel _

/-- The exponent of the sign of `Phi u x` at the label `y`. -/
def th (x y : Lab C) : ZMod 2 := x.t4 * y.t3 + x.p1 (x.s + y.s) * y.p2 y.s

/-- The exponent of the sign in the product of `Phi u x` and `Phi v y`, in the copy `c`. -/
def om (x y : Lab C) (c : C) : ZMod 2 := x.t4 * y.t3 + x.p1 c * y.p2 (c - x.s)

theorem cocycle (x y z : Lab C) : th x (y * z) + th y z = om x y (x * y * z).s + th (x * y) z := by
  have h1 : x.s + (y.s + z.s) = x.s + y.s + z.s := (add_assoc _ _ _).symm
  have h2 : y.s + z.s - y.s = z.s := by abel
  have h3 : x.s + y.s + z.s - x.s = y.s + z.s := by abel
  simp only [th, om, mul_s, mul_p1, mul_p2, mul_t3, mul_t4, h1, h2, h3]
  ring

theorem th_one (y : Lab C) : th 1 y = 0 := by simp [th, one_t4, one_p1]
theorem om_one_left (y : Lab C) (c : C) : om 1 y c = 0 := by simp [om, one_t4, one_p1]
theorem om_one_right (x : Lab C) (c : C) : om x 1 c = 0 := by simp [om, one_t3, one_p2]

end Labels

/-- The multiplicity space of one copy. -/
abbrev Mlt (C : Type) := (C → ZMod 2) × (C → ZMod 2) × ZMod 2 × ZMod 2

/-- Labels as pairs: a copy and an element of the multiplicity space. -/
def label (C : Type) : C × Mlt C ≃ Lab C where
  toFun p := ⟨p.1, p.2.1, p.2.2.1, p.2.2.2.1, p.2.2.2.2⟩
  invFun x := (x.s, x.p1, x.p2, x.t3, x.t4)
  left_inv _ := rfl
  right_inv _ := rfl

theorem label_s {C : Type} (p : C × Mlt C) : (label C p).s = p.1 := rfl

variable {C : Type} [AddCommGroup C] [Fintype C] [DecidableEq C]

instance : Fintype (Lab C) := Fintype.ofEquiv _ (label C)
instance : DecidableEq (Lab C) := (label C).symm.decidableEq

/-! ### The matrices -/

variable (C) in
/-- The dimension of the representation minus one. -/
def dm : ℕ := Fintype.card (Lab C × Fin 2) - 1

theorem dm_succ : dm C + 1 = Fintype.card (Lab C × Fin 2) := Nat.sub_add_cancel Fintype.card_pos

variable (C) in
/-- A numbering of the basis of `ℂ^(Lab C) ⊗ ℂ²`. -/
def num : Lab C × Fin 2 ≃ Fin (dm C + 1) := (Fintype.equivFin _).trans (finCongr dm_succ.symm)

def smat (u : C → M2) (x : Lab C) : Matrix (Fin (dm C + 1)) (Fin (dm C + 1)) ℂ :=
  Matrix.of fun a b => if ((num C).symm a).1 = x * ((num C).symm b).1
    then ((sg (th x ((num C).symm b).1) : ℝ) : ℂ) * u ((num C).symm a).1.s ((num C).symm a).2 ((num C).symm b).2 else 0

theorem smat_apply (u : C → M2) (x : Lab C) (p q : Lab C × Fin 2) : smat u x (num C p) (num C q) =
    if p.1 = x * q.1 then ((sg (th x q.1) : ℝ) : ℂ) * u p.1.s p.2 q.2 else 0 := by
  unfold smat
  rw [Matrix.of_apply, Equiv.symm_apply_apply, Equiv.symm_apply_apply]

theorem ext_num {A B : Matrix (Fin (dm C + 1)) (Fin (dm C + 1)) ℂ}
    (h : ∀ p q, A (num C p) (num C q) = B (num C p) (num C q)) : A = B := by
  ext a b
  simpa using h ((num C).symm a) ((num C).symm b)

theorem smat_mul (u v : C → M2) (x y : Lab C) : smat u x * smat v y =
    smat (fun c => ((sg (om x y c) : ℝ) : ℂ) • (u c * v (c - x.s))) (x * y) := by
  apply ext_num
  rintro ⟨p, i⟩ ⟨q, j⟩
  rw [Matrix.mul_apply, ← (num C).sum_comp, Fintype.sum_prod_type, Finset.sum_eq_single (y * q)]
  · simp only [smat_apply, if_true]
    by_cases h : p = x * y * q
    · subst h
      have h1 : (x * y * q).s - x.s = (y * q).s := by simp only [mul_s]; abel
      have h2 : ((sg (th x (y * q)) : ℝ) : ℂ) * ((sg (th y q) : ℝ) : ℂ) =
          ((sg (th (x * y) q) : ℝ) : ℂ) * ((sg (om x y (x * y * q).s) : ℝ) : ℂ) := by
        rw [← Complex.ofReal_mul, ← Complex.ofReal_mul, ← sg_add, ← sg_add, cocycle, add_comm]
      rw [if_pos rfl, h1, Matrix.smul_apply, Matrix.mul_apply, smul_eq_mul,
        ← mul_assoc ((sg (th (x * y) q) : ℝ) : ℂ), ← h2, Finset.mul_sum]
      refine Finset.sum_congr rfl fun k _ => ?_
      rw [if_pos (mul_assoc x y q)]
      ring
    · rw [if_neg h]
      refine Finset.sum_eq_zero fun k _ => ?_
      rw [if_neg (by rw [← mul_assoc]; exact h), zero_mul]
  · intro r _ hr
    refine Finset.sum_eq_zero fun k _ => ?_
    rw [smat_apply v, if_neg hr, mul_zero]
  · intro h; exact absurd (Finset.mem_univ _) h

theorem smat_one : smat (fun _ : C => 1) 1 = 1 := by
  apply ext_num
  rintro ⟨p, i⟩ ⟨q, j⟩
  rw [smat_apply, Matrix.one_apply]
  simp only [one_mul, th_one, sg_zero, Complex.ofReal_one, (num C).injective.eq_iff, Prod.mk.injEq, Matrix.one_apply]
  split_ifs <;> simp_all

theorem smat_unitary {u : C → M2} (hu : ∀ c, u c * star (u c) = 1) (x : Lab C) : smat u x * star (smat u x) = 1 := by
  apply ext_num
  rintro ⟨p, i⟩ ⟨q, j⟩
  rw [Matrix.mul_apply, ← (num C).sum_comp, Fintype.sum_prod_type, Finset.sum_eq_single (x⁻¹ * p)]
  · simp only [Matrix.star_apply, smat_apply, mul_inv_cancel_left, if_true]
    by_cases h : q = p
    · subst h
      have h1 := congrFun (congrFun (hu q.s) i) j
      rw [Matrix.mul_apply] at h1
      simp only [Matrix.star_apply] at h1
      have h2 : (1 : Matrix (Fin (dm C + 1)) (Fin (dm C + 1)) ℂ) (num C (q, i)) (num C (q, j)) = (1 : M2) i j := by
        simp [Matrix.one_apply]
      rw [h2, ← h1]
      refine Finset.sum_congr rfl fun k _ => ?_
      rw [if_pos rfl, star_mul', Complex.star_def, Complex.conj_ofReal]
      have h3 : ((sg (th x (x⁻¹ * q)) : ℝ) : ℂ) * ((sg (th x (x⁻¹ * q)) : ℝ) : ℂ) = 1 := by
        rw [← Complex.ofReal_mul, sg_sq, Complex.ofReal_one]
      linear_combination (u q.s i k * star (u q.s j k)) * h3
    · have h2 : (1 : Matrix (Fin (dm C + 1)) (Fin (dm C + 1)) ℂ) (num C (p, i)) (num C (q, j)) = 0 := by
        rw [Matrix.one_apply_ne]
        intro h3
        exact h (congrArg Prod.fst ((num C).injective h3)).symm
      rw [h2]
      refine Finset.sum_eq_zero fun k _ => ?_
      rw [if_neg h, star_zero, mul_zero]
  · intro r _ hr
    refine Finset.sum_eq_zero fun k _ => ?_
    rw [smat_apply u x (p, i), if_neg, zero_mul]
    intro h
    exact hr (by change p = x * r at h; rw [h, inv_mul_cancel_left])
  · intro h; exact absurd (Finset.mem_univ _) h

def uni (u : C → Q) (x : Lab C) : GaugeU (dm C) :=
  ⟨smat (fun c => (u c).1) x, Matrix.mem_unitaryGroup_iff.2 (smat_unitary (fun c => Q_unitary (u c)) x)⟩

/-- The product in coordinates. -/
def star2 (x y : Lab C) (u v : C → Q) : C → Q := fun c => cen (om x y c) * u c * v (c - x.s)

theorem uni_mul (u v : C → Q) (x y : Lab C) : uni u x * uni v y = uni (star2 x y u v) (x * y) := by
  apply Subtype.ext
  change smat (fun c => (u c).1) x * smat (fun c => (v c).1) y = smat (fun c => (star2 x y u v c).1) (x * y)
  rw [smat_mul]
  congr 1
  funext c
  change _ = ((cen (om x y c)).1 * (u c).1) * (v (c - x.s)).1
  rw [cen_val, Matrix.smul_mul, one_mul, Matrix.smul_mul]

theorem uni_one : uni (fun _ : C => 1) 1 = 1 := Subtype.ext smat_one

theorem uni_cont (x : Lab C) : Continuous fun u : C → Q => uni u x := by
  refine Continuous.subtype_mk ?_ _
  refine continuous_matrix fun a b => ?_
  simp only [smat, Matrix.of_apply]
  split_ifs
  · refine continuous_const.mul ?_
    exact (continuous_subtype_val.comp (continuous_apply _)).matrix_elem _ _
  · exact continuous_const

variable (C) in
/-- The group with one pair of signs for every copy. -/
def pairGroup : Gauge where
  n := dm C
  imageGroup :=
    { carrier := {A | ∃ (x : Lab C) (u : C → Q), uni u x = A}
      one_mem' := ⟨1, fun _ => 1, uni_one⟩
      mul_mem' := by
        rintro _ _ ⟨x, u, rfl⟩ ⟨y, v, rfl⟩
        exact ⟨x * y, _, (uni_mul u v x y).symm⟩
      inv_mem' := by
        rintro _ ⟨x, u, rfl⟩
        refine ⟨x⁻¹, fun c => cen (om x x⁻¹ (c + x.s)) * (u (c + x.s))⁻¹, ?_⟩
        rw [eq_comm, inv_eq_iff_mul_eq_one, uni_mul, ← uni_one, mul_inv_cancel]
        congr 1
        funext c
        simp only [star2, sub_add_cancel]
        rw [cen_comm, mul_assoc, ← mul_assoc (cen _) (cen _), cen_sq, one_mul, mul_inv_cancel] }
  closed_imageGroup := by
    have h : {A : GaugeU (dm C) | ∃ (x : Lab C) (u : C → Q), uni u x = A} = ⋃ x : Lab C, range fun u => uni u x := by
      ext A; simp
    change IsClosed {A : GaugeU (dm C) | ∃ (x : Lab C) (u : C → Q), uni u x = A}
    rw [h]
    exact isClosed_iUnion_of_finite fun x => (isCompact_range (uni_cont x)).isClosed

/-- The element with the component `x` and the matrices `u`. -/
def Phi (u : C → Q) (x : Lab C) : (pairGroup C).El := ⟨uni u x, x, u, rfl⟩

theorem Phi_cont (x : Lab C) : Continuous fun u => Phi u x := (uni_cont x).subtype_mk _
theorem mat_Phi (u : C → Q) (x : Lab C) : (pairGroup C).mat (Phi u x) = smat (fun c => (u c).1) x := rfl
theorem Phi_mul (u v : C → Q) (x y : Lab C) : Phi u x * Phi v y = Phi (star2 x y u v) (x * y) :=
  Subtype.ext (uni_mul u v x y)
theorem Phi_one : Phi (fun _ : C => 1) 1 = 1 := Subtype.ext uni_one
theorem Phi_surj (g : (pairGroup C).El) : ∃ x u, Phi u x = g := by
  obtain ⟨x, u, h⟩ := g.2
  exact ⟨x, u, Subtype.ext h⟩

theorem sg_ne (a : ZMod 2) : ((sg a : ℝ) : ℂ) ≠ 0 := by
  rcases two_cases a with h | h <;> simp [h, sg_zero, sg_one]

theorem Phi_inj {u v : C → Q} {x y : Lab C} (h : Phi u x = Phi v y) : x = y ∧ u = v := by
  have h0 : smat (fun c => (u c).1) x = smat (fun c => (v c).1) y := congrArg (pairGroup C).mat h
  have hx : x = y := by
    by_contra hne
    have h1 : (u x.s).1 = 0 := by
      ext i j
      have h2 := congrFun (congrFun h0 (num C (x, i))) (num C (1, j))
      rw [smat_apply, smat_apply, if_pos (by simp), if_neg (by simpa using hne)] at h2
      exact (mul_eq_zero.1 h2).resolve_left (sg_ne _)
    have h2 := (Matrix.mem_specialUnitaryGroup_iff.1 (u x.s).2).2
    rw [h1, Matrix.det_zero] at h2
    exact zero_ne_one h2
  subst hx
  refine ⟨rfl, funext fun c => Subtype.ext ?_⟩
  ext i j
  have h2 := congrFun (congrFun h0 (num C (label C (c, 0), i))) (num C (x⁻¹ * label C (c, 0), j))
  rw [smat_apply, smat_apply, if_pos (by simp), if_pos (by simp)] at h2
  exact mul_left_cancel₀ (sg_ne _) h2

variable (C) in
/-- The homomorphism to the group of components. -/
def comp : (pairGroup C).El →* Lab C := MonoidHom.mk' (fun g => g.2.choose) fun a b => by
  obtain ⟨x, u, rfl⟩ := Phi_surj a
  obtain ⟨y, v, rfl⟩ := Phi_surj b
  have h : ∀ (w : C → Q) (z : Lab C), (Phi w z).2.choose = z := by
    intro w z
    obtain ⟨w', hw⟩ := (Phi w z).2.choose_spec
    exact (Phi_inj (Subtype.ext hw : Phi w' _ = Phi w z)).1
  rw [Phi_mul, h, h, h]

theorem comp_Phi (u : C → Q) (x : Lab C) : comp C (Phi u x) = x := by
  obtain ⟨w', hw⟩ := (Phi u x).2.choose_spec
  exact (Phi_inj (Subtype.ext hw : Phi w' _ = Phi u x)).1

/-! ### The price -/

theorem card_dim : ((pairGroup C).repDim : ℝ) = 2 * (Fintype.card C * Fintype.card (Mlt C)) := by
  change ((dm C + 1 : ℕ) : ℝ) = _
  rw [dm_succ, Fintype.card_prod, Fintype.card_fin, ← Fintype.card_congr (label C), Fintype.card_prod]
  push_cast; ring

/-- The price is the mean of the SU(2) prices on the identity component, and 1 on every other component. -/
theorem price_Phi (u : C → Q) (x : Lab C) :
    (pairGroup C).price (Phi u x) = if x = 1 then (∑ c, (1 - a0 (u c))) / Fintype.card C else 1 := by
  have h1 : ((pairGroup C).mat (Phi u x)).trace =
      ∑ p : Lab C, ∑ i, smat (fun c => (u c).1) x (num C (p, i)) (num C (p, i)) := by
    change (smat (fun c => (u c).1) x).trace = _
    rw [Matrix.trace, ← (num C).sum_comp, Fintype.sum_prod_type]; rfl
  unfold Gauge.price
  rw [h1, card_dim]
  split_ifs with hx
  · subst hx
    have h2 : ∀ p : Lab C, ∑ i, smat (fun c => (u c).1) 1 (num C (p, i)) (num C (p, i)) = (u p.s).1.trace := by
      intro p
      refine Finset.sum_congr rfl fun i _ => ?_
      rw [smat_apply, if_pos (by simp), th_one, sg_zero, Complex.ofReal_one, one_mul]
      rfl
    have h3 : ∑ p : Lab C, (u p.s).1.trace = ((Fintype.card (Mlt C) : ℝ) : ℂ) * ∑ c, (u c).1.trace := by
      rw [← (label C).sum_comp, Fintype.sum_prod_type]
      simp only [label_s, Finset.sum_const, Finset.card_univ, nsmul_eq_mul, Complex.ofReal_natCast]
      rw [← Finset.mul_sum]
    have h4 : (((Fintype.card (Mlt C) : ℝ) : ℂ) * ∑ c, (u c).1.trace).re = 2 * Fintype.card (Mlt C) * ∑ c, a0 (u c) := by
      rw [Complex.re_ofReal_mul, Complex.re_sum, Finset.mul_sum, Finset.mul_sum]
      refine Finset.sum_congr rfl fun c _ => ?_
      unfold YMR110x.a0; ring
    have h5 : (Fintype.card C : ℝ) ≠ 0 := Nat.cast_ne_zero.2 Fintype.card_ne_zero
    have h6 : (Fintype.card (Mlt C) : ℝ) ≠ 0 := Nat.cast_ne_zero.2 Fintype.card_ne_zero
    rw [Finset.sum_congr rfl fun p _ => h2 p, h3, h4, Finset.sum_sub_distrib, Finset.sum_const, nsmul_eq_mul, mul_one,
      Finset.card_univ]
    field_simp
  · have h2 : ∑ p : Lab C, ∑ i, smat (fun c => (u c).1) x (num C (p, i)) (num C (p, i)) = 0 := by
      refine Finset.sum_eq_zero fun p _ => Finset.sum_eq_zero fun i _ => ?_
      rw [smat_apply, if_neg]
      simpa using hx
    rw [h2]; simp

theorem comp_price (g : (pairGroup C).El) (h : comp C g ≠ 1) : (pairGroup C).price g = 1 := by
  obtain ⟨x, u, rfl⟩ := Phi_surj g
  rw [price_Phi, if_neg]
  rintro rfl
  exact h (comp_Phi u 1)

/-! ### The hypothesis on the group -/

variable (C) in
/-- The numbering in the form of `Copies.lean`. -/
def numC : C × Fin 2 × Mlt C ≃ Fin (dm C + 1) where
  toFun p := num C (label C (p.1, p.2.2), p.2.1)
  invFun a := (((label C).symm ((num C).symm a).1).1, ((num C).symm a).2, ((label C).symm ((num C).symm a).1).2)
  left_inv p := by simp
  right_inv a := by simp

theorem smat_copies (u : C → M2) : smat u 1 = copies (numC C) u := by
  apply ext_copies (numC C)
  rintro ⟨c, i, m⟩ ⟨d, j, l⟩
  change smat u 1 (num C (label C (c, m), i)) (num C (label C (d, l), j)) = _
  rw [smat_apply, copies_apply, label_s, th_one, sg_zero, one_mul]
  simp [(label C).injective.eq_iff, Prod.mk.injEq]

/-- Matrices in SU(2) as elements of the group. -/
def toQ (u : C → M2) (hu : ∀ c, u c ∈ Gauge.SU2) : C → Q := fun c =>
  ⟨u c, Matrix.mem_specialUnitaryGroup_iff.2 ⟨Matrix.mem_unitaryGroup_iff.2 (hu c).1, (hu c).2⟩⟩

theorem copies_mem (u : C → M2) (hu : ∀ c, u c ∈ Gauge.SU2) : copies (numC C) u ∈ range (pairGroup C).mat :=
  ⟨Phi (toQ u hu) 1, smat_copies u⟩

theorem Phi_pow (u : C → Q) (x : Lab C) (k : ℕ) : ∃ v, Phi u x ^ k = Phi v (x ^ k) := by
  induction k with
  | zero => exact ⟨fun _ => 1, by rw [pow_zero, pow_zero, Phi_one]⟩
  | succ k ih =>
    obtain ⟨v, hv⟩ := ih
    exact ⟨_, by rw [pow_succ, hv, Phi_mul, pow_succ]⟩

theorem mat_pow (g : (pairGroup C).El) (k : ℕ) : (pairGroup C).mat (g ^ k) = (pairGroup C).mat g ^ k := by
  induction k with
  | zero => rfl
  | succ k ih => rw [pow_succ, pow_succ, ← ih]; rfl

/-- A power of every element is a matrix with one SU(2) block in every copy. -/
theorem pow_copies : ∀ A ∈ range (pairGroup C).mat, ∃ u : C → M2, (∀ c, u c ∈ Gauge.SU2) ∧
    A ^ Fintype.card (Lab C) = copies (numC C) u := by
  rintro _ ⟨g, rfl⟩
  obtain ⟨x, u, rfl⟩ := Phi_surj g
  obtain ⟨v, hv⟩ := Phi_pow u x (Fintype.card (Lab C))
  refine ⟨fun c => (v c).1, fun c => Q_mem (v c), ?_⟩
  rw [← mat_pow, hv, pow_card_eq_one, mat_Phi, smat_copies]

theorem pairGroup_simple : (pairGroup C).Simple := by
  refine simple_of_copies (pairGroup C) (numC C) (N := Fintype.card (Lab C)) Fintype.card_pos copies_mem pow_copies ?_
  · intro c d
    let x : Lab C := ⟨d - c, 0, 0, 0, 0⟩
    refine ⟨Phi (fun _ => 1) x, 1, Gauge.SU2_one, fun y => ?_⟩
    rw [show star (1 : M2) * y * 1 = y by simp]
    change smat (fun _ => ((1 : Q) : M2)) x * copies (numC C) (Pi.single c y) * star (smat (fun _ => ((1 : Q) : M2)) x) =
      copies (numC C) (Pi.single d y)
    have h1 : ((1 : Q) : M2) = 1 := rfl
    have h2 : smat (fun _ => ((1 : Q) : M2)) x * star (smat (fun _ => ((1 : Q) : M2)) x) = 1 :=
      smat_unitary (fun _ => by rw [h1]; simp) x
    have h3 : smat (fun _ => ((1 : Q) : M2)) x * smat (Pi.single c y) 1 =
        smat (Pi.single d y) 1 * smat (fun _ => ((1 : Q) : M2)) x := by
      rw [smat_mul, smat_mul, mul_one, one_mul]
      congr 1
      funext a
      rw [om_one_left, om_one_right, sg_zero, h1, one_mul, mul_one]
      congr 1
      by_cases h : a = d
      · subst h
        rw [show a - x.s = c by change a - (a - c) = c; abel, Pi.single_eq_same, Pi.single_eq_same]
      · rw [Pi.single_eq_of_ne h, Pi.single_eq_of_ne]
        intro h4
        apply h
        change a - (d - c) = c at h4
        have : a = a - (d - c) + (d - c) := by abel
        rw [this, h4]; abel
    rw [← smat_copies, ← smat_copies, h3, mul_assoc, h2, mul_one]

/-! ### Holonomies -/

/-- Two elements over commuting components commute up to a sign in every copy. -/
theorem Phi_commutator {x y : Lab C} (h : x * y = y * x) :
    Phi (fun _ => 1) x * Phi (fun _ => 1) y =
      Phi (fun c => cen (om x y c + om y x c)) 1 * (Phi (fun _ => 1) y * Phi (fun _ => 1) x) := by
  rw [Phi_mul, Phi_mul, Phi_mul, h, one_mul]
  congr 1
  funext c
  simp only [star2, one_s, sub_zero, om_one_left, cen_zero, one_mul, mul_one]
  rw [cen_add, mul_assoc, cen_sq, mul_one]

section Holonomies
variable (A : C → ZMod 2)

/-- The holonomies of the copies: `r₁`, `r₂` of all copies with `A c = 1`, and `q₃`, `q₄`. -/
def pat : Fin 4 → Lab C
  | 0 => ⟨0, A, 0, 0, 0⟩
  | 1 => ⟨0, 0, A, 0, 0⟩
  | 2 => ⟨0, 0, 0, 1, 0⟩
  | 3 => ⟨0, 0, 0, 0, 1⟩

theorem pat_s (i : Fin 4) : (pat A i).s = 0 := by fin_cases i <;> rfl

theorem mul_of_s {x y : Lab C} (hx : x.s = 0) (hy : y.s = 0) : x * y = y * x := by
  ext a
  · rw [mul_s, mul_s, add_comm]
  · rw [mul_p1, mul_p1, hx, hy, sub_zero, add_comm]
  · rw [mul_p2, mul_p2, hx, hy, sub_zero, add_comm]
  · rw [mul_t3, mul_t3, add_comm]
  · rw [mul_t4, mul_t4, add_comm]

theorem pat_comm (i j : Fin 4) : pat A i * pat A j = pat A j * pat A i := mul_of_s (pat_s A i) (pat_s A j)

/-- The twist in the copy `c`: in the plane (1,2) it is `A c`, in the plane (3,4) it is 1, in the other planes 0. -/
theorem pat_twist (c : C) (i j : Fin 4) (hij : i < j) : om (pat A i) (pat A j) c + om (pat A j) (pat A i) c =
    if i = 0 ∧ j = 1 then A c else if i = 2 ∧ j = 3 then 1 else 0 := by
  have h2 : A c * A c = A c := by rcases two_cases (A c) with h | h <;> rw [h] <;> decide
  fin_cases i <;> fin_cases j <;> simp_all [pat, om]

end Holonomies
end YM.Pairs
#print axioms YM.Pairs.price_Phi
#print axioms YM.Pairs.pairGroup_simple
#print axioms YM.Pairs.Phi_commutator
#print axioms YM.Pairs.pat_twist
