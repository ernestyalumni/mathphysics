import SheetSector
/-!
# YM-R110x, Proposition 4, third part: the copies glued along the holonomies

For the standard field of components with holonomies `h` the links of the 36 copies of the cube form a field of SU(2) on a
covering space.  This file treats covers given by finite data:

* `k i`: the number of cubes in direction `i`;  `P`: the set of the components of the cover;
* `δ : Copy ≃ P × (∀ i, ZMod (k i))`: the component and the digits of a copy;
* `φ`: a set of links on which the sign of the field is changed, to bring the twist into the standard form.

The conditions are `C1` (a step with holonomy `h i` raises the digit `i` by one) and `C2` (the signs of the plaquettes are
those of the class `b`); both are finite and are checked by `decide` in `SheetBox.lean`.

* `pull_measure`: the change of variables from fields on `P` boxes to `SU(2)^(links × copies)` preserves Haar measure;
* `cover_energy`: the energy of the group becomes 1/36 of the sum of the SU(2) actions of the boxes;
* `cover_formula`: so the weight of the sector is `KK n * (Z L b (β/36))^(card P)`.
-/
set_option autoImplicit false
noncomputable section
namespace YM.Sheets
open MeasureTheory Set Lattice Wilson Sectors
open YMR110x (haar a0 Box Field plaq sign action links Z)
open scoped BigOperators

/-! ### Digits -/

theorem zval' {m : ℕ} [NeZero m] (a : ZMod m) :
    (a = -1 ∧ (a + 1).val = 0 ∧ a.val + 1 = m) ∨ (a ≠ -1 ∧ (a + 1).val = a.val + 1) :=
  zval (n := ⟨m, Nat.pos_of_ne_zero (NeZero.ne m)⟩) a

/-- The point of the long circle with the position `z` in the cube number `d`. -/
def dmap (n k : ℕ) (z : ZMod n) (d : ZMod k) : ZMod (k * n) := ((z.val + n * d.val : ℕ) : ZMod (k * n))

section Digits
variable {n k : ℕ} [NeZero n] [NeZero k]

theorem dmap_step (z : ZMod n) (d : ZMod k) : dmap n k (z + 1) (if z = -1 then d + 1 else d) = dmap n k z d + 1 := by
  unfold dmap
  rcases zval' z with ⟨a1, a2, a3⟩ | ⟨a1, a2⟩
  · rw [if_pos a1, a2]
    rcases zval' d with ⟨b1, b2, b3⟩ | ⟨b1, b2⟩
    · rw [b2]
      have h : z.val + n * d.val + 1 = k * n := by
        have h5 : n * d.val + n = n * k := by rw [← Nat.mul_succ]; exact congrArg (n * ·) b3
        linarith [h5, a3, mul_comm k n]
      have h1 : ((z.val + n * d.val : ℕ) : ZMod (k * n)) + 1 = ((z.val + n * d.val + 1 : ℕ) : ZMod (k * n)) := by push_cast; ring
      rw [h1, h, ZMod.natCast_self]; simp
    · rw [b2]
      have h : 0 + n * (d.val + 1) = z.val + n * d.val + 1 := by linarith [a3]
      rw [h]; push_cast; ring
  · rw [if_neg a1, a2]; push_cast; ring

theorem dmap_lt (z : ZMod n) (d : ZMod k) : z.val + n * d.val < k * n := by
  have h1 := ZMod.val_lt z
  have h2 := ZMod.val_lt d
  calc z.val + n * d.val < n + n * d.val := by omega
    _ = n * (d.val + 1) := by ring
    _ ≤ n * k := Nat.mul_le_mul_left _ h2
    _ = k * n := by ring

theorem dmap_inj {z z' : ZMod n} {d d' : ZMod k} (h : dmap n k z d = dmap n k z' d') : z = z' ∧ d = d' := by
  haveI : NeZero (k * n) := ⟨mul_ne_zero (NeZero.ne k) (NeZero.ne n)⟩
  have h1 := congrArg ZMod.val h
  unfold dmap at h1
  rw [ZMod.val_natCast, ZMod.val_natCast, Nat.mod_eq_of_lt (dmap_lt z d), Nat.mod_eq_of_lt (dmap_lt z' d')] at h1
  have h2 := congrArg (· % n) h1
  simp only [Nat.add_mul_mod_self_left, Nat.mod_eq_of_lt (ZMod.val_lt _)] at h2
  have h3 : d.val = d'.val := by
    rw [h2] at h1
    exact Nat.eq_of_mul_eq_mul_left (Nat.pos_of_ne_zero (NeZero.ne n)) (Nat.add_left_cancel h1)
  exact ⟨ZMod.val_injective n h2, ZMod.val_injective k h3⟩

theorem dmap_neg (z : ZMod n) (d : ZMod k) : dmap n k z d = -1 ↔ z = -1 ∧ d = -1 := by
  constructor
  · intro h
    have h1 := dmap_step z d
    rw [h, neg_add_cancel] at h1
    have h0 : (0 : ZMod (k * n)) = dmap n k 0 0 := by simp [dmap]
    rw [h0] at h1
    obtain ⟨h2, h3⟩ := dmap_inj h1
    have h4 : z = -1 := eq_neg_of_add_eq_zero_left h2
    rw [if_pos h4] at h3
    exact ⟨h4, eq_neg_of_add_eq_zero_left h3⟩
  · rintro ⟨h1, h2⟩
    have h3 := dmap_step z d
    rw [if_pos h1, h1, h2, neg_add_cancel, neg_add_cancel] at h3
    have h0 : dmap n k 0 0 = 0 := by simp [dmap]
    rw [h0] at h3
    rw [h1, h2]
    exact eq_neg_of_add_eq_zero_left h3.symm

def dmE : ZMod n × ZMod k ≃ ZMod (k * n) := by
  haveI : NeZero (k * n) := ⟨mul_ne_zero (NeZero.ne k) (NeZero.ne n)⟩
  exact Equiv.ofBijective (fun p => dmap n k p.1 p.2) ((Fintype.bijective_iff_injective_and_card _).2
    ⟨fun p q h => Prod.ext (dmap_inj h).1 (dmap_inj h).2, by simp [ZMod.card, mul_comm]⟩)

theorem dmE_apply (p : ZMod n × ZMod k) : dmE p = dmap n k p.1 p.2 := rfl
end Digits

/-! ### Covers given by finite data -/
variable {n : Side} {P : Type} [Fintype P] {k : Fin 4 → ℕ} [∀ i, NeZero (k i)]

instance side_ne (n : Side) : NeZero n.val := ⟨n.pos.ne'⟩
instance sides_ne (i : Fin 4) : NeZero (k i * n.val) := ⟨mul_ne_zero (NeZero.ne (k i)) n.pos.ne'⟩

variable (n k) in
/-- The sides of the boxes. -/
abbrev LL : Fin 4 → ℕ := fun i => k i * n.val

variable (n) in
/-- A point of the cube and a copy, as a point of the cover. -/
def chi (δ : Copy ≃ P × (∀ i, ZMod (k i))) : Site n × Copy ≃ P × Box (LL n k) where
  toFun q := ((δ q.2).1, fun i => dmE (q.1 i, (δ q.2).2 i))
  invFun y := (fun i => (dmE.symm (y.2 i)).1, δ.symm (y.1, fun i => (dmE.symm (y.2 i)).2))
  left_inv q := by simp
  right_inv y := by simp

variable (δ : Copy ≃ P × (∀ i, ZMod (k i))) (φ : Copy → Axis → ZMod 2) (h : Axis → Comp)

/-- A step with holonomy `h i` raises the digit `i` by one. -/
def C1 : Prop := ∀ (c : Copy) (i : Axis), (δ (c - copy (h i))).1 = (δ c).1 ∧
  ∀ j, (δ (c - copy (h i))).2 j = (δ c).2 j + if j = i then 1 else 0

/-- The exponent of the sign of a plaquette at the corner of the cube. -/
def corner (c : Copy) (i j : Axis) : ZMod 2 := om (h i) (h j) c + om (h j) (h i) c +
  (φ c i + φ (c - copy (h i)) j + φ (c - copy (h j)) i + φ c j)

/-- The signs are those of the twist of the class `b`. -/
def C2 (b : Bool) : Prop := ∀ (c : Copy) (i j : Axis), i < j →
  (corner φ h c i j = 1 ↔ ((i = 2 ∧ j = 3 ∧ (δ c).2 2 = -1 ∧ (δ c).2 3 = -1) ∨
    (b = true ∧ i = 0 ∧ j = 1 ∧ (δ c).2 0 = -1 ∧ (δ c).2 1 = -1)))

variable {δ φ h}

omit [Fintype P] in
theorem chi_fst (z : Site n) (c : Copy) : (chi n δ (z, c)).1 = (δ c).1 := rfl
omit [Fintype P] in
theorem chi_snd (z : Site n) (c : Copy) (i : Fin 4) : (chi n δ (z, c)).2 i = dmap n.val (k i) (z i) ((δ c).2 i) := rfl

omit [Fintype P] in
theorem chi_step (h1 : C1 δ h) (z : Site n) (c : Copy) (i : Axis) :
    chi n δ (z + step i, c - copy (std n h (z, i))) = ((chi n δ (z, c)).1, (chi n δ (z, c)).2 + YMR110x.e i) := by
  have hs : std n h (z, i) = if z i = -1 then h i else 0 := rfl
  refine Prod.ext ?_ (funext fun j => ?_)
  · rw [chi_fst, chi_fst, hs]
    split_ifs
    · exact (h1 c i).1
    · simp
  · change (chi n δ (z + step i, c - copy (std n h (z, i)))).2 j = (chi n δ (z, c)).2 j + YMR110x.e i j
    rw [chi_snd, chi_snd]
    by_cases hj : j = i
    · subst hj
      have e1 : (z + step j : Site n) j = z j + 1 := by simp
      have e2 : (YMR110x.e j : Box (LL n k)) j = 1 := by simp [YMR110x.e]
      have e3 : (δ (c - copy (std n h (z, j)))).2 j = if z j = -1 then (δ c).2 j + 1 else (δ c).2 j := by
        rw [hs]
        split_ifs
        · rw [(h1 c j).2 j, if_pos rfl]
        · simp
      rw [e1, e2, e3, dmap_step]
    · have e1 : (z + step i : Site n) j = z j := by simp [step, Pi.single_eq_of_ne hj]
      have e2 : (YMR110x.e i : Box (LL n k)) j = 0 := by simp [YMR110x.e, Pi.single_eq_of_ne hj]
      have e3 : (δ (c - copy (std n h (z, i)))).2 j = (δ c).2 j := by
        rw [hs]
        split_ifs
        · rw [(h1 c i).2 j, if_neg hj, add_zero]
        · simp
      rw [e1, e2, e3, add_zero]

/-- The sign that is changed on the link `(z, i)` in the copy `c`. -/
def flip (φ : Copy → Axis → ZMod 2) (z : Site n) (c : Copy) (i : Axis) : ZMod 2 := if z i = -1 then φ c i else 0

/-- The field on the links and copies that belongs to a field on the cover. -/
def pull (δ : Copy ≃ P × (∀ i, ZMod (k i))) (φ : Copy → Axis → ZMod 2) (V : P → Field (LL n k)) :
    Edge (Site n) → Copy → Q :=
  fun e c => V (chi n δ (e.1, c)).1 ((chi n δ (e.1, c)).2, e.2) * cen (flip φ e.1 c e.2)

omit [Fintype P] in
theorem pull_cont : Continuous (pull (n := n) δ φ) := by
  refine continuous_pi fun e => continuous_pi fun c => ?_
  unfold pull
  fun_prop

omit [Fintype P] in
theorem pull_inj : Function.Injective (pull (n := n) δ φ) := by
  intro V W hVW
  funext p x
  obtain ⟨x, i⟩ := x
  have h1 := congrFun (congrFun hVW (((chi n δ).symm (p, x)).1, i)) ((chi n δ).symm (p, x)).2
  unfold pull at h1
  simp only [Prod.mk.eta, Equiv.apply_symm_apply] at h1
  exact mul_right_cancel h1

theorem pull_emb : MeasurableEmbedding (pull (n := n) δ φ) :=
  (pull_cont.isClosedEmbedding pull_inj).measurableEmbedding

theorem pull_measure : MeasurePreserving (pull (n := n) δ φ) (Measure.pi fun _ : P => links (LL n k)) (nus n) := by
  refine ⟨pull_cont.measurable, ?_⟩
  haveI hp : IsProbabilityMeasure ((Measure.pi fun _ : P => links (LL n k)).map (pull (n := n) δ φ)) :=
    Measure.isProbabilityMeasure_map pull_cont.measurable.aemeasurable
  haveI i1 : (links (LL n k)).IsMulLeftInvariant := by unfold YMR110x.links; infer_instance
  haveI i0 : (Measure.pi fun _ : P => links (LL n k)).IsMulLeftInvariant :=
    Measure.pi.isMulLeftInvariant (fun _ : P => links (LL n k))
  haveI i2 : nu.IsMulLeftInvariant := by unfold nu; infer_instance
  haveI i3 : (nus n).IsMulLeftInvariant := by unfold nus; infer_instance
  haveI hinv : ((Measure.pi fun _ : P => links (LL n k)).map (pull (n := n) δ φ)).IsMulLeftInvariant := by
    refine ⟨fun g => ?_⟩
    let g' : P → Field (LL n k) := fun p y => g (((chi n δ).symm (p, y.1)).1, y.2) ((chi n δ).symm (p, y.1)).2
    have h1 : (fun u => g * u) ∘ pull (n := n) δ φ = pull (n := n) δ φ ∘ fun V => g' * V := by
      funext V e c
      simp only [Function.comp, pull, Pi.mul_apply, g', Prod.mk.eta, Equiv.symm_apply_apply, mul_assoc]
    rw [Measure.map_map (measurable_const_mul g) pull_cont.measurable, h1,
      ← Measure.map_map pull_cont.measurable (measurable_const_mul g'), map_mul_left_eq_self]
  have a1 := Measure.haarMeasure_unique ((Measure.pi fun _ : P => links (LL n k)).map (pull (n := n) δ φ)) ⊤
  have a2 := Measure.haarMeasure_unique (nus n) ⊤
  rw [show ((⊤ : TopologicalSpace.PositiveCompacts (Edge (Site n) → Copy → Q)) : Set (Edge (Site n) → Copy → Q)) = univ from rfl,
    measure_univ, one_smul] at a1 a2
  rw [a1, ← a2]

omit [Fintype P] in
/-- The value of a plaquette of the group. -/
theorem cover_face (h1 : C1 δ h) (V : P → Field (LL n k)) (z : Site n) (i j : Axis) (hij : i ≠ j) :
    travel (Conf (std n h) (pull δ φ V)) z (square i j) =
      Phi (fun c => cen (if z i = -1 ∧ z j = -1 then corner φ h c i j else 0) *
        plaq (V (chi n δ (z, c)).1) (chi n δ (z, c)).2 i j) 0 := by
  set U := Conf (std n h) (pull δ φ V) with hU
  have ht : travel U z (square i j) = U (z, i) * U (z + step i, j) * (U (z, j) * U (z + step j, i))⁻¹ := by
    simp only [square, travel, Step.pos_read, Step.neg_read, Step.vec_pos, Step.vec_neg, mul_one, mul_inv_rev]
    have e1 : z + step i + step j + -step i = z + step j := by abel
    have e3 : z + step i + step j - step i = z + step j := by abel
    have e4 : z + step j - step j = z := by abel
    simp only [e1, e3, e4, mul_assoc]
  have si : std n h (z + step j, i) = std n h (z, i) := by
    unfold std; simp [step, Pi.single_eq_of_ne hij]
  have sj : std n h (z + step i, j) = std n h (z, j) := by
    unfold std; simp [step, Pi.single_eq_of_ne hij.symm]
  rw [ht, mul_inv_eq_iff_eq_mul]
  change Phi _ (std n h (z, i)) * Phi _ (std n h (z + step i, j)) = Phi _ 0 * (Phi _ (std n h (z, j)) * Phi _ (std n h (z + step j, i)))
  rw [si, sj, Phi_mul, Phi_mul, Phi_mul, zero_add, add_comm (std n h (z, j))]
  congr 1
  funext c
  simp only [star2, om_zero_left, cen_zero, one_mul, map_zero, sub_zero, pull]
  rw [chi_step h1, chi_step h1]
  simp only
  -- the signs
  have hf1 : flip φ (z + step i) (c - copy (std n h (z, i))) j = if z j = -1 then φ (c - copy (std n h (z, i))) j else 0 := by
    unfold flip; simp [step, Pi.single_eq_of_ne hij.symm]
  have hf2 : flip φ (z + step j) (c - copy (std n h (z, j))) i = if z i = -1 then φ (c - copy (std n h (z, j))) i else 0 := by
    unfold flip; simp [step, Pi.single_eq_of_ne hij]
  have hsign : om (std n h (z, i)) (std n h (z, j)) c + flip φ z c i + flip φ (z + step i) (c - copy (std n h (z, i))) j =
      (if z i = -1 ∧ z j = -1 then corner φ h c i j else 0) + (om (std n h (z, j)) (std n h (z, i)) c + flip φ z c j +
        flip φ (z + step j) (c - copy (std n h (z, j))) i) := by
    have two : ∀ a : ZMod 2, a + a = 0 := by decide
    rw [hf1, hf2]
    have hsi : std n h (z, i) = if z i = -1 then h i else 0 := rfl
    have hsj : std n h (z, j) = if z j = -1 then h j else 0 := rfl
    rw [hsi, hsj]
    unfold flip
    by_cases hi : z i = -1 <;> by_cases hj : z j = -1
    · simp only [hi, hj, and_self, if_true]
      unfold corner
      linear_combination (norm := ring_nf) (0 : ZMod 2) * two 0 - two (om (h j) (h i) c) - two (φ c j) - two (φ (c - copy (h j)) i)
    · simp only [hi, hj, and_false, if_true, if_false, om_zero_left, om_zero_right, map_zero, sub_zero]
      ring
    · simp only [hi, hj, false_and, if_true, if_false, om_zero_left, om_zero_right, map_zero, sub_zero]
      ring
    · simp only [hi, hj, false_and, if_false, om_zero_left]
      ring
  have key : ∀ (s1 a1 a2 s2 b1 b2 s : ZMod 2) (x y x' y' : Q), s1 + a1 + a2 = s + (s2 + b1 + b2) →
      cen s1 * (x * cen a1) * (y * cen a2) = cen s * (x * y * x'⁻¹ * y'⁻¹) * (cen s2 * (y' * cen b1) * (x' * cen b2)) := by
    intro s1 a1 a2 s2 b1 b2 s x y x' y' hs
    have c1 : cen s1 * (x * cen a1) * (y * cen a2) = cen (s1 + a1 + a2) * (x * y) := by
      rw [cen_add, cen_add, ← cen_comm a1 x, ← cen_comm a2 y]
      simp only [mul_assoc]
      rw [← mul_assoc x (cen a2) y, ← cen_comm a2 x]
      simp only [mul_assoc]
    have c2 : cen s2 * (y' * cen b1) * (x' * cen b2) = cen (s2 + b1 + b2) * (y' * x') := by
      rw [cen_add, cen_add, ← cen_comm b1 y', ← cen_comm b2 x']
      simp only [mul_assoc]
      rw [← mul_assoc y' (cen b2) x', ← cen_comm b2 y']
      simp only [mul_assoc]
    rw [c1, c2, hs, cen_add]
    have c3 : cen s * (x * y * x'⁻¹ * y'⁻¹) * (cen (s2 + b1 + b2) * (y' * x')) =
        cen s * cen (s2 + b1 + b2) * (x * y * x'⁻¹ * y'⁻¹ * (y' * x')) := by
      rw [mul_assoc (cen s), ← mul_assoc (x * y * x'⁻¹ * y'⁻¹), ← cen_comm]
      simp only [mul_assoc]
    rw [c3]; group
  exact key _ _ _ _ _ _ _ _ _ _ _ hsign
end YM.Sheets
#print axioms YM.Sheets.cover_face
