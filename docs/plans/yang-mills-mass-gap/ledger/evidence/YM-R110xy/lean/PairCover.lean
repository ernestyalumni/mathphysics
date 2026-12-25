import PairSector
import SheetBox
/-!
# YM-R110xy: every pattern of classes on every cover

`δ` cuts the copies into the components `p : P` of a cover and gives every copy its digits, `s i` is the translation of the
copies along the direction `i` (`C1`: it raises the digit `i` by one), and `B : P → ZMod 2` is **any** choice of classes.
`cov δ s B` are commuting holonomies such that the theory of the group `pairGroup C` in this sector is the product over the
components `p` of the SU(2) theories on the box with the sides `k i * n`, of class b if `B p = 1` and of class a if `B p = 0`.

* `cov_comm`, `cover_face`, `cover_energy`, `cover_integral`, **`cover_formula`**;
* `pat_formula`: no translations, so every copy is a component: the copies in the set `A` are in class b, the others in class a.

No signs have to be moved (compare `fb` in `SheetBox.lean`): the pairs put the twist at the corner of each component.
-/
set_option autoImplicit false
set_option linter.unusedSectionVars false
noncomputable section
namespace YM.Pairs
open MeasureTheory Set Lattice Wilson Sectors
open YM.Sheets (Q cen cen_zero cen_add cen_comm a0_cen sg sg_zero sg_one two_cases sum_axes LL dmap dmap_step dmap_neg dmE)
open YM.Flats (std)
open YMR110x (a0 Box Field plaq sign action links Z)
open scoped BigOperators

variable {C : Type} [AddCommGroup C] [Fintype C] [DecidableEq C]
variable {n : Side} {P : Type} [Fintype P] {k : Fin 4 → ℕ} [∀ i, NeZero (k i)]

/-! ### The cover -/

variable (n) in
/-- A point of the cube and a copy, as a point of the cover. -/
def chi (δ : C ≃ P × (∀ i, ZMod (k i))) : Site n × C ≃ P × Box (LL n k) where
  toFun q := ((δ q.2).1, fun i => dmE (q.1 i, (δ q.2).2 i))
  invFun y := (fun i => (dmE.symm (y.2 i)).1, δ.symm (y.1, fun i => (dmE.symm (y.2 i)).2))
  left_inv q := by simp
  right_inv y := by simp

variable (δ : C ≃ P × (∀ i, ZMod (k i))) (s : Axis → C) (B : P → ZMod 2)

/-- The translation `s i` raises the digit `i` by one. -/
def C1 : Prop := ∀ (c : C) (i : Axis), (δ (c - s i)).1 = (δ c).1 ∧
  ∀ j, (δ (c - s i)).2 j = (δ c).2 j + if j = i then 1 else 0

/-- There is one sheet only in the directions 3 and 4. -/
def C3 : Prop := ∀ c : C, (δ c).2 2 = -1 ∧ (δ c).2 3 = -1

/-- The holonomies: the translations `s`, the pairs that put the component `p` into the class `B p`, and `q₃`, `q₄`. -/
def cov : Axis → Lab C
  | 0 => ⟨s 0, fun c => if (δ c).2 0 = -1 then B (δ c).1 else 0, 0, 0, 0⟩
  | 1 => ⟨s 1, 0, fun c => if (δ c).2 1 = -1 then B (δ c).1 else 0, 0, 0⟩
  | 2 => ⟨s 2, 0, 0, 1, 0⟩
  | 3 => ⟨s 3, 0, 0, 0, 1⟩

variable {δ s B}

theorem cov_s (i : Axis) : (cov δ s B i).s = s i := by fin_cases i <;> rfl

theorem digit (h1 : C1 δ s) (c : C) {i j : Axis} (h : j ≠ i) : (δ (c - s i)).2 j = (δ c).2 j := by
  rw [(h1 c i).2 j, if_neg h, add_zero]

theorem cov_comm (h1 : C1 δ s) (i j : Axis) : cov δ s B i * cov δ s B j = cov δ s B j * cov δ s B i := by
  have p1 : ∀ (i : Axis) (c : C), (cov δ s B i).p1 c = if i = 0 then (if (δ c).2 0 = -1 then B (δ c).1 else 0) else 0 := by
    intro i c; fin_cases i <;> rfl
  have p2 : ∀ (i : Axis) (c : C), (cov δ s B i).p2 c = if i = 1 then (if (δ c).2 1 = -1 then B (δ c).1 else 0) else 0 := by
    intro i c; fin_cases i <;> rfl
  ext c
  · rw [mul_s, mul_s, add_comm]
  · rw [mul_p1, mul_p1, p1, p1, p1, p1, cov_s, cov_s]
    by_cases hi : i = 0 <;> by_cases hj : j = 0
    · rw [hi, hj]
    · rw [if_pos hi, if_neg hj, if_neg hj, if_pos hi, digit h1 c (Ne.symm hj), (h1 c j).1, add_comm]
    · rw [if_neg hi, if_pos hj, if_pos hj, if_neg hi, digit h1 c (Ne.symm hi), (h1 c i).1, add_comm]
    · rw [if_neg hi, if_neg hj, if_neg hj, if_neg hi]
  · rw [mul_p2, mul_p2, p2, p2, p2, p2, cov_s, cov_s]
    by_cases hi : i = 1 <;> by_cases hj : j = 1
    · rw [hi, hj]
    · rw [if_pos hi, if_neg hj, if_neg hj, if_pos hi, digit h1 c (Ne.symm hj), (h1 c j).1, add_comm]
    · rw [if_neg hi, if_pos hj, if_pos hj, if_neg hi, digit h1 c (Ne.symm hi), (h1 c i).1, add_comm]
    · rw [if_neg hi, if_neg hj, if_neg hj, if_neg hi]
  · rw [mul_t3, mul_t3, add_comm]
  · rw [mul_t4, mul_t4, add_comm]

/-- The class of a component: `true` is class b. -/
def cls (a : ZMod 2) : Bool := decide (a = 1)

/-- The sign of the plaquettes at the corner of the cube in the copy `c`. -/
def corner (h : Axis → Lab C) (c : C) (i j : Axis) : ZMod 2 := om (h i) (h j) c + om (h j) (h i) c

theorem corner_12 (h1 : C1 δ s) (c : C) : corner (cov δ s B) c 0 1 =
    if (δ c).2 0 = -1 ∧ (δ c).2 1 = -1 then B (δ c).1 else 0 := by
  have e01 : (δ (c - s 0)).2 1 = (δ c).2 1 := digit h1 c (by decide)
  have sq : ∀ b : ZMod 2, b * b = b := by decide
  have e : corner (cov δ s B) c 0 1 =
      (if (δ c).2 0 = -1 then B (δ c).1 else (0 : ZMod 2)) *
        (if (δ (c - s 0)).2 1 = -1 then B (δ (c - s 0)).1 else (0 : ZMod 2)) := by
    change (0 * 0 + (if (δ c).2 0 = -1 then B (δ c).1 else (0 : ZMod 2)) *
      (if (δ (c - s 0)).2 1 = -1 then B (δ (c - s 0)).1 else (0 : ZMod 2))) + (0 * 0 + 0 * (0 : ZMod 2)) = _
    ring
  rw [e, e01, (h1 c 0).1]
  by_cases a : (δ c).2 0 = -1
  · by_cases a' : (δ c).2 1 = -1
    · rw [if_pos a, if_pos a', if_pos (And.intro a a'), sq]
    · have h : ¬((δ c).2 0 = -1 ∧ (δ c).2 1 = -1) := fun h => a' h.2
      rw [if_neg a', if_neg h, mul_zero]
  · have h : ¬((δ c).2 0 = -1 ∧ (δ c).2 1 = -1) := fun h => a h.1
    rw [if_neg a, if_neg h, zero_mul]

theorem corner_34 (c : C) : corner (cov δ s B) c 2 3 = 1 := by
  change (0 * 0 + 0 * 0) + (1 * 1 + 0 * (0 : ZMod 2)) = 1
  decide

theorem corner_else (c : C) (i j : Axis) (hij : i < j) (a1 : ¬(i = 2 ∧ j = 3)) (a2 : ¬(i = 0 ∧ j = 1)) :
    corner (cov δ s B) c i j = 0 := by
  have t3 : ∀ i : Axis, i ≠ 2 → (cov δ s B i).t3 = 0
    | 0, _ => rfl
    | 1, _ => rfl
    | 2, h => absurd rfl h
    | 3, _ => rfl
  have t4 : ∀ i : Axis, i ≠ 3 → (cov δ s B i).t4 = 0
    | 0, _ => rfl
    | 1, _ => rfl
    | 2, _ => rfl
    | 3, h => absurd rfl h
  have p1 : ∀ i : Axis, i ≠ 0 → ∀ a, (cov δ s B i).p1 a = 0
    | 0, h, _ => absurd rfl h
    | 1, _, _ => rfl
    | 2, _, _ => rfl
    | 3, _, _ => rfl
  have p2 : ∀ i : Axis, i ≠ 1 → ∀ a, (cov δ s B i).p2 a = 0
    | 0, _, _ => rfl
    | 1, h, _ => absurd rfl h
    | 2, _, _ => rfl
    | 3, _, _ => rfl
  have l1 : ∀ i j : Axis, i < j → i = 3 → j ≠ 2 := by decide
  have l2 : ∀ i j : Axis, i < j → j ≠ 0 := by decide
  have e1 : (cov δ s B i).t4 * (cov δ s B j).t3 = 0 := by
    by_cases a : i = 3
    · rw [t3 j (l1 i j hij a), mul_zero]
    · rw [t4 i a, zero_mul]
  have e2 : (cov δ s B i).p1 c * (cov δ s B j).p2 (c - (cov δ s B i).s) = 0 := by
    by_cases a : i = 0
    · rw [p2 j (fun b => a2 ⟨a, b⟩), mul_zero]
    · rw [p1 i a, zero_mul]
  have e3 : (cov δ s B j).t4 * (cov δ s B i).t3 = 0 := by
    by_cases a : j = 3
    · rw [t3 i (fun b => a1 ⟨b, a⟩), mul_zero]
    · rw [t4 j a, zero_mul]
  have e4 : (cov δ s B j).p1 c * (cov δ s B i).p2 (c - (cov δ s B j).s) = 0 := by
    rw [p1 j (l2 i j hij), zero_mul]
  unfold corner om
  rw [e1, e2, e3, e4, add_zero, add_zero]

/-- At a plaquette of the cube the corner sign is the sign of the class on the box of the component. -/
theorem cov_sign (h1 : C1 δ s) (h3 : C3 δ) (z : Site n) (c : C) (i j : Axis) (hij : i < j) :
    sg (if z i = -1 ∧ z j = -1 then corner (cov δ s B) c i j else 0) = sign (cls (B (δ c).1)) (chi n δ (z, c)).2 i j := by
  have hx : ∀ i, (chi n δ (z, c)).2 i = -1 ↔ z i = -1 ∧ (δ c).2 i = -1 := fun i => dmap_neg _ _
  have sp : ∀ (b : Bool) (x : Box (LL n k)) (i j : Axis), ((i = 2 ∧ j = 3 ∧ x 2 = -1 ∧ x 3 = -1) ∨
      (b = true ∧ i = 0 ∧ j = 1 ∧ x 0 = -1 ∧ x 1 = -1)) → sign b x i j = -1 := fun _ _ _ _ h => if_pos h
  have sm : ∀ (b : Bool) (x : Box (LL n k)) (i j : Axis), ¬((i = 2 ∧ j = 3 ∧ x 2 = -1 ∧ x 3 = -1) ∨
      (b = true ∧ i = 0 ∧ j = 1 ∧ x 0 = -1 ∧ x 1 = -1)) → sign b x i j = 1 := fun _ _ _ _ h => if_neg h
  by_cases a1 : i = 2 ∧ j = 3
  · obtain ⟨rfl, rfl⟩ := a1
    rw [corner_34]
    by_cases hz : z 2 = -1 ∧ z 3 = -1
    · rw [if_pos hz, sg_one]
      exact (sp (cls (B (δ c).1)) (chi n δ (z, c)).2 2 3
        (Or.inl ⟨rfl, rfl, (hx 2).2 ⟨hz.1, (h3 c).1⟩, (hx 3).2 ⟨hz.2, (h3 c).2⟩⟩)).symm
    · rw [if_neg hz, sg_zero]
      refine (sm (cls (B (δ c).1)) (chi n δ (z, c)).2 2 3 ?_).symm
      rintro (⟨-, -, a, a'⟩ | ⟨-, a, -⟩)
      · exact hz ⟨((hx 2).1 a).1, ((hx 3).1 a').1⟩
      · exact absurd a (by decide)
  · by_cases a2 : i = 0 ∧ j = 1
    · obtain ⟨rfl, rfl⟩ := a2
      rw [corner_12 h1]
      by_cases hz : z 0 = -1 ∧ z 1 = -1
      · rw [if_pos hz]
        by_cases hd : (δ c).2 0 = -1 ∧ (δ c).2 1 = -1
        · rw [if_pos hd]
          rcases two_cases (B (δ c).1) with b | b
          · rw [b, sg_zero]
            refine (sm (cls 0) (chi n δ (z, c)).2 0 1 ?_).symm
            rintro (⟨a, -⟩ | ⟨a, -⟩)
            · exact absurd a (by decide)
            · exact absurd a (by decide)
          · rw [b, sg_one]
            exact (sp (cls 1) (chi n δ (z, c)).2 0 1
              (Or.inr ⟨by decide, rfl, rfl, (hx 0).2 ⟨hz.1, hd.1⟩, (hx 1).2 ⟨hz.2, hd.2⟩⟩)).symm
        · rw [if_neg hd, sg_zero]
          refine (sm (cls (B (δ c).1)) (chi n δ (z, c)).2 0 1 ?_).symm
          rintro (⟨a, -⟩ | ⟨-, -, -, a, a'⟩)
          · exact absurd a (by decide)
          · exact hd ⟨((hx 0).1 a).2, ((hx 1).1 a').2⟩
      · rw [if_neg hz, sg_zero]
        refine (sm (cls (B (δ c).1)) (chi n δ (z, c)).2 0 1 ?_).symm
        rintro (⟨a, -⟩ | ⟨-, -, -, a, a'⟩)
        · exact absurd a (by decide)
        · exact hz ⟨((hx 0).1 a).1, ((hx 1).1 a').1⟩
    · rw [corner_else c i j hij a1 a2, ite_self, sg_zero]
      refine (sm (cls (B (δ c).1)) (chi n δ (z, c)).2 i j ?_).symm
      rintro (⟨a, a', -⟩ | ⟨-, a, a', -⟩)
      · exact a1 ⟨a, a'⟩
      · exact a2 ⟨a, a'⟩

/-- A step on the cube, together with the translation of the copies, is a step on the cover. -/
theorem chi_step (h1 : C1 δ s) (z : Site n) (c : C) (i : Axis) :
    chi n δ (z + step i, c - (std n (cov δ s B) (z, i)).s) = ((chi n δ (z, c)).1, (chi n δ (z, c)).2 + YMR110x.e i) := by
  have hs : (std n (cov δ s B) (z, i)).s = if z i = -1 then s i else 0 := by
    change (if z i = -1 then cov δ s B i else 1).s = _
    split_ifs
    · exact cov_s i
    · rfl
  have c1 : ∀ (z : Site n) (c : C), (chi n δ (z, c)).1 = (δ c).1 := fun _ _ => rfl
  have c2 : ∀ (z : Site n) (c : C) (i : Fin 4), (chi n δ (z, c)).2 i = dmap n.val (k i) (z i) ((δ c).2 i) := fun _ _ _ => rfl
  refine Prod.ext ?_ (funext fun j => ?_)
  · rw [c1, c1, hs]
    split_ifs
    · exact (h1 c i).1
    · rw [sub_zero]
  · change (chi n δ (z + step i, c - (std n (cov δ s B) (z, i)).s)).2 j = (chi n δ (z, c)).2 j + YMR110x.e i j
    rw [c2, c2]
    by_cases hj : j = i
    · subst hj
      have e1 : (z + step j : Site n) j = z j + 1 := by simp
      have e2 : (YMR110x.e j : Box (LL n k)) j = 1 := by simp [YMR110x.e]
      have e3 : (δ (c - (std n (cov δ s B) (z, j)).s)).2 j = if z j = -1 then (δ c).2 j + 1 else (δ c).2 j := by
        rw [hs]
        split_ifs
        · rw [(h1 c j).2 j, if_pos rfl]
        · rw [sub_zero]
      rw [e1, e2, e3, dmap_step]
    · have e1 : (z + step i : Site n) j = z j := by simp [step, Pi.single_eq_of_ne hj]
      have e2 : (YMR110x.e i : Box (LL n k)) j = 0 := by simp [YMR110x.e, Pi.single_eq_of_ne hj]
      have e3 : (δ (c - (std n (cov δ s B) (z, i)).s)).2 j = (δ c).2 j := by
        rw [hs]
        split_ifs
        · exact digit h1 c hj
        · rw [sub_zero]
      rw [e1, e2, e3, add_zero]

/-! ### Fields on the cover -/

variable (n δ) in
/-- The field on the links and copies that belongs to a field on the cover. -/
def pull (V : P → Field (LL n k)) : Edge (Site n) → C → Q :=
  fun e c => V (chi n δ (e.1, c)).1 ((chi n δ (e.1, c)).2, e.2)

theorem pull_cont : Continuous (pull n δ) := by
  refine continuous_pi fun e => continuous_pi fun c => ?_
  unfold pull
  fun_prop

theorem pull_inj : Function.Injective (pull n δ) := by
  intro V W hVW
  funext p x
  obtain ⟨x, i⟩ := x
  have h1 := congrFun (congrFun hVW (((chi n δ).symm (p, x)).1, i)) ((chi n δ).symm (p, x)).2
  unfold pull at h1
  simp only [Prod.mk.eta, Equiv.apply_symm_apply] at h1
  exact h1

theorem pull_emb : MeasurableEmbedding (pull n δ) := (pull_cont.isClosedEmbedding pull_inj).measurableEmbedding

theorem pull_measure : MeasurePreserving (pull n δ) (Measure.pi fun _ : P => links (LL n k)) (nus C n) := by
  refine ⟨pull_cont.measurable, ?_⟩
  haveI hp : IsProbabilityMeasure ((Measure.pi fun _ : P => links (LL n k)).map (pull n δ)) :=
    Measure.isProbabilityMeasure_map pull_cont.measurable.aemeasurable
  haveI i1 : (links (LL n k)).IsMulLeftInvariant := by unfold YMR110x.links; infer_instance
  haveI i0 : (Measure.pi fun _ : P => links (LL n k)).IsMulLeftInvariant :=
    Measure.pi.isMulLeftInvariant (fun _ : P => links (LL n k))
  haveI i2 : (nu C).IsMulLeftInvariant := by unfold nu; infer_instance
  haveI i3 : (nus C n).IsMulLeftInvariant := by unfold nus; infer_instance
  haveI hinv : ((Measure.pi fun _ : P => links (LL n k)).map (pull n δ)).IsMulLeftInvariant := by
    refine ⟨fun g => ?_⟩
    let g' : P → Field (LL n k) := fun p y => g (((chi n δ).symm (p, y.1)).1, y.2) ((chi n δ).symm (p, y.1)).2
    have h1 : (fun u => g * u) ∘ pull n δ = pull n δ ∘ fun V => g' * V := by
      funext V e c
      simp only [Function.comp, pull, Pi.mul_apply, g', Prod.mk.eta, Equiv.symm_apply_apply]
    rw [Measure.map_map (measurable_const_mul g) pull_cont.measurable, h1,
      ← Measure.map_map pull_cont.measurable (measurable_const_mul g'), map_mul_left_eq_self]
  have a1 := Measure.haarMeasure_unique ((Measure.pi fun _ : P => links (LL n k)).map (pull n δ)) ⊤
  have a2 := Measure.haarMeasure_unique (nus C n) ⊤
  rw [show ((⊤ : TopologicalSpace.PositiveCompacts (Edge (Site n) → C → Q)) : Set (Edge (Site n) → C → Q)) = univ from rfl,
    measure_univ, one_smul] at a1 a2
  rw [a1, ← a2]

/-- The value of a plaquette of the group. -/
theorem cover_face (h1 : C1 δ s) (V : P → Field (LL n k)) (z : Site n) (i j : Axis) (hij : i ≠ j) :
    travel (Conf (std n (cov δ s B)) (pull n δ V)) z (square i j) =
      Phi (fun c => cen (if z i = -1 ∧ z j = -1 then corner (cov δ s B) c i j else 0) *
        plaq (V (chi n δ (z, c)).1) (chi n δ (z, c)).2 i j) 1 := by
  set U := Conf (std n (cov δ s B)) (pull n δ V) with hU
  have ht : travel U z (square i j) = U (z, i) * U (z + step i, j) * (U (z, j) * U (z + step j, i))⁻¹ := by
    simp only [square, travel, Step.pos_read, Step.neg_read, Step.vec_pos, Step.vec_neg, mul_one, mul_inv_rev]
    have e1 : z + step i + step j + -step i = z + step j := by abel
    have e3 : z + step i + step j - step i = z + step j := by abel
    have e4 : z + step j - step j = z := by abel
    simp only [e1, e3, e4, mul_assoc]
  have si : std n (cov δ s B) (z + step j, i) = std n (cov δ s B) (z, i) := by
    unfold std; simp [step, Pi.single_eq_of_ne hij]
  have sj : std n (cov δ s B) (z + step i, j) = std n (cov δ s B) (z, j) := by
    unfold std; simp [step, Pi.single_eq_of_ne hij.symm]
  have hsi : std n (cov δ s B) (z, i) = if z i = -1 then cov δ s B i else 1 := rfl
  have hsj : std n (cov δ s B) (z, j) = if z j = -1 then cov δ s B j else 1 := rfl
  have hc : std n (cov δ s B) (z, i) * std n (cov δ s B) (z, j) = std n (cov δ s B) (z, j) * std n (cov δ s B) (z, i) := by
    rw [hsi, hsj]
    split_ifs
    · exact cov_comm h1 i j
    · rw [mul_one, one_mul]
    · rw [mul_one, one_mul]
    · rfl
  rw [ht, mul_inv_eq_iff_eq_mul]
  change Phi _ (std n (cov δ s B) (z, i)) * Phi _ (std n (cov δ s B) (z + step i, j)) =
    Phi _ 1 * (Phi _ (std n (cov δ s B) (z, j)) * Phi _ (std n (cov δ s B) (z + step j, i)))
  rw [si, sj, Phi_mul, Phi_mul, Phi_mul, one_mul, hc]
  congr 1
  funext c
  simp only [star2, om_one_left, cen_zero, one_mul, one_s, sub_zero, pull]
  rw [chi_step h1, chi_step h1]
  simp only
  have hsign : om (std n (cov δ s B) (z, i)) (std n (cov δ s B) (z, j)) c =
      (if z i = -1 ∧ z j = -1 then corner (cov δ s B) c i j else 0) +
        om (std n (cov δ s B) (z, j)) (std n (cov δ s B) (z, i)) c := by
    have two : ∀ a : ZMod 2, a + a = 0 := by decide
    rw [hsi, hsj]
    by_cases hi : z i = -1 <;> by_cases hj : z j = -1
    · simp only [hi, hj, and_self, if_true]
      unfold corner
      rw [add_assoc, two, add_zero]
    · simp only [hi, hj, and_false, if_true, if_false, om_one_left, om_one_right, add_zero]
    · simp only [hi, hj, false_and, if_true, if_false, om_one_left, om_one_right, add_zero]
    · simp only [hi, hj, false_and, if_false, om_one_left, add_zero]
  have key : ∀ (a r t : ZMod 2) (x y x' y' : Q), a = t + r →
      cen a * x * y = cen t * (x * y * x'⁻¹ * y'⁻¹) * (cen r * y' * x') := by
    intro a r t x y x' y' h
    have e1 : ∀ w : Q, w * cen r = cen r * w := fun w => (cen_comm r w).symm
    rw [h, cen_add]
    calc cen t * cen r * x * y = cen t * (cen r * (x * y * x'⁻¹ * y'⁻¹)) * (y' * x') := by group
      _ = cen t * ((x * y * x'⁻¹ * y'⁻¹) * cen r) * (y' * x') := by rw [e1]
      _ = _ := by simp only [mul_assoc]
  exact key _ _ _ _ _ _ _ hsign

/-- **The energy** in the sector is the mean over all copies of the SU(2) actions on the components of the cover. -/
theorem cover_energy (h1 : C1 δ s) (h3 : C3 δ) (V : P → Field (LL n k)) :
    energy (Conf (std n (cov δ s B)) (pull n δ V)) = (∑ p, action (cls (B p)) (V p)) / Fintype.card C := by
  let f (y : P × Box (LL n k)) (i j : Axis) : ℝ := 1 - sign (cls (B y.1)) y.2 i j * a0 (plaq (V y.1) y.2 i j)
  have e1 : ∀ (z : Site n) (q : PlaqAxes), (pairGroup C).price (faceValue (Conf (std n (cov δ s B)) (pull n δ V)) (z, q)) =
      (∑ c, f (chi n δ (z, c)) q.1.1 q.1.2) / Fintype.card C := by
    rintro z ⟨⟨i, j⟩, hij⟩
    change (pairGroup C).price (travel (Conf (std n (cov δ s B)) (pull n δ V)) z (square i j)) = _
    rw [cover_face h1 V z i j (ne_of_lt hij), price_Phi, if_pos rfl]
    congr 1
    refine Finset.sum_congr rfl fun c _ => ?_
    rw [a0_cen, cov_sign h1 h3 z c i j hij]
    rfl
  unfold energy
  rw [Fintype.sum_prod_type]
  simp only [e1, ← Finset.sum_div]
  congr 1
  rw [Finset.sum_comm]
  have e2 : ∀ q : PlaqAxes, ∑ z : Site n, ∑ c, f (chi n δ (z, c)) q.1.1 q.1.2 = ∑ p, ∑ x, f (p, x) q.1.1 q.1.2 := by
    intro q
    rw [← Fintype.sum_prod_type' (f := fun z c => f (chi n δ (z, c)) q.1.1 q.1.2),
      ← Fintype.sum_prod_type' (f := fun p x => f (p, x) q.1.1 q.1.2)]
    exact (chi n δ).sum_comp fun y => f y q.1.1 q.1.2
  simp only [e2]
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun p _ => ?_
  rw [Finset.sum_comm]
  unfold YMR110x.action
  exact Finset.sum_congr rfl fun x _ => sum_axes fun i j => f (p, x) i j

/-- The integral of a gauge invariant function over the sector, as an integral over the fields on the cover. -/
theorem cover_integral (h1 : C1 δ s) {F : Config (pairGroup C) n → ℝ} (hF : Integrable F (prior (pairGroup C) n))
    (hg : ∀ t U, F (Lattice.gauge t U) = F U) :
    (∫ U in Good (comp C) n {cov δ s B}, F U ∂prior (pairGroup C) n) =
      KK C n * ∫ V, F (Conf (std n (cov δ s B)) (pull n δ V)) ∂Measure.pi fun _ : P => links (LL n k) := by
  rw [sector_formula hF hg (cov_comm h1)]
  congr 1
  exact ((pull_measure (δ := δ)).integral_comp pull_emb fun u => F (Conf (std n (cov δ s B)) u)).symm

/-- **The weight of the sector**: a product over the components of the cover, each in its own class. -/
theorem cover_formula (h1 : C1 δ s) (h3 : C3 δ) (β : ℝ) :
    (∫ U in Good (comp C) n {cov δ s B}, bare β U ∂prior (pairGroup C) n) =
      KK C n * ∏ p, Z (LL n k) (cls (B p)) (β / Fintype.card C) := by
  rw [cover_integral h1 (bare_integrable β) fun t U => bare_gauge β U t]
  congr 1
  have e : ∀ V : P → Field (LL n k), bare β (Conf (std n (cov δ s B)) (pull n δ V)) =
      ∏ p, Real.exp (-(β / Fintype.card C) * action (cls (B p)) (V p)) := by
    intro V
    unfold bare
    rw [cover_energy h1 h3, ← Real.exp_sum, ← Finset.mul_sum]
    congr 1; ring
  rw [integral_congr_ae (Filter.Eventually.of_forall e)]
  exact integral_fintype_prod_eq_prod fun (p : P) (V : Field (LL n k)) =>
    Real.exp (-(β / Fintype.card C) * action (cls (B p)) V)

/-! ### No translations: every copy is a component -/

/-- One sheet in every direction. -/
def k1 : Fin 4 → ℕ := fun _ => 1
instance (i : Fin 4) : NeZero (k1 i) := ⟨one_ne_zero⟩

theorem ones1 (i : Fin 4) (a b : ZMod (k1 i)) : a = b := Subsingleton.elim (α := Fin 1) a b

variable (C) in
def d1 : C ≃ C × (∀ i, ZMod (k1 i)) where
  toFun c := (c, fun _ => 0)
  invFun p := p.1
  left_inv _ := rfl
  right_inv p := Prod.ext rfl (funext fun i => ones1 i _ _)

theorem c1_1 : C1 (d1 C) (fun _ => 0) := fun c i => ⟨by rw [sub_zero], fun j => ones1 j _ _⟩
theorem c3_1 : C3 (d1 C) := fun _ => ⟨ones1 2 _ _, ones1 3 _ _⟩

/-- Without translations the holonomies are the products of the pairs of the copies in `A`, and `q₃`, `q₄`. -/
theorem cov_pat (A : C → ZMod 2) : cov (d1 C) (fun _ => 0) A = pat A := by
  have h : ∀ (c : C) (i : Fin 4), (d1 C c).2 i = -1 := fun c i => ones1 i _ _
  have e0 : cov (d1 C) (fun _ => 0) A 0 = pat A 0 := by
    change (⟨0, fun c => if (d1 C c).2 0 = -1 then A (d1 C c).1 else 0, 0, 0, 0⟩ : Lab C) = ⟨0, A, 0, 0, 0⟩
    exact congrArg (fun f => (⟨0, f, 0, 0, 0⟩ : Lab C)) (funext fun c => if_pos (h c 0))
  have e1 : cov (d1 C) (fun _ => 0) A 1 = pat A 1 := by
    change (⟨0, 0, fun c => if (d1 C c).2 1 = -1 then A (d1 C c).1 else 0, 0, 0⟩ : Lab C) = ⟨0, 0, A, 0, 0⟩
    exact congrArg (fun f => (⟨0, 0, f, 0, 0⟩ : Lab C)) (funext fun c => if_pos (h c 1))
  funext i
  fin_cases i
  · exact e0
  · exact e1
  · rfl
  · rfl

/-- **Every pattern of twists.**  For every set `A` of copies the holonomies `pat A` give independent copies, those in `A` in
class b and all others in class a. -/
theorem pat_formula (A : C → ZMod 2) (n : Side) (β : ℝ) :
    (∫ U in Good (comp C) n {pat A}, bare β U ∂prior (pairGroup C) n) =
      KK C n * ∏ c, Z (LL n k1) (cls (A c)) (β / Fintype.card C) := by
  rw [← cov_pat A]
  exact cover_formula c1_1 c3_1 β
end YM.Pairs
#print axioms YM.Pairs.cover_integral
#print axioms YM.Pairs.cover_formula
#print axioms YM.Pairs.pat_formula
