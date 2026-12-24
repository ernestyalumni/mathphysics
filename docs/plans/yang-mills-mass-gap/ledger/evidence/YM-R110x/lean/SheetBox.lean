import SheetCover
/-!
# YM-R110x, Proposition 4

`cover_energy`, `cover_formula`: the weight of a sector whose cover is given by finite data (`SheetCover.lean`).

`prop4_D`, `prop4_B`, `prop4_b`: for the group `sheetGroup` on the cube with `n` sites per side, at the coupling `β`, with one
constant `KK n > 0`:

    weight of the holonomies (S, T, q₃, q₄)      =  KK n * Z_a (6n, 6n; n, n),
    weight of the holonomies (S², T, q₃, q₄)     =  KK n * Z_a (3n, 6n; n, n)²,
    weight of the holonomies (S² q₁, T, q₃, q₄)  =  KK n * Z_b (3n, 6n; n, n)²,

where `Z_a`, `Z_b` are the SU(2) partition functions of the class a and b at the coupling `β/36`.
-/
set_option autoImplicit false
noncomputable section
namespace YM.Sheets
open MeasureTheory Set Lattice Wilson Sectors
open YMR110x (haar a0 Box Field plaq sign action links Z)
open scoped BigOperators

section Cover
variable {n : Side} {P : Type} [Fintype P] {k : Fin 4 → ℕ} [∀ i, NeZero (k i)]
variable {δ : Copy ≃ P × (∀ i, ZMod (k i))} {φ : Copy → Axis → ZMod 2} {h : Axis → Comp} {b : Bool}

omit [Fintype P] in
theorem cover_sign (h2 : C2 δ φ h b) (z : Site n) (c : Copy) (i j : Axis) (hij : i < j) :
    sg (if z i = -1 ∧ z j = -1 then corner φ h c i j else 0) = sign b (chi n δ (z, c)).2 i j := by
  have hx : ∀ i, (chi n δ (z, c)).2 i = -1 ↔ z i = -1 ∧ (δ c).2 i = -1 := fun i => by rw [chi_snd]; exact dmap_neg _ _
  have h3 := h2 c i j hij
  unfold YMR110x.sign
  by_cases hz : z i = -1 ∧ z j = -1
  · rw [if_pos hz]
    by_cases hc : corner φ h c i j = 1
    · rw [hc, sg_one, if_pos]
      rcases h3.1 hc with ⟨rfl, rfl, a, a'⟩ | ⟨hb, rfl, rfl, a, a'⟩
      · exact Or.inl ⟨rfl, rfl, (hx 2).2 ⟨hz.1, a⟩, (hx 3).2 ⟨hz.2, a'⟩⟩
      · exact Or.inr ⟨hb, rfl, rfl, (hx 0).2 ⟨hz.1, a⟩, (hx 1).2 ⟨hz.2, a'⟩⟩
    · have hc0 : corner φ h c i j = 0 := (two_cases _).resolve_right hc
      rw [hc0, sg_zero, if_neg]
      rintro (⟨rfl, rfl, a, a'⟩ | ⟨hb, rfl, rfl, a, a'⟩)
      · exact hc (h3.2 (Or.inl ⟨rfl, rfl, ((hx 2).1 a).2, ((hx 3).1 a').2⟩))
      · exact hc (h3.2 (Or.inr ⟨hb, rfl, rfl, ((hx 0).1 a).2, ((hx 1).1 a').2⟩))
  · rw [if_neg hz, sg_zero, if_neg]
    rintro (⟨rfl, rfl, a, a'⟩ | ⟨hb, rfl, rfl, a, a'⟩)
    · exact hz ⟨((hx 2).1 a).1, ((hx 3).1 a').1⟩
    · exact hz ⟨((hx 0).1 a).1, ((hx 1).1 a').1⟩

theorem sum_axes (g : Axis → Axis → ℝ) : ∑ q : PlaqAxes, g q.1.1 q.1.2 = ∑ i, ∑ j, if i < j then g i j else 0 := by
  rw [← Fintype.sum_prod_type' (f := fun i j => if i < j then g i j else 0), ← Finset.sum_filter]
  exact (Finset.sum_subtype (Finset.univ.filter fun x : Axis × Axis => x.1 < x.2) (by simp) fun x => g x.1 x.2).symm

/-- The energy of the group is 1/36 of the sum of the SU(2) actions on the components of the cover. -/
theorem cover_energy (h1 : C1 δ h) (h2 : C2 δ φ h b) (V : P → Field (LL n k)) :
    energy (Conf (std n h) (pull δ φ V)) = (1/36) * ∑ p, action b (V p) := by
  let f (y : P × Box (LL n k)) (i j : Axis) : ℝ := 1 - sign b y.2 i j * a0 (plaq (V y.1) y.2 i j)
  have e1 : ∀ (z : Site n) (q : PlaqAxes), sheetGroup.price (faceValue (Conf (std n h) (pull δ φ V)) (z, q)) =
      (1/36) * ∑ c, f (chi n δ (z, c)) q.1.1 q.1.2 := by
    rintro z ⟨⟨i, j⟩, hij⟩
    change sheetGroup.price (travel (Conf (std n h) (pull δ φ V)) z (square i j)) = _
    rw [cover_face h1 V z i j (ne_of_lt hij), price_Phi, if_pos rfl]
    congr 1
    refine Finset.sum_congr rfl fun c _ => ?_
    rw [a0_cen, cover_sign h2 z c i j hij]
  unfold energy
  rw [Fintype.sum_prod_type]
  simp only [e1]
  rw [Finset.sum_comm]
  simp only [← Finset.mul_sum]
  congr 1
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

/-- The integral of a gauge invariant function over a sector, as an integral over the fields on the cover. -/
theorem cover_integral {F : Config sheetGroup n → ℝ} (hF : Integrable F (prior sheetGroup n))
    (hg : ∀ t U, F (Lattice.gauge t U) = F U) :
    (∫ U in Good comp n {hh h}, F U ∂prior sheetGroup n) =
      KK n * ∫ V, F (Conf (std n h) (pull δ φ V)) ∂Measure.pi fun _ : P => links (LL n k) := by
  rw [sector_formula hF hg]
  congr 1
  exact ((pull_measure (δ := δ) (φ := φ)).integral_comp pull_emb fun u => F (Conf (std n h) u)).symm

theorem cover_formula (h1 : C1 δ h) (h2 : C2 δ φ h b) (β : ℝ) :
    (∫ U in Good comp n {hh h}, bare β U ∂prior sheetGroup n) = KK n * Z (LL n k) b (β/36) ^ Fintype.card P := by
  rw [cover_integral (δ := δ) (φ := φ) (bare_integrable β) fun t U => bare_gauge β U t]
  congr 1
  have e : ∀ V : P → Field (LL n k), bare β (Conf (std n h) (pull δ φ V)) = ∏ p, Real.exp (-(β/36) * action b (V p)) := by
    intro V
    unfold bare
    rw [cover_energy h1 h2, ← Real.exp_sum, ← Finset.mul_sum]
    congr 1; ring
  rw [integral_congr_ae (Filter.Eventually.of_forall e)]
  exact integral_fintype_prod_eq_pow fun V : Field (LL n k) => Real.exp (-(β/36) * action b V)
end Cover

/-! ### The three sectors -/

/-- The sides of the boxes, in units of the side of the cube. -/
def kD : Fin 4 → ℕ | 0 => 6 | 1 => 6 | 2 => 1 | 3 => 1
def kB : Fin 4 → ℕ | 0 => 3 | 1 => 6 | 2 => 1 | 3 => 1
instance (i : Fin 4) : NeZero (kD i) := ⟨by revert i; decide⟩
instance (i : Fin 4) : NeZero (kB i) := ⟨by revert i; decide⟩

/-- The holonomies (S, T, q₃, q₄), (S², T, q₃, q₄), (S² q₁, T, q₃, q₄). -/
def hD : Axis → Comp | 0 => (1, 0, 0, 0, 0) | 1 => (0, 1, 0, 0, 0) | 2 => (0, 0, 0, 1, 0) | 3 => (0, 0, 0, 0, 1)
def hB : Axis → Comp | 0 => (2, 0, 0, 0, 0) | 1 => (0, 1, 0, 0, 0) | 2 => (0, 0, 0, 1, 0) | 3 => (0, 0, 0, 0, 1)
def hb : Axis → Comp | 0 => (2, 0, 1, 0, 0) | 1 => (0, 1, 0, 0, 0) | 2 => (0, 0, 0, 1, 0) | 3 => (0, 0, 0, 0, 1)

theorem ones (a b : ZMod 1) : a = b := Subsingleton.elim (α := Fin 1) a b

def neg6 (a : ZMod 6) : ZMod 6 := -a
def sub6 (a : ZMod 6) : ZMod 6 := -1 - a

/-- For (S, T, q₃, q₄) the cover is connected. -/
def dD : Copy ≃ Unit × (∀ i, ZMod (kD i)) where
  toFun c := ((), fun | 0 => neg6 c.1 | 1 => sub6 c.2 | 2 => (0 : ZMod 1) | 3 => (0 : ZMod 1))
  invFun p := (neg6 (p.2 0), sub6 (p.2 1))
  left_inv c := Prod.ext (neg_neg c.1) (sub_sub_cancel (-1) c.2)
  right_inv p := by
    refine Prod.ext rfl (funext fun i => ?_)
    match i with
    | 0 => exact neg_neg (G := ZMod 6) (p.2 0)
    | 1 => exact sub_sub_cancel (G := ZMod 6) (-1) (p.2 1)
    | 2 => exact ones _ _
    | 3 => exact ones _ _

/-- `c = p - 2 d`. -/
def split6 : ZMod 6 ≃ ZMod 2 × ZMod 3 where
  toFun c := ((c.val : ZMod 2), ((c.val + 2 * (c.val % 2) : ℕ) : ZMod 3))
  invFun p := (p.1.val : ZMod 6) - 2 * (p.2.val : ZMod 6)
  left_inv := by unfold Function.LeftInverse; decide
  right_inv := by unfold Function.RightInverse Function.LeftInverse; decide

/-- For the other two holonomies it has two components: `c₁` even or odd. -/
def dB : Copy ≃ ZMod 2 × (∀ i, ZMod (kB i)) where
  toFun c := ((split6 c.1).1, fun | 0 => ((split6 c.1).2 : ZMod 3) | 1 => sub6 c.2 | 2 => (0 : ZMod 1) | 3 => (0 : ZMod 1))
  invFun p := (split6.symm (p.1, (p.2 0 : ZMod 3)), sub6 (p.2 1))
  left_inv c := Prod.ext (split6.symm_apply_apply c.1) (sub_sub_cancel (-1) c.2)
  right_inv p := by
    refine Prod.ext (by simp) (funext fun i => ?_)
    match i with
    | 0 => exact congrArg Prod.snd (split6.apply_symm_apply (p.1, (p.2 0 : ZMod 3)))
    | 1 => exact sub_sub_cancel (G := ZMod 6) (-1) (p.2 1)
    | 2 => exact ones _ _
    | 3 => exact ones _ _

/-- The links whose sign is changed: they move the three stacks of the class b to one stack. -/
def fb (c : Copy) (i : Axis) : ZMod 2 := if i = 1 ∧ c.2 = 0 ∧ (split6 c.1).2 = 1 then 1 else 0

theorem c1_D : C1 dD hD := by unfold C1; decide +kernel
theorem c1_B : C1 dB hB := by unfold C1; decide +kernel
theorem c1_b : C1 dB hb := by unfold C1; decide +kernel
theorem c2_D : C2 dD 0 hD false := by unfold C2; decide +kernel
theorem c2_B : C2 dB 0 hB false := by unfold C2; decide +kernel
theorem c2_b : C2 dB fb hb true := by unfold C2; decide +kernel

variable (n : Side) (β : ℝ)

theorem prop4_D : (∫ U in Good comp n {hh hD}, bare β U ∂prior sheetGroup n) = KK n * Z (LL n kD) false (β/36) := by
  rw [cover_formula c1_D c2_D]; simp

theorem prop4_B : (∫ U in Good comp n {hh hB}, bare β U ∂prior sheetGroup n) = KK n * Z (LL n kB) false (β/36) ^ 2 := by
  rw [cover_formula c1_B c2_B]; simp [ZMod.card]

theorem prop4_b : (∫ U in Good comp n {hh hb}, bare β U ∂prior sheetGroup n) = KK n * Z (LL n kB) true (β/36) ^ 2 := by
  rw [cover_formula c1_b c2_b]; simp [ZMod.card]
end YM.Sheets
#print axioms YM.Sheets.prop4_D
#print axioms YM.Sheets.prop4_B
#print axioms YM.Sheets.prop4_b
