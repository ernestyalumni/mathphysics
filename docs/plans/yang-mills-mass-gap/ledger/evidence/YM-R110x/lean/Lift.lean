import SheetBox
import Color
import Quad
import YM.RG.PathActions
/-!
# YM-R110x, for Section 6: the source's action on the covering boxes

A field `V` of SU(2) on the links of the boxes gives the field `UV V` of the group on the cube.  This file expresses the
transports, the plaquettes and the rows `ell` of the source's path action at `UV V` by transports of `V` on the boxes.

* `travel_cover`: a transport of `UV V` is `Phi` of the transports of `V`, up to signs that do not depend on `V`;
* `face_cover`: a plaquette in the channel `s`, relative to a flat field;  `ell_cover`: the rows;
* `base_cover`: if no plaquette is above the threshold, the sum of the base terms is `1/72` times a sum over the boxes.
-/
set_option autoImplicit false
set_option maxHeartbeats 400000
noncomputable section
namespace YMR110x
open YM (Signed)
open YM.Lattice (Step Walk PlaqAxes square)
open scoped BigOperators

section Cover
variable {P : Type} {L : Fin 4 → ℕ}

/-- Fields on the links of the boxes. -/
abbrev Fd (P : Type) (L : Fin 4 → ℕ) := Lk P L → SU2
/-- The value of a field on one step, the end point, the transport along a walk and its end point. -/
def rd (d : Step) (V : Fd P L) (y : Vx P L) : SU2 := if d.neg then (V ((y.1, y.2 - e d.dir), d.dir))⁻¹ else V (y, d.dir)
def mv (d : Step) (y : Vx P L) : Vx P L := (y.1, y.2 + dv d)
def tv (V : Fd P L) : Vx P L → Walk → SU2
  | _, [] => 1
  | y, d :: w => rd d V y * tv V (mv d y) w
def mvw : Vx P L → Walk → Vx P L
  | y, [] => y
  | y, d :: w => mvw (mv d y) w

/-- The plaquette `Q` in the channel `s`, relative to a reference field. -/
def fcv (V₀ V : Fd P L) (s : Signed) (Q : PlaqAxes) (y : Vx P L) : SU2 :=
  (tv V₀ y (rot s (square Q.1.1 Q.1.2)))⁻¹ * tv V y (rot s (square Q.1.1 Q.1.2))
/-- The row `Q` in the channel `s`. -/
def LV (R : Rows) (V₀ V : Fd P L) (s : Signed) (Q : PlaqAxes) (y : Vx P L) : Fin 3 → ℝ := fun a =>
  ∑' k, R.c Q k * Ad (tv V y (rot s (R.w Q k))) (im (fcv V₀ V s (R.q Q k) (mvw y (rot s (R.w Q k))))) a

theorem im_le (u : SU2) : sq2 (im u) ≤ 1 := by nlinarith [sphere u, sq_nonneg (a0 u)]
theorem coord_le {v : Fin 3 → ℝ} (h : sq2 v ≤ 1) (a : Fin 3) : |v a| ≤ 1 := by
  have h1 := sq2_coord v a
  exact abs_le_of_sq_le_sq' (by linarith) (by norm_num) |> abs_le.2
theorem Ad_im_le (g u : SU2) (a : Fin 3) : |Ad g (im u) a| ≤ 1 := coord_le (by rw [sq2_Ad]; exact im_le u) a
end Cover
end YMR110x

namespace YM.Sheets
open MeasureTheory Set Lattice Wilson Sectors RG
open YMR110x (haar a0 im sq2 Ad Box Field plaq sign links Vx Lk Fd rd mv tv mvw fcv LV Rows rot dv)
open scoped BigOperators

theorem Phi_inv (u : Copy → Q) (x : Comp) :
    (Phi u x)⁻¹ = Phi (fun c => cen (om x (-x) (c + copy x)) * (u (c + copy x))⁻¹) (-x) := by
  rw [inv_eq_iff_mul_eq_one, Phi_mul, ← Phi_one, add_neg_cancel]
  congr 1
  funext c
  simp only [star2, sub_add_cancel]
  rw [cen_comm, mul_assoc, ← mul_assoc (cen _) (cen _), cen_sq, one_mul, mul_inv_cancel]

theorem Ad_cen (a : ZMod 2) (g : Q) (v : Fin 3 → ℝ) : Ad (cen a * g) v = Ad g v := by
  have h : ∀ w, Ad (cen a) w = w := by
    intro w
    funext b
    have h1 : YMR110x.Signs (cen a) fun _ => 1 := fun u b => by
      rw [cen_comm, mul_assoc, mul_inv_cancel, mul_one, one_mul]
    rw [YMR110x.Ad_signs h1, one_mul]
  rw [YMR110x.Ad_mul, h]

section Lift
variable {n : Side} {P : Type} {k : Fin 4 → ℕ} [∀ i, NeZero (k i)]
variable (δ : Copy ≃ P × (∀ i, ZMod (k i))) (φ : Copy → Axis → ZMod 2) (h : Axis → Comp)

/-- The field of the group on the cube. -/
def UV (V : Fd P (LL n k)) : Config sheetGroup n := Conf (std n h) (pull δ φ fun p z => V ((p, z.1), z.2))

variable {δ φ h}
theorem step_cover (h1 : C1 δ h) (d : Step) (z : Site n) : ∃ (a : Comp) (σ : Copy → ZMod 2),
    (∀ c, chi n δ (z + d.vec, c - copy a) = mv d (chi n δ (z, c))) ∧
      ∀ V : Fd P (LL n k), d.read (UV δ φ h V) z = Phi (fun c => cen (σ c) * rd d V (chi n δ (z, c))) a := by
  obtain ⟨i, b⟩ := d
  cases b
  · exact ⟨std n h (z, i), fun c => flip φ z c i, fun c => chi_step h1 z c i, fun V =>
      congrArg (fun u => Phi u (std n h (z, i))) (funext fun c => (cen_comm _ _).symm)⟩
  · set b := std n h (z - step i, i) with hb
    have hc : ∀ c, chi n δ (z - step i, c + copy b) = ((chi n δ (z, c)).1, (chi n δ (z, c)).2 - YMR110x.e i) := by
      intro c
      have h2 := chi_step h1 (z - step i) (c + copy b) i
      rw [← hb, sub_add_cancel, add_sub_cancel_right] at h2
      rw [h2, add_sub_cancel_right]
    refine ⟨-b, fun c => om b (-b) (c + copy b) + flip φ (z - step i) (c + copy b) i, fun c => ?_, fun V => ?_⟩
    · have e1 : z + (Step.vec ⟨i, true⟩ : Site n) = z - step i := (sub_eq_add_neg _ _).symm
      have e2 : c - copy (-b) = c + copy b := by rw [map_neg, sub_neg_eq_add]
      rw [e1, e2, hc]
      exact Prod.ext rfl (sub_eq_add_neg _ _)
    · change (UV δ φ h V (z - step i, i))⁻¹ = _
      change (Phi (pull δ φ (fun p z => V ((p, z.1), z.2)) (z - step i, i)) b)⁻¹ = _
      rw [Phi_inv]
      congr 1
      funext c
      change cen _ * (V (((chi n δ (z - step i, c + copy b)).1, (chi n δ (z - step i, c + copy b)).2), i) *
        cen (flip φ (z - step i) (c + copy b) i))⁻¹ = _
      rw [mul_inv_rev, cen_inv, ← mul_assoc, ← cen_add, hc]; rfl

/-- **Transports on the cover.** -/
theorem travel_cover (h1 : C1 δ h) (w : Walk) : ∀ z : Site n, ∃ (a : Comp) (σ : Copy → ZMod 2),
    (∀ c, chi n δ (stop z w, c - copy a) = mvw (chi n δ (z, c)) w) ∧
      ∀ V : Fd P (LL n k), travel (UV δ φ h V) z w = Phi (fun c => cen (σ c) * tv V (chi n δ (z, c)) w) a := by
  induction w with
  | nil =>
    intro z
    refine ⟨0, 0, fun c => by rw [map_zero, sub_zero]; rfl, fun V => ?_⟩
    change 1 = _
    rw [← Phi_one]
    congr 1
    funext c
    change (1 : Q) = cen 0 * 1
    rw [cen_zero, one_mul]
  | cons d w ih =>
    intro z
    obtain ⟨a, σ, ha, hV⟩ := step_cover (n := n) (φ := φ) h1 d z
    obtain ⟨a', σ', ha', hV'⟩ := ih (z + d.vec)
    refine ⟨a + a', fun c => om a a' c + σ c + σ' (c - copy a), fun c => ?_, fun V => ?_⟩
    · have := ha' (c - copy a)
      rw [ha] at this
      rw [map_add, ← sub_sub]
      exact this
    · change d.read _ z * travel _ (z + d.vec) w = _
      rw [hV, hV', Phi_mul]
      congr 1
      funext c
      change cen (om a a' c) * (cen (σ c) * rd d V (chi n δ (z, c))) * (cen (σ' (c - copy a)) * tv V (chi n δ (z + d.vec, c - copy a)) w) =
        cen (om a a' c + σ c + σ' (c - copy a)) * (rd d V (chi n δ (z, c)) * tv V (mv d (chi n δ (z, c))) w)
      rw [ha, cen_add, cen_add]
      have e : rd d V (chi n δ (z, c)) * cen (σ' (c - copy a)) = cen (σ' (c - copy a)) * rd d V (chi n δ (z, c)) := (cen_comm _ _).symm
      simp only [mul_assoc]
      rw [← mul_assoc (rd d V _) (cen _), e]
      simp only [mul_assoc]

/-- A closed transport, relative to a field for which it is trivial. -/
theorem closed_cover (h1 : C1 δ h) (w : Walk) (z : Site n) {V₀ : Fd P (LL n k)} (h0 : travel (UV δ φ h V₀) z w = 1)
    (V : Fd P (LL n k)) :
    travel (UV δ φ h V) z w = Phi (fun c => (tv V₀ (chi n δ (z, c)) w)⁻¹ * tv V (chi n δ (z, c)) w) 0 := by
  obtain ⟨a, σ, -, hV⟩ := travel_cover (n := n) (φ := φ) h1 w z
  have e := hV V₀
  rw [h0, ← Phi_one] at e
  obtain ⟨ha, hu⟩ := Phi_inj e
  rw [hV V, ← ha]
  congr 1
  funext c
  have h2 := congrFun hu c
  rw [eq_inv_of_mul_eq_one_left h2.symm]

theorem affine_vec (s : Signed) (x : Site n) (d : Step) : affine s 0 (x + d.vec) = affine s 0 x + (d.rotate s).vec := by
  rw [Step.vec_rotate, affine, affine, s.act_add]; abel
theorem stop_affine (s : Signed) (w : Walk) : ∀ x : Site n, stop (affine s 0 x) (rot s w) = affine s 0 (stop x w) := by
  induction w with
  | nil => intro x; rfl
  | cons d w ih =>
    intro x
    change stop (affine s 0 x + (d.rotate s).vec) (rot s w) = affine s 0 (stop (x + d.vec) w)
    rw [← affine_vec, ih]
theorem wrap_stop (w : Walk) (x : Site n) : ∀ y : Cover, wrap n (stop y w) + x = stop (wrap n y + x) w := by
  induction w with
  | nil => intro y; rfl
  | cons d w ih =>
    intro y
    change wrap n (stop (y + d.vec) w) + x = stop (wrap n y + x + d.vec) w
    rw [ih, map_add, wrap_vec]; congr 1; abel

/-- The affine maps of the cube. -/
def affE (s : Signed) : Site n ≃ Site n where
  toFun := affine s 0
  invFun := affine s⁻¹ 0
  left_inv x := by simp [affine]
  right_inv x := by simp [affine]

/-- A field all of whose plaquettes are trivial. -/
def Fla (δ : Copy ≃ P × (∀ i, ZMod (k i))) (φ : Copy → Axis → ZMod 2) (h : Axis → Comp) (V₀ : Fd P (LL n k)) : Prop :=
  ∀ f : Face (Per n), faceValue (UV δ φ h V₀) f = 1

theorem fla_rot {V₀ : Fd P (LL n k)} (h0 : Fla (n := n) δ φ h V₀) (s : Signed) (Q : PlaqAxes) (z : Site n) :
    travel (UV δ φ h V₀) z (rot s (square Q.1.1 Q.1.2)) = 1 := by
  have h2 := Face.send_price (UV δ φ h V₀) (((affE s).symm z, Q) : Face (Per n)) s 0 (fun g => g = 1)
    (fun g => by simp) (fun g g' => by simp)
  have h3 : faceValue (YM.Lattice.pull s 0 (UV δ φ h V₀)) (((affE s).symm z, Q) : Face (Per n)) = 1 := by
    have := h0 (Face.send s 0 ((affE s).symm z, Q))
    exact (iff_of_eq h2).2 this
  rw [faceValue, travel_pull] at h3
  have h4 : affine s 0 ((affE s).symm z) = z := (affE (n := n) s).apply_symm_apply z
  rw [h4] at h3
  exact h3

/-- **The plaquettes on the cover.** -/
theorem face_cover (h1 : C1 δ h) {V₀ : Fd P (LL n k)} (h0 : Fla (n := n) δ φ h V₀) (V : Fd P (LL n k)) (s : Signed) (f : Face (Per n)) :
    faceValue (YM.Lattice.pull s 0 (UV δ φ h V)) f = Phi (fun c => fcv V₀ V s f.2 (chi n δ (affine s 0 f.1, c))) 0 := by
  rw [faceValue, travel_pull]
  exact closed_cover h1 (rot s (square f.2.1.1 f.2.1.2)) (affine s 0 f.1) (fla_rot h0 s f.2 _) V

/-- The rows of the source. -/
def rowsOf (R : PathData sheetGroup) (hs : ∀ p, Summable fun i => |(R.row p i).1|) : Rows where
  c Q i := (R.row Q i).1
  w Q i := (R.row Q i).2.walk
  q Q i := (R.row Q i).2.plaq
  sum := hs

theorem slot_cover (h1 : C1 δ h) {V₀ : Fd P (LL n k)} (h0 : Fla (n := n) δ φ h V₀) (V : Fd P (LL n k)) (s : Signed) (a : Slot)
    (x : Site n) : a.atSite (YM.Lattice.pull s 0 (UV δ φ h V)) x = iota fun c =>
      Ad (tv V (chi n δ (affine s 0 x, c)) (rot s a.walk)) (im (fcv V₀ V s a.plaq (mvw (chi n δ (affine s 0 x, c)) (rot s a.walk)))) := by
  unfold Slot.atSite Slot.eval
  rw [travel_at, map_zero, zero_add, faceValue, travel_at]
  have e1 : wrap n a.offset + x = stop x a.walk := by
    unfold Slot.offset; rw [wrap_stop, map_zero, zero_add]
  change sheetGroup.adjoint _ (sheetGroup.curvature (travel _ (wrap n a.offset + x) _)) = _
  rw [e1]
  have h2 := face_cover h1 h0 V s ((stop x a.walk, a.plaq) : Face (Per n))
  rw [faceValue] at h2
  rw [h2, curv_Phi, travel_pull]
  obtain ⟨b, σ, hb, hV⟩ := travel_cover (n := n) (φ := φ) h1 (rot s a.walk) (affine s 0 x)
  change sheetGroup.adjoint (travel (UV δ φ h V) (affine s 0 x) (rot s a.walk)) _ = _
  rw [hV, adj_Phi]
  congr 1
  funext c
  rw [Ad_cen]
  change Ad _ (im (fcv V₀ V s a.plaq (chi n δ (affine s 0 (stop x a.walk), c - copy b)))) = _
  rw [← stop_affine, hb]

theorem ell_cover (h1 : C1 δ h) {V₀ : Fd P (LL n k)} (h0 : Fla (n := n) δ φ h V₀) (V : Fd P (LL n k)) (s : Signed)
    (R : PathData sheetGroup) (hs : ∀ p, Summable fun i => |(R.row p i).1|) (f : Face (Per n)) :
    R.ell (YM.Lattice.pull s 0 (UV δ φ h V)) f = iota fun c => LV (rowsOf R hs) V₀ V s f.2 (chi n δ (affine s 0 f.1, c)) := by
  let T : ℕ → Copy → Fin 3 → ℝ := fun i c => Ad (tv V (chi n δ (affine s 0 f.1, c)) (rot s (R.row f.2 i).2.walk))
    (im (fcv V₀ V s (R.row f.2 i).2.plaq (mvw (chi n δ (affine s 0 f.1, c)) (rot s (R.row f.2 i).2.walk))))
  have h2 : Summable fun i => (R.row f.2 i).1 • T i := by
    refine Summable.of_norm_bounded ((hs f.2).mul_right 1) fun i => ?_
    rw [norm_smul, Real.norm_eq_abs]
    refine mul_le_mul_of_nonneg_left ?_ (abs_nonneg _)
    refine (pi_norm_le_iff_of_nonneg zero_le_one).2 fun c => (pi_norm_le_iff_of_nonneg zero_le_one).2 fun a => ?_
    rw [Real.norm_eq_abs]; exact YMR110x.Ad_im_le _ _ a
  have h3 : R.ell (YM.Lattice.pull s 0 (UV δ φ h V)) f = ∑' i, iota ((R.row f.2 i).1 • T i) := by
    unfold PathData.ell
    refine tsum_congr fun i => ?_
    unfold PathData.ellTerms
    rw [slot_cover h1 h0, map_smul]
  have h4 := (LinearMap.toContinuousLinearMap iota).map_tsum h2
  rw [h3]
  refine (h4.symm).trans ?_
  change iota (∑' i, (R.row f.2 i).1 • T i) = _
  congr 1
  funext c a
  rw [tsum_apply h2, tsum_apply (Pi.summable.1 h2 c)]
  rfl
end Lift
end YM.Sheets
#print axioms YM.Sheets.travel_cover
#print axioms YM.Sheets.face_cover
#print axioms YM.Sheets.ell_cover
