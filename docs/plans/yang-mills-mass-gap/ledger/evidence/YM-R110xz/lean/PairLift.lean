import PairCover
import PairColor
import Lift
/-!
# YM-R110xz: the source's action on the covering boxes, for the group `pairGroup C`

The port of `Lift.lean` (YM-R110x).  `δ` cuts the copies into the components `p : P` of a cover, `tr i` is the translation of the
copies along the direction `i` and `B p` the class of the component `p` (`PairCover.lean`).  A field `V` of SU(2) on the links of
the boxes gives the field `UV δ tr B V` of the group on the cube.

* `travel_cover`: a transport of `UV V` is `Phi` of the transports of `V`, up to signs that do not depend on `V`;
* `face_cover`: a plaquette in the channel `s`, relative to a flat field;  `ell_cover`: the rows of the source.

The transports `rd mv tv mvw fcv LV` on the boxes and the affine maps `affE` do not mention the group and are imported.  There are no
signs to move (`φ` in `Lift.lean`), because the pairs put the twist at the corner of each component.
-/
set_option autoImplicit false
set_option maxHeartbeats 400000
set_option linter.unusedSectionVars false
noncomputable section
namespace YM.Pairs
open MeasureTheory Set Lattice Wilson Sectors RG
open YM.Sheets (Q cen cen_zero cen_add cen_comm cen_sq cen_inv Ad_cen affine_vec stop_affine wrap_stop affE LL)
open YM.Flats (std)
open YMR110x (haar a0 im sq2 Ad Box Field plaq sign links Vx Lk Fd rd mv tv mvw fcv LV Rows rot dv)
open scoped BigOperators

variable {C : Type} [AddCommGroup C] [Fintype C] [DecidableEq C]
variable {n : Side} {P : Type} [Fintype P] {k : Fin 4 → ℕ} [∀ i, NeZero (k i)]

theorem inv_s (x : Lab C) : (x⁻¹).s = -x.s := rfl

theorem Phi_inv (u : C → Q) (x : Lab C) :
    (Phi u x)⁻¹ = Phi (fun c => cen (om x x⁻¹ (c + x.s)) * (u (c + x.s))⁻¹) x⁻¹ := by
  rw [inv_eq_iff_mul_eq_one, Phi_mul, ← Phi_one, mul_inv_cancel]
  congr 1
  funext c
  simp only [star2, sub_add_cancel]
  rw [cen_comm, mul_assoc, ← mul_assoc (cen _) (cen _), cen_sq, one_mul, mul_inv_cancel]

variable (δ : C ≃ P × (∀ i, ZMod (k i))) (tr : Axis → C) (B : P → ZMod 2)

/-- The field of the group on the cube. -/
def UV (V : Fd P (LL n k)) : Config (pairGroup C) n :=
  Conf (std n (cov δ tr B)) (pull n δ fun p z => V ((p, z.1), z.2))

variable {δ tr B}

theorem step_cover (h1 : C1 δ tr) (d : Step) (z : Site n) : ∃ (a : Lab C) (σ : C → ZMod 2),
    (∀ c, chi n δ (z + d.vec, c - a.s) = mv d (chi n δ (z, c))) ∧
      ∀ V : Fd P (LL n k), d.read (UV δ tr B V) z = Phi (fun c => cen (σ c) * rd d V (chi n δ (z, c))) a := by
  obtain ⟨i, b⟩ := d
  cases b
  · refine ⟨std n (cov δ tr B) (z, i), fun _ => 0, fun c => chi_step h1 z c i, fun V => ?_⟩
    change Phi (fun c => V (chi n δ (z, c), i)) (std n (cov δ tr B) (z, i)) =
      Phi (fun c => cen 0 * V (chi n δ (z, c), i)) (std n (cov δ tr B) (z, i))
    congr 1
    funext c
    rw [cen_zero, one_mul]
  · set b := std n (cov δ tr B) (z - step i, i) with hb
    have hc : ∀ c, chi n δ (z - step i, c + b.s) = ((chi n δ (z, c)).1, (chi n δ (z, c)).2 - YMR110x.e i) := by
      intro c
      have h2 := chi_step (B := B) h1 (z - step i) (c + b.s) i
      rw [← hb, sub_add_cancel, add_sub_cancel_right] at h2
      rw [h2, add_sub_cancel_right]
    refine ⟨b⁻¹, fun c => om b b⁻¹ (c + b.s), fun c => ?_, fun V => ?_⟩
    · have e1 : z + (Step.vec ⟨i, true⟩ : Site n) = z - step i := (sub_eq_add_neg _ _).symm
      have e2 : c - (b⁻¹).s = c + b.s := by rw [inv_s, sub_neg_eq_add]
      rw [e1, e2, hc]
      exact Prod.ext rfl (sub_eq_add_neg _ _)
    · change (UV δ tr B V (z - step i, i))⁻¹ = _
      change (Phi (pull n δ (fun p z => V ((p, z.1), z.2)) (z - step i, i)) b)⁻¹ = _
      rw [Phi_inv]
      congr 1
      funext c
      exact congrArg (fun y : Vx P (LL n k) => cen (om b b⁻¹ (c + b.s)) * (V (y, i))⁻¹) (hc c)

/-- **Transports on the cover.** -/
theorem travel_cover (h1 : C1 δ tr) (w : Walk) : ∀ z : Site n, ∃ (a : Lab C) (σ : C → ZMod 2),
    (∀ c, chi n δ (stop z w, c - a.s) = mvw (chi n δ (z, c)) w) ∧
      ∀ V : Fd P (LL n k), travel (UV δ tr B V) z w = Phi (fun c => cen (σ c) * tv V (chi n δ (z, c)) w) a := by
  induction w with
  | nil =>
    intro z
    refine ⟨1, 0, fun c => by rw [one_s, sub_zero]; rfl, fun V => ?_⟩
    change 1 = _
    rw [← Phi_one]
    congr 1
    funext c
    change (1 : Q) = cen 0 * 1
    rw [cen_zero, one_mul]
  | cons d w ih =>
    intro z
    obtain ⟨a, σ, ha, hV⟩ := step_cover (n := n) (B := B) h1 d z
    obtain ⟨a', σ', ha', hV'⟩ := ih (z + d.vec)
    refine ⟨a * a', fun c => om a a' c + σ c + σ' (c - a.s), fun c => ?_, fun V => ?_⟩
    · have := ha' (c - a.s)
      rw [ha] at this
      rw [mul_s, ← sub_sub]
      exact this
    · change d.read _ z * travel _ (z + d.vec) w = _
      rw [hV, hV', Phi_mul]
      congr 1
      funext c
      change cen (om a a' c) * (cen (σ c) * rd d V (chi n δ (z, c))) *
          (cen (σ' (c - a.s)) * tv V (chi n δ (z + d.vec, c - a.s)) w) =
        cen (om a a' c + σ c + σ' (c - a.s)) * (rd d V (chi n δ (z, c)) * tv V (mv d (chi n δ (z, c))) w)
      rw [ha, cen_add, cen_add]
      have e : rd d V (chi n δ (z, c)) * cen (σ' (c - a.s)) = cen (σ' (c - a.s)) * rd d V (chi n δ (z, c)) :=
        (cen_comm _ _).symm
      simp only [mul_assoc]
      rw [← mul_assoc (rd d V _) (cen _), e]
      simp only [mul_assoc]

/-- A closed transport, relative to a field for which it is trivial. -/
theorem closed_cover (h1 : C1 δ tr) (w : Walk) (z : Site n) {V₀ : Fd P (LL n k)} (h0 : travel (UV δ tr B V₀) z w = 1)
    (V : Fd P (LL n k)) :
    travel (UV δ tr B V) z w = Phi (fun c => (tv V₀ (chi n δ (z, c)) w)⁻¹ * tv V (chi n δ (z, c)) w) 1 := by
  obtain ⟨a, σ, -, hV⟩ := travel_cover (n := n) (B := B) h1 w z
  have e := hV V₀
  rw [h0, ← Phi_one] at e
  obtain ⟨ha, hu⟩ := Phi_inj e
  rw [hV V, ← ha]
  congr 1
  funext c
  have h2 := congrFun hu c
  rw [eq_inv_of_mul_eq_one_left h2.symm]

/-- A field all of whose plaquettes are trivial. -/
def Fla (δ : C ≃ P × (∀ i, ZMod (k i))) (tr : Axis → C) (B : P → ZMod 2) (V₀ : Fd P (LL n k)) : Prop :=
  ∀ f : Face (Per n), faceValue (UV δ tr B V₀) f = 1

theorem fla_rot {V₀ : Fd P (LL n k)} (h0 : Fla (n := n) δ tr B V₀) (s : Signed) (Q : PlaqAxes) (z : Site n) :
    travel (UV δ tr B V₀) z (rot s (square Q.1.1 Q.1.2)) = 1 := by
  have h2 := Face.send_price (UV δ tr B V₀) (((affE s).symm z, Q) : Face (Per n)) s 0 (fun g => g = 1)
    (fun g => by simp) (fun g g' => by simp)
  have h3 : faceValue (YM.Lattice.pull s 0 (UV δ tr B V₀)) (((affE s).symm z, Q) : Face (Per n)) = 1 := by
    have := h0 (Face.send s 0 ((affE s).symm z, Q))
    exact (iff_of_eq h2).2 this
  rw [faceValue, travel_pull] at h3
  have h4 : affine s 0 ((affE s).symm z) = z := (affE (n := n) s).apply_symm_apply z
  rw [h4] at h3
  exact h3

/-- **The plaquettes on the cover.** -/
theorem face_cover (h1 : C1 δ tr) {V₀ : Fd P (LL n k)} (h0 : Fla (n := n) δ tr B V₀) (V : Fd P (LL n k)) (s : Signed)
    (f : Face (Per n)) :
    faceValue (YM.Lattice.pull s 0 (UV δ tr B V)) f = Phi (fun c => fcv V₀ V s f.2 (chi n δ (affine s 0 f.1, c))) 1 := by
  rw [faceValue, travel_pull]
  exact closed_cover h1 (rot s (square f.2.1.1 f.2.1.2)) (affine s 0 f.1) (fla_rot h0 s f.2 _) V

/-- The rows of the source, for any gauge group. -/
def rowsOf {G : Gauge} (R : PathData G) (hs : ∀ p, Summable fun i => |(R.row p i).1|) : Rows where
  c Q i := (R.row Q i).1
  w Q i := (R.row Q i).2.walk
  q Q i := (R.row Q i).2.plaq
  sum := hs

theorem slot_cover (h1 : C1 δ tr) {V₀ : Fd P (LL n k)} (h0 : Fla (n := n) δ tr B V₀) (V : Fd P (LL n k)) (s : Signed)
    (a : Slot) (x : Site n) : a.atSite (YM.Lattice.pull s 0 (UV δ tr B V)) x = iota C fun c =>
      Ad (tv V (chi n δ (affine s 0 x, c)) (rot s a.walk))
        (im (fcv V₀ V s a.plaq (mvw (chi n δ (affine s 0 x, c)) (rot s a.walk)))) := by
  unfold Slot.atSite Slot.eval
  rw [travel_at, map_zero, zero_add, faceValue, travel_at]
  have e1 : wrap n a.offset + x = stop x a.walk := by
    unfold Slot.offset; rw [wrap_stop, map_zero, zero_add]
  change (pairGroup C).adjoint _ ((pairGroup C).curvature (travel _ (wrap n a.offset + x) _)) = _
  rw [e1]
  have h2 := face_cover h1 h0 V s ((stop x a.walk, a.plaq) : Face (Per n))
  rw [faceValue] at h2
  rw [h2, curv_Phi, travel_pull]
  obtain ⟨b, σ, hb, hV⟩ := travel_cover (n := n) (B := B) h1 (rot s a.walk) (affine s 0 x)
  change (pairGroup C).adjoint (travel (UV δ tr B V) (affine s 0 x) (rot s a.walk)) _ = _
  rw [hV, adj_Phi]
  congr 1
  funext c
  rw [Ad_cen]
  change Ad _ (im (fcv V₀ V s a.plaq (chi n δ (affine s 0 (stop x a.walk), c - b.s)))) = _
  rw [← stop_affine, hb]

theorem ell_cover (h1 : C1 δ tr) {V₀ : Fd P (LL n k)} (h0 : Fla (n := n) δ tr B V₀) (V : Fd P (LL n k)) (s : Signed)
    (R : PathData (pairGroup C)) (hs : ∀ p, Summable fun i => |(R.row p i).1|) (f : Face (Per n)) :
    R.ell (YM.Lattice.pull s 0 (UV δ tr B V)) f =
      iota C fun c => LV (rowsOf R hs) V₀ V s f.2 (chi n δ (affine s 0 f.1, c)) := by
  let T : ℕ → C → Fin 3 → ℝ := fun i c => Ad (tv V (chi n δ (affine s 0 f.1, c)) (rot s (R.row f.2 i).2.walk))
    (im (fcv V₀ V s (R.row f.2 i).2.plaq (mvw (chi n δ (affine s 0 f.1, c)) (rot s (R.row f.2 i).2.walk))))
  have h2 : Summable fun i => (R.row f.2 i).1 • T i := by
    refine Summable.of_norm_bounded ((hs f.2).mul_right 1) fun i => ?_
    rw [norm_smul, Real.norm_eq_abs]
    refine mul_le_mul_of_nonneg_left ?_ (abs_nonneg _)
    refine (pi_norm_le_iff_of_nonneg zero_le_one).2 fun c => (pi_norm_le_iff_of_nonneg zero_le_one).2 fun a => ?_
    rw [Real.norm_eq_abs]; exact YMR110x.Ad_im_le _ _ a
  have h3 : R.ell (YM.Lattice.pull s 0 (UV δ tr B V)) f = ∑' i, iota C ((R.row f.2 i).1 • T i) := by
    unfold PathData.ell
    refine tsum_congr fun i => ?_
    unfold PathData.ellTerms
    rw [slot_cover h1 h0, map_smul]
  have h4 := (LinearMap.toContinuousLinearMap (iota C)).map_tsum h2
  rw [h3]
  refine (h4.symm).trans ?_
  change iota C (∑' i, (R.row f.2 i).1 • T i) = _
  congr 1
  funext c a
  rw [tsum_apply h2, tsum_apply (Pi.summable.1 h2 c)]
  rfl

end YM.Pairs
#print axioms YM.Pairs.travel_cover
#print axioms YM.Pairs.face_cover
#print axioms YM.Pairs.ell_cover
