import PairLift
import LiftSum
/-!
# YM-R110xz: sums over the covering boxes, for the group `pairGroup C`

The port of `LiftSum.lean` (YM-R110x).  `K = card C` is the number of copies.

* `flat_fla`: if all components have class a, the flat fields of the boxes give fields all of whose plaquettes are trivial;
* `chord_cover`: the plaquettes of the group and the signed plaquettes of the boxes, each component in its own class;
* `box_small`: without large plaquettes of the group there are no large plaquettes on the boxes (`K / 2 * t²`);
* `gauge_cover`: gauge transformations of the boxes are gauge transformations of the group;
* `UV_integral`: the integral over a sector as an integral over the fields on the boxes;
* `base_cover`, `channels_near`: without large plaquettes the averaged action is `b / (2 K)` times the mean over the channels of
  a sum over the boxes (`EV`), up to the price of the other terms.

The cost of a large plaquette (`channels_far`) is proved for every gauge group in `LiftSum.lean` and is imported.
-/
set_option autoImplicit false
set_option maxHeartbeats 400000
set_option linter.unusedSectionVars false
noncomputable section
namespace YM.Pairs
open MeasureTheory Set Lattice Wilson Sectors RG
open YM.Sheets (Q cen cen_zero a0_cen affE LL)
open YM.Flats (std)
open YMR110x (haar a0 im sq2 Ad Box Field plaq sign links Vx Lk Fd rd mv tv mvw fcv LV EV Rows rot dv flat flatF gV)
open scoped BigOperators

theorem cls_zero : cls 0 = false := by decide
theorem cls_one : cls 1 = true := by decide

variable {C : Type} [AddCommGroup C] [Fintype C] [DecidableEq C]
variable {n : Side} {P : Type} [Fintype P] {k : Fin 4 → ℕ} [∀ i, NeZero (k i)]
variable {δ : C ≃ P × (∀ i, ZMod (k i))} {tr : Axis → C} {B : P → ZMod 2}

variable (C) in
theorem card_pos' : (0 : ℝ) < Fintype.card C := Nat.cast_pos.2 Fintype.card_pos

/-- The value of an unrotated plaquette. -/
theorem face_plain (h1 : C1 δ tr) (V : Fd P (LL n k)) (z : Site n) (i j : Axis) (hij : i ≠ j) :
    travel (UV δ tr B V) z (square i j) = Phi (fun c => cen (if z i = -1 ∧ z j = -1 then corner (cov δ tr B) c i j else 0) *
      plaq (fun w : Box (LL n k) × Fin 4 => V (((chi n δ (z, c)).1, w.1), w.2)) (chi n δ (z, c)).2 i j) 1 :=
  cover_face h1 (fun p w => V ((p, w.1), w.2)) z i j hij

theorem flat_fla (h1 : C1 δ tr) (h3 : C3 δ) (hB : ∀ p, B p = 0) (s : P → Fin 2 → Bool) :
    Fla (n := n) δ tr B (flatF s) := by
  rintro ⟨z, ⟨⟨i, j⟩, hij⟩⟩
  have hij' : i < j := hij
  change travel (UV δ tr B (flatF s)) z (square i j) = 1
  rw [face_plain h1 _ z i j hij'.ne, ← Phi_one]
  congr 1
  funext c
  apply YMR110x.eq_one_of_re
  rw [a0_cen, cov_sign h1 h3 z c i j hij', hB, cls_zero]
  exact YMR110x.plaq_flat (s (chi n δ (z, c)).1) (chi n δ (z, c)).2 hij'

/-- The plaquettes of the group are the mean of the signed plaquettes of the boxes. -/
theorem chord_cover (h1 : C1 δ tr) (h3 : C3 δ) (V : Fd P (LL n k)) (z : Site n) (i j : Axis) (hij : i < j) :
    (pairGroup C).chord (faceValue (UV δ tr B V) (z, ⟨(i, j), hij⟩)) ^ 2 = 2 / Fintype.card C * ∑ c,
      (1 - sign (cls (B (chi n δ (z, c)).1)) (chi n δ (z, c)).2 i j *
        a0 (plaq (fun w : Box (LL n k) × Fin 4 => V (((chi n δ (z, c)).1, w.1), w.2)) (chi n δ (z, c)).2 i j)) := by
  change (pairGroup C).chord (travel (UV δ tr B V) z (square i j)) ^ 2 = _
  rw [face_plain h1 _ z i j hij.ne, chord_Phi]
  congr 1
  refine Finset.sum_congr rfl fun c _ => ?_
  rw [a0_cen, cov_sign h1 h3 z c i j hij] <;> rfl

/-- If no plaquette of the group is large, no plaquette of the boxes is large. -/
theorem box_small (h1 : C1 δ tr) (h3 : C3 δ) {V : Fd P (LL n k)} {t : ℝ}
    (hV : ∀ f, (pairGroup C).chord (faceValue (UV δ tr B V) f) ≤ t) (p : P) (x : Box (LL n k)) (i j : Axis) (hij : i < j) :
    1 - sign (cls (B p)) x i j * a0 (plaq (fun w : Box (LL n k) × Fin 4 => V ((p, w.1), w.2)) x i j) ≤
      (Fintype.card C : ℝ) / 2 * t ^ 2 := by
  obtain ⟨⟨z, c⟩, hzc⟩ := (chi n δ).surjective (p, x)
  have hK := card_pos' C
  have e1 : (Fintype.card C : ℝ) / 2 * (2 / Fintype.card C) = 1 := by
    rw [← mul_div_assoc, div_mul_cancel₀ _ (two_ne_zero : (2 : ℝ) ≠ 0), div_self hK.ne']
  have h4 := hV (z, ⟨(i, j), hij⟩)
  have h5 : (pairGroup C).chord (faceValue (UV δ tr B V) (z, ⟨(i, j), hij⟩)) ^ 2 ≤ t ^ 2 :=
    pow_le_pow_left₀ ((pairGroup C).chord_nonneg _) h4 2
  have h7 := mul_le_mul_of_nonneg_left h5 (by positivity : (0 : ℝ) ≤ (Fintype.card C : ℝ) / 2)
  rw [chord_cover h1 h3 V z i j hij, ← mul_assoc, e1, one_mul] at h7
  have h6 := Finset.single_le_sum (f := fun c => 1 - sign (cls (B (chi n δ (z, c)).1)) (chi n δ (z, c)).2 i j *
    a0 (plaq (fun w : Box (LL n k) × Fin 4 => V (((chi n δ (z, c)).1, w.1), w.2)) (chi n δ (z, c)).2 i j))
    (fun c _ => sub_nonneg.2 (YMR110x.abs_sign_mul _ _ i j _)) (Finset.mem_univ c)
  have h8 := h6.trans h7
  simp only [hzc] at h8
  exact h8

/-- Gauge transformations. -/
theorem gauge_cover (h1 : C1 δ tr) (τ : Vx P (LL n k) → Q) (V : Fd P (LL n k)) :
    UV δ tr B (gV τ V) = Lattice.gauge (fun z => Phi (fun c => τ (chi n δ (z, c))) 1) (UV δ tr B V) := by
  funext ⟨z, i⟩
  change Phi _ (std n (cov δ tr B) (z, i)) = Phi _ (1 : Lab C) * Phi _ (std n (cov δ tr B) (z, i)) * (Phi _ (1 : Lab C))⁻¹
  rw [Phi_inv0, Phi_mul, Phi_mul, one_mul (std n (cov δ tr B) (z, i)), mul_one (std n (cov δ tr B) (z, i))]
  congr 1
  funext c
  simp only [star2, om_one_left, om_one_right, cen_zero, one_mul, one_s, sub_zero]
  change τ (chi n δ (z, c)) * V (chi n δ (z, c), i) * (τ ((chi n δ (z, c)).1, (chi n δ (z, c)).2 + YMR110x.e i))⁻¹ =
    τ (chi n δ (z, c)) * V (chi n δ (z, c), i) * (τ (chi n δ (z + step i, c - (std n (cov δ tr B) (z, i)).s)))⁻¹
  rw [chi_step h1]

/-! ### The integral over the fields on the boxes -/

/-- **The integral over a sector.** -/
theorem UV_integral (h1 : C1 δ tr) {F : Config (pairGroup C) n → ℝ} (hF : Integrable F (prior (pairGroup C) n))
    (hg : ∀ t U, F (Lattice.gauge t U) = F U) :
    (∫ U in Good (comp C) n {cov δ tr B}, F U ∂prior (pairGroup C) n) =
      KK C n * ∫ V, F (UV δ tr B V) ∂Measure.pi fun _ : Lk P (LL n k) => haar := by
  rw [cover_integral h1 hF hg]
  congr 1
  exact ((YM.Sheets.unf_measure (n := n) (P := P) (k := k)).integral_comp YM.Sheets.unf_emb
    fun W => F (Conf (std n (cov δ tr B)) (pull n δ W))).symm

theorem UV_cont : Continuous (UV (n := n) δ tr B) := by
  have hcont : Continuous (fun (V : Fd P (LL n k)) (p : P) (z : Box (LL n k) × Fin 4) => V ((p, z.1), z.2)) := by fun_prop
  exact (Conf_cont _).comp (pull_cont.comp hcont)

/-! ### The base terms -/

theorem sum_lift (s : Signed) (g : Vx P (LL n k) → ℝ) : ∑ x : Site n, ∑ c, g (chi n δ (affine s 0 x, c)) = ∑ y, g y := by
  have h1 := (affE (n := n) s).sum_comp fun x => ∑ c, g (chi n δ (x, c))
  refine h1.trans ?_
  rw [← Fintype.sum_prod_type' (f := fun x c => g (chi n δ (x, c)))]
  exact (chi n δ).sum_comp g

theorem chord_pull {V : Fd P (LL n k)} {t : ℝ} (hV : ∀ f, (pairGroup C).chord (faceValue (UV δ tr B V) f) ≤ t) (s : Signed)
    (f : Face (Per n)) : (pairGroup C).chord (faceValue (YM.Lattice.pull s 0 (UV δ tr B V)) f) ≤ t := by
  rw [Face.send_price (UV δ tr B V) f s 0 (pairGroup C).chord (fun g => (pairGroup C).chord_inv g)
    (fun g g' => (pairGroup C).chord_conj g' g)]
  exact hV _

/-- **The base terms on the boxes.** -/
theorem base_cover (h1 : C1 δ tr) {V₀ : Fd P (LL n k)} (h0 : Fla (n := n) δ tr B V₀) (R : PathData (pairGroup C))
    (hs : ∀ p, Summable fun i => |(R.row p i).1|) (Cl : Clip) (p : BudgetPoint) {V : Fd P (LL n k)}
    (hV : ∀ f, (pairGroup C).chord (faceValue (UV δ tr B V) f) ≤ p.threshold) (s : Signed) :
    ∑ f, R.baseTerm Cl p (YM.Lattice.pull s 0 (UV δ tr B V)) f =
      1 / (2 * (Fintype.card C : ℝ)) * EV (rowsOf R hs) Cl.direct V₀ V s := by
  classical
  have hc := chord_pull hV s
  have e1 : ∀ (x : Site n) (Q : PlaqAxes), R.baseTerm Cl p (YM.Lattice.pull s 0 (UV δ tr B V)) (x, Q) =
      1 / (2 * (Fintype.card C : ℝ)) * ∑ c, (Cl.direct * (2 * (1 - a0 (fcv V₀ V s Q (chi n δ (affine s 0 x, c))))) +
        sq2 (LV (rowsOf R hs) V₀ V s Q (chi n δ (affine s 0 x, c)))) := by
    intro x Q
    unfold PathData.baseTerm PathData.clipped
    rw [if_pos (hc (x, Q)), if_pos (PathData.kept_of_small Cl p.threshold_pos.le hc x), ell_cover h1 h0 V s R hs, iota_norm,
      face_cover h1 h0 V s, chord_Phi, Finset.sum_add_distrib]
    simp only [← Finset.mul_sum]
    ring
  rw [Fintype.sum_prod_type, Finset.sum_comm]
  unfold EV
  rw [Finset.mul_sum]
  refine Finset.sum_congr rfl fun Q _ => ?_
  rw [Finset.sum_congr rfl fun x _ => e1 x Q, ← Finset.mul_sum]
  congr 1
  exact sum_lift s fun y => Cl.direct * (2 * (1 - a0 (fcv V₀ V s Q y))) + sq2 (LV (rowsOf R hs) V₀ V s Q y)

/-- The averaged action without large plaquettes. -/
theorem channels_near (h1 : C1 δ tr) {V₀ : Fd P (LL n k)} (h0 : Fla (n := n) δ tr B V₀) (R : PathData (pairGroup C))
    (hs : ∀ p, Summable fun i => |(R.row p i).1|) (Cl : Clip) (p : BudgetPoint) {β σ A Λ : ℝ} (hβ : 0 ≤ β)
    (hR : R.Bounds Cl σ A Λ) {V : Fd P (LL n k)}
    (hV : ∀ f, (pairGroup C).chord (faceValue (UV δ tr B V) f) ≤ p.threshold) :
    |R.inChannels Cl p β (UV δ tr B V) -
        β / (2 * (Fintype.card C : ℝ)) * (YMR110x.NS⁻¹ * ∑ s, EV (rowsOf R hs) Cl.direct V₀ V s)| ≤
      Fintype.card (Site n) * PathData.loopsPrice p β A Λ := by
  have hN := YMR110x.NS_pos
  have h2 : ∀ s : Signed, |R.principal Cl p β (YM.Lattice.pull s 0 (UV δ tr B V)) -
      β * (1 / (2 * (Fintype.card C : ℝ)) * EV (rowsOf R hs) Cl.direct V₀ V s)| ≤
      Fintype.card (Site n) * PathData.loopsPrice p β A Λ := fun s => by
    have h3 := R.volume_price Cl p β hβ (YM.Lattice.pull s 0 (UV δ tr B V)) hR
    rwa [base_cover h1 h0 R hs Cl p hV s] at h3
  have e : R.inChannels Cl p β (UV δ tr B V) -
      β / (2 * (Fintype.card C : ℝ)) * (YMR110x.NS⁻¹ * ∑ s, EV (rowsOf R hs) Cl.direct V₀ V s) =
      YMR110x.NS⁻¹ * ∑ s : Signed, (R.principal Cl p β (YM.Lattice.pull s 0 (UV δ tr B V)) -
        β * (1 / (2 * (Fintype.card C : ℝ)) * EV (rowsOf R hs) Cl.direct V₀ V s)) := by
    rw [Finset.sum_sub_distrib, ← Finset.mul_sum, ← Finset.mul_sum]
    unfold PathData.inChannels YMR110x.NS
    ring
  rw [e, abs_mul, abs_of_pos (inv_pos.2 hN), inv_mul_le_iff₀ hN]
  refine (Finset.abs_sum_le_sum_abs _ _).trans ((Finset.sum_le_sum fun s _ => h2 s).trans (le_of_eq ?_))
  rw [Finset.sum_const, Finset.card_univ, nsmul_eq_mul]; rfl

end YM.Pairs
#print axioms YM.Pairs.flat_fla
#print axioms YM.Pairs.box_small
#print axioms YM.Pairs.gauge_cover
#print axioms YM.Pairs.UV_integral
#print axioms YM.Pairs.channels_near
