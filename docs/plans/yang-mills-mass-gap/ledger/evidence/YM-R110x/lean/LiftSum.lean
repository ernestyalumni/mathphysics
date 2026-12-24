import Lift
import Flat
import YM.Vac.Caps
import Clauses
/-!
# YM-R110x, for Section 6: sums over the covering boxes

* `flat_fla`: the flat fields of the boxes give fields of the group all of whose plaquettes are trivial;
* `chord_cover`: the plaquettes of the group and the signed plaquettes of the boxes;
* `gauge_cover`: gauge transformations of the boxes are gauge transformations of the group;
* `UV_integral`: the integral over a sector as an integral over the fields on the boxes;
* `base_cover`, `channels_near`: without large plaquettes the averaged action is `b/72` times the mean over the channels of
  a sum over the boxes (`EV`), up to the price of the other terms;  `channels_far`: a large plaquette costs `linear * b t²`.
-/
set_option autoImplicit false
set_option maxHeartbeats 400000
noncomputable section
namespace YMR110x
open YM (Signed)
open YM.Lattice (Step Walk PlaqAxes square)
open scoped BigOperators

section
variable {P : Type} {L : Fin 4 → ℕ}
/-- One flat field on each box. -/
def flatF (s : P → Fin 2 → Bool) : Fd P L := fun i => flat (s i.1.1) (i.1.2, i.2)
/-- Gauge transformations on the boxes. -/
def gV (τ : Vx P L → SU2) (V : Fd P L) : Fd P L := fun i => τ i.1 * V i * (τ (i.1.1, i.1.2 + e i.2))⁻¹
/-- The sum of the quadratic terms over the boxes in the channel `s`. -/
def EV [Fintype P] [∀ i, NeZero (L i)] (R : Rows) (lam : ℝ) (V₀ V : Fd P L) (s : Signed) : ℝ :=
  ∑ Q : PlaqAxes, ∑ y : Vx P L, (lam * (2 * (1 - a0 (fcv V₀ V s Q y))) + sq2 (LV R V₀ V s Q y))

theorem eq_one_of_re {u : SU2} (h : a0 u = 1) : u = 1 := by
  have h1 := sphere u
  rw [h] at h1
  have h2 : sq2 (im u) = 0 := by linarith
  refine ext_q (by rw [h, re_one]) (funext fun a => ?_)
  have h3 := sq2_coord (im u) a
  rw [h2] at h3
  rw [im_one]; nlinarith [sq_nonneg (im u a)]
theorem abs_sign_mul (b : Bool) (x : Box L) (i j : Fin 4) (u : SU2) : sign b x i j * a0 u ≤ 1 := by
  have h := abs_le.1 (abs_re_le u)
  unfold sign; split_ifs <;> linarith
end
end YMR110x

namespace YM.Sheets
open MeasureTheory Set Lattice Wilson Sectors RG
open YMR110x (haar a0 im sq2 Ad Box Field plaq sign links Vx Lk Fd rd mv tv mvw fcv LV EV Rows rot dv flat flatF gV)
open scoped BigOperators

section
variable {n : Side} {P : Type} {k : Fin 4 → ℕ} [∀ i, NeZero (k i)]
variable {δ : Copy ≃ P × (∀ i, ZMod (k i))} {φ : Copy → Axis → ZMod 2} {h : Axis → Comp} {b : Bool}

/-- The value of an unrotated plaquette. -/
theorem face_plain (h1 : C1 δ h) (V : Fd P (LL n k)) (z : Site n) (i j : Axis) (hij : i ≠ j) :
    travel (UV δ φ h V) z (square i j) = Phi (fun c => cen (if z i = -1 ∧ z j = -1 then corner φ h c i j else 0) *
      plaq (fun w : Box (LL n k) × Fin 4 => V (((chi n δ (z, c)).1, w.1), w.2)) (chi n δ (z, c)).2 i j) 0 :=
  cover_face h1 (fun p w => V ((p, w.1), w.2)) z i j hij

theorem flat_fla (h1 : C1 δ h) (h2 : C2 δ φ h false) (s : P → Fin 2 → Bool) : Fla (n := n) δ φ h (flatF s) := by
  rintro ⟨z, ⟨⟨i, j⟩, hij⟩⟩
  have hij' : i < j := hij
  change travel (UV δ φ h (flatF s)) z (square i j) = 1
  rw [face_plain h1 _ z i j hij'.ne, ← Phi_one]
  congr 1
  funext c
  apply YMR110x.eq_one_of_re
  rw [a0_cen, cover_sign h2 z c i j hij']
  exact YMR110x.plaq_flat (s (chi n δ (z, c)).1) (chi n δ (z, c)).2 hij'

/-- The plaquettes of the group are the mean of the signed plaquettes of the boxes. -/
theorem chord_cover (h1 : C1 δ h) (h2 : C2 δ φ h b) (V : Fd P (LL n k)) (z : Site n) (i j : Axis) (hij : i < j) :
    sheetGroup.chord (faceValue (UV δ φ h V) (z, ⟨(i, j), hij⟩)) ^ 2 = (1/18) * ∑ c, (1 - sign b (chi n δ (z, c)).2 i j *
      a0 (plaq (fun w : Box (LL n k) × Fin 4 => V (((chi n δ (z, c)).1, w.1), w.2)) (chi n δ (z, c)).2 i j)) := by
  change sheetGroup.chord (travel (UV δ φ h V) z (square i j)) ^ 2 = _
  rw [face_plain h1 _ z i j hij.ne, chord_Phi]
  congr 1
  refine Finset.sum_congr rfl fun c _ => ?_
  rw [a0_cen, cover_sign h2 z c i j hij]

/-- If no plaquette of the group is large, no plaquette of the boxes is large. -/
theorem box_small (h1 : C1 δ h) (h2 : C2 δ φ h b) {V : Fd P (LL n k)} {t : ℝ}
    (hV : ∀ f, sheetGroup.chord (faceValue (UV δ φ h V) f) ≤ t) (p : P) (x : Box (LL n k)) (i j : Axis) (hij : i < j) :
    1 - sign b x i j * a0 (plaq (fun w : Box (LL n k) × Fin 4 => V ((p, w.1), w.2)) x i j) ≤ 18 * t ^ 2 := by
  obtain ⟨⟨z, c⟩, hzc⟩ := (chi n δ).surjective (p, x)
  have h3 := chord_cover h1 h2 V z i j hij
  have h4 := hV (z, ⟨(i, j), hij⟩)
  have h5 : sheetGroup.chord (faceValue (UV δ φ h V) (z, ⟨(i, j), hij⟩)) ^ 2 ≤ t ^ 2 :=
    pow_le_pow_left₀ (sheetGroup.chord_nonneg _) h4 2
  have h6 := Finset.single_le_sum (f := fun c => 1 - sign b (chi n δ (z, c)).2 i j *
    a0 (plaq (fun w : Box (LL n k) × Fin 4 => V (((chi n δ (z, c)).1, w.1), w.2)) (chi n δ (z, c)).2 i j))
    (fun c _ => sub_nonneg.2 (YMR110x.abs_sign_mul b _ i j _)) (Finset.mem_univ c)
  simp only [hzc] at h6
  linarith

/-- Gauge transformations. -/
theorem gauge_cover (h1 : C1 δ h) (τ : Vx P (LL n k) → Q) (V : Fd P (LL n k)) :
    UV δ φ h (gV τ V) = Lattice.gauge (fun z => Phi (fun c => τ (chi n δ (z, c))) 0) (UV δ φ h V) := by
  funext ⟨z, i⟩
  change Phi _ (std n h (z, i)) = Phi _ 0 * Phi _ (std n h (z, i)) * (Phi _ 0)⁻¹
  rw [Phi_inv0, Phi_mul, Phi_mul, zero_add, add_zero]
  congr 1
  funext c
  simp only [star2, om_zero_left, om_zero_right, cen_zero, one_mul, map_zero, sub_zero]
  change τ (chi n δ (z, c)) * V (chi n δ (z, c), i) * (τ ((chi n δ (z, c)).1, (chi n δ (z, c)).2 + YMR110x.e i))⁻¹ * cen (flip φ z c i) =
    τ (chi n δ (z, c)) * (V (chi n δ (z, c), i) * cen (flip φ z c i)) * (τ (chi n δ (z + step i, c - copy (std n h (z, i)))))⁻¹
  rw [chi_step h1]
  simp only [mul_assoc]
  rw [cen_comm]

/-! ### The integral over the fields on the boxes -/
variable [Fintype P]

theorem unf_measure : MeasurePreserving (fun (V : Fd P (LL n k)) (p : P) (z : Box (LL n k) × Fin 4) => V ((p, z.1), z.2))
    (Measure.pi fun _ : Lk P (LL n k) => haar) (Measure.pi fun _ : P => links (LL n k)) := by
  set c : Fd P (LL n k) → P → Field (LL n k) := fun V p z => V ((p, z.1), z.2) with hc
  have hcont : Continuous c := by unfold c; fun_prop
  refine ⟨hcont.measurable, ?_⟩
  haveI hp : IsProbabilityMeasure ((Measure.pi fun _ : Lk P (LL n k) => haar).map c) :=
    Measure.isProbabilityMeasure_map hcont.measurable.aemeasurable
  haveI i0 : (Measure.pi fun _ : Lk P (LL n k) => haar).IsMulLeftInvariant := inferInstance
  haveI i1 : (links (LL n k)).IsMulLeftInvariant := by unfold YMR110x.links; infer_instance
  haveI i2 : (Measure.pi fun _ : P => links (LL n k)).IsMulLeftInvariant :=
    Measure.pi.isMulLeftInvariant (fun _ : P => links (LL n k))
  haveI hinv : ((Measure.pi fun _ : Lk P (LL n k) => haar).map c).IsMulLeftInvariant := by
    refine ⟨fun g => ?_⟩
    let g' : Fd P (LL n k) := fun i => g i.1.1 (i.1.2, i.2)
    have h1 : (fun u => g * u) ∘ c = c ∘ fun V => g' * V := by funext V p z; rfl
    rw [Measure.map_map (measurable_const_mul g) hcont.measurable, h1,
      ← Measure.map_map hcont.measurable (measurable_const_mul g'), map_mul_left_eq_self]
  have a1 := Measure.haarMeasure_unique ((Measure.pi fun _ : Lk P (LL n k) => haar).map c) ⊤
  have a2 := Measure.haarMeasure_unique (Measure.pi fun _ : P => links (LL n k)) ⊤
  rw [show ((⊤ : TopologicalSpace.PositiveCompacts (P → Field (LL n k))) : Set (P → Field (LL n k))) = univ from rfl,
    measure_univ, one_smul] at a1 a2
  rw [a1, ← a2]

theorem unf_emb : MeasurableEmbedding (fun (V : Fd P (LL n k)) (p : P) (z : Box (LL n k) × Fin 4) => V ((p, z.1), z.2)) := by
  have hcont : Continuous (fun (V : Fd P (LL n k)) (p : P) (z : Box (LL n k) × Fin 4) => V ((p, z.1), z.2)) := by fun_prop
  refine (hcont.isClosedEmbedding fun V W hVW => ?_).measurableEmbedding
  funext ⟨⟨p, x⟩, i⟩
  exact congrFun (congrFun hVW p) (x, i)

/-- **The integral over a sector.** -/
theorem UV_integral {F : Config sheetGroup n → ℝ} (hF : Integrable F (prior sheetGroup n))
    (hg : ∀ t U, F (Lattice.gauge t U) = F U) : (∫ U in Good comp n {hh h}, F U ∂prior sheetGroup n) =
      KK n * ∫ V, F (UV δ φ h V) ∂Measure.pi fun _ : Lk P (LL n k) => haar := by
  rw [cover_integral (δ := δ) (φ := φ) hF hg]
  congr 1
  exact ((unf_measure (n := n) (P := P) (k := k)).integral_comp unf_emb fun W => F (Conf (std n h) (pull δ φ W))).symm

omit [Fintype P] in
theorem UV_cont : Continuous (UV (n := n) δ φ h) := by
  have hcont : Continuous (fun (V : Fd P (LL n k)) (p : P) (z : Box (LL n k) × Fin 4) => V ((p, z.1), z.2)) := by fun_prop
  exact (Conf_cont _).comp (pull_cont.comp hcont)

/-! ### The base terms -/

theorem sum_lift (s : Signed) (g : Vx P (LL n k) → ℝ) : ∑ x : Site n, ∑ c, g (chi n δ (affine s 0 x, c)) = ∑ y, g y := by
  have h1 := (affE (n := n) s).sum_comp fun x => ∑ c, g (chi n δ (x, c))
  refine h1.trans ?_
  rw [← Fintype.sum_prod_type' (f := fun x c => g (chi n δ (x, c)))]
  exact (chi n δ).sum_comp g

omit [Fintype P] in
theorem chord_pull {V : Fd P (LL n k)} {t : ℝ} (hV : ∀ f, sheetGroup.chord (faceValue (UV δ φ h V) f) ≤ t) (s : Signed) (f : Face (Per n)) :
    sheetGroup.chord (faceValue (YM.Lattice.pull s 0 (UV δ φ h V)) f) ≤ t := by
  rw [Face.send_price (UV δ φ h V) f s 0 sheetGroup.chord (fun g => sheetGroup.chord_inv g) (fun g g' => sheetGroup.chord_conj g' g)]
  exact hV _

/-- **The base terms on the boxes.** -/
theorem base_cover (h1 : C1 δ h) {V₀ : Fd P (LL n k)} (h0 : Fla (n := n) δ φ h V₀) (R : PathData sheetGroup)
    (hs : ∀ p, Summable fun i => |(R.row p i).1|) (C : Clip) (p : BudgetPoint) {V : Fd P (LL n k)}
    (hV : ∀ f, sheetGroup.chord (faceValue (UV δ φ h V) f) ≤ p.threshold) (s : Signed) :
    ∑ f, R.baseTerm C p (YM.Lattice.pull s 0 (UV δ φ h V)) f = (1/72) * EV (rowsOf R hs) C.direct V₀ V s := by
  classical
  have hc := chord_pull hV s
  have e1 : ∀ (x : Site n) (Q : PlaqAxes), R.baseTerm C p (YM.Lattice.pull s 0 (UV δ φ h V)) (x, Q) =
      (1/72) * ∑ c, (C.direct * (2 * (1 - a0 (fcv V₀ V s Q (chi n δ (affine s 0 x, c))))) +
        sq2 (LV (rowsOf R hs) V₀ V s Q (chi n δ (affine s 0 x, c)))) := by
    intro x Q
    unfold PathData.baseTerm PathData.clipped
    rw [if_pos (hc (x, Q)), if_pos (PathData.kept_of_small C p.threshold_pos.le hc x), ell_cover h1 h0 V s R hs, iota_norm,
      face_cover h1 h0 V s, chord_Phi, Finset.sum_add_distrib]
    simp only [← Finset.mul_sum]
    ring
  rw [Fintype.sum_prod_type, Finset.sum_comm]
  unfold EV
  rw [Finset.mul_sum]
  refine Finset.sum_congr rfl fun Q _ => ?_
  rw [Finset.sum_congr rfl fun x _ => e1 x Q, ← Finset.mul_sum]
  congr 1
  exact sum_lift s fun y => C.direct * (2 * (1 - a0 (fcv V₀ V s Q y))) + sq2 (LV (rowsOf R hs) V₀ V s Q y)

/-- The averaged action without large plaquettes. -/
theorem channels_near (h1 : C1 δ h) {V₀ : Fd P (LL n k)} (h0 : Fla (n := n) δ φ h V₀) (R : PathData sheetGroup)
    (hs : ∀ p, Summable fun i => |(R.row p i).1|) (C : Clip) (p : BudgetPoint) {β σ A Λ : ℝ} (hβ : 0 ≤ β) (hR : R.Bounds C σ A Λ)
    {V : Fd P (LL n k)} (hV : ∀ f, sheetGroup.chord (faceValue (UV δ φ h V) f) ≤ p.threshold) :
    |R.inChannels C p β (UV δ φ h V) - β / 72 * (YMR110x.NS⁻¹ * ∑ s, EV (rowsOf R hs) C.direct V₀ V s)| ≤
      Fintype.card (Site n) * PathData.loopsPrice p β A Λ := by
  have hN := YMR110x.NS_pos
  have h2 : ∀ s : Signed, |R.principal C p β (YM.Lattice.pull s 0 (UV δ φ h V)) - β * ((1/72) * EV (rowsOf R hs) C.direct V₀ V s)| ≤
      Fintype.card (Site n) * PathData.loopsPrice p β A Λ := fun s => by
    have h3 := R.volume_price C p β hβ (YM.Lattice.pull s 0 (UV δ φ h V)) hR
    rwa [base_cover h1 h0 R hs C p hV s] at h3
  have e : R.inChannels C p β (UV δ φ h V) - β / 72 * (YMR110x.NS⁻¹ * ∑ s, EV (rowsOf R hs) C.direct V₀ V s) =
      YMR110x.NS⁻¹ * ∑ s : Signed, (R.principal C p β (YM.Lattice.pull s 0 (UV δ φ h V)) - β * ((1/72) * EV (rowsOf R hs) C.direct V₀ V s)) := by
    rw [Finset.sum_sub_distrib, ← Finset.mul_sum, ← Finset.mul_sum]
    unfold PathData.inChannels YMR110x.NS
    ring
  rw [e, abs_mul, abs_of_pos (inv_pos.2 hN), inv_mul_le_iff₀ hN]
  refine (Finset.abs_sum_le_sum_abs _ _).trans ((Finset.sum_le_sum fun s _ => h2 s).trans (le_of_eq ?_))
  rw [Finset.sum_const, Finset.card_univ, nsmul_eq_mul]; rfl
end

/-- A large plaquette. -/
theorem channels_far {n : Side} {G : Gauge} (R : PathData G) (C : Clip) (p : BudgetPoint) {β σ A Λ : ℝ} (hβ : 0 ≤ β) (hR : R.Bounds C σ A Λ)
    {U : Config G n} (hU : ∃ f, p.threshold < G.chord (faceValue U f)) :
    β * (YMR110x.NS⁻¹ * (C.linear * p.threshold ^ 2)) - Fintype.card (Site n) * PathData.loopsPrice p β A Λ ≤ R.inChannels C p β U := by
  classical
  have hN := YMR110x.NS_pos
  obtain ⟨f, hf⟩ := hU
  have ht := p.threshold_pos
  have hl := C.tail_pos
  set K := Fintype.card (Site n) * PathData.loopsPrice p β A Λ with hK
  have h2 : ∀ s : Signed, β * (if s = 1 then C.linear * p.threshold ^ 2 else 0) - K ≤ R.principal C p β (YM.Lattice.pull s 0 U) := by
    intro s
    have h3 := (abs_le.1 (R.volume_price C p β hβ (YM.Lattice.pull s 0 U) hR)).1
    have h4 : (if s = 1 then C.linear * p.threshold ^ 2 else 0) ≤ ∑ x, R.baseTerm C p (YM.Lattice.pull s 0 U) x := by
      split_ifs with h5
      · subst h5
        rw [pull_id]
        refine le_trans ?_ (Finset.single_le_sum (fun x _ => R.base_nonneg C p U x) (Finset.mem_univ f))
        unfold PathData.baseTerm PathData.clipped
        rw [if_neg (not_le.2 hf)]
        have h6 : C.linear * p.threshold ^ 2 ≤ C.linear * p.threshold * G.chord (faceValue U f) := by
          rw [sq, ← mul_assoc]; exact mul_le_mul_of_nonneg_left hf.le (by positivity)
        refine h6.trans (le_add_of_nonneg_right ?_)
        split_ifs <;> positivity
      · exact Finset.sum_nonneg fun x _ => R.base_nonneg C p _ x
    have h7 := mul_le_mul_of_nonneg_left h4 hβ
    linarith
  have h8 := Finset.sum_le_sum fun s (_ : s ∈ Finset.univ) => h2 s
  rw [Finset.sum_sub_distrib, ← Finset.mul_sum, Finset.sum_ite_eq' Finset.univ (1 : Signed)] at h8
  simp only [Finset.mem_univ, if_true, Finset.sum_const, Finset.card_univ, nsmul_eq_mul] at h8
  have e : R.inChannels C p β U = YMR110x.NS⁻¹ * ∑ s : Signed, R.principal C p β (YM.Lattice.pull s 0 U) := rfl
  rw [e]
  have h9 := mul_le_mul_of_nonneg_left h8 (inv_pos.2 hN).le
  refine le_trans (le_of_eq ?_) h9
  have hN' : (Fintype.card Signed : ℝ) = YMR110x.NS := rfl
  rw [hN']
  field_simp
end YM.Sheets
#print axioms YM.Sheets.flat_fla
#print axioms YM.Sheets.gauge_cover
#print axioms YM.Sheets.UV_integral
#print axioms YM.Sheets.channels_near
#print axioms YM.Sheets.channels_far
