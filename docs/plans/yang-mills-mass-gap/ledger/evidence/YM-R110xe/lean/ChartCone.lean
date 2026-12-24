import Box
import Gauss
import Quat
import Mathlib.MeasureTheory.Measure.Haar.Unique
/-!
# YM-R110x, for Section 6: Haar measure of SU(2) in the gnomonic chart, one factor

`chart_one`: the image under `gn` of Haar measure on the half `0 < a0 u` of the group is Lebesgue measure on `ℝ³` with the
density `dens y = (volume ball4)⁻¹ * (1/4) (1 + |y|²)⁻²`.

The proof.  `rad x = x / |x|` maps `ℝ⁴` without the origin onto the group (`co`ordinates `a0, im 0, im 1, im 2`).
`cone` is the image of Lebesgue measure on the unit ball.  Left multiplication by `v` is the orthogonal matrix `lm v` in
these coordinates, so `cone` is left invariant (`cone_map`) and therefore a multiple of Haar measure (`cone_eq`).  The cone
over a set `S` of the chart is `{(t, t y) : 0 < t, t² (1 + |y|²) ≤ 1, y ∈ S}`; Fubini and the scaling of `ℝ³` give its
volume (`cone_chart`).
-/
set_option autoImplicit false
set_option maxHeartbeats 400000
set_option linter.unnecessarySeqFocus false
noncomputable section
namespace YMR110x
namespace Chart
open MeasureTheory Set Matrix
open scoped BigOperators ENNReal

/-- `field_simp`, then `ring1` if something is left. -/
macro "chart_fs" : tactic => `(tactic| first | (field_simp; ring1) | field_simp | ring1)

/-! ### Left multiplication in four real coordinates -/

/-- The matrix of the left multiplication by `v` in the coordinates `(a0, im 0, im 1, im 2)`. -/
def lm (v : SU2) : Matrix (Fin 4) (Fin 4) ℝ :=
  !![a0 v, -im v 0, -im v 1, -im v 2;
     im v 0, a0 v, im v 2, -im v 1;
     im v 1, -im v 2, a0 v, im v 0;
     im v 2, im v 1, -im v 0, a0 v]

theorem lm0 (v : SU2) (x : Fin 4 → ℝ) :
    (lm v).mulVec x 0 = a0 v * x 0 - im v 0 * x 1 - im v 1 * x 2 - im v 2 * x 3 := by
  simp [lm, Matrix.mulVec, dotProduct, Fin.sum_univ_four] <;> ring
theorem lm1 (v : SU2) (x : Fin 4 → ℝ) :
    (lm v).mulVec x 1 = im v 0 * x 0 + a0 v * x 1 + im v 2 * x 2 - im v 1 * x 3 := by
  simp [lm, Matrix.mulVec, dotProduct, Fin.sum_univ_four] <;> ring
theorem lm2 (v : SU2) (x : Fin 4 → ℝ) :
    (lm v).mulVec x 2 = im v 1 * x 0 - im v 2 * x 1 + a0 v * x 2 + im v 0 * x 3 := by
  simp [lm, Matrix.mulVec, dotProduct, Fin.sum_univ_four] <;> ring
theorem lm3 (v : SU2) (x : Fin 4 → ℝ) :
    (lm v).mulVec x 3 = im v 2 * x 0 + im v 1 * x 1 - im v 0 * x 2 + a0 v * x 3 := by
  simp [lm, Matrix.mulVec, dotProduct, Fin.sum_univ_four] <;> ring

theorem sphere4 (v : SU2) : a0 v ^ 2 + im v 0 ^ 2 + im v 1 ^ 2 + im v 2 ^ 2 = 1 := by
  have h := sphere v
  unfold sq2 at h
  rw [Fin.sum_univ_three] at h
  linarith

theorem lm_orth (v : SU2) : lm v * (lm v)ᵀ = 1 := by
  have h := sphere4 v
  ext i j
  fin_cases i <;> fin_cases j <;> simp [lm, Matrix.mul_apply, Fin.sum_univ_four] <;>
    first | linear_combination h | ring1

theorem lm_det (v : SU2) : |(lm v).det| = 1 := by
  have h := congrArg Matrix.det (lm_orth v)
  rw [Matrix.det_mul, Matrix.det_transpose, Matrix.det_one] at h
  rcases mul_self_eq_one_iff.1 h with h1 | h1 <;> rw [h1] <;> simp

theorem lm_mp (v : SU2) : MeasurePreserving (Matrix.toLin' (lm v)) (volume : Measure (Fin 4 → ℝ)) volume := by
  have hd := lm_det v
  have hne : (lm v).det ≠ 0 := fun h => by rw [h, abs_zero] at hd; exact zero_ne_one hd
  refine ⟨(LinearMap.continuous_of_finiteDimensional _).measurable, ?_⟩
  rw [Real.map_matrix_volume_pi_eq_smul_volume_pi hne, abs_inv, hd, inv_one, ENNReal.ofReal_one, one_smul]

theorem sq2_lm (v : SU2) (x : Fin 4 → ℝ) : sq2 ((lm v).mulVec x) = sq2 x := by
  have h := sphere4 v
  unfold sq2
  rw [Fin.sum_univ_four, Fin.sum_univ_four, lm0, lm1, lm2, lm3]
  linear_combination (x 0 ^ 2 + x 1 ^ 2 + x 2 ^ 2 + x 3 ^ 2) * h

/-! ### The radial projection -/

/-- The last three coordinates. -/
def tl (x : Fin 4 → ℝ) : Fin 3 → ℝ := fun k => x k.succ

theorem sq2_four (x : Fin 4 → ℝ) : sq2 x = x 0 ^ 2 + sq2 (tl x) := by
  unfold sq2 tl
  rw [Fin.sum_univ_succ]

theorem sq2_pos {x : Fin 4 → ℝ} (h : sq2 x ≠ 0) : 0 < sq2 x := lt_of_le_of_ne (sq2_nonneg x) (Ne.symm h)

theorem rad_aux {x : Fin 4 → ℝ} (h : sq2 x ≠ 0) :
    (x 0 / √(sq2 x)) ^ 2 + sq2 ((√(sq2 x))⁻¹ • tl x) = 1 := by
  have hs := sq2_pos h
  have h2 := sq2_four x
  rw [sq2_smul, inv_pow, div_pow, Real.sq_sqrt hs.le]
  field_simp
  linarith

/-- The radial projection of `ℝ⁴` onto the group (1 at the origin). -/
def rad (x : Fin 4 → ℝ) : SU2 :=
  if h : sq2 x = 0 then 1 else mkq (x 0 / √(sq2 x)) ((√(sq2 x))⁻¹ • tl x) (rad_aux h)

theorem re_rad {x : Fin 4 → ℝ} (h : sq2 x ≠ 0) : a0 (rad x) = x 0 / √(sq2 x) := by
  unfold rad; rw [dif_neg h, re_mkq]
theorem im_rad {x : Fin 4 → ℝ} (h : sq2 x ≠ 0) : im (rad x) = (√(sq2 x))⁻¹ • tl x := by
  unfold rad; rw [dif_neg h, im_mkq]

theorem cont_mk {X : Type*} [TopologicalSpace X] {f g : X → ℝ} (hf : Continuous f) (hg : Continuous g) :
    Continuous fun y => (⟨f y, g y⟩ : ℂ) := by
  have e : (fun y => (⟨f y, g y⟩ : ℂ)) = fun y => (f y : ℂ) + (g y : ℂ) * Complex.I := by
    funext y; apply Complex.ext <;> simp
  rw [e]; fun_prop

theorem rad_meas : Measurable rad := by
  have hs : MeasurableSet {x : Fin 4 → ℝ | sq2 x = 0} := (isClosed_eq sq2_cont continuous_const).measurableSet
  refine measurable_of_restrict_of_restrict_compl hs ?_ ?_
  · have e : ({x : Fin 4 → ℝ | sq2 x = 0}).restrict rad = fun _ => 1 := by
      funext x
      have hx : sq2 x.1 = 0 := x.2
      simp [Set.restrict, rad, hx]
    rw [e]; exact measurable_const
  · have e : ({x : Fin 4 → ℝ | sq2 x = 0}ᶜ).restrict rad =
        fun x => mkq (x.1 0 / √(sq2 x.1)) ((√(sq2 x.1))⁻¹ • tl x.1) (rad_aux x.2) := by
      funext x
      have hx : sq2 x.1 ≠ 0 := x.2
      simp only [Set.restrict_apply, rad, dif_neg hx]
    rw [e]
    apply Continuous.measurable
    unfold mkq
    refine Continuous.subtype_mk ?_ _
    have hne : ∀ x : ↥({x : Fin 4 → ℝ | sq2 x = 0}ᶜ), √(sq2 x.1) ≠ 0 := fun x =>
      (Real.sqrt_pos.2 (sq2_pos x.2)).ne'
    have hq : Continuous fun x : ↥({x : Fin 4 → ℝ | sq2 x = 0}ᶜ) => √(sq2 x.1) :=
      Real.continuous_sqrt.comp (sq2_cont.comp continuous_subtype_val)
    have h0 : Continuous fun x : ↥({x : Fin 4 → ℝ | sq2 x = 0}ᶜ) => x.1 0 / √(sq2 x.1) :=
      ((continuous_apply 0).comp continuous_subtype_val).div hq hne
    have h : ∀ a : Fin 3, Continuous fun x : ↥({x : Fin 4 → ℝ | sq2 x = 0}ᶜ) =>
        ((√(sq2 x.1))⁻¹ • tl x.1) a := fun a =>
      (hq.inv₀ hne).mul ((continuous_apply a.succ).comp continuous_subtype_val)
    refine continuous_matrix fun i j => ?_
    fin_cases i <;> fin_cases j
    · exact cont_mk h0 (h 2)
    · exact cont_mk (h 1) (h 0)
    · exact cont_mk (h 1).neg (h 0)
    · exact cont_mk h0 (h 2).neg

theorem rad_lm (v : SU2) {x : Fin 4 → ℝ} (h : sq2 x ≠ 0) : rad ((lm v).mulVec x) = v * rad x := by
  have h' : sq2 ((lm v).mulVec x) ≠ 0 := by rwa [sq2_lm]
  have hq : √(sq2 x) ≠ 0 := (Real.sqrt_pos.2 (sq2_pos h)).ne'
  have i0 : im (rad x) 0 = (√(sq2 x))⁻¹ * x 1 := by rw [im_rad h]; rfl
  have i1 : im (rad x) 1 = (√(sq2 x))⁻¹ * x 2 := by rw [im_rad h]; rfl
  have i2 : im (rad x) 2 = (√(sq2 x))⁻¹ * x 3 := by rw [im_rad h]; rfl
  refine ext_q ?_ (funext fun a => ?_)
  · rw [re_rad h', sq2_lm, lm0, re_mul, re_rad h, i0, i1, i2]
    chart_fs
  · rw [im_rad h', sq2_lm]
    fin_cases a
    · change (√(sq2 x))⁻¹ * (lm v).mulVec x 1 = im (v * rad x) 0
      rw [lm1, im_mul0, re_rad h, i0, i1, i2]
      chart_fs
    · change (√(sq2 x))⁻¹ * (lm v).mulVec x 2 = im (v * rad x) 1
      rw [lm2, im_mul1, re_rad h, i0, i1, i2]
      chart_fs
    · change (√(sq2 x))⁻¹ * (lm v).mulVec x 3 = im (v * rad x) 2
      rw [lm3, im_mul2, re_rad h, i0, i1, i2]
      chart_fs

/-! ### The cone measure -/

/-- The closed unit ball without its center. -/
def ball4 : Set (Fin 4 → ℝ) := {x | 0 < sq2 x ∧ sq2 x ≤ 1}

theorem ball4_meas : MeasurableSet ball4 :=
  (measurableSet_lt measurable_const sq2_cont.measurable).inter (measurableSet_le sq2_cont.measurable measurable_const)

/-- The volume of the cone over a set of the group. -/
def cone : Measure SU2 := Measure.map rad (volume.restrict ball4)

theorem cone_map (v : SU2) : Measure.map (fun u => v * u) cone = cone := by
  unfold cone
  have hL := lm_mp v
  have hpre : (Matrix.toLin' (lm v)) ⁻¹' ball4 = ball4 := by
    ext x
    simp only [mem_preimage, ball4, mem_setOf_eq, Matrix.toLin'_apply, sq2_lm]
  have hR : MeasurePreserving (Matrix.toLin' (lm v)) (volume.restrict ball4) (volume.restrict ball4) := by
    have h := hL.restrict_preimage ball4_meas
    rwa [hpre] at h
  rw [Measure.map_map (continuous_const_mul v).measurable rad_meas]
  have e : Measure.map ((fun u => v * u) ∘ rad) (volume.restrict ball4) =
      Measure.map (rad ∘ Matrix.toLin' (lm v)) (volume.restrict ball4) := by
    refine Measure.map_congr ?_
    refine (ae_restrict_iff' ball4_meas).2 (Filter.Eventually.of_forall fun x hx => ?_)
    simp only [Function.comp_apply, Matrix.toLin'_apply]
    exact (rad_lm v hx.1.ne').symm
  rw [e, ← Measure.map_map rad_meas hL.measurable, hR.map_eq]

instance : cone.IsMulLeftInvariant := ⟨cone_map⟩

theorem cone_univ : cone univ = volume ball4 := by
  unfold cone
  rw [Measure.map_apply rad_meas MeasurableSet.univ, preimage_univ, Measure.restrict_apply_univ]

theorem ball4_lt_top : volume ball4 < ∞ := by
  refine lt_of_le_of_lt (measure_mono ?_) (measure_closedBall_lt_top (x := (0 : Fin 4 → ℝ)) (r := 1))
  intro x hx
  rw [mem_closedBall_zero_iff, pi_norm_le_iff_of_nonneg zero_le_one]
  intro k
  rw [Real.norm_eq_abs]
  have h1 := sq2_coord x k
  have h2 : x k * x k = x k ^ 2 := by ring
  exact abs_le_one_iff_mul_self_le_one.2 (by rw [h2]; exact h1.trans hx.2)

theorem ball4_pos : 0 < volume ball4 := by
  have ho : IsOpen {x : Fin 4 → ℝ | 0 < sq2 x ∧ sq2 x < 1} :=
    (isOpen_lt continuous_const sq2_cont).inter (isOpen_lt sq2_cont continuous_const)
  have hne : ({x : Fin 4 → ℝ | 0 < sq2 x ∧ sq2 x < 1}).Nonempty := by
    refine ⟨fun _ => 1/4, ?_⟩
    have h : sq2 (fun _ : Fin 4 => (1/4 : ℝ)) = 1/4 := by
      unfold sq2; rw [Fin.sum_univ_four]; norm_num
    rw [mem_setOf_eq, h]; norm_num
  exact lt_of_lt_of_le (ho.measure_pos volume hne) (measure_mono fun x hx => ⟨hx.1, hx.2.le⟩)

instance : IsFiniteMeasure cone := ⟨by rw [cone_univ]; exact ball4_lt_top⟩

/-- The cone measure is a multiple of Haar measure. -/
theorem cone_eq : cone = volume ball4 • haar := by
  have h := Measure.haarMeasure_unique cone (⊤ : TopologicalSpace.PositiveCompacts SU2)
  rw [TopologicalSpace.PositiveCompacts.coe_top, cone_univ] at h
  exact h

/-! ### The chart -/

/-- The splitting of the first coordinate. -/
def sp (x : Fin 4 → ℝ) : ℝ × (Fin 3 → ℝ) := (x 0, tl x)

theorem sp_mp : MeasurePreserving sp (volume : Measure (Fin 4 → ℝ)) (volume.prod volume) := by
  have h := volume_preserving_piFinSuccAbove (fun _ : Fin 4 => ℝ) 0
  have e : sp = ⇑(MeasurableEquiv.piFinSuccAbove (fun _ : Fin 4 => ℝ) 0) := by funext x; rfl
  rw [e]; exact h

/-- The cone over a set of the chart, in split coordinates. -/
def coneSet (S : Set (Fin 3 → ℝ)) : Set (ℝ × (Fin 3 → ℝ)) :=
  {p | 0 < p.1 ∧ p.1 ^ 2 + sq2 p.2 ≤ 1 ∧ p.1⁻¹ • p.2 ∈ S}

theorem coneSet_meas {S : Set (Fin 3 → ℝ)} (hS : MeasurableSet S) : MeasurableSet (coneSet S) := by
  have h1 : MeasurableSet {p : ℝ × (Fin 3 → ℝ) | 0 < p.1} := measurableSet_lt measurable_const measurable_fst
  have h2 : MeasurableSet {p : ℝ × (Fin 3 → ℝ) | p.1 ^ 2 + sq2 p.2 ≤ 1} :=
    measurableSet_le ((measurable_fst.pow_const 2).add (sq2_cont.measurable.comp measurable_snd)) measurable_const
  have h3 : MeasurableSet ((fun p : ℝ × (Fin 3 → ℝ) => p.1⁻¹ • p.2) ⁻¹' S) :=
    (measurable_fst.inv.smul measurable_snd) hS
  exact h1.inter (h2.inter h3)

theorem gn_rad {x : Fin 4 → ℝ} (h : sq2 x ≠ 0) (h0 : x 0 ≠ 0) : gn (rad x) = (x 0)⁻¹ • tl x := by
  have hq : √(sq2 x) ≠ 0 := (Real.sqrt_pos.2 (sq2_pos h)).ne'
  funext a
  unfold gn
  rw [re_rad h, im_rad h]
  simp only [Pi.smul_apply, smul_eq_mul]
  chart_fs

theorem rad_pre (S : Set (Fin 3 → ℝ)) :
    rad ⁻¹' (gn ⁻¹' S ∩ {u | 0 < a0 u}) ∩ ball4 = sp ⁻¹' coneSet S := by
  ext x
  simp only [mem_inter_iff, mem_preimage, mem_setOf_eq, ball4, coneSet, sp]
  constructor
  · rintro ⟨⟨hS, hpos⟩, h1, h2⟩
    have hne : sq2 x ≠ 0 := h1.ne'
    have hq : 0 < √(sq2 x) := Real.sqrt_pos.2 h1
    rw [re_rad hne] at hpos
    have hx0 : 0 < x 0 := by
      have h3 := mul_pos hpos hq
      rwa [div_mul_cancel₀ _ hq.ne'] at h3
    refine ⟨hx0, ?_, ?_⟩
    · rw [← sq2_four]; exact h2
    · rw [← gn_rad hne hx0.ne']; exact hS
  · rintro ⟨hx0, h2, hS⟩
    rw [← sq2_four] at h2
    have h1 : 0 < sq2 x := by
      rw [sq2_four]
      have h3 := sq2_nonneg (tl x)
      have h4 := pow_pos hx0 2
      linarith
    have hne : sq2 x ≠ 0 := h1.ne'
    refine ⟨⟨?_, ?_⟩, h1, h2⟩
    · rw [gn_rad hne hx0.ne']; exact hS
    · rw [re_rad hne]; exact div_pos hx0 (Real.sqrt_pos.2 h1)

/-- The density of one slice `t` of the cone. -/
def gg (t : ℝ) (y : Fin 3 → ℝ) : ℝ≥0∞ := if 0 < t ∧ t ^ 2 * (1 + sq2 y) ≤ 1 then ENNReal.ofReal (t ^ 3) else 0

theorem gg_meas : Measurable (Function.uncurry gg) := by
  have h : MeasurableSet {p : ℝ × (Fin 3 → ℝ) | 0 < p.1 ∧ p.1 ^ 2 * (1 + sq2 p.2) ≤ 1} :=
    (measurableSet_lt measurable_const measurable_fst).inter
      (measurableSet_le ((measurable_fst.pow_const 2).mul (measurable_const.add (sq2_cont.measurable.comp measurable_snd)))
        measurable_const)
  exact Measurable.ite h (ENNReal.measurable_ofReal.comp (measurable_fst.pow_const 3)) measurable_const

theorem slice_vol (S : Set (Fin 3 → ℝ)) (t : ℝ) :
    volume (Prod.mk t ⁻¹' coneSet S) = ∫⁻ y in S, gg t y := by
  by_cases ht : 0 < t
  · have ht0 : t ≠ 0 := ht.ne'
    have hD : MeasurableSet {y : Fin 3 → ℝ | t ^ 2 * (1 + sq2 y) ≤ 1} :=
      measurableSet_le (measurable_const.mul (measurable_const.add sq2_cont.measurable)) measurable_const
    have e1 : Prod.mk t ⁻¹' coneSet S =
        (fun w : Fin 3 → ℝ => t⁻¹ • w) ⁻¹' (S ∩ {y | t ^ 2 * (1 + sq2 y) ≤ 1}) := by
      ext w
      simp only [mem_preimage, coneSet, mem_setOf_eq, mem_inter_iff, sq2_smul]
      have e : t ^ 2 * (1 + t⁻¹ ^ 2 * sq2 w) = t ^ 2 + sq2 w := by chart_fs
      rw [e]
      tauto
    have e2 : ∀ y, gg t y =
        ({y : Fin 3 → ℝ | t ^ 2 * (1 + sq2 y) ≤ 1}).indicator (fun _ => ENNReal.ofReal (t ^ 3)) y := by
      intro y
      simp only [gg, indicator_apply, mem_setOf_eq, ht, true_and]
    rw [e1, Measure.addHaar_preimage_smul volume (inv_ne_zero ht0), Module.finrank_fin_fun]
    simp_rw [e2]
    rw [lintegral_indicator hD, Measure.restrict_restrict hD, lintegral_const, Measure.restrict_apply_univ,
      inter_comm, inv_pow, inv_inv, abs_of_pos (pow_pos ht 3)]
  · have e1 : Prod.mk t ⁻¹' coneSet S = ∅ := by
      ext w
      simp only [mem_preimage, coneSet, mem_setOf_eq, mem_empty_iff_false, iff_false]
      exact fun h => ht h.1
    have e2 : ∀ y, gg t y = 0 := fun y => by simp only [gg, ht, false_and, if_false]
    rw [e1, measure_empty]
    simp_rw [e2]
    rw [lintegral_zero]

theorem inner_int (y : Fin 3 → ℝ) : ∫⁻ t, gg t y = ENNReal.ofReal ((len y)⁻¹ ^ 4 / 4) := by
  have hl := len_pos y
  have hs : 0 < (len y)⁻¹ := inv_pos.2 hl
  have hset : ∀ t : ℝ, (0 < t ∧ t ^ 2 * (1 + sq2 y) ≤ 1) ↔ t ∈ Ioc 0 (len y)⁻¹ := by
    intro t
    rw [← len_sq y, ← mul_pow, mem_Ioc]
    refine and_congr_right fun h0 => ?_
    have h3 : 0 < t * len y := mul_pos h0 hl
    constructor
    · intro h1
      have h2 : t * len y ≤ 1 := le_of_not_gt fun hc => by nlinarith
      calc t = t * len y * (len y)⁻¹ := (mul_inv_cancel_right₀ hl.ne' t).symm
        _ ≤ 1 * (len y)⁻¹ := mul_le_mul_of_nonneg_right h2 hs.le
        _ = (len y)⁻¹ := one_mul _
    · intro h1
      have h2 : t * len y ≤ 1 := by
        calc t * len y ≤ (len y)⁻¹ * len y := mul_le_mul_of_nonneg_right h1 hl.le
          _ = 1 := inv_mul_cancel₀ hl.ne'
      exact pow_le_one₀ h3.le h2
  have e : (fun t => gg t y) = (Ioc 0 (len y)⁻¹).indicator fun t => ENNReal.ofReal (t ^ 3) := by
    funext t
    simp only [gg, indicator_apply]
    exact if_congr (hset t) rfl rfl
  rw [e, lintegral_indicator measurableSet_Ioc,
    ← ofReal_integral_eq_lintegral_ofReal ((continuous_pow 3).integrableOn_Ioc)
      ((ae_restrict_iff' measurableSet_Ioc).2 (Filter.Eventually.of_forall fun t ht => pow_nonneg ht.1.le 3)),
    ← intervalIntegral.integral_of_le hs.le, integral_pow]
  congr 1
  norm_num

/-- The volume of the cone over a set of the chart. -/
theorem cone_chart {S : Set (Fin 3 → ℝ)} (hS : MeasurableSet S) :
    cone (gn ⁻¹' S ∩ {u | 0 < a0 u}) = ∫⁻ y in S, ENNReal.ofReal ((len y)⁻¹ ^ 4 / 4) := by
  have hA : MeasurableSet (gn ⁻¹' S ∩ {u : SU2 | 0 < a0 u}) :=
    (gn_meas hS).inter (isOpen_lt continuous_const continuous_a0).measurableSet
  have hK := coneSet_meas hS
  unfold cone
  rw [Measure.map_apply rad_meas hA, Measure.restrict_apply (rad_meas hA), rad_pre,
    sp_mp.measure_preimage hK.nullMeasurableSet, Measure.prod_apply hK]
  simp_rw [slice_vol]
  rw [lintegral_lintegral_swap gg_meas.aemeasurable]
  simp_rw [inner_int]

/-- The density of Haar measure in the gnomonic chart. -/
def dens (y : Fin 3 → ℝ) : ℝ≥0∞ := (volume ball4)⁻¹ * ENNReal.ofReal ((len y)⁻¹ ^ 4 / 4)

theorem dens_meas : Measurable dens := by
  unfold dens
  exact measurable_const.mul (ENNReal.measurable_ofReal.comp
    (((len_cont.inv₀ fun y => (len_pos y).ne').pow 4).div_const 4).measurable)

/-- **Haar measure in the gnomonic chart.** -/
theorem chart_one :
    Measure.map gn (haar.restrict {u | 0 < a0 u}) = (volume : Measure (Fin 3 → ℝ)).withDensity dens := by
  refine Measure.ext fun S hS => ?_
  have h0 : volume ball4 ≠ 0 := ball4_pos.ne'
  have h1 : volume ball4 ≠ ∞ := ball4_lt_top.ne
  rw [Measure.map_apply gn_meas hS, Measure.restrict_apply (gn_meas hS), withDensity_apply _ hS]
  unfold dens
  rw [lintegral_const_mul' _ _ (ENNReal.inv_ne_top.2 h0), ← cone_chart hS, cone_eq, Measure.smul_apply, smul_eq_mul,
    ← mul_assoc, ENNReal.inv_mul_cancel h0 h1, one_mul]

end Chart
end YMR110x
#print axioms YMR110x.Chart.chart_one
