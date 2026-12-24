import ChartCone
/-!
# YM-R110x, for Section 6: Haar measure of SU(2) in the gnomonic chart

`small ι r`: the fields `V : ι → SU(2)` with `0 < a0 (V i)` and all gnomonic coordinates at most `r` in absolute value.

`chart_integral`: there is a constant `c0 > 0` such that for every finite index type `ι`, every measurable `F` and every `r`

    ∫ V in small ι r, F V  =  ∫ y in {|y j| ≤ r}, (∏ i, c0 / (1 + |y_i|²)²) * F (nn ∘ y),

where the first integral is with respect to the product of the Haar measures and the second with respect to Lebesgue
measure on `ι × Fin 3 → ℝ`.  No integrability is assumed: both sides are Bochner integrals, and the proof goes through an
identity of measures.

The steps: `chart_one` (one factor, `ChartCone.lean`); `pi_dens` (a product of measures with densities has the product
density); `map_upper` (the image of the product measure under the chart); `chart_pi` (the formula with the coordinates
grouped as `ι → Fin 3 → ℝ`); `unc_mp` (the regrouping to `ι × Fin 3 → ℝ` preserves Lebesgue measure).
-/
set_option autoImplicit false
set_option maxHeartbeats 400000
noncomputable section
namespace YMR110x
open MeasureTheory Set
open scoped BigOperators ENNReal
namespace Chart

/-! ### The real density -/

/-- The density as a real number. -/
def dr (y : Fin 3 → ℝ) : ℝ := (volume ball4).toReal⁻¹ * ((len y)⁻¹ ^ 4 / 4)

theorem ball4_real : 0 < (volume ball4).toReal := ENNReal.toReal_pos ball4_pos.ne' ball4_lt_top.ne

theorem dr_nonneg (y : Fin 3 → ℝ) : 0 ≤ dr y := by
  unfold dr
  have h1 := ball4_real
  have h2 := len_pos y
  positivity

theorem dr_cont : Continuous dr :=
  continuous_const.mul (((len_cont.inv₀ fun y => (len_pos y).ne').pow 4).div_const 4)

theorem dens_eq (y : Fin 3 → ℝ) : dens y = ENNReal.ofReal (dr y) := by
  unfold dens dr
  rw [ENNReal.ofReal_mul (inv_nonneg.2 ball4_real.le), ENNReal.ofReal_inv_of_pos ball4_real,
    ENNReal.ofReal_toReal ball4_lt_top.ne]

/-- The constant of the statement. -/
def c0v : ℝ := (4 * (volume ball4).toReal)⁻¹

theorem c0v_pos : 0 < c0v := by
  unfold c0v
  have h1 := ball4_real
  positivity

theorem dr_eq (y : Fin 3 → ℝ) : dr y = c0v / (1 + sq2 y) ^ 2 := by
  have h1 := ball4_real.ne'
  have h2 : 0 < 1 + sq2 y := by linarith [sq2_nonneg y]
  have h3 := h2.ne'
  have h4 : len y ^ 4 = (1 + sq2 y) ^ 2 := by rw [← len_sq]; ring
  unfold dr c0v
  rw [inv_pow, h4]
  chart_fs

instance dens_fin : IsFiniteMeasure ((volume : Measure (Fin 3 → ℝ)).withDensity dens) := by
  rw [← chart_one]; infer_instance

theorem dr_int : Integrable dr (volume : Measure (Fin 3 → ℝ)) := by
  refine ⟨dr_cont.aestronglyMeasurable, ?_⟩
  rw [hasFiniteIntegral_iff_ofReal (Filter.Eventually.of_forall dr_nonneg)]
  have h : ∫⁻ y, ENNReal.ofReal (dr y) = ((volume : Measure (Fin 3 → ℝ)).withDensity dens) univ := by
    rw [withDensity_apply _ MeasurableSet.univ, Measure.restrict_univ]
    simp_rw [dens_eq]
  rw [h]
  exact measure_lt_top _ _

/-! ### Products -/

variable {ι : Type} [Fintype ι]

/-- The integral of a product over a box is the product of the integrals. -/
theorem lint_prod (s : ι → Set (Fin 3 → ℝ)) (hs : ∀ i, MeasurableSet (s i)) :
    ∫⁻ y in univ.pi s, ∏ i, dens (y i) ∂Measure.pi (fun _ : ι => (volume : Measure (Fin 3 → ℝ))) =
      ∏ i, ∫⁻ y in s i, dens y := by
  have hf : ∀ i, Integrable ((s i).indicator dr) (volume : Measure (Fin 3 → ℝ)) := fun i => dr_int.indicator (hs i)
  have h0 : ∀ i y, 0 ≤ (s i).indicator dr y := fun i y => indicator_nonneg (fun y _ => dr_nonneg y) y
  have e1 : ∀ y : ι → Fin 3 → ℝ, (univ.pi s).indicator (fun y => ∏ i, dens (y i)) y =
      ENNReal.ofReal (∏ i, (s i).indicator dr (y i)) := by
    intro y
    rw [ENNReal.ofReal_prod_of_nonneg fun i _ => h0 i (y i)]
    by_cases hy : y ∈ univ.pi s
    · rw [indicator_of_mem hy]
      refine Finset.prod_congr rfl fun i _ => ?_
      rw [indicator_of_mem (hy i (mem_univ i)), dens_eq]
    · rw [indicator_of_notMem hy]
      obtain ⟨i, hi⟩ : ∃ i, y i ∉ s i := by
        by_contra hc
        exact hy fun i _ => not_not.1 fun h => hc ⟨i, h⟩
      exact (Finset.prod_eq_zero (Finset.mem_univ i) (by rw [indicator_of_notMem hi, ENNReal.ofReal_zero])).symm
  rw [← lintegral_indicator (MeasurableSet.univ_pi hs)]
  simp_rw [e1]
  rw [← ofReal_integral_eq_lintegral_ofReal (Integrable.fintype_prod hf)
      (Filter.Eventually.of_forall fun y => Finset.prod_nonneg fun i _ => h0 i (y i)),
    integral_fintype_prod_eq_prod, ENNReal.ofReal_prod_of_nonneg fun i _ => integral_nonneg (h0 i)]
  refine Finset.prod_congr rfl fun i _ => ?_
  rw [ofReal_integral_eq_lintegral_ofReal (hf i) (Filter.Eventually.of_forall (h0 i)), ← lintegral_indicator (hs i)]
  refine lintegral_congr fun y => ?_
  by_cases hy : y ∈ s i
  · rw [indicator_of_mem hy, indicator_of_mem hy, dens_eq]
  · rw [indicator_of_notMem hy, indicator_of_notMem hy, ENNReal.ofReal_zero]

/-- A product of measures with densities has the product density. -/
theorem pi_dens (ι : Type) [Fintype ι] :
    Measure.pi (fun _ : ι => (volume : Measure (Fin 3 → ℝ)).withDensity dens) =
      (Measure.pi fun _ : ι => (volume : Measure (Fin 3 → ℝ))).withDensity fun y => ∏ i, dens (y i) := by
  refine Measure.pi_eq fun s hs => ?_
  rw [withDensity_apply _ (MeasurableSet.univ_pi hs), lint_prod s hs]
  exact Finset.prod_congr rfl fun i _ => (withDensity_apply _ (hs i)).symm

/-- The half of the group on which the chart is defined. -/
def upper : Set SU2 := {u | 0 < a0 u}

theorem upper_meas : MeasurableSet upper := (isOpen_lt continuous_const continuous_a0).measurableSet

/-- The chart and its inverse on a product. -/
def gnP (ι : Type) (V : ι → SU2) : ι → Fin 3 → ℝ := fun i => gn (V i)
def nnP (ι : Type) (y : ι → Fin 3 → ℝ) : ι → SU2 := fun i => nn (y i)

omit [Fintype ι] in
theorem gnP_meas : Measurable (gnP ι) := measurable_pi_lambda _ fun i => gn_meas.comp (measurable_pi_apply i)
omit [Fintype ι] in
theorem nnP_meas : Measurable (nnP ι) :=
  measurable_pi_lambda _ fun i => nn_cont.measurable.comp (measurable_pi_apply i)

/-- The image of the product of the Haar measures on the upper halves. -/
theorem map_upper (ι : Type) [Fintype ι] :
    Measure.map (gnP ι) ((Measure.pi fun _ : ι => haar).restrict (univ.pi fun _ => upper)) =
      (Measure.pi fun _ : ι => (volume : Measure (Fin 3 → ℝ))).withDensity fun y => ∏ i, dens (y i) := by
  rw [Measure.restrict_pi_pi, ← pi_dens, ← chart_one]
  exact Measure.pi_map_pi fun _ => gn_meas.aemeasurable

/-- The box of the coordinates, grouped by the factors. -/
def boxP (ι : Type) (r : ℝ) : Set (ι → Fin 3 → ℝ) := {y | ∀ i a, |y i a| ≤ r}

theorem boxP_meas (r : ℝ) : MeasurableSet (boxP ι r) := by
  have e : boxP ι r = ⋂ i, ⋂ a, {y : ι → Fin 3 → ℝ | |y i a| ≤ r} := by
    ext y; simp only [boxP, mem_setOf_eq, mem_iInter]
  rw [e]
  exact MeasurableSet.iInter fun i => MeasurableSet.iInter fun a =>
    (isClosed_le (by fun_prop) continuous_const).measurableSet

theorem prod_dens (y : ι → Fin 3 → ℝ) : ∏ i, dens (y i) = ENNReal.ofReal (∏ i, dr (y i)) := by
  rw [ENNReal.ofReal_prod_of_nonneg fun i _ => dr_nonneg (y i)]
  exact Finset.prod_congr rfl fun i _ => dens_eq (y i)

end Chart
open Chart

/-- The fields in the domain of the chart with all coordinates at most `r`. -/
def small (ι : Type) (r : ℝ) : Set (ι → SU2) := {V | ∀ i, 0 < a0 (V i) ∧ ∀ a, |gn (V i) a| ≤ r}

namespace Chart
variable {ι : Type} [Fintype ι]

theorem small_eq (ι : Type) (r : ℝ) : small ι r = (univ.pi fun _ : ι => upper) ∩ gnP ι ⁻¹' boxP ι r := by
  ext V
  constructor
  · intro h
    exact ⟨fun i _ => (h i).1, fun i a => (h i).2 a⟩
  · rintro ⟨h1, h2⟩ i
    exact ⟨h1 i (mem_univ i), fun a => h2 i a⟩

/-- The formula with the coordinates grouped by the factors. -/
theorem chart_pi (F : (ι → SU2) → ℝ) (hF : Measurable F) (r : ℝ) :
    ∫ V in small ι r, F V ∂(Measure.pi fun _ : ι => haar) =
      ∫ y in boxP ι r, (∏ i, dr (y i)) * F (nnP ι y) ∂(Measure.pi fun _ : ι => (volume : Measure (Fin 3 → ℝ))) := by
  have hB : MeasurableSet (boxP ι r) := boxP_meas r
  have hH : MeasurableSet (univ.pi fun _ : ι => upper) := MeasurableSet.univ_pi fun _ => upper_meas
  have hG : Measurable ((boxP ι r).indicator fun y => F (nnP ι y)) := (hF.comp nnP_meas).indicator hB
  have e1 : EqOn ((gnP ι ⁻¹' boxP ι r).indicator F)
      (fun V => (boxP ι r).indicator (fun y => F (nnP ι y)) (gnP ι V)) (univ.pi fun _ : ι => upper) := by
    intro V hV
    have hN : nnP ι (gnP ι V) = V := funext fun i => nn_gn (V i) (hV i (mem_univ i))
    by_cases hy : gnP ι V ∈ boxP ι r
    · rw [indicator_of_mem (show V ∈ gnP ι ⁻¹' boxP ι r from hy)]
      change F V = (boxP ι r).indicator (fun y => F (nnP ι y)) (gnP ι V)
      rw [indicator_of_mem hy, hN]
    · rw [indicator_of_notMem (show V ∉ gnP ι ⁻¹' boxP ι r from hy)]
      change (0 : ℝ) = (boxP ι r).indicator (fun y => F (nnP ι y)) (gnP ι V)
      rw [indicator_of_notMem hy]
  have hdm : Measurable fun y : ι → Fin 3 → ℝ => ∏ i, dens (y i) :=
    Finset.measurable_prod _ fun i _ => dens_meas.comp (measurable_pi_apply i)
  have hdf : ∀ᵐ y ∂(Measure.pi fun _ : ι => (volume : Measure (Fin 3 → ℝ))), ∏ i, dens (y i) < ∞ :=
    Filter.Eventually.of_forall fun y => by rw [prod_dens]; exact ENNReal.ofReal_lt_top
  calc ∫ V in small ι r, F V ∂(Measure.pi fun _ : ι => haar)
      = ∫ V in univ.pi fun _ : ι => upper, (gnP ι ⁻¹' boxP ι r).indicator F V ∂(Measure.pi fun _ : ι => haar) := by
        rw [small_eq, setIntegral_indicator (gnP_meas hB)]
    _ = ∫ V in univ.pi fun _ : ι => upper, (boxP ι r).indicator (fun y => F (nnP ι y)) (gnP ι V)
          ∂(Measure.pi fun _ : ι => haar) := setIntegral_congr_fun hH e1
    _ = ∫ y, (boxP ι r).indicator (fun y => F (nnP ι y)) y
          ∂(Measure.map (gnP ι) ((Measure.pi fun _ : ι => haar).restrict (univ.pi fun _ => upper))) :=
        (integral_map gnP_meas.aemeasurable hG.aestronglyMeasurable).symm
    _ = ∫ y, (boxP ι r).indicator (fun y => F (nnP ι y)) y
          ∂((Measure.pi fun _ : ι => (volume : Measure (Fin 3 → ℝ))).withDensity fun y => ∏ i, dens (y i)) := by
        rw [map_upper]
    _ = ∫ y, (∏ i, dens (y i)).toReal • (boxP ι r).indicator (fun y => F (nnP ι y)) y
          ∂(Measure.pi fun _ : ι => (volume : Measure (Fin 3 → ℝ))) :=
        integral_withDensity_eq_integral_toReal_smul hdm hdf _
    _ = ∫ y, (boxP ι r).indicator (fun y => (∏ i, dr (y i)) * F (nnP ι y)) y
          ∂(Measure.pi fun _ : ι => (volume : Measure (Fin 3 → ℝ))) := by
        refine integral_congr_ae (Filter.Eventually.of_forall fun y => ?_)
        change (∏ i, dens (y i)).toReal • (boxP ι r).indicator (fun y => F (nnP ι y)) y =
          (boxP ι r).indicator (fun y => (∏ i, dr (y i)) * F (nnP ι y)) y
        rw [prod_dens, ENNReal.toReal_ofReal (Finset.prod_nonneg fun i _ => dr_nonneg (y i))]
        by_cases hy : y ∈ boxP ι r
        · rw [indicator_of_mem hy, indicator_of_mem hy, smul_eq_mul]
        · rw [indicator_of_notMem hy, indicator_of_notMem hy, smul_zero]
    _ = ∫ y in boxP ι r, (∏ i, dr (y i)) * F (nnP ι y) ∂(Measure.pi fun _ : ι => (volume : Measure (Fin 3 → ℝ))) :=
        integral_indicator hB

/-! ### The order of the coordinates -/

/-- The coordinates grouped by the factors, and as one family. -/
def unc (ι : Type) : (ι → Fin 3 → ℝ) ≃ᵐ (ι × Fin 3 → ℝ) where
  toFun y := fun p => y p.1 p.2
  invFun z := fun i a => z (i, a)
  left_inv _ := rfl
  right_inv _ := rfl
  measurable_toFun := measurable_pi_lambda _ fun p => (measurable_pi_apply p.2).comp (measurable_pi_apply p.1)
  measurable_invFun := measurable_pi_lambda _ fun i => measurable_pi_lambda _ fun a => measurable_pi_apply (i, a)

theorem unc_map (ι : Type) [Fintype ι] :
    Measure.map (unc ι) (Measure.pi fun _ : ι => (volume : Measure (Fin 3 → ℝ))) =
      Measure.pi fun _ : ι × Fin 3 => (volume : Measure ℝ) := by
  symm
  refine Measure.pi_eq fun t ht => ?_
  have e : (unc ι) ⁻¹' (univ.pi t) = univ.pi fun i => univ.pi fun a => t (i, a) := by
    ext y
    constructor
    · intro h i _ a _
      exact h (i, a) (mem_univ _)
    · intro h p _
      exact h p.1 (mem_univ _) p.2 (mem_univ _)
  rw [Measure.map_apply (unc ι).measurable (MeasurableSet.univ_pi ht), e, Measure.pi_pi]
  simp_rw [volume_pi_pi]
  exact (Fintype.prod_prod_type fun p => (volume : Measure ℝ) (t p)).symm

theorem unc_mp (ι : Type) [Fintype ι] :
    MeasurePreserving (unc ι) (Measure.pi fun _ : ι => (volume : Measure (Fin 3 → ℝ))) volume :=
  ⟨(unc ι).measurable, unc_map ι⟩

/-- The box of the coordinates as one family. -/
def boxZ (ι : Type) (r : ℝ) : Set (ι × Fin 3 → ℝ) := {y | ∀ j, |y j| ≤ r}

theorem boxZ_meas (r : ℝ) : MeasurableSet (boxZ ι r) := by
  have e : boxZ ι r = ⋂ j, {y : ι × Fin 3 → ℝ | |y j| ≤ r} := by
    ext y; simp only [boxZ, mem_setOf_eq, mem_iInter]
  rw [e]
  exact MeasurableSet.iInter fun j => (isClosed_le (by fun_prop) continuous_const).measurableSet

end Chart
open Chart

/-- **Haar measure in the gnomonic chart**, for a product of copies of SU(2). -/
theorem chart_integral : ∃ c0 : ℝ, 0 < c0 ∧ ∀ (ι : Type) [Fintype ι] (F : (ι → SU2) → ℝ), Measurable F → ∀ r : ℝ,
    ∫ V in small ι r, F V ∂(Measure.pi fun _ : ι => haar) =
      ∫ y in {y : ι × Fin 3 → ℝ | ∀ j, |y j| ≤ r},
        (∏ i, c0 / (1 + sq2 fun a => y (i, a)) ^ 2) * F (fun i => nn fun a => y (i, a)) := by
  refine ⟨c0v, c0v_pos, fun ι _ F hF r => ?_⟩
  have hB : MeasurableSet (boxP ι r) := boxP_meas r
  have hZ : MeasurableSet (boxZ ι r) := boxZ_meas r
  rw [chart_pi F hF r]
  change ∫ y in boxP ι r, (∏ i, dr (y i)) * F (nnP ι y) ∂(Measure.pi fun _ : ι => (volume : Measure (Fin 3 → ℝ))) =
    ∫ y in boxZ ι r, (∏ i, c0v / (1 + sq2 fun a => y (i, a)) ^ 2) * F (fun i => nn fun a => y (i, a))
  rw [← integral_indicator hB, ← integral_indicator hZ,
    ← (unc_mp ι).integral_comp' ((boxZ ι r).indicator fun y : ι × Fin 3 → ℝ =>
      (∏ i, c0v / (1 + sq2 fun a => y (i, a)) ^ 2) * F (fun i => nn fun a => y (i, a)))]
  refine integral_congr_ae (Filter.Eventually.of_forall fun y => ?_)
  change (boxP ι r).indicator (fun y => (∏ i, dr (y i)) * F (nnP ι y)) y =
    (boxZ ι r).indicator (fun y : ι × Fin 3 → ℝ =>
      (∏ i, c0v / (1 + sq2 fun a => y (i, a)) ^ 2) * F (fun i => nn fun a => y (i, a))) (unc ι y)
  by_cases hy : y ∈ boxP ι r
  · have hz : unc ι y ∈ boxZ ι r := fun j => hy j.1 j.2
    rw [indicator_of_mem hy, indicator_of_mem hz]
    have e : ∏ i, dr (y i) = ∏ i, c0v / (1 + sq2 fun a => unc ι y (i, a)) ^ 2 :=
      Finset.prod_congr rfl fun i _ => dr_eq (y i)
    rw [e]
    rfl
  · have hz : unc ι y ∉ boxZ ι r := fun h => hy fun i a => h (i, a)
    rw [indicator_of_notMem hy, indicator_of_notMem hz]

end YMR110x
#print axioms YMR110x.chart_integral
