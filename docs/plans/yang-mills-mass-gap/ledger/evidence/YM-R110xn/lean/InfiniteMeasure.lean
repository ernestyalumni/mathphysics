import InfiniteLimit
import Mathlib.MeasureTheory.Measure.Prokhorov
import Mathlib.MeasureTheory.Function.ContinuousMapDense
import Mathlib.MeasureTheory.Constructions.Cylinders
import Mathlib.Topology.Metrizable.Urysohn
/-!
# YM-R110x: the limit as a probability measure on the fields on `ℤ² × (ZMod l)²`

* `boxLaw l β x y`: the state on the box as a probability measure on the fields on `ℤ⁴`;  `boxLaw_integral`.
* `seqLaw n`: this measure for the box with the sides `N n = 8 (n + l + 1)`, moved by `(n, n)`, so that the origin is far from
  the stack of flipped plaquettes.  `seqLaw_near`: for a function of the links in a rectangle, moved by any `(t, s) ∈ ℤ²`, its
  integrals are close to `om l β F`, with an error that does not depend on `F` apart from its bound.
* `exists_state`: the probability measures on the compact space of fields are compact, so there is a limit `μ` along an
  ultrafilter; for continuous functions its integrals are `om`, and the error bound extends this to all measurable ones.
* `state_inv`: `μ` is invariant under the translations of the long plane.
-/
set_option autoImplicit false
set_option maxHeartbeats 800000
noncomputable section
namespace OnePage
open MeasureTheory Filter Topology Set
open YMR110x (links)
open scoped ENNReal BoundedContinuousFunction

instance : CompactSpace ZField := inferInstance
instance : T2Space ZField := inferInstance
instance : BorelSpace ZField := inferInstance

/-! ### The state on a box as a measure -/

section Box
variable (l : ℕ) (β : ℝ) (x y : ℕ) [NeZero x] [NeZero y] [NeZero l]

/-- The weight of the class `b` as a measure on the fields on `ℤ⁴`. -/
def classLaw (b : Bool) : Measure ZField :=
  ((links (bx x y l)).withDensity fun U => ENNReal.ofReal (Real.exp (-β * action b U))).map unwrap

/-- The state on a box as a measure on the fields on `ℤ⁴`. -/
def boxLaw : Measure ZField :=
  (ENNReal.ofReal (Z (bx x y l) false β + Z (bx x y l) true β))⁻¹ • (classLaw l β x y false + classLaw l β x y true)

theorem weight_cont (b : Bool) : Continuous fun U : Field (bx x y l) => Real.exp (-β * action b U) :=
  Real.continuous_exp.comp (continuous_const.mul (YMR110x.continuous_action b))

theorem classLaw_univ (b : Bool) : classLaw l β x y b univ = ENNReal.ofReal (Z (bx x y l) b β) := by
  unfold classLaw
  rw [Measure.map_apply unwrap_meas MeasurableSet.univ, preimage_univ, withDensity_apply _ MeasurableSet.univ,
    Measure.restrict_univ]
  exact (ofReal_integral_eq_lintegral_ofReal (YMR110x.integrable_weight b β)
    (Eventually.of_forall fun U => (Real.exp_pos _).le)).symm

instance (b : Bool) : IsFiniteMeasure (classLaw l β x y b) := ⟨by rw [classLaw_univ]; exact ENNReal.ofReal_lt_top⟩

theorem classLaw_integral (b : Bool) {F : ZField → ℝ} (hm : Measurable F) :
    ∫ U, F U ∂classLaw l β x y b = num (bx x y l) b β F := by
  unfold classLaw
  rw [integral_map unwrap_meas.aemeasurable hm.stronglyMeasurable.aestronglyMeasurable,
    integral_withDensity_eq_integral_toReal_smul (weight_cont l β x y b).measurable.ennreal_ofReal
      (Eventually.of_forall fun U => ENNReal.ofReal_lt_top)]
  refine integral_congr_ae (Eventually.of_forall fun U => ?_)
  change (ENNReal.ofReal (Real.exp (-β * action b U))).toReal • F (unwrap U) = F (unwrap U) * Real.exp (-β * action b U)
  rw [ENNReal.toReal_ofReal (Real.exp_pos _).le, smul_eq_mul, mul_comm]

theorem Zsum_pos : 0 < Z (bx x y l) false β + Z (bx x y l) true β :=
  add_pos (YMR110x.Z_pos (L := bx x y l) false β) (YMR110x.Z_pos (L := bx x y l) true β)

instance : IsProbabilityMeasure (boxLaw l β x y) := ⟨by
  have h1 : 0 < Z (bx x y l) false β := YMR110x.Z_pos (L := bx x y l) false β
  have h2 : 0 < Z (bx x y l) true β := YMR110x.Z_pos (L := bx x y l) true β
  unfold boxLaw
  rw [Measure.smul_apply, Measure.add_apply, classLaw_univ, classLaw_univ, ← ENNReal.ofReal_add h1.le h2.le, smul_eq_mul]
  exact ENNReal.inv_mul_cancel (ENNReal.ofReal_pos.2 (Zsum_pos l β x y)).ne' ENNReal.ofReal_ne_top⟩

theorem boxLaw_integral {F : ZField → ℝ} (hm : Measurable F) {a : ℝ} (ha : ∀ U, |F U| ≤ a) :
    ∫ U, F U ∂boxLaw l β x y = state l β x y fun U => F (unwrap U) := by
  have hi : ∀ b, Integrable F (classLaw l β x y b) := fun b =>
    Integrable.of_bound hm.stronglyMeasurable.aestronglyMeasurable a (Eventually.of_forall ha)
  unfold boxLaw
  rw [integral_smul_measure, integral_add_measure (hi false) (hi true), classLaw_integral l β x y false hm,
    classLaw_integral l β x y true hm, state_num, ENNReal.toReal_inv, ENNReal.toReal_ofReal (Zsum_pos l β x y).le,
    smul_eq_mul, div_eq_inv_mul]
end Box

theorem state_le {l : ℕ} {β : ℝ} {x y : ℕ} (hx : x ≠ 0) (hy : y ≠ 0) (hl : l ≠ 0) {F : ZField → ℝ} (hm : Measurable F)
    {a : ℝ} (ha : ∀ U, |F U| ≤ a) : |state l β x y fun U => F (unwrap U)| ≤ a := by
  haveI : NeZero x := ⟨hx⟩
  haveI : NeZero y := ⟨hy⟩
  haveI : NeZero l := ⟨hl⟩
  rw [← boxLaw_integral l β x y hm ha]
  exact YMR110x.abs_integral_le ha

/-! ### The sequence -/

/-- The size of the box number `n`. -/
def side (l n : ℕ) : ℕ := 8 * (n + l + 1)

instance side_ne (l n : ℕ) : NeZero (side l n) := ⟨by unfold side; omega⟩

section Seq
variable (l : ℕ) (β : ℝ) [NeZero l]

/-- The state on the box number `n`, moved by `(n, n)`. -/
def seqLaw (n : ℕ) : Measure ZField := (boxLaw l β (side l n) (side l n)).map (move n n)

instance (n : ℕ) : IsProbabilityMeasure (seqLaw l β n) :=
  Measure.isProbabilityMeasure_map (move_meas n n).aemeasurable

theorem seqLaw_integral (n : ℕ) {F : ZField → ℝ} (hm : Measurable F) {a : ℝ} (ha : ∀ U, |F U| ≤ a) :
    ∫ U, F U ∂seqLaw l β n = state l β (side l n) (side l n) fun U => F (move n n (unwrap U)) := by
  unfold seqLaw
  rw [integral_map (move_meas n n).aemeasurable hm.stronglyMeasurable.aestronglyMeasurable]
  exact boxLaw_integral l β (side l n) (side l n) (F := fun U => F (move n n U)) (hm.comp (move_meas n n)) fun U => ha _

variable {l β}

/-- The integrals of a function of the links in a rectangle, at any place of the plane. -/
theorem seqLaw_near (hβ : 0 ≤ β) (hbox : OneBox l β) {u v : ℕ} {F : ZField → ℝ} {a : ℝ} (hm : Measurable F)
    (ha : ∀ U, |F U| ≤ a) (hF : On u v F) (t s : ℤ) (n : ℕ) (hn : u + v + t.natAbs + s.natAbs ≤ n) :
    |∫ U, F (move t s U) ∂seqLaw l β n - om l β F| ≤ a * err l (side l n) := by
  have hl : l ≠ 0 := NeZero.ne l
  rw [seqLaw_integral l β n (F := fun U => F (move t s U)) (hm.comp (move_meas t s)) fun U => ha _]
  obtain ⟨t', ht⟩ : ∃ t' : ℕ, (t' : ℤ) = t + n := ⟨(t + n).toNat, by omega⟩
  obtain ⟨s', hs⟩ : ∃ s' : ℕ, (s' : ℤ) = s + n := ⟨(s + n).toNat, by omega⟩
  have e : ∀ U : ZField, F (move t s (move n n U)) = F (move t' s' U) := fun U => by rw [move_move, ht, hs]
  simp only [e]
  have hside : side l n = 8 * (n + l + 1) := rfl
  rw [state_move β hl hm hF (by omega) t' s' (by omega)]
  have h := om_spec hl hβ hbox hm ha hF (x := side l n) (y := side l n) (by rw [min_self]; omega)
    (by rw [min_self]; have := max_le (Nat.le_add_right u v) (Nat.le_add_left v u); omega)
  rwa [min_self] at h

omit [NeZero l] in
theorem side_err (hl : l ≠ 0) : Tendsto (fun n => err l (side l n)) atTop (𝓝 0) := by
  refine (err_tendsto hl).comp (tendsto_atTop_mono (fun n => ?_) tendsto_id)
  change n ≤ 8 * (n + l + 1)
  omega
end Seq

/-! ### The limit measure -/

open Classical in
/-- The field with all links outside of a set replaced by 1. -/
def cut (S : Set ((Fin 4 → ℤ) × Fin 4)) (U : ZField) : ZField := fun q => if q ∈ S then U q else 1

theorem cut_cont (S : Set ((Fin 4 → ℤ) × Fin 4)) : Continuous (cut S) := by
  refine continuous_pi fun q => ?_
  unfold cut
  by_cases h : q ∈ S
  · simp only [if_pos h]; exact continuous_apply q
  · simp only [if_neg h]; exact continuous_const

theorem On.cut_eq {u v : ℕ} {F : ZField → ℝ} (hF : On u v F) (U : ZField) : F (cut (rect u v) U) = F U :=
  hF _ _ fun q hq => by unfold cut; rw [if_pos hq]

theorem on_cut {u v : ℕ} (g : ZField → ℝ) : On u v fun U => g (cut (rect u v) U) := by
  intro U U' h
  change g (cut (rect u v) U) = g (cut (rect u v) U')
  congr 1
  funext q
  unfold cut
  by_cases hq : q ∈ rect u v
  · rw [if_pos hq, if_pos hq, h q hq]
  · rw [if_neg hq, if_neg hq]

/-- Approximation by a continuous function of the same links. -/
theorem approx_local {u v : ℕ} {F : ZField → ℝ} {a : ℝ} (hm : Measurable F) (ha : ∀ U, |F U| ≤ a) (hF : On u v F)
    (ν : Measure ZField) [IsFiniteMeasure ν] {δ : ℝ} (hδ : 0 < δ) :
    ∃ g : ZField → ℝ, Continuous g ∧ (∀ U, |g U| ≤ a) ∧ On u v g ∧ ∫ U, |F U - g U| ∂ν ≤ δ := by
  haveI : TopologicalSpace.MetrizableSpace ZField := TopologicalSpace.metrizableSpace_of_t3_secondCountable ZField
  have ha0 : 0 ≤ a := (abs_nonneg _).trans (ha fun _ => 1)
  set S := rect u v
  have hcm : Measurable (cut S) := (cut_cont S).measurable
  haveI : IsFiniteMeasure (ν.map (cut S)) := Measure.isFiniteMeasure_map ν _
  have hFi : Integrable F (ν.map (cut S)) :=
    Integrable.of_bound hm.stronglyMeasurable.aestronglyMeasurable a (Eventually.of_forall ha)
  obtain ⟨g0, hg0, hg0i⟩ := hFi.exists_boundedContinuous_integral_sub_le hδ
  set g1 : ZField → ℝ := fun U => max (-a) (min a (g0 U)) with hg1
  have g1c : Continuous g1 := continuous_const.max (continuous_const.min g0.continuous)
  have g1a : ∀ U, |g1 U| ≤ a := fun U => abs_le.2 ⟨le_max_left _ _, max_le (by linarith) (min_le_left _ _)⟩
  have g1F : ∀ U, |F U - g1 U| ≤ ‖F U - g0 U‖ := by
    intro U
    have h1 := abs_le.1 (ha U)
    rw [Real.norm_eq_abs]
    have h2 : max (-a) (min a (F U)) = F U := by rw [min_eq_right h1.2, max_eq_right h1.1]
    calc |F U - g1 U| = |max (-a) (min a (F U)) - max (-a) (min a (g0 U))| := by rw [h2]
      _ ≤ |min a (F U) - min a (g0 U)| := by
          rw [max_comm (-a), max_comm (-a)]; exact abs_max_sub_max_le_abs _ _ _
      _ ≤ |F U - g0 U| := abs_min_sub_min_le_max _ _ _ _ |>.trans (by simp)
  refine ⟨fun U => g1 (cut S U), g1c.comp (cut_cont S), fun U => g1a _, on_cut g1, ?_⟩
  have h3 : ∫ U, |F U - g1 (cut S U)| ∂ν = ∫ U, |F U - g1 U| ∂(ν.map (cut S)) := by
    have hms : Measurable fun U => |F U - g1 U| := continuous_abs.measurable.comp (hm.sub g1c.measurable)
    rw [integral_map hcm.aemeasurable hms.stronglyMeasurable.aestronglyMeasurable]
    refine integral_congr_ae (Eventually.of_forall fun U => ?_)
    change |F U - g1 (cut S U)| = |F (cut S U) - g1 (cut S U)|
    rw [hF.cut_eq U]
  rw [h3]
  refine le_trans (integral_mono_of_nonneg (Eventually.of_forall fun U => abs_nonneg _) (hFi.sub hg0i).norm
    (Eventually.of_forall g1F)) hg0

section Limit
variable {l : ℕ} {β : ℝ} [NeZero l]

/-- **The limit measure.**  Its integral of a function of the links in a rectangle, at any place of the plane, is `om`. -/
theorem exists_state (hβ : 0 ≤ β) (hbox : OneBox l β) : ∃ μ : Measure ZField, IsProbabilityMeasure μ ∧
    ∀ (u v : ℕ) (F : ZField → ℝ) (a : ℝ), Measurable F → (∀ U, |F U| ≤ a) → On u v F → ∀ t s : ℤ,
      ∫ U, F (move t s U) ∂μ = om l β F := by
  have hl : l ≠ 0 := NeZero.ne l
  -- the limit along an ultrafilter
  let P (n : ℕ) : ProbabilityMeasure ZField := ⟨seqLaw l β n, inferInstance⟩
  let 𝒰 : Ultrafilter ℕ := Ultrafilter.of atTop
  have h𝒰 : (𝒰 : Filter ℕ) ≤ atTop := Ultrafilter.of_le atTop
  obtain ⟨μ, -, hμ⟩ := isCompact_univ.ultrafilter_le_nhds (𝒰.map P) (by simp)
  have hlim : Tendsto P 𝒰 (𝓝 μ) := hμ
  rw [ProbabilityMeasure.tendsto_iff_forall_integral_tendsto] at hlim
  -- continuous functions
  have hc : ∀ (u v : ℕ) (F : ZField → ℝ) (a : ℝ), Continuous F → (∀ U, |F U| ≤ a) → On u v F → ∀ t s : ℤ,
      ∫ U, F (move t s U) ∂(μ : Measure ZField) = om l β F := by
    intro u v F a hFc ha hF t s
    let f : ZField →ᵇ ℝ := BoundedContinuousFunction.ofNormedAddCommGroup (fun U => F (move t s U))
      (hFc.comp (move_cont t s)) a fun U => ha _
    have h1 := hlim f
    have h2 : Tendsto (fun n => ∫ U, F (move t s U) ∂seqLaw l β n) atTop (𝓝 (om l β F)) := by
      rw [tendsto_iff_norm_sub_tendsto_zero]
      have h3 := (side_err (l := l) hl).const_mul a
      rw [mul_zero] at h3
      refine squeeze_zero' (Eventually.of_forall fun n => norm_nonneg _) ?_ h3
      filter_upwards [eventually_ge_atTop (u + v + t.natAbs + s.natAbs)] with n hn
      exact seqLaw_near hβ hbox hFc.measurable ha hF t s n hn
    exact tendsto_nhds_unique h1 (h2.mono_left h𝒰)
  refine ⟨μ, μ.2, fun u v F a hm ha hF t s => ?_⟩
  have ha0 : 0 ≤ a := (abs_nonneg _).trans (ha fun _ => 1)
  -- measurable functions
  rw [← sub_eq_zero, ← abs_nonpos_iff]
  refine le_of_forall_pos_le_add fun ε hε => ?_
  rw [zero_add]
  have h3 := (side_err (l := l) hl).const_mul a
  rw [mul_zero] at h3
  obtain ⟨n, hn1, hn2⟩ := ((h3.eventually (gt_mem_nhds (show 0 < ε/4 by linarith))).and
    (eventually_ge_atTop (u + v + t.natAbs + s.natAbs))).exists
  set ν : Measure ZField := (μ : Measure ZField) + seqLaw l β n with hν
  haveI : IsFiniteMeasure (ν.map (move t s)) := Measure.isFiniteMeasure_map ν _
  obtain ⟨g, gc, ga, gon, gd⟩ := approx_local hm ha hF (ν.map (move t s)) (show 0 < ε/4 by linarith)
  have hd : Measurable fun U => |F U - g U| := continuous_abs.measurable.comp (hm.sub gc.measurable)
  rw [integral_map (move_meas t s).aemeasurable hd.stronglyMeasurable.aestronglyMeasurable] at gd
  have hbd : ∀ U : ZField, |(fun U => |F (move t s U) - g (move t s U)|) U| ≤ 2 * a := fun U => by
    change |(|F (move t s U) - g (move t s U)|)| ≤ _
    rw [abs_abs]
    refine (abs_sub _ _).trans ?_
    linarith [ha (move t s U), ga (move t s U)]
  have hdm : StronglyMeasurable fun U => |F (move t s U) - g (move t s U)| := (hd.comp (move_meas t s)).stronglyMeasurable
  have i1 : Integrable (fun U => |F (move t s U) - g (move t s U)|) (μ : Measure ZField) := YMR110x.prob_integrable hdm hbd
  have i2 : Integrable (fun U => |F (move t s U) - g (move t s U)|) (seqLaw l β n) := YMR110x.prob_integrable hdm hbd
  rw [hν, integral_add_measure i1 i2] at gd
  have j1 : 0 ≤ ∫ U, |F (move t s U) - g (move t s U)| ∂(μ : Measure ZField) := integral_nonneg fun _ => abs_nonneg _
  have j2 : 0 ≤ ∫ U, |F (move t s U) - g (move t s U)| ∂seqLaw l β n := integral_nonneg fun _ => abs_nonneg _
  have hdiff : ∀ (ρ : Measure ZField) [IsProbabilityMeasure ρ],
      |∫ U, F (move t s U) ∂ρ - ∫ U, g (move t s U) ∂ρ| ≤ ∫ U, |F (move t s U) - g (move t s U)| ∂ρ := by
    intro ρ _
    have k1 : Integrable (fun U => F (move t s U)) ρ :=
      YMR110x.prob_integrable (hm.comp (move_meas t s)).stronglyMeasurable fun U => ha _
    have k2 : Integrable (fun U => g (move t s U)) ρ :=
      YMR110x.prob_integrable (gc.measurable.comp (move_meas t s)).stronglyMeasurable fun U => ga _
    rw [← integral_sub k1 k2]
    exact abs_integral_le_integral_abs
  have d1 := hdiff (μ : Measure ZField)
  have d2 := hdiff (seqLaw l β n)
  rw [hc u v g a gc ga gon t s] at d1
  have d3 := seqLaw_near hβ hbox hm ha hF t s n hn2
  have d4 := seqLaw_near hβ hbox gc.measurable ga gon t s n hn2
  have e : ∫ U, F (move t s U) ∂(μ : Measure ZField) - om l β F =
      (∫ U, F (move t s U) ∂(μ : Measure ZField) - om l β g) -
        (∫ U, g (move t s U) ∂seqLaw l β n - om l β g) -
        (∫ U, F (move t s U) ∂seqLaw l β n - ∫ U, g (move t s U) ∂seqLaw l β n) +
        (∫ U, F (move t s U) ∂seqLaw l β n - om l β F) := by ring
  rw [e]
  have t1 := abs_le.1 d1
  have t2 := abs_le.1 d2
  have t3 := abs_le.1 d3
  have t4 := abs_le.1 d4
  rw [abs_le]
  constructor <;> linarith [t1.1, t1.2, t2.1, t2.2, t3.1, t3.2, t4.1, t4.2]

/-- A bounded measurable function of finitely many links is a function of a rectangle, moved. -/
theorem finite_place (s : Finset ((Fin 4 → ℤ) × Fin 4)) : ∃ w : ℕ, ∀ q ∈ s, (q.1 + ![(w : ℤ), w, 0, 0], q.2) ∈ rect (2*w) (2*w) := by
  refine ⟨∑ q ∈ s, ((q.1 0).natAbs + (q.1 1).natAbs + 1), fun q hq => ?_⟩
  have h1 := Finset.single_le_sum (f := fun q : (Fin 4 → ℤ) × Fin 4 => (q.1 0).natAbs + (q.1 1).natAbs + 1)
    (fun _ _ => Nat.zero_le _) hq
  set w := ∑ q ∈ s, ((q.1 0).natAbs + (q.1 1).natAbs + 1)
  change (q.1 0).natAbs + (q.1 1).natAbs + 1 ≤ w at h1
  refine ⟨?_, ?_, ?_, ?_⟩
  · change 0 ≤ q.1 0 + (w : ℤ); omega
  · change (if q.2 = 0 then q.1 0 + (w : ℤ) + 1 else q.1 0 + (w : ℤ)) ≤ ((2*w : ℕ) : ℤ)
    split_ifs <;> omega
  · change 0 ≤ q.1 1 + (w : ℤ); omega
  · change (if q.2 = 1 then q.1 1 + (w : ℤ) + 1 else q.1 1 + (w : ℤ)) ≤ ((2*w : ℕ) : ℤ)
    split_ifs <;> omega

omit [NeZero l] in
/-- A measure with these integrals is invariant under the translations of the long plane. -/
theorem state_inv {μ : Measure ZField} [IsProbabilityMeasure μ]
    (h : ∀ (u v : ℕ) (F : ZField → ℝ) (a : ℝ), Measurable F → (∀ U, |F U| ≤ a) → On u v F → ∀ t s : ℤ,
      ∫ U, F (move t s U) ∂μ = om l β F) (t s : ℤ) : μ.map (move t s) = μ := by
  haveI : IsProbabilityMeasure (μ.map (move t s)) := Measure.isProbabilityMeasure_map (move_meas t s).aemeasurable
  refine ext_of_generate_finite (measurableCylinders fun _ : (Fin 4 → ℤ) × Fin 4 => SU2)
    (generateFrom_measurableCylinders (α := fun _ : (Fin 4 → ℤ) × Fin 4 => SU2)).symm isPiSystem_measurableCylinders ?_
    (by rw [measure_univ, measure_univ])
  intro A hA
  obtain ⟨I, S, hS, rfl⟩ := (mem_measurableCylinders _).1 hA
  have hAm : MeasurableSet (cylinder I S) :=
    MeasurableSet.cylinder (α := fun _ : (Fin 4 → ℤ) × Fin 4 => SU2) I hS
  obtain ⟨w, hw⟩ := finite_place I
  set χ : ZField → ℝ := (cylinder I S).indicator fun _ => 1 with hχ
  have hχm : Measurable χ := measurable_const.indicator hAm
  have hχ1 : ∀ U, |χ U| ≤ 1 := fun U => by
    by_cases hU : U ∈ cylinder I S
    · rw [hχ, Set.indicator_of_mem hU]; simp
    · rw [hχ, Set.indicator_of_notMem hU]; simp
  -- the function, moved into the rectangle
  have hon : On (2*w) (2*w) fun U => χ (move w w U) := by
    intro U U' hU
    have e : (move w w U ∈ cylinder I S) = (move w w U' ∈ cylinder I S) := by
      rw [mem_cylinder, mem_cylinder]
      congr 1
      have h3 : I.restrict (move (w : ℤ) w U) = I.restrict (move (w : ℤ) w U') := by
        funext q
        exact hU _ (hw q.1 q.2)
      rw [h3]
    change χ (move w w U) = χ (move w w U')
    by_cases hU2 : move (w : ℤ) w U ∈ cylinder I S
    · rw [hχ, Set.indicator_of_mem hU2, Set.indicator_of_mem (e ▸ hU2)]
    · rw [hχ, Set.indicator_of_notMem hU2, Set.indicator_of_notMem (e ▸ hU2)]
  have h1 := h (2*w) (2*w) (fun U => χ (move w w U)) 1 (hχm.comp (move_meas w w)) (fun U => hχ1 _) hon (-w) (-w)
  have h2 := h (2*w) (2*w) (fun U => χ (move w w U)) 1 (hχm.comp (move_meas w w)) (fun U => hχ1 _) hon (t - w) (s - w)
  have e1 : ∀ U : ZField, move (w : ℤ) w (move (-w) (-w) U) = U := fun U => by
    rw [move_move, add_neg_cancel, move_zero]
  have e2 : ∀ U : ZField, move (w : ℤ) w (move (t - w) (s - w) U) = move t s U := fun U => by
    rw [move_move, add_sub_cancel, add_sub_cancel]
  simp only [e1] at h1
  simp only [e2] at h2
  have h3 : ∫ U, χ U ∂(μ.map (move t s)) = ∫ U, χ U ∂μ := by
    rw [integral_map (move_meas t s).aemeasurable hχm.stronglyMeasurable.aestronglyMeasurable, h1, h2]
  rw [hχ, integral_indicator_const _ hAm, integral_indicator_const _ hAm, smul_eq_mul, smul_eq_mul, mul_one, mul_one] at h3
  exact (measureReal_eq_measureReal_iff).1 h3
end Limit

end OnePage
#print axioms OnePage.boxLaw_integral
#print axioms OnePage.exists_state
#print axioms OnePage.state_inv
