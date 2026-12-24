import Mathlib.Analysis.SpecialFunctions.Gaussian.GaussianIntegral
import Mathlib.MeasureTheory.Measure.Lebesgue.EqHaar
import Mathlib.MeasureTheory.Integral.Pi
import Mathlib.LinearAlgebra.Matrix.PosDef
import Mathlib.Analysis.Matrix.PosDef
import Mathlib.Analysis.Matrix.Order
import Mathlib.Tactic
/-!
# YM-R110x, for Section 6: Gaussian integrals

For a linear map `T` between finite-dimensional spaces of functions, `gint T β = ∫ exp (-β |T x|²) dx`.

* `gint_shift`: a shift by an element of the range of `T` changes nothing;
* `gint_quarter`: a quarter of the exponent gives the factor `2 ^ dim`;
* `gint_tail`: the part of the integral with one coordinate larger than `ρ` is small;
* `gint_det`: `gint T β = (π/β)^(dim/2) / √(det (Tᵀ T))`.
-/
set_option autoImplicit false
noncomputable section
namespace YMR110x
open MeasureTheory Real
open scoped BigOperators Matrix MatrixOrder

variable {ι κ : Type} [Fintype ι] [Fintype κ]

/-- The sum of the squares. -/
def sq2 (v : κ → ℝ) : ℝ := ∑ k, v k ^ 2

theorem sq2_nonneg (v : κ → ℝ) : 0 ≤ sq2 v := Finset.sum_nonneg fun _ _ => sq_nonneg _
theorem sq2_smul (r : ℝ) (v : κ → ℝ) : sq2 (r • v) = r^2 * sq2 v := by
  unfold sq2; rw [Finset.mul_sum]
  exact Finset.sum_congr rfl fun k _ => by simp only [Pi.smul_apply, smul_eq_mul]; ring
theorem sq2_coord (v : κ → ℝ) (k : κ) : v k ^ 2 ≤ sq2 v :=
  Finset.single_le_sum (f := fun k => v k ^ 2) (fun _ _ => sq_nonneg _) (Finset.mem_univ k)
theorem sq2_le {v : κ → ℝ} {r : ℝ} (h : ∀ k, |v k| ≤ r) : sq2 v ≤ Fintype.card κ * r^2 := by
  unfold sq2
  calc ∑ k, v k ^ 2 ≤ ∑ _k : κ, r^2 := Finset.sum_le_sum fun k _ => by
        rw [← sq_abs]; exact pow_le_pow_left₀ (abs_nonneg _) (h k) 2
    _ = Fintype.card κ * r^2 := by rw [Finset.sum_const, Finset.card_univ, nsmul_eq_mul]
@[fun_prop] theorem sq2_cont : Continuous (sq2 (κ := κ)) := by unfold sq2; fun_prop

/-- `|a - b|² ≥ |b|²/2 - |a|²`. -/
theorem sq2_sub_ge (a b : κ → ℝ) : sq2 b / 2 - sq2 a ≤ sq2 (a - b) := by
  unfold sq2
  rw [Finset.sum_div, ← Finset.sum_sub_distrib]
  exact Finset.sum_le_sum fun k _ => by
    simp only [Pi.sub_apply]; nlinarith [sq_nonneg (2 * a k - b k)]

variable (T : (ι → ℝ) →ₗ[ℝ] (κ → ℝ)) {β c : ℝ}

def gint (β : ℝ) : ℝ := ∫ x, Real.exp (-β * sq2 (T x))

omit [Fintype κ] in
theorem T_cont : Continuous T := T.continuous_of_finiteDimensional

theorem gauss_prod (hβ : 0 < β) : Integrable (fun x : ι → ℝ => Real.exp (-β * sq2 x)) := by
  have h : (fun x : ι → ℝ => Real.exp (-β * sq2 x)) = fun x => ∏ i, Real.exp (-β * x i ^ 2) := by
    funext x; unfold sq2; rw [Finset.mul_sum, Real.exp_sum]
  rw [h]
  exact Integrable.fintype_prod (f := fun _ (t : ℝ) => Real.exp (-β * t ^ 2)) fun _ => integrable_exp_neg_mul_sq hβ

variable {T}

theorem gint_integrable (hβ : 0 < β) (hc : 0 < c) (hT : ∀ x, c * sq2 x ≤ sq2 (T x)) :
    Integrable fun x => Real.exp (-β * sq2 (T x)) := by
  refine Integrable.mono' (gauss_prod (β := β * c) (by positivity)) ?_ (Filter.Eventually.of_forall fun x => ?_)
  · exact (Real.continuous_exp.comp (continuous_const.mul (sq2_cont.comp (T_cont T)))).aestronglyMeasurable
  · rw [Real.norm_eq_abs, abs_of_pos (Real.exp_pos _)]
    exact Real.exp_le_exp.2 (by nlinarith [hT x])

theorem gint_pos (hβ : 0 < β) (hc : 0 < c) (hT : ∀ x, c * sq2 x ≤ sq2 (T x)) : 0 < gint T β :=
  integral_exp_pos (gint_integrable hβ hc hT)

theorem gint_shift (β : ℝ) (x0 : ι → ℝ) : ∫ x, Real.exp (-β * sq2 (T x0 - T x)) = gint T β := by
  unfold gint
  rw [← integral_sub_left_eq_self (fun x => Real.exp (-β * sq2 (T x))) volume x0]
  simp only [map_sub]

theorem shift_integrable (hβ : 0 < β) (hc : 0 < c) (hT : ∀ x, c * sq2 x ≤ sq2 (T x)) (x0 : ι → ℝ) :
    Integrable fun x => Real.exp (-β * sq2 (T x0 - T x)) := by
  have h := (gint_integrable hβ hc hT).comp_sub_left x0
  simpa only [map_sub] using h

theorem gint_quarter (β : ℝ) : gint T (β/4) = 2 ^ Fintype.card ι * gint T β := by
  unfold gint
  have h := Measure.integral_comp_smul (volume : Measure (ι → ℝ)) (fun x => Real.exp (-β * sq2 (T x))) (1/2 : ℝ)
  have e : ∀ x : ι → ℝ, Real.exp (-β * sq2 (T ((1/2 : ℝ) • x))) = Real.exp (-(β/4) * sq2 (T x)) := fun x => by
    rw [map_smul, sq2_smul]; congr 1; ring
  simp only [e] at h
  rw [h, Module.finrank_fintype_fun_eq_card, smul_eq_mul]
  congr 1
  rw [abs_of_pos (by positivity), ← inv_pow]; norm_num

/-- The part of a Gaussian integral with one large coordinate. -/
theorem gint_tail (hβ : 0 < β) (hc : 0 < c) (hT : ∀ x, c * sq2 x ≤ sq2 (T x)) {ρ : ℝ} (hρ : 0 ≤ ρ) :
    ∫ x in {x | ∀ i, |x i| ≤ ρ}ᶜ, Real.exp (-β * sq2 (T x)) ≤
      Real.exp (-(3/4) * β * c * ρ^2) * 2 ^ Fintype.card ι * gint T β := by
  have hm : MeasurableSet {x : ι → ℝ | ∀ i, |x i| ≤ ρ} := by
    have : {x : ι → ℝ | ∀ i, |x i| ≤ ρ} = ⋂ i, {x | |x i| ≤ ρ} := by ext; simp
    rw [this]
    exact MeasurableSet.iInter fun i => (isClosed_le (continuous_abs.comp (continuous_apply i)) continuous_const).measurableSet
  have i4 := gint_integrable (T := T) (β := β/4) (by positivity) hc hT
  calc ∫ x in {x | ∀ i, |x i| ≤ ρ}ᶜ, Real.exp (-β * sq2 (T x))
      ≤ ∫ x in {x | ∀ i, |x i| ≤ ρ}ᶜ, Real.exp (-(3/4) * β * c * ρ^2) * Real.exp (-(β/4) * sq2 (T x)) := by
        refine setIntegral_mono_on (gint_integrable hβ hc hT).integrableOn (i4.const_mul _).integrableOn hm.compl fun x hx => ?_
        rw [← Real.exp_add]
        refine Real.exp_le_exp.2 ?_
        simp only [Set.mem_compl_iff, Set.mem_setOf_eq, not_forall, not_le] at hx
        obtain ⟨i, hi⟩ := hx
        have h1 : ρ^2 ≤ sq2 x := by
          refine le_trans ?_ (sq2_coord x i)
          rw [← sq_abs (x i)]; exact pow_le_pow_left₀ hρ hi.le 2
        have h2 : c * ρ^2 ≤ sq2 (T x) := (mul_le_mul_of_nonneg_left h1 hc.le).trans (hT x)
        nlinarith [mul_le_mul_of_nonneg_left h2 hβ.le]
    _ ≤ ∫ x, Real.exp (-(3/4) * β * c * ρ^2) * Real.exp (-(β/4) * sq2 (T x)) :=
        setIntegral_le_integral (i4.const_mul _) (Filter.Eventually.of_forall fun x => by positivity)
    _ = Real.exp (-(3/4) * β * c * ρ^2) * 2 ^ Fintype.card ι * gint T β := by
        rw [integral_const_mul]
        change _ * gint T (β/4) = _
        rw [gint_quarter]; ring

/-! ### The determinant -/

theorem gint_one (β : ℝ) : ∫ x : ι → ℝ, Real.exp (-β * sq2 x) = √(π/β) ^ Fintype.card ι := by
  have h : ∀ x : ι → ℝ, Real.exp (-β * sq2 x) = ∏ i, Real.exp (-β * x i ^ 2) := by
    intro x; unfold sq2; rw [Finset.mul_sum, Real.exp_sum]
  simp only [h]
  rw [integral_fintype_prod_volume_eq_pow (fun t : ℝ => Real.exp (-β * t ^ 2)), integral_gaussian]

theorem gint_det [DecidableEq ι] (hβ : 0 < β) (h : 0 < ((LinearMap.toMatrix' T)ᵀ * LinearMap.toMatrix' T).det) :
    gint T β = √(π/β) ^ Fintype.card ι / √((LinearMap.toMatrix' T)ᵀ * LinearMap.toMatrix' T).det := by
  classical
  set M := LinearMap.toMatrix' T with hM
  have hp : (Mᵀ * M).PosSemidef := by
    have := Matrix.posSemidef_conjTranspose_mul_self M
    rwa [Matrix.conjTranspose_eq_transpose_of_trivial] at this
  obtain ⟨B, hB⟩ : ∃ B : Matrix ι ι ℝ, Mᵀ * M = Bᵀ * B := by
    obtain ⟨B, hB⟩ := CStarAlgebra.nonneg_iff_eq_star_mul_self.1 (Matrix.nonneg_iff_posSemidef.2 hp)
    exact ⟨B, by rw [hB, Matrix.star_eq_conjTranspose, Matrix.conjTranspose_eq_transpose_of_trivial]⟩
  have hd : (Mᵀ * M).det = B.det ^ 2 := by rw [hB, Matrix.det_mul, Matrix.det_transpose, sq]
  have hB0 : B.det ≠ 0 := fun h0 => by rw [hd, h0] at h; norm_num at h
  have e : ∀ x, sq2 (T x) = sq2 (Matrix.toLin' B x) := by
    intro x
    have a1 : ∀ {m : Type} [Fintype m] (N : Matrix m ι ℝ), sq2 (N *ᵥ x) = x ⬝ᵥ ((Nᵀ * N) *ᵥ x) := by
      intro m _ N
      rw [← Matrix.mulVec_mulVec, Matrix.dotProduct_mulVec, Matrix.vecMul_transpose]
      unfold sq2 dotProduct
      exact Finset.sum_congr rfl fun k _ => sq _
    have a2 : T x = M *ᵥ x := by rw [hM, LinearMap.toMatrix'_mulVec]
    rw [a2, Matrix.toLin'_apply, a1 M, a1 B, hB]
  unfold gint
  simp only [e]
  have hc : Continuous fun y : ι → ℝ => Real.exp (-β * sq2 y) := by fun_prop
  have h1 := Real.map_matrix_volume_pi_eq_smul_volume_pi hB0
  have h2 : ∫ x, Real.exp (-β * sq2 (Matrix.toLin' B x)) = ∫ y, Real.exp (-β * sq2 y) ∂(Measure.map (Matrix.toLin' B) volume) :=
    (integral_map (Matrix.toLin' B).continuous_of_finiteDimensional.measurable.aemeasurable hc.aestronglyMeasurable).symm
  rw [h2, h1, integral_smul_measure, gint_one, hd, Real.sqrt_sq_eq_abs, ENNReal.toReal_ofReal (abs_nonneg _), abs_inv,
    smul_eq_mul]
  exact (div_eq_inv_mul _ _).symm
end YMR110x
#print axioms YMR110x.gint_tail
#print axioms YMR110x.gint_det
