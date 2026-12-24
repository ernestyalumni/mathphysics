import Mathlib.LinearAlgebra.UnitaryGroup
import Mathlib.Topology.Algebra.Star.Unitary
import Mathlib.MeasureTheory.Measure.Haar.Basic
import Mathlib.MeasureTheory.Constructions.Pi
import Mathlib.MeasureTheory.Integral.Bochner.Basic
import Mathlib.MeasureTheory.Function.LocallyIntegrable
import Mathlib.Analysis.Matrix.Normed
import Mathlib.Data.ZMod.Basic
import Mathlib.Tactic
/-!
# YM-R110x: SU(2) lattice gauge theory on a periodic box, with 't Hooft twists

The definitions of Section 1 of the note.  This file is common to all parts of the formal proof that speak about SU(2)
boxes; it needs Mathlib only.

* `SU2`, `haar` (probability Haar measure), `a0 u` = half the trace of `u`.
* `Box L`: the sites of the periodic lattice with the sides `L 0, L 1, L 2, L 3` (the directions 1, 2, 3, 4 of the note).
* `Field L`: a matrix for every link `(x, i)` from `x` to `x + e i`.  `plaq U x i j`: the plaquette at `x` in the plane `(i,j)`.
* `sign b x i j`: the twist.  Class a (`b = false`): -1 on the stack of plaquettes of the plane (3,4) at the last
  coordinates; class b (`b = true`): in addition the stack of the plane (1,2).
* `action b U` = sum over the plaquettes of `1 - sign * a0`;  `Z b L β` = integral of `exp (-β action)`;
  `A s L β` = (Z_a + (-1)^s Z_b)/2, the partition function with `s` units of electric flux in direction 2.
-/
set_option autoImplicit false
noncomputable section
namespace YMR110x
open MeasureTheory
open scoped Matrix.Norms.Frobenius

/-- The group SU(2). -/
abbrev SU2 := Matrix.specialUnitaryGroup (Fin 2) ℂ

theorem SU2_continuous_inv : Continuous fun u : SU2 => u⁻¹ := by
  refine Continuous.subtype_mk ?_ _
  exact continuous_star.comp continuous_subtype_val

instance : IsTopologicalGroup SU2 where
  continuous_mul := by
    refine Continuous.subtype_mk ?_ _
    exact (continuous_subtype_val.comp continuous_fst).mul (continuous_subtype_val.comp continuous_snd)
  continuous_inv := SU2_continuous_inv

theorem SU2_isCompact : IsCompact (Matrix.specialUnitaryGroup (Fin 2) ℂ : Set (Matrix (Fin 2) (Fin 2) ℂ)) := by
  haveI : ProperSpace (Matrix (Fin 2) (Fin 2) ℂ) := FiniteDimensional.proper ℝ _
  have hc : IsClosed (Matrix.specialUnitaryGroup (Fin 2) ℂ : Set (Matrix (Fin 2) (Fin 2) ℂ)) := by
    have e : (Matrix.specialUnitaryGroup (Fin 2) ℂ : Set (Matrix (Fin 2) (Fin 2) ℂ)) = {A | A * star A = 1} ∩ {A | A.det = 1} := by
      ext A
      simp only [SetLike.mem_coe, Matrix.mem_specialUnitaryGroup_iff, Matrix.mem_unitaryGroup_iff, Set.mem_inter_iff,
        Set.mem_setOf_eq]
    rw [e]
    refine (isClosed_eq (continuous_id.mul continuous_star) continuous_const).inter (isClosed_eq ?_ continuous_const)
    exact Continuous.matrix_det continuous_id
  refine (isCompact_closedBall (0 : Matrix (Fin 2) (Fin 2) ℂ) 2).of_isClosed_subset hc fun A hA => ?_
  rw [mem_closedBall_zero_iff, Matrix.frobenius_norm_def, ← Real.sqrt_eq_rpow]
  have h1 : ∑ i, ∑ j, ‖A i j‖ ^ (2:ℝ) = 2 := by
    have h2 := (Matrix.mem_unitaryGroup_iff.1 (Matrix.mem_specialUnitaryGroup_iff.1 hA).1)
    have h3 : ∀ i, ∑ j, ‖A i j‖ ^ (2:ℝ) = 1 := by
      intro i
      have h4 := congrArg Complex.re (congrFun (congrFun h2 i) i)
      simp only [Matrix.mul_apply, Matrix.star_eq_conjTranspose, Matrix.conjTranspose_apply, Complex.star_def,
        Complex.mul_conj, Complex.re_sum, Complex.ofReal_re, Matrix.one_apply_eq, Complex.one_re,
        Complex.normSq_eq_norm_sq] at h4
      simpa only [Real.rpow_two] using h4
    rw [Finset.sum_congr rfl fun i _ => h3 i]; simp
  rw [h1]
  calc Real.sqrt 2 ≤ Real.sqrt (2^2) := Real.sqrt_le_sqrt (by norm_num)
    _ = 2 := Real.sqrt_sq (by norm_num)

instance : CompactSpace SU2 := isCompact_iff_compactSpace.1 SU2_isCompact

instance : SecondCountableTopology SU2 := by
  haveI : SecondCountableTopology (Matrix (Fin 2) (Fin 2) ℂ) :=
    inferInstanceAs (SecondCountableTopology (Fin 2 → Fin 2 → ℂ))
  exact inferInstanceAs (SecondCountableTopology ↥(Matrix.specialUnitaryGroup (Fin 2) ℂ : Set (Matrix (Fin 2) (Fin 2) ℂ)))

instance : MeasurableSpace SU2 := borel _
instance : BorelSpace SU2 := ⟨rfl⟩

/-- The Haar measure with total mass 1. -/
def haar : Measure SU2 := Measure.haarMeasure ⊤

instance : Measure.IsHaarMeasure haar := by unfold haar; infer_instance
instance : IsProbabilityMeasure haar := ⟨by
  have := Measure.haarMeasure_self (G := SU2) (K₀ := ⊤)
  simpa [haar] using this⟩

/-- Half the trace: the real part of the unit quaternion `u`. -/
def a0 (u : SU2) : ℝ := (u.1.trace).re / 2

theorem continuous_a0 : Continuous a0 := by
  unfold a0
  exact (Complex.continuous_re.comp (Continuous.matrix_trace continuous_subtype_val)).div_const 2

variable {L : Fin 4 → ℕ}

/-- The sites of the periodic lattice with the sides `L i`. -/
abbrev Box (L : Fin 4 → ℕ) := ∀ i, ZMod (L i)

/-- The unit vector in the direction `i`. -/
def e (i : Fin 4) : Box L := Pi.single i 1

/-- A matrix for every link. -/
abbrev Field (L : Fin 4 → ℕ) := Box L × Fin 4 → SU2

/-- The product around the plaquette at `x` in the plane `(i,j)`. -/
def plaq (U : Field L) (x : Box L) (i j : Fin 4) : SU2 :=
  U (x,i) * U (x + e i, j) * (U (x + e j, i))⁻¹ * (U (x,j))⁻¹

/-- The twist (the coordinate -1 is the last one). -/
def sign (b : Bool) (x : Box L) (i j : Fin 4) : ℝ :=
  if (i = 2 ∧ j = 3 ∧ x 2 = -1 ∧ x 3 = -1) ∨ (b = true ∧ i = 0 ∧ j = 1 ∧ x 0 = -1 ∧ x 1 = -1) then -1 else 1

variable [∀ i, NeZero (L i)]

/-- The sum over all plaquettes of `1 - sign * a0`. -/
def action (b : Bool) (U : Field L) : ℝ :=
  ∑ x : Box L, ∑ i, ∑ j, if i < j then 1 - sign b x i j * a0 (plaq U x i j) else 0

variable (L)

/-- The product of the Haar measures of the links. -/
def links : Measure (Field L) := Measure.pi fun _ => haar

instance : IsProbabilityMeasure (links L) := by unfold links; infer_instance

/-- The partition function of the class `b` at the coupling `β`. -/
def Z (b : Bool) (β : ℝ) : ℝ := ∫ U, Real.exp (-β * action b U) ∂links L

/-- The partition function with `s` units of electric flux in direction 2. -/
def A (s : Fin 2) (β : ℝ) : ℝ := (Z L false β + (-1)^(s : ℕ) * Z L true β) / 2
variable {L}

omit [∀ i, NeZero (L i)] in
theorem continuous_plaq (x : Box L) (i j : Fin 4) : Continuous fun U : Field L => plaq U x i j := by
  unfold plaq; fun_prop

theorem continuous_action (b : Bool) : Continuous (action (L := L) b) := by
  unfold action
  refine continuous_finsetSum _ fun x _ => continuous_finsetSum _ fun i _ => continuous_finsetSum _ fun j _ => ?_
  split_ifs
  · exact continuous_const.sub (continuous_const.mul (continuous_a0.comp (continuous_plaq x i j)))
  · exact continuous_const

theorem abs_a0_le (u : SU2) : |a0 u| ≤ 1 := by
  have h2 := (Matrix.mem_unitaryGroup_iff.1 (Matrix.mem_specialUnitaryGroup_iff.1 u.2).1)
  have h3 : ∀ i, |(u.1 i i).re| ≤ 1 := by
    intro i
    have h4 := congrArg Complex.re (congrFun (congrFun h2 i) i)
    simp only [Matrix.mul_apply, Matrix.star_eq_conjTranspose, Matrix.conjTranspose_apply, Complex.star_def,
      Complex.mul_conj, Complex.re_sum, Complex.ofReal_re, Matrix.one_apply_eq, Complex.one_re] at h4
    have h5 : Complex.normSq (u.1 i i) ≤ 1 := by
      rw [← h4]
      exact Finset.single_le_sum (f := fun j => Complex.normSq (u.1 i j)) (fun j _ => Complex.normSq_nonneg _) (Finset.mem_univ i)
    rw [Complex.normSq_apply] at h5
    exact abs_le_one_iff_mul_self_le_one.2 (by nlinarith [mul_self_nonneg (u.1 i i).im])
  have h0 := abs_le.1 (h3 0)
  have h1 := abs_le.1 (h3 1)
  unfold a0
  rw [Matrix.trace_fin_two, Complex.add_re, abs_le]
  constructor <;> linarith [h0.1, h0.2, h1.1, h1.2]

theorem integrable_weight (b : Bool) (β : ℝ) : Integrable (fun U : Field L => Real.exp (-β * action b U)) (links L) :=
  (Real.continuous_exp.comp (continuous_const.mul (continuous_action b))).integrable_of_hasCompactSupport
    (HasCompactSupport.of_compactSpace _)

theorem Z_pos (b : Bool) (β : ℝ) : 0 < Z L b β := integral_exp_pos (integrable_weight b β)
end YMR110x
#print axioms YMR110x.Z_pos
