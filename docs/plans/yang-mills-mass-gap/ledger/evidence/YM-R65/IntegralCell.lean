import Mathlib

set_option autoImplicit false
noncomputable section
namespace YM.CompactCenter
open MeasureTheory
open scoped Topology BigOperators
variable {X : Type*} [TopologicalSpace X] [CompactSpace X] [MeasurableSpace X] [BorelSpace X]
variable [SecondCountableTopology X]

abbrev Pair (X : Type*) := X × X
abbrev Four (X : Type*) := (X × X) × (X × X)
def mass (μ ν : Measure X) (A : Pair X → ℝ) := ∫ p,A p^2 ∂μ.prod ν
def row (A C : Pair X → ℝ) (p : Four X) := A p.1*C p.2
def cross (B D : Pair X → ℝ) (p : Four X) := B (p.1.2,p.2.1)*D (p.1.1,p.2.2)

variable (α β γ δ : Measure X) [IsFiniteMeasure α] [IsFiniteMeasure β]
  [IsFiniteMeasure γ] [IsFiniteMeasure δ]

omit [CompactSpace X] [BorelSpace X] in
theorem parallel_mass (A C : Pair X → ℝ) :
    (∫ p,row A C p^2 ∂(α.prod β).prod (γ.prod δ))=mass α β A*mass γ δ C := by
  simp only [row,mul_pow,mass]
  exact integral_prod_mul (fun p => A p^2) (fun p => C p^2)

theorem crossed_mass (B D : Pair X → ℝ) (b : Continuous B) (d : Continuous D) :
    (∫ p,cross B D p^2 ∂(α.prod β).prod (γ.prod δ))=mass β γ B*mass α δ D := by
  have bi := (b.pow 2).integrable_of_hasCompactSupport (μ:=β.prod γ) (HasCompactSupport.of_compactSpace _)
  have di := (d.pow 2).integrable_of_hasCompactSupport (μ:=α.prod δ) (HasCompactSupport.of_compactSpace _)
  have ci : Continuous (fun p : Four X => cross B D p^2) := by unfold cross; fun_prop
  rw [integral_prod _ (ci.integrable_of_hasCompactSupport (HasCompactSupport.of_compactSpace _))]
  have inner (xy : Pair X) : (∫ zw,cross B D (xy,zw)^2 ∂γ.prod δ)=
      (∫ z,B (xy.2,z)^2 ∂γ)*(∫ t,D (xy.1,t)^2 ∂δ) := by
    simp only [cross,mul_pow]
    exact integral_prod_mul (fun z => B (xy.2,z)^2) (fun t => D (xy.1,t)^2)
  simp_rw [inner]
  calc
    _=∫ xy,(∫ t,D (xy.1,t)^2 ∂δ)*(∫ z,B (xy.2,z)^2 ∂γ) ∂α.prod β :=
      integral_congr_ae (Filter.Eventually.of_forall (fun _ => mul_comm _ _))
    _= (∫ x,∫ t,D (x,t)^2 ∂δ ∂α)*(∫ y,∫ z,B (y,z)^2 ∂γ ∂β) :=
      integral_prod_mul (fun x => ∫ t,D (x,t)^2 ∂δ) (fun y => ∫ z,B (y,z)^2 ∂γ)
    _=_ := by unfold mass
              rw [integral_prod (fun p => D p^2) di,integral_prod (fun p => B p^2) bi,mul_comm]

theorem integral_cell (A B C D : Pair X → ℝ) (a : Continuous A) (b : Continuous B)
    (c : Continuous C) (d : Continuous D) (ap : ∀ x,0≤A x) (bp : ∀ x,0≤B x)
    (cp : ∀ x,0≤C x) (dp : ∀ x,0≤D x) :
    (∫ p,row A C p*cross B D p ∂(α.prod β).prod (γ.prod δ))≤
      Real.sqrt (mass α β A*mass γ δ C)*Real.sqrt (mass β γ B*mass α δ D) := by
  let μ := (α.prod β).prod (γ.prod δ)
  have rc : Continuous (row A C) := by unfold row; fun_prop
  have sc : Continuous (cross B D) := by unfold cross; fun_prop
  have hl := integral_mul_le_Lp_mul_Lq_of_nonneg (μ:=μ) Real.HolderConjugate.two_two
    (f:=row A C) (g:=cross B D)
    (Filter.Eventually.of_forall (fun p => mul_nonneg (ap p.1) (cp p.2)))
    (Filter.Eventually.of_forall (fun p => mul_nonneg (bp _) (dp _)))
    (rc.memLp_of_hasCompactSupport (HasCompactSupport.of_compactSpace _))
    (sc.memLp_of_hasCompactSupport (HasCompactSupport.of_compactSpace _))
  rw [Real.sqrt_eq_rpow,Real.sqrt_eq_rpow,←parallel_mass α β γ δ A C,←crossed_mass α β γ δ B D b d]
  simpa only [μ,Real.rpow_two] using hl

#print axioms parallel_mass
#print axioms crossed_mass
#print axioms integral_cell
end YM.CompactCenter
end
