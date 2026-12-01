import Mathlib.Analysis.Real.Sqrt
import Mathlib.Algebra.BigOperators.Group.Finset.Basic

set_option autoImplicit false
set_option format.width 200
noncomputable section
namespace YM.Independent.CoarsePurity
open Finset
open scoped BigOperators
variable {α β γ δ : Type*} [Fintype α] [Fintype β] [Fintype γ] [Fintype δ]
def mass (A : α → β → ℝ) := ∑ p : α × β, (A p.1 p.2)^2
def cell (A : α → β → ℝ) (B : γ → β → ℝ) (C : γ → δ → ℝ) (D : α → δ → ℝ) :=
  ∑ p : (α × β) × (γ × δ), (A p.1.1 p.1.2*C p.2.1 p.2.2)*(B p.2.1 p.1.2*D p.1.1 p.2.2)

private lemma independent_mass (A : α → β → ℝ) (C : γ → δ → ℝ) :
    (∑ p : (α × β) × (γ × δ), (A p.1.1 p.1.2*C p.2.1 p.2.2)^2) = mass A*mass C := by
  rw [Fintype.sum_prod_type]
  simp only [mul_pow]
  exact (Finset.sum_mul_sum ..).symm

theorem cell_bound (A : α → β → ℝ) (B : γ → β → ℝ) (C : γ → δ → ℝ) (D : α → δ → ℝ) :
    cell A B C D ≤ Real.sqrt (mass A)*Real.sqrt (mass C)*(Real.sqrt (mass B)*Real.sqrt (mass D)) := by
  let swapEnds : (α × β) × (γ × δ) ≃ (γ × β) × (α × δ) :=
    ⟨fun p => ((p.2.1,p.1.2),(p.1.1,p.2.2)),fun p => ((p.2.1,p.1.2),(p.1.1,p.2.2)),fun _ => rfl,fun _ => rfl⟩
  let f := fun p : (α × β) × (γ × δ) => A p.1.1 p.1.2*C p.2.1 p.2.2
  let g := fun p : (α × β) × (γ × δ) => B p.2.1 p.1.2*D p.1.1 p.2.2
  have right : (∑ p, g p^2)=mass B*mass D := by
    exact (Equiv.sum_comp swapEnds (fun p => (B p.1.1 p.1.2*D p.2.1 p.2.2)^2)).trans (independent_mass B D)
  have cs := Real.sum_mul_le_sqrt_mul_sqrt Finset.univ f g
  change cell A B C D ≤ Real.sqrt (∑ p,f p^2)*Real.sqrt (∑ p,g p^2) at cs
  have ap : 0≤mass A := sum_nonneg fun _ _ => sq_nonneg _
  have bp : 0≤mass B := sum_nonneg fun _ _ => sq_nonneg _
  rw [right,show (∑ p,f p^2)=_ from independent_mass A C,
    Real.sqrt_mul ap,
    Real.sqrt_mul bp] at cs
  exact cs

/-- Enumerate all four bin labels while allowing every bin to have its own size. -/
theorem coarse_purity {I J : Type*} [Fintype I] [Fintype J]
    (X : I → Type*) (Y : J → Type*) [∀ i,Fintype (X i)] [∀ j,Fintype (Y j)]
    (A : ∀ i j,X i → Y j → ℝ) :
    (∑ i,∑ k,∑ j,∑ l,cell (A i j) (A k j) (A k l) (A i l)) ≤
      ∑ i,∑ k,(∑ j,Real.sqrt (mass (A i j))*Real.sqrt (mass (A k j)))^2 := by
  apply sum_le_sum
  intro i _
  apply sum_le_sum
  intro k _
  rw [sq,Finset.sum_mul]
  apply sum_le_sum
  intro j _
  rw [Finset.mul_sum]
  apply sum_le_sum
  intro l _
  exact (cell_bound (A i j) (A k j) (A k l) (A i l)).trans_eq (by ring)

/-- Balanced binary endpoints with correlation r. Equal and opposite labels
each have cell probability (1+r)/4 or (1-r)/4, respectively. -/
theorem binary_purity (r x y : ℝ) (xx : x^2=(1+r)/4) (yy : y^2=(1-r)/4) :
    2*(x*x+y*y)^2+2*(x*y+y*x)^2=1-r^2/2 := by nlinarith [congrArg (fun z : ℝ => z^2) xx,congrArg (fun z : ℝ => z^2) yy,congrArg₂ (·*·) xx yy]

#print axioms cell_bound
#print axioms coarse_purity
#print axioms binary_purity
end YM.Independent.CoarsePurity
end
