import IntegralCell

set_option autoImplicit false
noncomputable section
namespace YM.CompactCenter
open MeasureTheory Finset
open scoped Topology BigOperators Classical
variable {X : Type*} [TopologicalSpace X] [CompactSpace X] [MeasurableSpace X] [BorelSpace X]
variable [SecondCountableTopology X]
variable {I J : Type*} [Fintype I] [Fintype J]

theorem compact_coarse (u : I → Measure X) (v : J → Measure X)
    [∀ i,IsFiniteMeasure (u i)] [∀ j,IsFiniteMeasure (v j)]
    (A : Pair X → ℝ) (a : Continuous A) (ap : ∀ x,0≤A x) :
    let μ := (Measure.sum u).prod (Measure.sum v)
    let h := fun i j => mass (u i) (v j) A
    (∫ p,row A A p*cross (A ∘ Prod.swap) A p ∂μ.prod μ) ≤
      ∑ x : I × J,∑ y : I × J,Real.sqrt (h x.1 x.2*h y.1 y.2)*
        Real.sqrt (h y.1 x.2*h x.1 y.2) := by
  dsimp only
  let F := fun p : Four X => row A A p*cross (A ∘ Prod.swap) A p
  let m := fun x : I × J => (u x.1).prod (v x.2)
  have fc : Continuous F := by unfold F row cross; fun_prop
  have swapm (i j) : mass (v j) (u i) (A ∘ Prod.swap)=mass (u i) (v j) A :=
    integral_prod_swap (fun p => A p^2)
  have cell (x y : I × J) := integral_cell (u x.1) (v x.2) (u y.1) (v y.2) A (A ∘ Prod.swap) A A a
    (a.comp continuous_swap) a a ap (fun p => ap p.swap) ap ap
  simp_rw [swapm] at cell
  change (∫ p,F p ∂((Measure.sum u).prod (Measure.sum v)).prod ((Measure.sum u).prod (Measure.sum v)))≤_
  rw [Measure.prod_sum u v]
  change (∫ p,F p ∂(Measure.sum m).prod (Measure.sum m))≤_
  rw [Measure.prod_sum m m,Measure.sum_fintype,integral_finsetSum_measure]
  · rw [Fintype.sum_prod_type]
    exact sum_le_sum fun x _ => sum_le_sum fun y _ => cell x y
  · intro i _
    exact fc.integrable_of_hasCompactSupport (HasCompactSupport.of_compactSpace _)

#print axioms compact_coarse
end YM.CompactCenter
end
