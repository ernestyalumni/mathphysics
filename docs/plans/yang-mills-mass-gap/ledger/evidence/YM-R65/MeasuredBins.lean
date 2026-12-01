import CompactBins

set_option autoImplicit false
set_option maxHeartbeats 1500000
noncomputable section
namespace YM.CompactCenter
open MeasureTheory Finset Function Set
open scoped Topology BigOperators Classical
variable {X : Type*} [TopologicalSpace X] [CompactSpace X] [MeasurableSpace X] [BorelSpace X]
variable [SecondCountableTopology X]
variable {I J : Type*} [Fintype I] [Fintype J]

theorem table_square (h : I → J → ℝ) (hn : ∀ i j,0≤h i j) :
    (∑ x : I × J,∑ y : I × J,Real.sqrt (h x.1 x.2*h y.1 y.2)*
        Real.sqrt (h y.1 x.2*h x.1 y.2)) =
      ∑ i,∑ k,(∑ j,Real.sqrt (h i j)*Real.sqrt (h k j))^2 := by
  simp only [Fintype.sum_prod_type,Real.sqrt_mul (hn _ _)]
  apply sum_congr rfl
  intro i _
  rw [Finset.sum_comm]
  apply sum_congr rfl
  intro k _
  rw [sq,Finset.sum_mul]
  apply sum_congr rfl
  intro j _
  rw [Finset.mul_sum]
  apply sum_congr rfl
  intro l _
  ring

theorem partition_purity (μ ν : Measure X) [IsFiniteMeasure μ] [IsFiniteMeasure ν]
    (S : I → Set X) (T : J → Set X) (ds : Pairwise (Disjoint on S)) (dt : Pairwise (Disjoint on T))
    (ms : ∀ i,MeasurableSet (S i)) (mt : ∀ j,MeasurableSet (T j))
    (us : (⋃ i,S i)=univ) (ut : (⋃ j,T j)=univ)
    (A : Pair X → ℝ) (a : Continuous A) (ap : ∀ x,0≤A x) :
    let h := fun i j => mass (μ.restrict (S i)) (ν.restrict (T j)) A
    (∫ p,row A A p*cross (A ∘ Prod.swap) A p ∂(μ.prod ν).prod (μ.prod ν)) ≤
      ∑ i,∑ k,(∑ j,Real.sqrt (h i j)*Real.sqrt (h k j))^2 := by
  let u := fun i => μ.restrict (S i)
  let v := fun j => ν.restrict (T j)
  have su : Measure.sum u=μ := by simpa only [us,Measure.restrict_univ] using (Measure.restrict_iUnion (μ:=μ) ds ms).symm
  have sv : Measure.sum v=ν := by simpa only [ut,Measure.restrict_univ] using (Measure.restrict_iUnion (μ:=ν) dt mt).symm
  have h := compact_coarse u v A a ap
  dsimp only at h ⊢
  rw [su,sv] at h
  have positive (i : I) (j : J) : 0 ≤ mass (u i) (v j) A := integral_nonneg fun _ => sq_nonneg _
  exact h.trans_eq (table_square (fun i j => mass (u i) (v j) A) positive)

#print axioms table_square
#print axioms partition_purity
end YM.CompactCenter
end
