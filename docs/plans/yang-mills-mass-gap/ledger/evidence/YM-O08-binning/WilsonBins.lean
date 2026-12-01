import OppositeSlices

set_option autoImplicit false
set_option synthInstance.maxHeartbeats 150000
set_option maxHeartbeats 1500000
noncomputable section
namespace YM.BinningReview
open Function MeasureTheory Lattice Slice TimeKernel Extraction.Banks CompactCenter
open scoped Topology BigOperators Classical
variable {G : Gauge} {n : Side} (a : Axis)

private def pairFour {X : Type*} (x : Fin 4 → X) : CompactCenter.Four X := ((x 0,x 1),(x 2,x 3))

private theorem four_preserving :
    MeasurePreserving (pairFour (X:=Leaf G a n)) (endpointLaw G a n 4)
      (((trans n G a).prod (trans n G a)).prod ((trans n G a).prod (trans n G a))) := by
  let e : (Fin 4 → Leaf G a n) ≃* CompactCenter.Four (Leaf G a n) := {
    toFun := pairFour
    invFun := fun p => ![p.1.1,p.1.2,p.2.1,p.2.2]
    left_inv := by intro x; funext i; fin_cases i <;> rfl
    right_inv := by intro p; rfl
    map_mul' _ _ := rfl }
  have ce : Continuous (pairFour (X:=Leaf G a n)) := by unfold pairFour; fun_prop
  letI : Measure.IsHaarMeasure ((trans n G a).prod (trans n G a)) := Measure.prod.instIsHaarMeasure ..
  letI : Measure.IsHaarMeasure (((trans n G a).prod (trans n G a)).prod ((trans n G a).prod (trans n G a))) :=
    Measure.prod.instIsHaarMeasure ..
  exact MonoidHom.measurePreserving (f:=e.toMonoidHom) ce e.surjective (by simp)

/-- The original four-slab strip partition is the quartic form to which R65 applies. -/
theorem four_partition (β : ℝ) (k : ℕ) :
    (stripPartition (G:=G) (n:=n) a β (4*(k+1))).re =
      let A := slab (G:=G) (n:=n) a β k
      let μ := trans n G a
      ∫ p,row A A p * cross (A ∘ Prod.swap) A p ∂(μ.prod μ).prod (μ.prod μ) := by
  let A := slab (G:=G) (n:=n) a β k
  let f := fun p : CompactCenter.Four (Leaf G a n) => row A A p * cross (A ∘ Prod.swap) A p
  have fc : Continuous f := by
    have ha := slab_cont (G:=G) (n:=n) a β k
    change Continuous A at ha
    unfold f row cross
    fun_prop
  have hw := weighted_slabs (G:=G) (n:=n) a β k (b:=4) (fun _ => 1) measurable_const
    (by exact ⟨1,fun _ => by simp⟩)
  rw [unweighted_partition] at hw
  have point (x : Fin 4 → Leaf G a n) :
      (1:ℂ) * ∏ i,block a β k (x i) (x (finRotate _ i)) = (f (pairFour x) : ℂ) := by
    simp only [one_mul,Fin.prod_univ_four,show finRotate 4 0=1 by decide,
      show finRotate 4 1=2 by decide,show finRotate 4 2=3 by decide,show finRotate 4 3=0 by decide]
    simp only [block_value,f,row,cross,pairFour,Function.comp_apply,Prod.swap_prod_mk,A,Complex.ofReal_mul]
    rw [slab_symm a β k (x 1) (x 2),slab_symm a β k (x 0) (x 3)]
    ring
  rw [hw]
  simp_rw [point,integral_complex_ofReal,Complex.ofReal_re]
  have mp := four_preserving (G:=G) (n:=n) a
  have eq := integral_map (f:=f) mp.aemeasurable fc.aestronglyMeasurable
  rw [mp.map_eq] at eq
  exact eq.symm

/-- The unnormalized R65 inequality for the original Wilson strip, with every entry
given by its original two-opposite-slice weighted partition. -/
theorem wilson_bin_upper {I J : Type*} [Fintype I] [Fintype J] (β : ℝ) (k : ℕ)
    (S : I → Set (Leaf G a n)) (T : J → Set (Leaf G a n))
    (ds : Pairwise (Disjoint on S)) (dt : Pairwise (Disjoint on T))
    (ms : ∀ i,MeasurableSet (S i)) (mt : ∀ j,MeasurableSet (T j))
    (us : (⋃ i,S i)=Set.univ) (ut : (⋃ j,T j)=Set.univ) :
    let h := fun i j => (weighted a β k (fun x : Fin 2 → Leaf G a n =>
      ((((S i) ×ˢ (T j)).indicator (fun _ => (1 : ℝ)) (x 0,x 1) : ℝ) : ℂ))).re
    (stripPartition (G:=G) (n:=n) a β (4*(k+1))).re ≤
      ∑ i,∑ l,(∑ j,Real.sqrt (h i j)*Real.sqrt (h l j))^2 := by
  dsimp only
  simp_rw [two_bin_mass a β k _ _ (ms _) (mt _)]
  rw [four_partition]
  exact partition_purity (trans n G a) (trans n G a) S T ds dt ms mt us ut
    (slab a β k) (slab_cont a β k) (slab_nonneg a β k)


/-- The strictly positive original strip partition normalizes the finite bin law.
The numerator is the doubled-time strip at the same spatial size. -/
theorem strip_purity_upper {I J : Type*} [Fintype I] [Fintype J] (β : ℝ) (k : ℕ)
    (S : I → Set (Leaf G a n)) (T : J → Set (Leaf G a n))
    (ds : Pairwise (Disjoint on S)) (dt : Pairwise (Disjoint on T))
    (ms : ∀ i,MeasurableSet (S i)) (mt : ∀ j,MeasurableSet (T j))
    (us : (⋃ i,S i)=Set.univ) (ut : (⋃ j,T j)=Set.univ) :
    let z := (stripPartition (G:=G) (n:=n) a β (2*(k+1))).re
    let prob := fun i j => (weighted a β k (fun x : Fin 2 → Leaf G a n =>
      ((((S i) ×ˢ (T j)).indicator (fun _ => (1 : ℝ)) (x 0,x 1) : ℝ) : ℂ))).re / z
    (stripPartition (G:=G) (n:=n) a β (4*(k+1))).re / z^2 ≤
      ∑ i,∑ l,(∑ j,Real.sqrt (prob i j)*Real.sqrt (prob l j))^2 := by
  let z := (stripPartition (G:=G) (n:=n) a β (2*(k+1))).re
  let h := fun (i : I) (j : J) => (weighted a β k (fun x : Fin 2 → Leaf G a n =>
    ((((S i) ×ˢ (T j)).indicator (fun _ => (1 : ℝ)) (x 0,x 1) : ℝ) : ℂ))).re
  have hz : 0 < z := strip_pos a β 2 k
  have hnon (i : I) (j : J) : 0 ≤ h i j := by
    unfold h
    rw [two_bin_mass a β k _ _ (ms _) (mt _)]
    exact integral_nonneg fun _ => sq_nonneg _
  have pair (i l : I) (j : J) :
      Real.sqrt (h i j/z) * Real.sqrt (h l j/z) =
      (Real.sqrt (h i j)*Real.sqrt (h l j))/z := by
    rw [Real.sqrt_div (hnon i j),Real.sqrt_div (hnon l j),div_mul_div_comm,←sq,Real.sq_sqrt hz.le]
  have bound := wilson_bin_upper a β k S T ds dt ms mt us ut
  change (stripPartition (G:=G) (n:=n) a β (4*(k+1))).re / z^2 ≤
      ∑ i,∑ l,(∑ j,Real.sqrt (h i j/z)*Real.sqrt (h l j/z))^2
  simp_rw [pair,← Finset.sum_div,div_pow,←Finset.sum_div]
  exact div_le_div_of_nonneg_right bound (sq_nonneg z)

#print axioms strip_purity_upper

#print axioms four_partition
#print axioms wilson_bin_upper
end YM.BinningReview
