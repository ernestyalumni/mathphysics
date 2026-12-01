import AxisCut

set_option autoImplicit false
noncomputable section
namespace YM.GraphWilson
open Set Function MeasureTheory Lattice Slice
open scoped Topology BigOperators Classical ComplexOrder Matrix.Norms.Frobenius
variable {G : Gauge} {d : Axis → Side}

theorem separate_axis (a : Axis) (f : Axis → ℝ) : (∑ i,f i)=f a+∑ i : Flat a,f i.val := by
  rw [←Equiv.sum_comp (Equiv.optionSubtypeNe a) f,Fintype.sum_option]
  rfl

theorem loop_price_swap {I : Type*} [Fintype I] [LinearOrder I] {e : I → Side}
    (U : Spatial e → G.El) (x : Vertex e) (i j : I) :
    G.price (loop U x j i)=G.price (loop U x i j) := by
  rw [←G.price_inv (loop U x i j)]
  congr 1
  simp [loop,mul_assoc]

def atCost (a : Axis) (U : FullField d G) (t : Clock d a) (v : RowAt d a) (i : Flat a) : ℝ :=
  let X := (cutting d a U).1
  let u := (cutting d a U).2 t
  G.price (X t (v,i)*u (next v i)*(X (finRotate _ t) (v,i))⁻¹*(u v)⁻¹)

theorem mixed_price (a : Axis) (U : FullField d G) (t : Clock d a) (v : RowAt d a) (i : Flat a) :
    G.price (loop U (vertexAt d a t v) i.val a)=atCost a U t v i := by
  simp only [loop,atCost,cutting,next_space,next_time]

theorem transverse_price (a : Axis) (U : FullField d G) (t : Clock d a) (v : RowAt d a) (i j : Flat a) :
    G.price (loop U (vertexAt d a t v) i.val j.val)=G.price (loop ((cutting d a U).1 t) v i j) := by
  simp only [loop,cutting,next_space]

theorem local_energy (a : Axis) (U : FullField d G) (t : Clock d a) (v : RowAt d a) :
    (∑ i,∑ j,if i<j then G.price (loop U (vertexAt d a t v) i j) else 0)=
    (∑ i : Flat a,∑ j : Flat a,if i<j then G.price (loop ((cutting d a U).1 t) v i j) else 0)+
      ∑ i : Flat a,atCost a U t v i := by
  let c := fun i j => G.price (loop U (vertexAt d a t v) i j)
  change (∑ i : Axis,∑ j : Axis,if i<j then c i j else 0)=_
  rw [separate_axis a (fun i => ∑ j : Axis, if i<j then c i j else 0)]
  simp_rw [separate_axis a (fun j => if _<j then c _ j else 0)]
  simp only [lt_irrefl,ite_false,zero_add,Finset.sum_add_distrib]
  have pair (i : Flat a) :
      (if a < i.val then c a i.val else 0)+(if i.val<a then c i.val a else 0)=atCost a U t v i := by
    rcases lt_or_gt_of_ne i.property with h|h
    · simp [h,h.not_gt,c,mixed_price]
    · simp only [h,h.not_gt,ite_true,ite_false,add_zero,c]
      rw [loop_price_swap U (vertexAt d a t v) i.val a,mixed_price]
  have sp : (∑ i : Flat a,∑ j : Flat a,if i.val<j.val then c i.val j.val else 0)=
      ∑ i : Flat a,∑ j : Flat a,if i<j then G.price (loop ((cutting d a U).1 t) v i j) else 0 := by
    simp only [c,transverse_price]; rfl
  rw [sp,←Finset.sum_congr rfl (fun i _ => pair i),Finset.sum_add_distrib]
  ring

theorem full_energy (a : Axis) (U : FullField d G) :
    spaceEnergy U=∑ t, (spaceEnergy ((cutting d a U).1 t)+
      priceAcross ((cutting d a U).1 t) ((cutting d a U).1 (finRotate _ t)) ((cutting d a U).2 t)) := by
  let f := fun (x : Vertex d) => ∑ i,∑ j,if i<j then G.price (loop U x i j) else 0
  change (∑ x,f x)=_
  rw [←Equiv.sum_comp (siteCut d a).symm f,Fintype.sum_prod_type]
  change (∑ t,∑ v,∑ i,∑ j,if i<j then G.price (loop U (vertexAt d a t v) i j) else 0)=_
  simp only [local_energy,Finset.sum_add_distrib,spaceEnergy,priceAcross,Fintype.sum_prod_type,atCost,dest]
  rfl

def boxPart (d : Axis → Side) (G : Gauge) (β : ℝ) : ℂ :=
  ∫ U : FullField d G, ((Real.exp (-β*spaceEnergy U):ℝ):ℂ) ∂fullLaw d G

theorem box_axis (d : Axis → Side) (a : Axis) (G : Gauge) (β : ℝ) :
    boxPart d G β=graphPart (G:=G) (lengths d a) β (d a).val := by
  let F := fun p : SliceFields d a G => ((Real.exp (-β*∑ t,(spaceEnergy (p.1 t)+
    priceAcross (p.1 t) (p.1 (finRotate _ t)) (p.2 t))):ℝ):ℂ)
  have c : Continuous F := by
    unfold F spaceEnergy priceAcross
    apply Complex.continuous_ofReal.comp
    apply Real.continuous_exp.comp
    apply Continuous.const_mul
    apply continuous_finsetSum
    intro t _
    apply Continuous.add
    · apply continuous_finsetSum
      intro x _
      apply continuous_finsetSum
      intro i _
      apply continuous_finsetSum
      intro j _
      by_cases h : i<j <;> simp only [h,ite_true,ite_false] <;> first | exact continuous_const | unfold loop; fun_prop
    · fun_prop
  have I := c.integrable_of_hasCompactSupport (μ:=cutLaw d a G) (HasCompactSupport.of_compactSpace _)
  have m := cut_volume d a G
  have pull := integral_map (f:=F) m.aemeasurable (by rw [m.map_eq]; exact I.aestronglyMeasurable)
  rw [m.map_eq] at pull
  calc
    boxPart d G β=∫ U,F (cutting d a U) ∂fullLaw d G := by
      unfold boxPart; apply integral_congr_ae; filter_upwards with U
      simp only [F,full_energy a U]
    _=∫ p,F p ∂cutLaw d a G := pull.symm
    _=_ := integral_prod _ I

#print axioms separate_axis
#print axioms loop_price_swap
#print axioms mixed_price
#print axioms transverse_price
#print axioms local_energy
#print axioms full_energy
#print axioms box_axis
end YM.GraphWilson
end
