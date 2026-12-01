import SingleOpen

set_option autoImplicit false
noncomputable section
namespace YM.GraphWilson
open Set Function MeasureTheory Lattice Slice Extraction.Banks YMFormal
open scoped Topology BigOperators Classical ComplexOrder Matrix.Norms.Frobenius
variable {I : Type*} [Fintype I] [LinearOrder I] {G : Gauge} {d : I → Side}

theorem across_price_range (X Y : Spatial d → G.El) (u : Vertex d → G.El) :
    0≤priceAcross X Y u ∧ priceAcross X Y u≤2*(Fintype.card (Spatial d):ℝ) := by
  constructor
  · exact Finset.sum_nonneg (fun _ _ => (G.price_range _).1)
  · calc
      _≤∑ _ : Spatial d,(2:ℝ) := Finset.sum_le_sum (fun _ _ => (G.price_range _).2)
      _=_ := by simp [mul_comm]

def spatialMean (d : I → Side) (G : Gauge) (β : ℝ) :=
  ∫ X : Spatial d → G.El,Real.exp (-β*spaceEnergy X) ∂linksLaw d G

theorem geometric_box_bounds (d : I → Side) (G : Gauge) {β : ℝ} (bp : 0≤β) (t : ℕ) :
    Real.exp (-β*(2*Fintype.card (Spatial d)*t))*spatialMean d G β^t≤Z d G β t ∧
      Z d G β t ≤ spatialMean d G β^t := by
  let W := fun X : Spatial d → G.El => Real.exp (-β*spaceEnergy X)
  let c := Real.exp (-β*(2*Fintype.card (Spatial d)*t))
  let B := fun X : Fin t → Spatial d → G.El => ∏ i,W (X i)
  let f := fun (X : Fin t → Spatial d → G.El) (u : Fin t → Vertex d → G.El) =>
    Real.exp (-β*∑ i,(spaceEnergy (X i)+priceAcross (X i) (X (finRotate t i)) (u i)))
  let μ := Measure.pi fun _ : Fin t => linksLaw d G
  let ν := Measure.pi fun _ : Fin t => vertexLaw d G
  have bw : Continuous W := by
    have eq : W=halfWeight (G:=G) (d:=d) (2*β) := by funext x; unfold W halfWeight; congr 1; ring
    rw [eq]; exact half_cont d _
  have bc : Continuous B := continuous_finsetProd _ (fun i _ => bw.comp (continuous_apply i))
  have bi := bc.integrable_of_hasCompactSupport (μ:=μ) (HasCompactSupport.of_compactSpace _)
  have fact : ∫ X,B X ∂μ=spatialMean d G β^t := by
    unfold B μ spatialMean
    rw [integral_fintype_prod_eq_prod (μ:=fun _ : Fin t => linksLaw d G) (fun _ => W)]
    simp [W]
  have cut (X u) : c*B X≤f X u ∧ f X u≤B X := by
    have bounded : (∑ i,priceAcross (X i) (X (finRotate t i)) (u i))≤2*Fintype.card (Spatial d)*t := by
      calc
        _≤∑ _ : Fin t,(2*(Fintype.card (Spatial d):ℝ)) := Finset.sum_le_sum (fun i _ => (across_price_range ..).2)
        _=_ := by simp [mul_comm]
    have nonneg : 0≤∑ i,priceAcross (X i) (X (finRotate t i)) (u i) :=
      Finset.sum_nonneg (fun i _ => (across_price_range ..).1)
    unfold c f B W
    simp only [←Real.exp_sum,←Real.exp_add,Real.exp_le_exp,←Finset.mul_sum,Finset.sum_add_distrib]
    constructor <;> nlinarith [mul_le_mul_of_nonneg_left bounded bp,mul_nonneg bp nonneg]
  have fc : Continuous (fun p => f p.1 p.2 : (Fin t → Spatial d → G.El) × (Fin t → Vertex d → G.El) → ℝ) := by
    unfold f
    simp_rw [Finset.sum_add_distrib,mul_add,Real.exp_add,Finset.mul_sum,Real.exp_sum]
    apply Continuous.mul
    · exact continuous_finsetProd _ (fun i _ => bw.comp (show Continuous (fun p : (Fin t → Spatial d → G.El) × (Fin t → Vertex d → G.El) => p.1 i) from by fun_prop))
    · unfold priceAcross; fun_prop
  have fi := fc.integrable_of_hasCompactSupport (μ:=μ.prod ν) (HasCompactSupport.of_compactSpace _)
  have joint : Z d G β t=∫ p,f p.1 p.2 ∂μ.prod ν := by
    rw [integral_prod _ fi]
    unfold Z graphPart
    simp only [integral_complex_ofReal,Complex.ofReal_re,f,μ,ν]
  have point (X) : Integrable (fun u => f X u) ν :=
    (fc.comp (show Continuous (fun u : Fin t → Vertex d → G.El => (X,u)) from by fun_prop)).integrable_of_hasCompactSupport (HasCompactSupport.of_compactSpace _)
  rw [joint,integral_prod _ fi,←fact]
  change c*(∫ X,B X ∂μ)≤_ ∧ _≤_
  rw [←integral_const_mul]
  constructor
  · apply integral_mono (bi.const_mul _) fi.integral_prod_left
    intro X
    calc
      _=∫ _ : Fin t → Vertex d → G.El,c*B X ∂ν := by simp [ν]
      _≤_ := integral_mono (integrable_const _) (point X) (fun u => (cut X u).1)
  · apply integral_mono fi.integral_prod_left bi
    intro X
    calc
      _≤∫ _ : Fin t → Vertex d → G.El,B X ∂ν := integral_mono (point X) (integrable_const _) (fun u => (cut X u).2)
      _=_ := by simp [ν]

#print axioms across_price_range
#print axioms geometric_box_bounds
end YM.GraphWilson
end
