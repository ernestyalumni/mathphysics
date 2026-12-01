import CenteredPrice

set_option autoImplicit false
noncomputable section
namespace YM.GraphWilson
open Function Set Filter MeasureTheory Lattice
open scoped Topology BigOperators Classical
variable {I : Type*} [Fintype I] [LinearOrder I] {G : Gauge} {d : I → Side}

def temporal (β : ℝ) (X Y : Spatial d → G.El) :=
  ∫ u,Real.exp (-β*priceAcross X Y u) ∂vertexLaw d G

theorem temporal_cont (d : I → Side) (G : Gauge) (β : ℝ) :
    Continuous (fun p : (Spatial d → G.El) × (Spatial d → G.El) => temporal β p.1 p.2) := by
  let f := fun (p : (Spatial d → G.El) × (Spatial d → G.El)) (u : Vertex d → G.El) =>
    Real.exp (-β*priceAcross p.1 p.2 u)
  have h : Continuous f.uncurry := by unfold f Function.uncurry priceAcross; fun_prop
  have c := continuous_parametric_integral_of_continuous (μ:=vertexLaw d G) h isCompact_univ
  simpa only [Measure.restrict_univ,temporal,f] using c

set_option maxHeartbeats 600000 in
theorem temporal_box (d : I → Side) (G : Gauge) (β : ℝ) (t : ℕ) {lo hi : ℝ} (lp : 0≤lo)
    (bounds : ∀ X Y : Spatial d → G.El,lo≤temporal β X Y ∧ temporal β X Y≤hi) :
    (lo*spatialMean d G β)^t≤Z d G β t ∧ Z d G β t≤(hi*spatialMean d G β)^t := by
  let space := fun X : Spatial d → G.El => Real.exp (-β*spaceEnergy X)
  let μ := Measure.pi fun _ : Fin t => linksLaw d G
  let F := fun X : Fin t → Spatial d → G.El =>
    ∏ i,space (X i)*temporal β (X i) (X (finRotate t i))
  have c : Continuous space := by
    have eq : space=halfWeight (G:=G) (d:=d) (2*β) := by funext X; unfold space halfWeight; congr 1; ring
    rw [eq]; exact half_cont d _
  have cf : Continuous F := by
    apply continuous_finsetProd
    intro i _
    have p : Continuous (fun X : Fin t → Spatial d → G.El => (X i,X (finRotate t i))) := by fun_prop
    have h := (temporal_cont d G β).comp p
    exact (c.comp (continuous_apply i)).mul h
  have fi := cf.integrable_of_hasCompactSupport (μ:=μ) (HasCompactSupport.of_compactSpace _)
  have ref (v : ℝ) : (v*spatialMean d G β)^t=∫ X,∏ i,v*space (X i) ∂μ := by
    rw [integral_fintype_prod_eq_prod (μ:=fun _ : Fin t => linksLaw d G) (fun _ X => v*space X)]
    simp [integral_const_mul,space,spatialMean]
  have refi (v : ℝ) : Integrable (fun X : Fin t → Spatial d → G.El => ∏ i,v*space (X i)) μ :=
    (continuous_finsetProd _ (fun i _ => (c.comp (continuous_apply i)).const_mul v)).integrable_of_hasCompactSupport
      (HasCompactSupport.of_compactSpace _)
  have z : Z d G β t=∫ X,F X ∂μ := by
    unfold Z graphPart
    simp only [integral_complex_ofReal,Complex.ofReal_re]
    apply integral_congr_ae; filter_upwards with X
    have term (u : Fin t → Vertex d → G.El) :
        Real.exp (-β*∑ i,(spaceEnergy (X i)+priceAcross (X i) (X (finRotate t i)) (u i)))=
        ∏ i,space (X i)*Real.exp (-β*priceAcross (X i) (X (finRotate t i)) (u i)) := by
      simp only [space,←Real.exp_add,←Real.exp_sum,mul_add,Finset.mul_sum]
    simp_rw [term]
    rw [integral_fintype_prod_eq_prod (μ:=fun _ : Fin t => vertexLaw d G)
      (fun i u => space (X i)*Real.exp (-β*priceAcross (X i) (X (finRotate t i)) u))]
    simp only [F,temporal,integral_const_mul]
  rw [z,ref,ref]
  constructor
  · apply integral_mono (refi lo) fi
    intro X; apply Finset.prod_le_prod (fun i _ => mul_nonneg lp (Real.exp_pos _).le)
    intro i _; rw [mul_comm lo]; exact mul_le_mul_of_nonneg_left (bounds _ _).1 (Real.exp_pos _).le
  · apply integral_mono fi (refi hi)
    intro X; apply Finset.prod_le_prod (fun i _ => mul_nonneg (Real.exp_pos _).le (lp.trans (bounds _ _).1))
    intro i _; rw [mul_comm hi]; exact mul_le_mul_of_nonneg_left (bounds _ _).2 (Real.exp_pos _).le

theorem centered_temporal (d : I → Side) (G : Gauge) (β : ℝ) (free : ∀ e : Spatial d,e.1≠dest e)
    (X Y : Spatial d → G.El) :
    let E : ℝ := Fintype.card (Spatial d)
    let l := Real.exp (-β*(E*(∫ g,G.price g ∂G.probHaar)))
    l≤temporal β X Y ∧ temporal β X Y≤l*Real.exp ((β*E)^2/2) := by
  have hm : Continuous (priceAcross X Y) := by unfold priceAcross; fun_prop
  have h := centered_budget (vertexLaw d G) (priceAcross X Y) hm.aemeasurable
    (E:=(Fintype.card (Spatial d):ℝ)) (by positivity) (fun u => across_price_range X Y u) β
  dsimp only at h ⊢
  rw [across_mean free X Y] at h
  exact h

#print axioms temporal_cont
#print axioms temporal_box
#print axioms centered_temporal
end YM.GraphWilson
end
