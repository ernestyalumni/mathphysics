import GraphTorus

set_option autoImplicit false
set_option format.width 200
noncomputable section
namespace YM.GraphWilson
open Set Function Filter MeasureTheory Lattice TimeKernel Analysis
open scoped Topology BigOperators Classical Matrix.Norms.Frobenius ComplexOrder
variable {I : Type*} [Fintype I] [LinearOrder I] {G : Gauge} {d : I → Side}

abbrev linksLaw (d : I → Side) (G : Gauge) := Measure.pi fun _ : Spatial d => G.probHaar
abbrev vertexLaw (d : I → Side) (G : Gauge) := Measure.pi fun _ : Vertex d => G.probHaar

def priceAcross (X Y : Spatial d → G.El) (u : Vertex d → G.El) :=
  ∑ e,G.price (X e*u (dest e)*(Y e)⁻¹*(u e.1)⁻¹)

def localWeight (β : ℝ) (X Y : Spatial d → G.El) (u : Vertex d → G.El) :=
  halfWeight β X*Real.exp (-β*priceAcross X Y u)*halfWeight β Y

def graphPart (d : I → Side) (β : ℝ) (t : ℕ) : ℂ :=
  ∫ X : Fin t → Spatial d → G.El, (∫ u : Fin t → Vertex d → G.El,
    ((Real.exp (-β*∑ i,(spaceEnergy (X i)+priceAcross (X i) (X (finRotate t i)) (u i))):ℝ):ℂ)
    ∂Measure.pi (fun _ => vertexLaw d G)) ∂Measure.pi (fun _ => linksLaw d G)

abbrev transfer (d : I → Side) (G : Gauge) (β : ℝ) :=
  gaugeHeat (G:=G) (Prod.fst : Spatial d → Vertex d) dest β (halfWeight β)

theorem transfer_weight (β : ℝ) (X Y : Spatial d → G.El) :
    transfer d G β X Y=∫ u,((localWeight β X Y u:ℝ):ℂ) ∂vertexLaw d G := by
  unfold transfer gaugeHeat
  apply integral_congr_ae
  filter_upwards with u
  have eq : (∑ e,G.price (X e*(paint Prod.fst dest Y u e)⁻¹))=priceAcross X Y u := by
    simp [paint,priceAcross,mul_assoc]
  simp only [bareStep,localWeight,eq,halfWeight,torus_invariant]

theorem rectangular_cycle (β : ℝ) (t : ℕ) :
    graphPart (G:=G) d β t=closed (linksLaw d G) (List.replicate t (transfer d G β)) := by
  let W := transfer d G β
  have eval {b : ℕ} {ks : List (K (Spatial d → G.El))} (eq : ks.length=b) (v : Fin b → K (Spatial d → G.El))
      (hv : ∀ i,ks.get i=v (Fin.cast eq i)) :
      closed (linksLaw d G) ks = ∫ x,cycle v x ∂(Measure.pi fun _ : Fin b => linksLaw d G) := by
    subst b; unfold closed
    rw [show ks.get=v from funext hv]
  rw [eval (List.length_replicate ..) (fun _ => W) (by simp [W])]
  unfold graphPart
  apply integral_congr_ae
  filter_upwards with X
  have weight (u : Fin t → Vertex d → G.El) :
      Real.exp (-β*∑ i,(spaceEnergy (X i)+priceAcross (X i) (X (finRotate t i)) (u i))) =
      ∏ i,localWeight β (X i) (X (finRotate t i)) (u i) := by
    unfold localWeight halfWeight
    simp_rw [←Real.exp_add,←Real.exp_sum]
    congr 1
    have shift : ∑ i,spaceEnergy (X (finRotate t i))=∑ i,spaceEnergy (X i) := Equiv.sum_comp (finRotate t) (fun j => spaceEnergy (X j))
    simp only [Finset.sum_add_distrib,←Finset.sum_div,←Finset.mul_sum,shift]
    ring
  simp_rw [weight,Complex.ofReal_prod]
  unfold cycle
  simp only [W,transfer_weight]
  exact integral_fintype_prod_eq_prod (μ:=fun _ : Fin t => vertexLaw d G)
    (fun i u => ((localWeight β (X i) (X (finRotate t i)) u:ℝ):ℂ))

@[fun_prop] theorem transfer_cont (β : ℝ) : Continuous (fun p : (Spatial d → G.El) × (Spatial d → G.El) =>
    transfer d G β p.1 p.2) := by
  have localC : Continuous (fun z : ((Spatial d → G.El) × (Spatial d → G.El)) × (Vertex d → G.El) =>
      ((localWeight β z.1.1 z.1.2 z.2:ℝ):ℂ)) := by unfold localWeight priceAcross; fun_prop
  obtain ⟨c,hc⟩ := localC.bounded_above_of_compact_support (HasCompactSupport.of_compactSpace _)
  simp_rw [transfer_weight]
  refine continuous_iff_continuousAt.mpr fun x => tendsto_integral_filter_of_dominated_convergence
    (bound:=fun _ => c) (F:=fun z : (Spatial d → G.El) × (Spatial d → G.El) => fun u => ((localWeight β z.1 z.2 u:ℝ):ℂ))
    (Eventually.of_forall fun i => (localC.comp (show Continuous (fun p : Vertex d → G.El => (i,p)) from by fun_prop)).aestronglyMeasurable) ?_
    (integrable_const _) ?_
  · exact Eventually.of_forall fun i => Eventually.of_forall fun u => hc (i,u)
  · exact Eventually.of_forall fun u => (localC.comp (show Continuous fun p : (Spatial d → G.El) × (Spatial d → G.El) => (p,u) from by fun_prop)).continuousAt.tendsto

noncomputable def graphQuad (d : I → Side) (G : Gauge) : ℕ → Quad (Spatial d → G.El) := by
  letI : @BorelSpace (Spatial d → G.El) (MetricSpace.toPseudoMetricSpace (α:=Spatial d → G.El)).toUniformSpace.toTopologicalSpace (inferInstance : MeasurableSpace _) := (inferInstance : BorelSpace (Spatial d → G.El))
  letI : @CompactSpace (Spatial d → G.El) (MetricSpace.toPseudoMetricSpace (α:=Spatial d → G.El)).toUniformSpace.toTopologicalSpace := (inferInstance : CompactSpace (Spatial d → G.El))
  exact Quad.shrink _

abbrev graphSample (d : I → Side) (G : Gauge) (β : ℝ) (q : ℕ) :=
  sample (linksLaw d G) (graphQuad d G q) (transfer d G β)

theorem graph_positive (d : I → Side) (G : Gauge) {β : ℝ} (bp : 0≤β) (q : ℕ) :
    (graphSample d G β q).PosSemidef := TimeKernel.safe _ _ _ (torus_positive d bp)

theorem graph_trace_limit (d : I → Side) (G : Gauge) (β : ℝ) (t : ℕ) (ht : 0<t) :
    Tendsto (fun q => ((graphSample d G β q)^t).trace) atTop (𝓝 (graphPart (G:=G) d β t)) := by
  letI : @BorelSpace (Spatial d → G.El) (MetricSpace.toPseudoMetricSpace (α:=Spatial d → G.El)).toUniformSpace.toTopologicalSpace (inferInstance : MeasurableSpace _) := (inferInstance : BorelSpace (Spatial d → G.El))
  letI : @CompactSpace (Spatial d → G.El) (MetricSpace.toPseudoMetricSpace (α:=Spatial d → G.El)).toUniformSpace.toTopologicalSpace := (inferInstance : CompactSpace (Spatial d → G.El))
  letI : @SecondCountableTopology (Spatial d → G.El) (MetricSpace.toPseudoMetricSpace (α:=Spatial d → G.El)).toUniformSpace.toTopologicalSpace := (inferInstance : SecondCountableTopology (Spatial d → G.El))
  have h := learns (X:=Spatial d → G.El) (linksLaw d G) (List.replicate t (transfer d G β))
    (by simp [ht.ne']) (fun i hi => (List.mem_replicate.mp hi).2 ▸ transfer_cont β)
  rw [rectangular_cycle]
  simp only [List.map_replicate,List.prod_replicate] at h
  convert h using 1
  rfl

#print axioms transfer_weight
#print axioms rectangular_cycle
#print axioms transfer_cont
#print axioms graph_positive
#print axioms graph_trace_limit
end YM.GraphWilson
end
