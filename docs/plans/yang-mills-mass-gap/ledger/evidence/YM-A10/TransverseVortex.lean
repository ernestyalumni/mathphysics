import VortexCut

/-!
For a cut transverse to the marked plane all changes to the action
are spatial. The two endpoint factors absorb the stack. The electric
kernel and its gauge averaging measure are unchanged.
-/
set_option autoImplicit false
set_option maxHeartbeats 450000
noncomputable section
namespace YM.GraphWilson.Seam
open Function Filter Set MeasureTheory YM.Lattice YM.Slice TimeKernel Analysis
open scoped Topology BigOperators Classical Matrix.Norms.Frobenius ComplexOrder

variable {G : Gauge} {I : Type*} [Fintype I] [LinearOrder I] {d : I → Side}
variable (k l : I)

def spatialPart (d : I → Side) (β : ℝ) (t : ℕ) : ℂ :=
  ∫ X : Fin t → Spatial d → G.El, (∫ u : Fin t → Vertex d → G.El,
    ((Real.exp (-β * ∑ i, (signedEnergy k l (X i) +
      priceAcross (X i) (X (finRotate t i)) (u i))) : ℝ) : ℂ)
      ∂Measure.pi (fun _ => vertexLaw d G)) ∂Measure.pi (fun _ => linksLaw d G)

theorem transverse_axis (d : Axis → Side) (a : Axis) (i j : Flat a) (G : Gauge) (β : ℝ) :
    signedBox d G β i.val j.val = spatialPart (G := G) i j (lengths d a) β (d a).val :=
  cut_integral d a β _ (fun p => ∑ t, (signedEnergy i j (p.1 t) +
    priceAcross (p.1 t) (p.1 (finRotate _ t)) (p.2 t)))
    (signed_cont i.val j.val d G) (cut_transverse a i j)

def spatialHalf (β : ℝ) (X : Spatial d → G.El) := Real.exp (-β * signedEnergy k l X / 2)

@[fun_prop] theorem spatial_half_cont (d : I → Side) (β : ℝ) :
    Continuous (spatialHalf (G := G) (d := d) k l β) :=
  Real.continuous_exp.comp (((signed_cont k l d G).const_mul _).div_const _)

def spatialTransfer (d : I → Side) (G : Gauge) (β : ℝ) :=
  gaugeHeat (G := G) (Prod.fst : Spatial d → Vertex d) dest β (spatialHalf k l β)

theorem spatial_psd (d : I → Side) (G : Gauge) {β : ℝ} (hb : 0 ≤ β) :
    NNKernel (spatialTransfer k l d G β) := by
  unfold spatialTransfer
  refine graph_step_positive _ _ hb _ (spatial_half_cont k l d β) ?_
  intro X u
  simp only [spatialHalf, signed_invariant]

def spatialWeight (β : ℝ) (X Y : Spatial d → G.El) (u : Vertex d → G.El) :=
  spatialHalf k l β X * Real.exp (-β * priceAcross X Y u) * spatialHalf k l β Y

theorem spatial_transfer_weight (β : ℝ) (X Y : Spatial d → G.El) :
    spatialTransfer k l d G β X Y =
      ∫ u, ((spatialWeight k l β X Y u : ℝ) : ℂ) ∂vertexLaw d G := by
  unfold spatialTransfer gaugeHeat
  apply integral_congr_ae
  filter_upwards with u
  have eq : (∑ e, G.price (X e * (paint Prod.fst dest Y u e)⁻¹)) = priceAcross X Y u := by
    simp [paint, priceAcross, mul_assoc]
  simp only [bareStep, spatialWeight, eq, spatialHalf, signed_invariant]

theorem integral_cont {A B : Type*} [TopologicalSpace A] [CompactSpace A] [FirstCountableTopology A]
    [TopologicalSpace B] [CompactSpace B] [MeasurableSpace B] [OpensMeasurableSpace B]
    (μ : Measure B) [IsFiniteMeasure μ] (f : A × B → ℂ) (hf : Continuous f) :
    Continuous (fun x => ∫ y, f (x,y) ∂μ) := by
  obtain ⟨C,hC⟩ := hf.bounded_above_of_compact_support (HasCompactSupport.of_compactSpace _)
  refine continuous_iff_continuousAt.mpr fun x => tendsto_integral_filter_of_dominated_convergence
    (bound := fun _ => C) (F := fun x y => f (x,y)) ?_ ?_ (integrable_const _) ?_
  · exact Eventually.of_forall fun z =>
      (hf.comp (show Continuous fun y : B => (z,y) from by fun_prop)).aestronglyMeasurable
  · exact Eventually.of_forall fun z => Eventually.of_forall fun y => hC (z,y)
  · exact Eventually.of_forall fun y =>
      (hf.comp (show Continuous fun z : A => (z,y) from by fun_prop)).continuousAt.tendsto

theorem spatial_cont (d : I → Side) (G : Gauge) (β : ℝ) :
    Continuous (uncurry (spatialTransfer k l d G β)) := by
  unfold uncurry
  simp_rw [spatial_transfer_weight]
  let f := fun z : ((Spatial d → G.El) × (Spatial d → G.El)) × (Vertex d → G.El) =>
    ((spatialWeight k l β z.1.1 z.1.2 z.2 : ℝ) : ℂ)
  exact integral_cont (vertexLaw d G) f (by unfold f spatialWeight priceAcross; fun_prop)

theorem spatial_cycle (d : I → Side) (G : Gauge) (β : ℝ) (t : ℕ) :
    spatialPart (G := G) k l d β t =
      closed (linksLaw d G) (List.replicate t (spatialTransfer k l d G β)) := by
  let W := spatialTransfer k l d G β
  have eval {n : ℕ} {ks : List (K (Spatial d → G.El))} (eq : ks.length = n)
      (v : Fin n → K (Spatial d → G.El))
      (hv : ∀ i, ks.get i = v (Fin.cast eq i)) :
      closed (linksLaw d G) ks = ∫ x, cycle v x ∂(Measure.pi fun _ : Fin n => linksLaw d G) := by
    subst n
    unfold closed
    rw [show ks.get = v from funext hv]
  rw [eval (List.length_replicate ..) (fun _ => W) (by simp [W])]
  unfold spatialPart
  apply integral_congr_ae
  filter_upwards with X
  have weight (u : Fin t → Vertex d → G.El) :
      Real.exp (-β * ∑ i, (signedEnergy k l (X i) + priceAcross (X i) (X (finRotate t i)) (u i))) =
      ∏ i, spatialWeight k l β (X i) (X (finRotate t i)) (u i) := by
    unfold spatialWeight spatialHalf
    simp_rw [← Real.exp_add, ← Real.exp_sum]
    congr 1
    have shift : ∑ i, signedEnergy k l (X (finRotate t i)) = ∑ i, signedEnergy k l (X i) :=
      Equiv.sum_comp (finRotate t) (fun i => signedEnergy k l (X i))
    simp only [Finset.sum_add_distrib, ← Finset.sum_div, ← Finset.mul_sum, shift]
    ring
  simp_rw [weight, Complex.ofReal_prod]
  unfold cycle
  simp only [W, spatial_transfer_weight]
  exact integral_fintype_prod_eq_prod (μ := fun _ : Fin t => vertexLaw d G)
    (fun i u => ((spatialWeight k l β (X i) (X (finRotate t i)) u : ℝ) : ℂ))

def spatialSample (d : I → Side) (G : Gauge) (β : ℝ) (q : ℕ) :=
  sample (linksLaw d G) (graphQuad d G q) (spatialTransfer k l d G β)

theorem spatial_sample_psd (d : I → Side) (G : Gauge) {β : ℝ} (hb : 0 ≤ β) (q : ℕ) :
    (spatialSample k l d G β q).PosSemidef :=
  TimeKernel.safe _ _ _ (spatial_psd k l d G hb)

theorem spatial_limit (d : I → Side) (G : Gauge) (β : ℝ) (t : ℕ) (ht : 0 < t) :
    Tendsto (fun q => ((spatialSample k l d G β q)^t).trace)
      atTop (𝓝 (spatialPart (G := G) k l d β t)) := by
  let : @BorelSpace (Spatial d → G.El)
      (MetricSpace.toPseudoMetricSpace (α := Spatial d → G.El)).toUniformSpace.toTopologicalSpace
      (inferInstance : MeasurableSpace _) := (inferInstance : BorelSpace (Spatial d → G.El))
  let : @CompactSpace (Spatial d → G.El)
      (MetricSpace.toPseudoMetricSpace (α := Spatial d → G.El)).toUniformSpace.toTopologicalSpace :=
    (inferInstance : CompactSpace (Spatial d → G.El))
  let : @SecondCountableTopology (Spatial d → G.El)
      (MetricSpace.toPseudoMetricSpace (α := Spatial d → G.El)).toUniformSpace.toTopologicalSpace :=
    (inferInstance : SecondCountableTopology (Spatial d → G.El))
  have h := learns (X := Spatial d → G.El) (linksLaw d G)
    (List.replicate t (spatialTransfer k l d G β))
    (by simp [ht.ne']) (fun _ hi => (List.mem_replicate.mp hi).2 ▸ spatial_cont k l d G β)
  rw [spatial_cycle]
  simp only [List.map_replicate, List.prod_replicate] at h
  exact h

#print axioms transverse_axis
#print axioms spatial_psd
#print axioms spatial_cycle
#print axioms spatial_sample_psd
#print axioms spatial_limit
end YM.GraphWilson.Seam
end
