import DriveTrace

set_option autoImplicit false
noncomputable section
namespace YM.Extraction.Banks
open Set Filter Function MeasureTheory Lattice Wilson Slice Slice.Time TimeKernel Analysis
open scoped Topology BigOperators Classical ComplexOrder Matrix.Norms.Frobenius
variable {G : Gauge} {n : Side} (a : Axis)

/-- The action sums each spatial and spatial-temporal plaquette once. Only the
time circle is changed. The spatial row, gauges, and prices are the original ones. -/
def stripEnergy {b : ℕ} (x : Fin b → Leaf G a n) (u : Fin b → Thread G a n) : ℝ :=
  ∑ i, (potential a (x i) + transition a (x i) (x (finRotate b i)) (u i))

def stripPartition (β : ℝ) (b : ℕ) : ℂ :=
  ∫ x : Fin b → Leaf G a n, (∫ u : Fin b → Thread G a n,
    ((Real.exp (-β*stripEnergy a x u):ℝ):ℂ) ∂Measure.pi (fun _ => threads n G a))
    ∂Measure.pi (fun _ => trans n G a)

theorem strip_integrand (β : ℝ) {b : ℕ} (x : Fin b → Leaf G a n) (u : Fin b → Thread G a n) :
    Real.exp (-β*stripEnergy a x u) = ∏ i, Slice.weight a β (x i) (x (finRotate b i)) (u i) := by
  unfold stripEnergy Slice.weight evenPart
  simp_rw [← Real.exp_add, ← Real.exp_sum]
  congr 1
  have shift : ∑ i, potential a (x (finRotate b i)) = ∑ i, potential a (x i) :=
    Equiv.sum_comp (finRotate b) (fun i => potential a (x i))
  simp only [Finset.sum_add_distrib,← Finset.sum_div,← Finset.mul_sum,shift]
  ring

private lemma unfoldClosed {b : ℕ} {ks : List (K (Leaf G a n))} (h : ks.length=b)
    (v : Fin b → K (Leaf G a n)) (hv : ∀ i, ks.get i=v (Fin.cast h i)) :
    closed (trans n G a) ks = ∫ x, cycle v x ∂(Measure.pi fun _ : Fin b => trans n G a) := by
  subst b; unfold closed
  rw [show ks.get=v from funext hv]

theorem strip_closed (β : ℝ) (b : ℕ) : stripPartition (n := n) (G := G) a β b =
    closed (trans n G a) (List.replicate b (heat a β)) := by
  rw [unfoldClosed a (List.length_replicate ..) (fun _ => heat a β) (by simp)]
  unfold stripPartition
  apply integral_congr_ae
  filter_upwards with x
  simp_rw [strip_integrand,Complex.ofReal_prod]
  unfold cycle heat
  exact integral_fintype_prod_eq_prod (μ := fun _ : Fin b => threads n G a)
    (fun i u => ((Slice.weight a β (x i) (x (finRotate b i)) u:ℝ):ℂ))

theorem strip_cube (β : ℝ) : stripPartition (n := n) (G := G) a β n.val = (partition G n β : ℂ) :=
  (strip_closed a β n.val).trans (partition_seen β)

theorem strip_matrix_limit (β : ℝ) (b : ℕ) (hb : 0<b) :
    Tendsto (fun q => ((sample (trans n G a) (wilsonQuad G a n q) (heat a β))^b).trace)
      atTop (𝓝 (stripPartition (n := n) (G := G) a β b)) := by
  letI : @BorelSpace (Leaf G a n) (MetricSpace.toPseudoMetricSpace (α := Leaf G a n)).toUniformSpace.toTopologicalSpace (inferInstance : MeasurableSpace _) := instBorelSpaceLeaf _
  letI : @SecondCountableTopology (Leaf G a n) (MetricSpace.toPseudoMetricSpace (α := Leaf G a n)).toUniformSpace.toTopologicalSpace := instSecondCountableTopologyLeaf _
  letI : @CompactSpace (Leaf G a n) (MetricSpace.toPseudoMetricSpace (α := Leaf G a n)).toUniformSpace.toTopologicalSpace := (inferInstance : CompactSpace (Leaf G a n))
  have h := learns (X := Leaf G a n) (trans n G a) (List.replicate b (heat (G := G) a β))
    (by simp [hb.ne']) (fun i hi => (List.mem_replicate.mp hi).2 ▸ heat_cont ..)
  rw [strip_closed]
  simp only [List.map_replicate,List.prod_replicate] at h
  convert h using 1
  rfl

theorem strip_sample_positive (β : ℝ) (hb : 0 ≤ β) (q : ℕ) :
    (sample (trans n G a) (wilsonQuad G a n q) (heat a β)).PosSemidef :=
  TimeKernel.safe (trans n G a) _ _ (step_positive a hb)

theorem strip_half_ratio (β : ℝ) {b : ℕ} (half : b+b=n.val) :
    let K := fun q => sample (trans n G a) (wilsonQuad G a n q) (heat a β)
    Tendsto (fun q => ((K q ^ b).trace)^2 / (K q ^ n.val).trace) atTop
      (𝓝 ((stripPartition (n := n) (G := G) a β b)^2/(partition G n β:ℂ))) := by
  intro K
  have hb : 0<b := by
    by_contra! h
    have eq : b=0 := Nat.eq_zero_of_le_zero h
    rw [eq,zero_add] at half
    exact n.property.ne' half.symm
  have short := strip_matrix_limit (G := G) (n := n) a β b hb
  have full := strip_matrix_limit (G := G) (n := n) a β n.val n.property
  rw [strip_cube] at full
  have hn : (partition G n β:ℂ) ≠ 0 := by exact_mod_cast (partition_pos β (G := G) (n := n)).ne'
  exact (short.pow 2).div full hn

#print axioms strip_integrand
#print axioms strip_closed
#print axioms strip_cube
#print axioms strip_matrix_limit
#print axioms strip_sample_positive
#print axioms strip_half_ratio
end YM.Extraction.Banks
end
