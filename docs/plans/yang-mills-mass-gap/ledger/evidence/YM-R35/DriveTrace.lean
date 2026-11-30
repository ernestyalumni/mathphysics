import YM.Slice.Ordered

set_option autoImplicit false
noncomputable section
namespace YM.Extraction.Banks
open Set Filter Function MeasureTheory Lattice Wilson Slice Slice.Time TimeKernel Analysis
open scoped Topology BigOperators Classical Matrix.Norms.Frobenius
variable {G : Gauge} {a : Axis} {n : Side}

/-- The pinned shrinking quadrature in the metric topology of a Wilson slice. -/
noncomputable def wilsonQuad (G : Gauge) (a : Axis) (n : Side) : ℕ → Quad (Leaf G a n) := by
  letI : @BorelSpace (Leaf G a n) (MetricSpace.toPseudoMetricSpace (α := Leaf G a n)).toUniformSpace.toTopologicalSpace (inferInstance : MeasurableSpace _) := instBorelSpaceLeaf _
  letI : @SecondCountableTopology (Leaf G a n) (MetricSpace.toPseudoMetricSpace (α := Leaf G a n)).toUniformSpace.toTopologicalSpace := instSecondCountableTopologyLeaf _
  letI : @CompactSpace (Leaf G a n) (MetricSpace.toPseudoMetricSpace (α := Leaf G a n)).toUniformSpace.toTopologicalSpace := (inferInstance : CompactSpace (Leaf G a n))
  exact Quad.shrink _

/-- All finite source tours use the same quadrature at a fixed regulator.
In particular a four-brick expression uses four elementary source matrices,
without identifying a sampled preintegrated compound with their product. -/
theorem normalized_drive_limit {m : ℕ} [Nonempty (Fin m)] (β : ℝ)
    (D : Fin m → Brick a G n) (Y : Fin m → ℕ) (b : Per n)
    (fit : ∑ i, ((D i).width+Y i) = n.val) :
    let μ := trans n G a
    let Q := wilsonQuad G a n
    Tendsto (fun q =>
      (Holder.combine (fun i => sample μ (Q q) ((D i).pulse β) *
        (sample μ (Q q) (heat a β))^(Y i))).trace /
      ((sample μ (Q q) (heat a β))^n.val).trace) atTop
      (𝓝 (moment β (word (drive D Y) b))) := by
  intro μ Q
  letI : @BorelSpace (Leaf G a n) (MetricSpace.toPseudoMetricSpace (α := Leaf G a n)).toUniformSpace.toTopologicalSpace (inferInstance : MeasurableSpace _) := instBorelSpaceLeaf _
  letI : @SecondCountableTopology (Leaf G a n) (MetricSpace.toPseudoMetricSpace (α := Leaf G a n)).toUniformSpace.toTopologicalSpace := instSecondCountableTopologyLeaf _
  letI : @CompactSpace (Leaf G a n) (MetricSpace.toPseudoMetricSpace (α := Leaf G a n)).toUniformSpace.toTopologicalSpace := (inferInstance : CompactSpace (Leaf G a n))
  have h := goes (X := Leaf G a n) μ (heat a β) (heat_cont ..) (fun i => (D i).pulse β)
    (fun i => testB_cont β _ (D i).reads) Y
  rw [←B_start, ←closed_eval (drive D Y) β b ((drive_time D Y).trans fit)] at h
  have hz := learns (X := Leaf G a n) μ (List.replicate n.val (heat (G := G) a β))
    (by simp) (fun i hi => (List.mem_replicate.mp hi).2 ▸ heat_cont ..)
  rw [Time.partition_seen β] at hz
  simp only [List.map_replicate,List.prod_replicate] at hz
  have nz : (partition G n β:ℂ) ≠ 0 := by exact_mod_cast (partition_pos β (G := G) (n := n)).ne'
  have lim := h.div hz nz
  simp only [Pi.div_def,mul_div_cancel_left₀ _ nz] at lim
  convert lim using 1
  rfl


#print axioms normalized_drive_limit
end YM.Extraction.Banks
end
