import Realization

/-!
Closed integral quadrature for arbitrary words of continuous pulses on
a Wilson transverse graph, including their reflected adjoints.
-/
set_option autoImplicit false
set_option maxHeartbeats 650000
noncomputable section
namespace YMR134S

open Filter Matrix YM YM.GraphWilson YM.TimeKernel
open scoped Topology BigOperators Classical Matrix.Norms.Frobenius ComplexOrder

open YM.Lattice
variable {I : Type*} [Fintype I] [LinearOrder I] {H : Gauge} {d : I → Side}

structure SlicePulse (d : I → Side) (H : Gauge) where
  kernel : YM.TimeKernel.K (Spatial d → H.El)
  cont : Continuous (Function.uncurry kernel)

def SlicePulse.flip (A : SlicePulse d H) : SlicePulse d H where
  kernel := YM.TimeKernel.op A.kernel
  cont := (A.cont.comp continuous_swap).star

def step (d : I → Side) (H : Gauge) (β : ℝ) : SlicePulse d H :=
  ⟨transfer d H β, transfer_cont β⟩

def tag (j : ℕ) (A : SlicePulse d H) :=
  sample (linksLaw d H) (graphQuad d H j) A.kernel

theorem tag_flip (j : ℕ) (A : SlicePulse d H) : tag j A.flip = (tag j A)ᴴ :=
  (oriented _ _ _).symm

theorem tag_step (j : ℕ) (d : I → Side) (H : Gauge) (β : ℝ) :
    tag j (step d H β) = graphSample d H β j := rfl

theorem slice_words_limit (u : List (SlicePulse d H)) (hu : u ≠ []) :
    Tendsto (fun j => ((u.map (tag j)).prod).trace)
      atTop (𝓝 (closed (linksLaw d H) (u.map SlicePulse.kernel))) := by
  let : @BorelSpace (Spatial d → H.El)
      (MetricSpace.toPseudoMetricSpace (α := Spatial d → H.El)).toUniformSpace.toTopologicalSpace
      (inferInstance : MeasurableSpace _) := (inferInstance : BorelSpace (Spatial d → H.El))
  let : @CompactSpace (Spatial d → H.El)
      (MetricSpace.toPseudoMetricSpace (α := Spatial d → H.El)).toUniformSpace.toTopologicalSpace :=
    (inferInstance : CompactSpace (Spatial d → H.El))
  let : @SecondCountableTopology (Spatial d → H.El)
      (MetricSpace.toPseudoMetricSpace (α := Spatial d → H.El)).toUniformSpace.toTopologicalSpace :=
    (inferInstance : SecondCountableTopology (Spatial d → H.El))
  have numerator := learns (X := Spatial d → H.El) (linksLaw d H)
    (u.map SlicePulse.kernel) (by simpa using hu) (by
      intro k hk
      obtain ⟨v,_,rfl⟩ := List.mem_map.mp hk
      exact v.cont)
  simp only [List.map_map] at numerator
  convert numerator using 1
  rfl

#print axioms tag_flip
#print axioms tag_step
#print axioms slice_words_limit
end YMR134S
end
