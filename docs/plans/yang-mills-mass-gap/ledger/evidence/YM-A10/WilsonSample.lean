import WilsonSeam
import OrbitLimit

/-!
The ordinary transfer sample paired at the level of an actual shrinking
quadrature. One sequence is used for every time. Its construction needs
a measure-preserving involution, not an exactly invariant initial mesh.
-/
set_option autoImplicit false
set_option maxHeartbeats 1200000
noncomputable section
namespace YM.GraphWilson.Seam

open Function Filter MeasureTheory YM.Lattice TimeKernel Analysis Analysis.OrbitQuad
open scoped Topology BigOperators Classical Matrix.Norms.Frobenius ComplexOrder

variable {G : Gauge} {I : Type*} [Fintype I] [LinearOrder I] (a : Minus G) (k : I) (d : I → Side)

/-- A representative of each orbit is taken before sampling. Its mate
is sent to the flipped tag in the same pair of labels. -/
def direction : Selector (flip a k (d := d)) := by
  letI : @BorelSpace (Spatial d → G.El)
      (MetricSpace.toPseudoMetricSpace (α := Spatial d → G.El)).toUniformSpace.toTopologicalSpace
      (inferInstance : MeasurableSpace _) := (inferInstance : BorelSpace (Spatial d → G.El))
  letI : @CompactSpace (Spatial d → G.El)
      (MetricSpace.toPseudoMetricSpace (α := Spatial d → G.El)).toUniformSpace.toTopologicalSpace :=
    (inferInstance : CompactSpace (Spatial d → G.El))
  exact orient _ (flip_cont a k) (flip_involutive a k) (flip_free a k)

def mesh (q : ℕ) : Quad (Spatial d → G.El) :=
  paired (direction a k d) (graphQuad d G q) (flip_haar a k d).measurable

def exchange (q : ℕ) : Fin (mesh a k d q).size → Fin (mesh a k d q).size :=
  mate (graphQuad d G q)

theorem exchange_inv (q : ℕ) : Involutive (exchange a k d q) := mate_inv (graphQuad d G q)

theorem exchange_free (q : ℕ) (i) : exchange a k d q i ≠ i := mate_free (graphQuad d G q) i

theorem tag_exchange (q : ℕ) (i) :
    (mesh a k d q).tag (exchange a k d q i) = flip a k ((mesh a k d q).tag i) :=
  tag_flip (direction a k d) (flip_haar a k d).measurable (flip_involutive a k) (graphQuad d G q) i

theorem mass_exchange (q : ℕ) (i) :
    (mesh a k d q).mass (linksLaw d G) (exchange a k d q i) =
      (mesh a k d q).mass (linksLaw d G) i :=
  same_mass (direction a k d) (flip_haar a k d).measurable (flip_involutive a k)
    (flip_haar a k d) (graphQuad d G q) i

def weights (β : ℝ) (q : ℕ) :=
  sample (linksLaw d G) (mesh a k d q) (transfer d G β)

theorem weights_psd {β : ℝ} (hb : 0 ≤ β) (q : ℕ) :
    (weights a k d β q).PosSemidef :=
  TimeKernel.safe _ _ _ (torus_positive d hb)

theorem weights_exchange (β : ℝ) (q : ℕ) (i j) :
    weights a k d β q (exchange a k d q i) (exchange a k d q j) =
      weights a k d β q i j := by
  simp only [weights, sample, Matrix.of_apply, piece, mass_exchange, tag_exchange, flip_transfer]

theorem common_limit (ks : List (K (Spatial d → G.El))) (hn : ks ≠ [])
    (hc : ∀ f ∈ ks, Continuous (uncurry f)) :
    Tendsto (fun q => ((ks.map (sample (linksLaw d G) (mesh a k d q))).prod).trace)
      atTop (𝓝 (closed (linksLaw d G) ks)) := by
  letI : @BorelSpace (Spatial d → G.El)
      (MetricSpace.toPseudoMetricSpace (α := Spatial d → G.El)).toUniformSpace.toTopologicalSpace
      (inferInstance : MeasurableSpace _) := (inferInstance : BorelSpace (Spatial d → G.El))
  letI : @CompactSpace (Spatial d → G.El)
      (MetricSpace.toPseudoMetricSpace (α := Spatial d → G.El)).toUniformSpace.toTopologicalSpace :=
    (inferInstance : CompactSpace (Spatial d → G.El))
  letI : @SecondCountableTopology (Spatial d → G.El)
      (MetricSpace.toPseudoMetricSpace (α := Spatial d → G.El)).toUniformSpace.toTopologicalSpace :=
    (inferInstance : SecondCountableTopology (Spatial d → G.El))
  exact trace_limit (linksLaw d G) (mesh a k d)
    (converges (direction a k d) (flip_haar a k d).measurable (flip_cont a k)
      (flip_involutive a k)) ks hn hc

theorem ordinary_limit (β : ℝ) (t : ℕ) (ht : 0 < t) :
    Tendsto (fun q => ((weights a k d β q)^t).trace)
      atTop (𝓝 (graphPart (G := G) d β t)) := by
  rw [rectangular_cycle]
  have h := common_limit a k d (List.replicate t (transfer d G β)) (by simp [ht.ne'])
    (fun _ hi => (List.mem_replicate.mp hi).2 ▸ transfer_cont β)
  simpa only [List.map_replicate, List.prod_replicate, weights] using h

#print axioms exchange_inv
#print axioms exchange_free
#print axioms tag_exchange
#print axioms mass_exchange
#print axioms weights_psd
#print axioms weights_exchange
#print axioms ordinary_limit
end YM.GraphWilson.Seam
end
