import WilsonSample
import WilsonTwist

/-!
Changing the first endpoint of the first kernel takes the corresponding
row at the paired index. Equal endpoint weights are essential here.
-/
set_option autoImplicit false
set_option maxHeartbeats 600000
noncomputable section
namespace YM.GraphWilson.Seam

open Function Filter MeasureTheory YM.Lattice TimeKernel Analysis
open scoped Topology BigOperators Classical Matrix.Norms.Frobenius ComplexOrder

variable {G : Gauge} {I : Type*} [Fintype I] [LinearOrder I] (a : Minus G) (k : I) (d : I → Side)

theorem head_row (β : ℝ) (q : ℕ) (i j) :
    sample (linksLaw d G) (mesh a k d q) (headKernel a k d β) i j =
      weights a k d β q (exchange a k d q i) j := by
  simp only [weights, sample, Matrix.of_apply, piece, headKernel, mass_exchange, tag_exchange]

theorem paired_power (β : ℝ) (q n : ℕ) :
    (sample (linksLaw d G) (mesh a k d q) (headKernel a k d β) *
      (weights a k d β q)^n).trace =
      ∑ i, ((weights a k d β q)^(n+1)) (exchange a k d q i) i := by
  simp only [pow_succ', Matrix.trace, Matrix.diag_apply, Matrix.mul_apply, head_row]

/-- The marked integral is computed with the same ordinary positive
matrices that compute the unmodified integral, at every fixed t > 0. -/
theorem paired_limit (β : ℝ) (t : ℕ) (ht : 0 < t) :
    Tendsto (fun q => ∑ i, ((weights a k d β q)^t) (exchange a k d q i) i)
      atTop (𝓝 (vortex (G := G) k d β t)) := by
  obtain _ | n := t
  · exact False.elim (Nat.lt_irrefl 0 ht)
  rw [signed_cycle a k d β n]
  have h := common_limit a k d (headKernel a k d β :: List.replicate n (transfer d G β))
    (List.cons_ne_nil _ _) (by
      intro f hf
      rcases List.mem_cons.mp hf with h | h
      · subst f
        exact head_cont a k d β
      · exact (List.mem_replicate.mp h).2 ▸ transfer_cont β)
  simp only [List.map_cons, List.prod_cons, List.map_replicate, List.prod_replicate] at h
  exact h.congr (fun q => paired_power a k d β q n)

#print axioms head_row
#print axioms paired_power
#print axioms paired_limit
end YM.GraphWilson.Seam
end
