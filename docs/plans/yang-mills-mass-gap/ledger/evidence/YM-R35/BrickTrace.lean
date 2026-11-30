import WordTour
import DriveTrace

set_option autoImplicit false
noncomputable section
namespace YM.Extraction.Banks
open Set Filter Function MeasureTheory Lattice Wilson Slice Slice.Time TimeKernel Analysis
open scoped Topology BigOperators Classical Matrix.Norms.Frobenius
variable {G : Gauge} {a : Axis} {n : Side}

/-- Fixed regulator, same positive-mass tags for every kernel including the
two source kernels and every unmarked heat power. -/
theorem pair_matrix_limit (β : ℝ) (D E : Brick a G n) (s r : ℕ)
    (fit : D.width+s+E.width+r=n.val) :
    let μ := trans n G a
    let Q := wilsonQuad G a n
    let K := fun q => sample μ (Q q) (heat a β)
    let A := fun q => sample μ (Q q) (D.pulse β)
    let B := fun q => sample μ (Q q) (E.pulse β)
    Tendsto (fun q => ((A q).conjTranspose * K q ^ s * B q * K q ^ r).trace /
      ((K q ^ n.val).trace)) atTop
      (𝓝 (moment β (fun U => D.reflect.value (-(D.width:Per n)) U * E.value s U))) := by
  intro μ Q K A B
  have size : ∑ i, ((twoBricks D E i).width + twoGaps s r i) = n.val := by
    simpa [Fin.sum_univ_two,twoBricks,twoGaps,add_assoc] using fit
  have h := normalized_drive_limit β (twoBricks D E) (twoGaps s r) (-(D.width:Per n)) size
  simp_rw [funext (two_word D E s r)] at h
  simpa [A,B,K,Q,μ,Holder.combine,twoBricks,twoGaps,List.ofFn_succ,←TimeKernel.oriented,mul_assoc] using h

#print axioms pair_matrix_limit
end YM.Extraction.Banks
end
