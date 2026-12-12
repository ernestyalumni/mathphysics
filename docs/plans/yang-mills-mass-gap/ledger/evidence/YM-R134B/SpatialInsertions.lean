import TourBounds
import SliceWords

/-!
The one-step Wilson pulse has a marked left endpoint. Sampling this
pulse is exactly left multiplication of the ordinary graph sample by
the diagonal matrix of the marked observable on the same tags.
-/
set_option autoImplicit false
set_option maxHeartbeats 650000
noncomputable section
namespace YMR134B

open Filter Matrix MeasureTheory YM YM.Lattice YM.GraphWilson YM.TimeKernel YMR134S
open scoped Topology BigOperators Classical ComplexOrder Matrix.Norms.Frobenius

variable {I : Type*} [Fintype I] [LinearOrder I] {H : Gauge} {d : I → Side}

structure Observable (d : I → Side) (H : Gauge) where
  value : (Spatial d → H.El) → ℂ
  cont : Continuous value

def Observable.mark (f : Observable d H) (β : ℝ) : SlicePulse d H where
  kernel X Y := f.value X * transfer d H β X Y
  cont := (f.cont.comp continuous_fst).mul (transfer_cont β)

def Observable.values (f : Observable d H) (j : ℕ) (i : Fin (graphQuad d H j).size) : ℂ :=
  f.value ((graphQuad d H j).tag i)

theorem positive_transfer (β : ℝ) (X Y : Spatial d → H.El) :
    0 ≤ transfer d H β X Y := by
  rw [transfer_weight]
  apply integral_nonneg
  intro u
  refine Complex.nonneg_iff.mpr ⟨?_,rfl⟩
  simp only [Complex.ofReal_re, localWeight, halfWeight]
  positivity

theorem graph_entries (d : I → Side) (H : Gauge) (β : ℝ) (j : ℕ) :
    Entries (graphSample d H β j) := by
  let Q := graphQuad d H j
  let μ := linksLaw d H
  have pos (l : Fin Q.size) : 0 ≤ piece μ Q l :=
    Complex.nonneg_iff.mpr ⟨Real.sqrt_nonneg _,rfl⟩
  intro i l
  exact mul_nonneg (mul_nonneg (pos i) (positive_transfer β (Q.tag i) (Q.tag l))) (pos l)

theorem Observable.tag_mark (f : Observable d H) (β : ℝ) (j : ℕ) :
    tag j (f.mark β) = diagonal (f.values j) * graphSample d H β j := by
  ext1 i l
  rw [diagonal_mul]
  simp only [mark, values, tag, graphSample, sample, Matrix.of_apply]
  ring

theorem Observable.dominated (f : Observable d H) (β : ℝ) (j : ℕ) {b : ℝ} (hb : 0 ≤ b)
    (hf : ∀ X, ‖f.value X‖ ≤ b) :
    Dominated (graphSample d H β j) 1 b (tag j (f.mark β)) := by
  rw [f.tag_mark]
  simpa only [pow_one] using Dominated.multiplier (graphSample d H β j) 1
    (f.values j) hb (fun i => hf _)

#print axioms positive_transfer
#print axioms graph_entries
#print axioms Observable.tag_mark
#print axioms Observable.dominated
end YMR134B
end
