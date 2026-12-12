import WilsonPaired
import TransverseVortex
import PairedKernel

/-!
The R54 and R55 Wilson laws mapped into the public A07 and A08 records.
The zero-face convention is the one implemented by YMA08.lifted. The
following Z and V are evaluated on positive rectangles in those records.
-/
set_option autoImplicit false
set_option maxHeartbeats 500000
noncomputable section
namespace YM.GraphWilson.Seam
open Function Filter MeasureTheory YM.Lattice YM.Slice Next.Foundations YMA07 YMA08
open scoped Topology BigOperators Classical Matrix.Norms.Frobenius ComplexOrder

/-- A total choice of sides. Its default value on a zero coordinate is
immaterial because lifted and physicalFlux use the zero extension. -/
def sides (x : Box) : Axis → Side := fun i => ⟨max 1 (x i), by omega⟩

theorem original_side (x : Box) (hx : PositiveBox x) (a : Axis) : (sides x a).val = x a :=
  max_eq_right (hx a)

theorem period (x : Box) (a : Axis) (t : ℕ) (ht : 0 < t) :
    (sides (update x a t) a).val = t := by
  simp only [sides, update_self]
  exact max_eq_right ht

theorem parallel (x : Box) (a : Axis) (t : ℕ) :
    lengths (sides (update x a t)) a = lengths (sides x) a := by
  funext i
  apply Subtype.ext
  simp only [lengths, sides, update_of_ne i.property]

def firstMark : Flat 0 := ⟨1, by decide⟩

variable (G : Gauge) (β : ℝ)

/-- The ordinary and marked partitions are defined before choosing a cut. -/
def Z (x : Box) := (boxPart (sides x) G β).re
def V (x : Box) := (signedBox (sides x) G β 0 1).re

theorem positive_Z : Positive (Z G β) := fun _ _ => box_pos _ G β
theorem positive_V : Positive (V G β) := fun _ _ => signed_pos _ G β _ _

theorem swap_Z (a : Axis) : Swap (Z G β) a :=
  fun x _ => congrArg Complex.re (rotation_box (sides x) G β (Equiv.swap 0 a))

theorem swap_V : Swap (V G β) 1 :=
  fun x _ => congrArg Complex.re (swap_box (sides x) G β 0 1)

theorem z_time (x : Box) (a : Axis) (t : ℕ) (ht : 0 < t) :
    Z G β (update x a t) = (graphPart (G := G) (lengths (sides x) a) β t).re := by
  unfold Z
  rw [box_axis _ a, parallel, period x a t ht]

theorem v_time (x : Box) (t : ℕ) (ht : 0 < t) :
    V G β (update x 0 t) = (vortex (G := G) firstMark (lengths (sides x) 0) β t).re := by
  change (signedBox _ G β 0 firstMark.val).re = _
  rw [signed_axis, parallel, period x 0 t ht]

theorem transverse_time (x : Box) (a : Axis) (i j : Flat a) (hi : i.val = 0) (hj : j.val = 1)
    (t : ℕ) (ht : 0 < t) :
    V G β (update x a t) = (spatialPart (G := G) i j (lengths (sides x) a) β t).re := by
  unfold V
  rw [← hi, ← hj, transverse_axis, parallel, period x a t ht]

private theorem real_limit {f : ℕ → ℂ} {z : ℂ} (h : Tendsto f atTop (𝓝 z)) :
    Tendsto (fun n => (f n).re) atTop (𝓝 z.re) :=
  (Complex.continuous_re.tendsto z).comp h

theorem ordinary_along {β : ℝ} (hb : 0 ≤ β) (a : Axis) : Along (Z G β) a := by
  intro x _
  let d := lengths (sides x) a
  refine ⟨fun q => (graphQuad d G q).size, graphSample d G β, graph_positive d G hb, ?_⟩
  intro t ht
  rw [z_time G β x a t ht]
  exact real_limit (graph_trace_limit d G β t ht)

theorem ordinary_axes {β : ℝ} (hb : 0 ≤ β) : HasTransfers (Z G β) :=
  fun x a hx => ordinary_along G hb a x hx

theorem transverse_along {β : ℝ} (hb : 0 ≤ β) (a : Axis) (hi : 0 ≠ a) (hj : 1 ≠ a) :
    Along (V G β) a := by
  intro x _
  let d := lengths (sides x) a
  let i : Flat a := ⟨0,hi⟩
  let j : Flat a := ⟨1,hj⟩
  refine ⟨fun q => (graphQuad d G q).size, spatialSample i j d G β,
    spatial_sample_psd i j d G hb, ?_⟩
  intro t ht
  rw [transverse_time G β x a i j rfl rfl t ht]
  exact real_limit (spatial_limit i j d G β t ht)

variable {G} {β : ℝ}

/-- Same finite matrices and same index maps for every positive time. -/
def attached (m : Minus G) (hb : 0 ≤ β) (x : Box) : PairedWilsonTrace (Z G β) (V G β) x 0 := by
  let d := lengths (sides x) 0
  let k := firstMark
  refine ⟨⟨fun q => (mesh m k d q).size, weights m k d β, weights_psd m k d hb, ?_⟩,
    exchange m k d, exchange_inv m k d, weights_exchange m k d β, ?_⟩
  · intro t ht
    rw [z_time G β x 0 t ht]
    exact real_limit (ordinary_limit m k d β t ht)
  · intro t ht
    rw [v_time G β x t ht]
    exact real_limit (paired_limit m k d β t ht)

theorem su_two_paired (hb : 0 ≤ β) (x : Box) :
    Nonempty (PairedWilsonTrace (Z SUtwo β) (V SUtwo β) x 0) :=
  ⟨attached su hb x⟩

theorem ordinary_hyp (G : Gauge) (hb : 0 ≤ β) : YMR112W.Hyp (lifted (Z G β)) :=
  r112_hyp _ (positive_Z G β) (ordinary_along G hb 0)
    (swap_Z G β 1) (swap_Z G β 2) (swap_Z G β 3)

/-- Only strict odd weight is left as a premise in this reduction. -/
theorem signed_hyp_of_strict (m : Minus G) (hb : 0 ≤ β)
    (strict : ∀ x, PositiveBox x → V G β x < Z G β x) :
    YMR118.Hyp (lifted (Z G β)) (lifted (V G β)) (physicalFlux (Z G β) (V G β)) :=
  r118_from_paired_kernel _ _ (positive_Z G β) (positive_V G β) strict
    (swap_Z G β 1) (swap_V G β) (fun x _ => ⟨attached m hb x⟩)
    (ordinary_along G hb 2) (ordinary_along G hb 3)
    (transverse_along G hb 2 (by decide) (by decide))
    (transverse_along G hb 3 (by decide) (by decide))

#print axioms ordinary_axes
#print axioms transverse_along
#print axioms su_two_paired
#print axioms ordinary_hyp
#print axioms signed_hyp_of_strict
end YM.GraphWilson.Seam
end
