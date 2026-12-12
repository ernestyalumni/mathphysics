import SpatialInsertions
import GraphWords
import SliceOrders

/-!
Unit width counts the one ordinary transfer in each marked pulse.
The reflection separation is one. Neither the observable nor its
normalization changes between the two shifts.
-/
set_option autoImplicit false
set_option maxHeartbeats 650000
noncomputable section
namespace YMR134B

open Filter Matrix MeasureTheory YM YM.Lattice YM.GraphWilson YM.TimeKernel YMR134S
open scoped Topology BigOperators Classical ComplexOrder Matrix.Norms.Frobenius

variable {Γ ι : Type*} {F : Filter Γ} {m n s : ℕ} {H : Gauge}

def Room (m n : ℕ) : Prop := 4*m + 5 ≤ 2*n

theorem scales_fit {m n : Γ → ℕ} (scale : SeparatedScales F m n) :
    ∀ᶠ r in F, Room (m r) (n r) := by
  filter_upwards [scale.1.eventually (eventually_ge_atTop 2),
    scale.2.eventually (eventually_ge_atTop 4)] with r big ratio
  have pos : 0 < (m r : ℝ) := by exact_mod_cast (show 0 < m r by omega)
  have hn : 4*m r ≤ n r := by exact_mod_cast (le_div_iff₀ pos).mp ratio
  unfold Room
  omega

def unitSlabs (h : Room m n) (A : ι → MatrixAt s) : Slabs ι s m n where
  width := 1
  A := A
  separation _ _ _ := 1
  room _ _ z := by
    unfold Room at h
    cases z <;> simp [span,delay] <;> omega

abbrev SiteFunction (H : Gauge) (n : ℕ) := Observable (transverse n) H

def unitMean (β : ℝ) (f : SiteFunction H n) : ℂ :=
  closedRatio β (oneOrder β (2*n-1) (f.mark β))

def unitPair (β : ℝ) (m : ℕ) (f g : SiteFunction H n) (z : Bool) : ℂ :=
  closedRatio β (twoOrder β (delay m z) (2*n-span 1 m z) (f.mark β) (g.mark β))

def unitFourth (β : ℝ) (m : ℕ) (f g : SiteFunction H n) (z : Bool) : ℂ :=
  let e := span 1 m z
  closedRatio β (fourOrder β (delay m z) 1 (2*n-(e+1+e)) (f.mark β) (g.mark β))

namespace Room
variable (h : Room m n) (β : ℝ) (f : ι → SiteFunction H n)

def slabs (j : ℕ) : Slabs ι (graphQuad (transverse n) H j).size m n :=
  unitSlabs h fun i => tag j ((f i).mark β)

include h in
theorem pos : 0 < n := by unfold Room at h; omega

include h in
theorem period (z : Bool) :
    let e := span 1 m z
    0 < 2*n-(e+1+e) ∧ e + 1 + e + (2*n-(e+1+e)) = 2*n := by
  unfold Room at h
  cases z <;> simp [span,delay] <;> omega

theorem one_limit (i : ι) :
    Tendsto (fun j => (h.slabs β f j).mean (graphSample (transverse n) H β j) i)
      atTop (𝓝 (unitMean β (f i))) := by
  unfold unitMean
  refine (graph_words_limit β _ ?_ h.pos).congr ?_
  · simp [oneOrder]
  · intro j
    rw [read_one]
    rfl

theorem pair_limit (i l : ι) (z : Bool) :
    Tendsto (fun j => (h.slabs β f j).pair (graphSample (transverse n) H β j) i l z)
      atTop (𝓝 (unitPair β m (f i) (f l) z)) := by
  unfold unitPair
  refine (graph_words_limit β _ ?_ h.pos).congr ?_
  · simp [twoOrder]
  · intro j
    rw [read_two]
    rfl

theorem fourth_limit (i l : ι) (z : Bool) :
    Tendsto (fun j => (h.slabs β f j).four (graphSample (transverse n) H β j) i l z)
      atTop (𝓝 (unitFourth β m (f i) (f l) z)) := by
  unfold unitFourth
  refine (graph_words_limit β _ ?_ h.pos).congr ?_
  · simp [fourOrder]
  · intro j
    rw [read_four]
    simp only [slabs, unitSlabs, Slabs.four, Slabs.block, Matrix.mul_assoc]

variable {B : ι → ℝ}

theorem mesh_fourth (bp : 0 ≤ β) (nn : ∀ i, 0 ≤ B i)
    (bounded : ∀ i X, ‖(f i).value X‖ ≤ B i) (i l : ι) (z : Bool) (j : ℕ) :
    ‖(h.slabs β f j).four (graphSample (transverse n) H β j) i l z‖ ≤ B i^2 * B l^2 :=
  fourth_bound (h.slabs β f j) (graph_entries _ _ _ _) (graph_positive _ _ bp j).isHermitian
    (fun u => (f u).dominated β j (nn u) (bounded u)) i l z

include h in
theorem exact_fourth (bp : 0 ≤ β) (nn : ∀ i, 0 ≤ B i)
    (bounded : ∀ i X, ‖(f i).value X‖ ≤ B i) (i l : ι) (z : Bool) :
    ‖unitFourth β m (f i) (f l) z‖ ≤ B i^2 * B l^2 :=
  le_of_tendsto (h.fourth_limit β f i l z).norm
    (Eventually.of_forall (h.mesh_fourth β f bp nn bounded i l z))

#print axioms pos
#print axioms period
#print axioms one_limit
#print axioms pair_limit
#print axioms fourth_limit
#print axioms mesh_fourth
#print axioms exact_fourth
end Room
#print axioms scales_fit
end YMR134B
end
