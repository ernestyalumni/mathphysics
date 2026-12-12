import FullAction

/-!
Spatial and temporal origins on the periodic four-torus are equivalent.
Keeping just one orientation of the total action suffices to bound the
expected price of every individual plaquette.
-/
set_option autoImplicit false
set_option maxHeartbeats 1800000
noncomputable section
namespace YMR134B

open Set Function Filter Matrix MeasureTheory YM YM.Lattice YM.Slice YM.GraphWilson YM.TimeKernel
open scoped Topology BigOperators Classical ComplexOrder Matrix.Norms.Frobenius

namespace Cold

variable {d : Axis → Side} {H : Gauge} {δ β : ℝ}

def move (w : Vertex d) (U : FullField d H) : FullField d H := fun e => U (w+e.1,e.2)

theorem moved_loop (w : Vertex d) (U : FullField d H) (x : Vertex d) (i j : Axis) :
    loop (move w U) x i j = loop U (w+x) i j := by
  simp only [loop,move,next,add_assoc]

theorem moved_energy (w : Vertex d) (U : FullField d H) :
    spaceEnergy (move w U) = spaceEnergy U := by
  unfold spaceEnergy
  simp only [moved_loop]
  exact Equiv.sum_comp (Equiv.addLeft w)
    (fun x => ∑ i, ∑ j, if i < j then H.price (loop U x i j) else 0)

theorem move_volume (w : Vertex d) (H : Gauge) :
    MeasurePreserving (move w) (fullLaw d H) (fullLaw d H) := by
  let e : FullField d H ≃* FullField d H := {
    toFun := move w
    invFun := move (-w)
    left_inv U := by funext x; simp [move]
    right_inv U := by funext x; simp [move]
    map_mul' := fun _ _ => rfl }
  let : Measure.IsHaarMeasure (fullLaw d H) := by constructor
  have ce : Continuous (move w (H := H)) := by unfold move; fun_prop
  exact MonoidHom.measurePreserving (f := e.toMonoidHom) ce e.surjective (by simp)

def markedCost (β : ℝ) (x : Vertex d) (i j : Axis) (U : FullField d H) :=
  H.price (loop U x i j) * density β U

theorem cost_cont (H : Gauge) (β : ℝ) (x : Vertex d) (i j : Axis) :
    Continuous (markedCost β x i j (H := H)) := by
  unfold markedCost loop
  fun_prop

def numerator (H : Gauge) (β : ℝ) (x : Vertex d) (i j : Axis) :=
  ∫ U : FullField d H, markedCost β x i j U ∂fullLaw d H

theorem numerator_shift (H : Gauge) (β : ℝ) (x y : Vertex d) (i j : Axis) :
    numerator H β x i j = numerator H β y i j := by
  have h := move_volume (y-x) H
  have pull := integral_map (f := markedCost β x i j) h.aemeasurable
    (by rw [h.map_eq]; exact (cost_cont H β x i j).aestronglyMeasurable)
  rw [h.map_eq] at pull
  unfold numerator
  simpa only [markedCost,density,moved_energy,moved_loop,sub_add_cancel] using pull

theorem cell_bound (U : FullField d H) (x : Vertex d) {i j : Axis} (lt : i < j) :
    H.price (loop U x i j) ≤
      ∑ a, ∑ b, if a < b then H.price (loop U x a b) else 0 := by
  let f := fun a b => if a < b then H.price (loop U x a b) else 0
  have nn (a b : Axis) : 0 ≤ f a b := by
    unfold f
    split
    · exact (H.price_range _).1
    · exact le_rfl
  calc
    _ = f i j := by simp [f,lt]
    _ ≤ ∑ b, f i b := Finset.single_le_sum (fun b _ => nn i b) (Finset.mem_univ j)
    _ ≤ ∑ a, ∑ b, f a b := Finset.single_le_sum
      (fun a _ => Finset.sum_nonneg fun b _ => nn a b) (Finset.mem_univ i)

theorem price_action (U : FullField d H) {i j : Axis} (ne : i ≠ j) :
    (∑ x, H.price (loop U x i j)) ≤ spaceEnergy U := by
  refine Finset.sum_le_sum fun x _ => ?_
  rcases lt_or_gt_of_ne ne with lt | lt
  · exact cell_bound U x lt
  · rw [loop_price_swap U x j i]
    exact cell_bound U x lt

theorem total_dominates (H : Gauge) (β : ℝ) (x : Vertex d) {i j : Axis} (ne : i ≠ j) :
    sites d * numerator H β x i j ≤
      ∫ U : FullField d H, spaceEnergy U * density β U ∂fullLaw d H := by
  have int (y : Vertex d) : Integrable (markedCost β y i j) (fullLaw d H) :=
    (cost_cont H β y i j).integrable_of_hasCompactSupport (HasCompactSupport.of_compactSpace _)
  have cont : Continuous (fun U : FullField d H => spaceEnergy U * density β U) :=
    continuous_energy.mul (continuous_density β)
  calc
    _ = ∑ _y : Vertex d, numerator H β x i j := by
      rw [Finset.sum_const,Finset.card_univ,nsmul_eq_mul]; rfl
    _ = ∑ y : Vertex d, numerator H β y i j :=
      Finset.sum_congr rfl fun y _ => numerator_shift H β x y i j
    _ = ∫ U : FullField d H, ∑ y, markedCost β y i j U ∂fullLaw d H :=
      (integral_finsetSum _ fun y _ => int y).symm
    _ ≤ _ := by
      refine integral_mono (integrable_finsetSum _ fun y _ => int y)
        (cont.integrable_of_hasCompactSupport (HasCompactSupport.of_compactSpace _)) ?_
      intro U
      change (∑ y, H.price (loop U y i j) * density β U) ≤ _
      rw [← Finset.sum_mul]
      exact mul_le_mul_of_nonneg_right (price_action U ne) (Real.exp_pos _).le

def meanPrice (H : Gauge) (β : ℝ) (x : Vertex d) (i j : Axis) :=
  numerator H β x i j / realBox d H β

theorem price_nonneg (H : Gauge) (β : ℝ) (x : Vertex d) (i j : Axis) :
    0 ≤ meanPrice H β x i j := by
  apply div_nonneg _ (realBox_pos _ _ _).le
  exact integral_nonneg fun U => mul_nonneg (H.price_range _).1 (Real.exp_pos _).le

theorem uniform_price (H : Gauge) (x : Vertex d) {i j : Axis} (ne : i ≠ j)
    (hp : 0 < δ) (bp : 0 < β) : meanPrice H β x i j ≤ 16*δ + cost H δ / β := by
  apply (div_le_iff₀ (realBox_pos d H β)).mpr
  apply le_of_mul_le_mul_left _ (mul_pos bp (sites_pos d))
  calc
    _ = β * (sites d * numerator H β x i j) := by ring
    _ ≤ _ := mul_le_mul_of_nonneg_left (total_dominates H β x ne) bp.le
    _ ≤ _ := budget d H hp bp.le
    _ = _ := by field_simp

#print axioms moved_loop
#print axioms moved_energy
#print axioms move_volume
#print axioms numerator_shift
#print axioms price_action
#print axioms total_dominates
#print axioms price_nonneg
#print axioms uniform_price
end Cold
end YMR134B
end
