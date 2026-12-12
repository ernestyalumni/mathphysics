import RawEndpoint

/-! Integrity checks at the level of the actual action. -/
set_option autoImplicit false
set_option maxHeartbeats 2000000
noncomputable section
namespace YMR134.Audit
open MeasureTheory YM YM.Lattice YM.GraphWilson
open scoped Classical

variable (G : Gauge) (d : Axis → Side)

theorem actual_price (g : G.El) :
    G.price g = 1 - (Matrix.trace (G.mat g)).re / G.repDim := rfl

theorem actual_probability : IsProbabilityMeasure (fullLaw d G) := by
  unfold fullLaw linksLaw
  infer_instance

theorem zero_coupling (m : ℕ) : kappa G 0 m = 0 := by
  have h (s : Axis → Side) : realBox s G 0 = 1 := by
    have : IsProbabilityMeasure (fullLaw s G) := actual_probability G s
    simp [realBox]
  simp [kappa, wilson, h]

/-- All links are trivial except one specified positive zero-axis link. -/
def oneEdge (z : Vertex d) (g : G.El) : FullField d G :=
  fun p => if p.2 = 0 ∧ p.1 = z then g else 1

private theorem onePlane (hd : ∀ i, 2 ≤ (d i).val) (z : Vertex d) (g : G.El)
    (i j : Axis) :
    (∑ x : Vertex d, if i < j then G.price (loop (oneEdge G d z g) x i j) else 0) =
      if i < j ∧ i = 0 then 2 * G.price g else 0 := by
  by_cases lt : i < j
  · have jn : j ≠ 0 := ne_of_gt (lt_of_le_of_lt (Fin.zero_le i) lt)
    by_cases ie : i = 0
    · subst i
      let step : Vertex d := Pi.single j 1
      have step_ne : step ≠ 0 := by
        have : Fact (1 < (d j).val) := ⟨hd j⟩
        have u : (1 : ZMod (d j).val) ≠ 0 := one_ne_zero
        intro hs
        apply u
        simpa [step] using congrFun hs j
      have point (x : Vertex d) :
          (if (0 : Axis) < j then G.price (loop (oneEdge G d z g) x 0 j) else 0) =
          (if x = z then G.price g else 0) +
          (if x = z - step then G.price g else 0) := by
        have shift : YM.GraphWilson.next x j = z ↔ x = z - step :=
          eq_sub_iff_add_eq.symm
        by_cases eq : x = z
        · have other : x ≠ z - step := by
            intro e
            have e' : x + step = z := eq_sub_iff_add_eq.mp e
            rw [eq] at e'
            exact step_ne (add_left_cancel (e'.trans (add_zero z).symm))
          have distinct := mt shift.mp other
          rw [show (if x = z then G.price g else 0) = G.price g by simp [eq]]
          have no : YM.GraphWilson.next z j ≠ z := eq ▸ distinct
          rw [show (if x = z - step then G.price g else 0) = 0 by simp [other]]
          simp [loop, oneEdge, lt, jn, eq, no]
        · by_cases other : x = z - step
          · have meet := shift.mpr other
            rw [show (if x = z - step then G.price g else 0) = G.price g by simp [other]]
            simp [loop, oneEdge, lt, jn, eq, meet]
          · have distinct := mt shift.mp other
            simp [loop, oneEdge, lt, jn, eq, other, distinct]
      simp_rw [point]
      rw [Finset.sum_add_distrib]
      simp [lt, two_mul]
    · simp [loop, oneEdge, lt, ie, jn]
  · simp [lt]

theorem six_faces (hd : ∀ i, 2 ≤ (d i).val) (z : Vertex d) (g : G.El) :
    spaceEnergy (oneEdge G d z g) = 6 * G.price g := by
  unfold spaceEnergy
  rw [Finset.sum_comm]
  have reorder (i : Axis) :
      (∑ x : Vertex d, ∑ j : Axis,
        if i < j then G.price (loop (oneEdge G d z g) x i j) else 0) =
      ∑ j : Axis, if i < j ∧ i = 0 then 2 * G.price g else 0 := by
    rw [Finset.sum_comm]
    exact Finset.sum_congr rfl fun j _ => onePlane G d hd z g i j
  simp_rw [reorder]
  norm_num [Fin.sum_univ_succ]
  ring

theorem not_twelve (hd : ∀ i, 2 ≤ (d i).val) (z : Vertex d) (g : G.El)
    (hp : 0 < G.price g) :
    spaceEnergy (oneEdge G d z g) ≠ 12 * G.price g := by
  rw [six_faces G d hd z g]
  linarith

#print axioms actual_price
#print axioms actual_probability
#print axioms zero_coupling
#print axioms six_faces
#print axioms not_twelve

end YMR134.Audit
end
