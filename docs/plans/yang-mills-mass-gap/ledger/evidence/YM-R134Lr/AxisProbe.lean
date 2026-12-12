import OneLink

/-! Exercise both positions in the actual ordered plaquette, before taking the price. -/
set_option autoImplicit false
set_option maxHeartbeats 3200000
noncomputable section
namespace YMR134.Audit
open YM YM.Lattice YM.GraphWilson
open scoped Classical

variable (G : Gauge) (d : Axis → Side) (k : Axis)

def mark (z : Vertex d) (g : G.El) : FullField d G :=
  fun p => if p.2 = k ∧ p.1 = z then g else 1

def move (j : Axis) : Vertex d := Pi.single j 1

theorem distinct_neighbor {j : Axis} (hd : 2 ≤ (d j).val) (z : Vertex d) :
    z ≠ z - move d j := by
  have : Fact (1 < (d j).val) := ⟨hd⟩
  have u : (1 : ZMod (d j).val) ≠ 0 := one_ne_zero
  intro h
  have e : z + move d j = z := eq_sub_iff_add_eq.mp h
  have zero : move d j = 0 := add_left_cancel (e.trans (add_zero z).symm)
  apply u
  simpa [move] using congrFun zero j

/-- The backward neighbor carries the inverse in the first slot. -/
theorem first_slot (z : Vertex d) (g : G.El) {j : Axis} (hj : j ≠ k) (x : Vertex d) :
    loop (mark G d k z g) x k j =
      (if x = z then g else 1) * (if x = z - move d j then g else 1)⁻¹ := by
  have shift : YM.GraphWilson.next x j = z ↔ x = z - move d j := eq_sub_iff_add_eq.symm
  simp [loop, mark, hj, shift]

/-- The two orientations interchange in the second slot. -/
theorem second_slot (z : Vertex d) (g : G.El) {i : Axis} (hi : i ≠ k) (x : Vertex d) :
    loop (mark G d k z g) x i k =
      (if x = z - move d i then g else 1) * (if x = z then g else 1)⁻¹ := by
  have shift : YM.GraphWilson.next x i = z ↔ x = z - move d i := eq_sub_iff_add_eq.symm
  simp [loop, mark, hi, shift]

private theorem two_terms (g : G.El) (a b : Vertex d) (h : a ≠ b) :
    (∑ x : Vertex d, G.price ((if x = a then g else 1) *
                                   (if x = b then g else 1)⁻¹)) = 2 * G.price g := by
  have pt (x : Vertex d) :
      G.price ((if x = a then g else 1) * (if x = b then g else 1)⁻¹) =
        (if x = a then G.price g else 0) + (if x = b then G.price g else 0) := by
    by_cases e : x = a
    · subst x
      simp [h]
    by_cases f : x = b
    · subst x
      simp [Ne.symm h]
    simp [e, f]
  simp_rw [pt]
  rw [Finset.sum_add_distrib]
  simp [two_mul]

private theorem two_in_plane (hd : ∀ j, j ≠ k → 2 ≤ (d j).val) (z : Vertex d)
    (g : G.El) (i j : Axis) :
    (∑ x : Vertex d, if i < j then G.price (loop (mark G d k z g) x i j) else 0) =
      if i < j ∧ (i = k ∨ j = k) then 2 * G.price g else 0 := by
  by_cases h : i < j
  · by_cases e : i = k
    · subst i
      have jn : j ≠ k := ne_of_gt h
      simp only [h, ↓reduceIte, first_slot G d k z g jn, true_or, and_true]
      exact two_terms G d g z _ (distinct_neighbor d (hd j jn) z)
    by_cases f : j = k
    · subst j
      simp only [h, ↓reduceIte, second_slot G d k z g e, or_true, and_true]
      exact two_terms G d g _ z (Ne.symm (distinct_neighbor d (hd i e) z))
    simp [loop, mark, e, f]
  · simp [h]

theorem six_every_axis (hd : ∀ j, j ≠ k → 2 ≤ (d j).val)
    (z : Vertex d) (g : G.El) :
    spaceEnergy (mark G d k z g) = 6 * G.price g := by
  unfold spaceEnergy
  rw [Finset.sum_comm]
  have reorder (i : Axis) :
      (∑ x : Vertex d, ∑ j : Axis,
        if i < j then G.price (loop (mark G d k z g) x i j) else 0) =
      ∑ j : Axis, if i < j ∧ (i = k ∨ j = k) then 2 * G.price g else 0 := by
    rw [Finset.sum_comm]
    exact Finset.sum_congr rfl fun j _ => two_in_plane G d k hd z g i j
  simp_rw [reorder]
  fin_cases k <;> norm_num [Fin.sum_univ_succ] <;> ring

#print axioms distinct_neighbor
#print axioms first_slot
#print axioms second_slot
#print axioms six_every_axis
end YMR134.Audit
end
