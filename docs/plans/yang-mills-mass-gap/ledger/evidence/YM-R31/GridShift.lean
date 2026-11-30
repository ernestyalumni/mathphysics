import YM.Extraction.Banks

set_option autoImplicit false
noncomputable section
namespace YM.Extraction.Banks
open Set Lattice Filter
open scoped Topology BigOperators
variable {G : Gauge} {C : Family G} {S : Schedule} {N p n : ℕ}

lemma grid_sum (u v : Cover) : S.gridPoint N (u+v) = S.gridPoint N u + S.gridPoint N v := by
  apply PiLp.ext
  intro i
  change S.a N * (((u i+v i : ℤ):ℝ)) = S.a N*(u i:ℝ) + S.a N*(v i:ℝ)
  push_cast; ring

lemma grid_neg (u : Cover) : S.gridPoint N (-u) = -S.gridPoint N u := by
  apply PiLp.ext
  intro i
  change S.a N * (((-(u i):ℤ):ℝ)) = -(S.a N*(u i:ℝ))
  push_cast; ring

/-- A centered coordinate has a unique lift, including the positive tie. -/
lemma grid_unwrap (y : Cover)
    (h : ∀ i, -S.radius p < S.gridPoint N y i ∧ S.gridPoint N y i ≤ S.radius p) :
    S.place (wrap (S.side N p) y) = S.gridPoint N y := by
  unfold Schedule.place
  rw [show lift (wrap (S.side N p) y) = y by
    apply lift_eq_iff.mpr
    refine ⟨rfl, fun i => ?_⟩
    have hi := h i
    change -S.radius p < S.a N*(y i : ℝ) ∧ S.a N*(y i : ℝ) ≤ S.radius p at hi
    rw [Schedule.radius, ← S.span_side N p] at hi
    have a := S.a_pos N
    have low : -((S.side N p).val : ℝ) < 2*(y i:ℝ) := by
      apply (mul_lt_mul_iff_right₀ a).mp
      linarith [hi.1]
    have high : 2*(y i:ℝ) ≤ ((S.side N p).val : ℝ) := by
      apply (mul_le_mul_iff_right₀ a).mp
      linarith [hi.2]
    exact_mod_cast And.intro low high]

def shiftSites (r : Fin n → Site (S.side N p)) (u : Cover) : Fin n → Site (S.side N p) :=
  fun i => r i + wrap (S.side N p) u

def gridOffsets (S : Schedule) (N n : ℕ) (u : Cover) : Points n := points fun _ => S.gridPoint N u

lemma cells_shift_of_inside (r : Fin n → Site (C.side N p)) (u : Cover)
    (h : Order.cells C N p r + gridOffsets C.S N n u ∈ Inside C.S p n) :
    Order.cells C N p (shiftSites r u) = Order.cells C N p r + gridOffsets C.S N n u := by
  apply PiLp.ext
  intro i
  change C.S.place (r i + wrap _ u) = C.S.place (r i) + C.S.gridPoint N u
  have e : r i + wrap (C.side N p) u = wrap _ (lift (r i)+u) := by simp
  rw [e, grid_unwrap, grid_sum]; rfl
  intro j
  rw [grid_sum]
  exact ⟨(h i j).1,(h i j).2.le⟩

/-- Translation commutes with sampling a compactly supported test at each
lattice mesh, as soon as both original and translated supports fit in the box. -/
lemma sample_shift (f : Points n → ℂ) (r : Fin n → Site (C.side N p)) (u : Cover)
    (h0 : ∀ x, f x ≠ 0 → x ∈ Inside C.S p n)
    (h1 : ∀ x, f x ≠ 0 → x + gridOffsets C.S N n u ∈ Inside C.S p n) :
    f (Order.cells C N p (shiftSites r u) - gridOffsets C.S N n u) = f (Order.cells C N p r) := by
  let w := gridOffsets C.S N n u
  let x := Order.cells C N p r
  let y := Order.cells C N p (shiftSites r u)
  change f (y-w) = f x
  by_cases hx : f x ≠ 0
  · have e : y = x+w := cells_shift_of_inside r u (h1 x hx)
    rw [e,add_sub_cancel_right]
  by_cases hy : f (y-w) ≠ 0
  · have back : gridOffsets C.S N n (-u) = -w := by
      apply PiLp.ext; intro i; exact grid_neg u
    have cancel : shiftSites (shiftSites r u) (-u) = r := by
      funext i; simp [shiftSites]
    have inside : y + gridOffsets C.S N n (-u) ∈ Inside C.S p n := by
      rw [back,← sub_eq_add_neg]; exact h0 (y-w) hy
    have h := cells_shift_of_inside (C := C) (shiftSites r u) (-u) inside
    rw [cancel,back] at h
    exact congrArg f (show y-w=x by simpa [x,y,sub_eq_add_neg] using h.symm)
  exact (not_ne_iff.mp hy).trans (not_ne_iff.mp hx).symm

#print axioms grid_unwrap
#print axioms cells_shift_of_inside
#print axioms sample_shift
end YM.Extraction.Banks
end
