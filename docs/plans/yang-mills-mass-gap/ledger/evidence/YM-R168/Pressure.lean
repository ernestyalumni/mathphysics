import OneAxis

set_option autoImplicit false
set_option maxHeartbeats 1400000

noncomputable section
namespace YMR168
open YMR134 Filter Real
open scoped Topology

variable {g : BoxLog} {a b c d u v w x m n : ℕ}

lemma turn (S : Symmetry g) (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d) :
    pressure g a b c d = pressure g b c d a := by
  rw [(norm_symm S).swap a b c d ha hb hc hd, (norm_symm S).cycle b a c d hb ha hc hd]

lemma next_box (S : Symmetry g) (M : AxisMoments g)
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d) (hau : a ≤ u) :
    pressure g b c d u ≤ pressure g a b c d := by
  rw [← turn S (ha.trans_le hau) hb hc hd]
  exact axis_le M ha hau hb hc hd

/-- No matching powers or parities are needed. -/
theorem rect_anti (S : Symmetry g) (M : AxisMoments g)
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d)
    (hau : a ≤ u) (hbv : b ≤ v) (hcw : c ≤ w) (hdx : d ≤ x) :
    pressure g u v w x ≤ pressure g a b c d := by
  have hu := ha.trans_le hau
  have hv := hb.trans_le hbv
  have hw := hc.trans_le hcw
  calc
    _ ≤ pressure g d u v w := next_box S M hd hu hv hw hdx
    _ ≤ pressure g c d u v := next_box S M hc hd hu hv hcw
    _ ≤ pressure g b c d u := next_box S M hb hc hd hu hbv
    _ ≤ pressure g a b c d := next_box S M ha hb hc hd hau

theorem cube_anti (S : Symmetry g) (M : AxisMoments g) (hm : 0 < m) (hmn : m ≤ n) :
    cube g n ≤ cube g m := rect_anti S M hm hm hm hm hmn hmn hmn hmn

/-- Every intermediate strip is bounded above by the first strip. -/
lemma next_lower (S : Symmetry g) (M : AxisMoments g) (hm : 0 < m)
    (ha : 2*m ≤ a) (hb : 2*m ≤ b) (hc : 2*m ≤ c) (hd : 2*m ≤ d) :
    2 * pressure g (2*m) b c d - strip g m ≤ pressure g b c d a := by
  have hp : 0 < 2*m := by omega
  have bp := hp.trans_le hb
  have cp := hp.trans_le hc
  have dp := hp.trans_le hd
  have sm : pressure g m b c d ≤ strip g m :=
    rect_anti S M hm hp hp hp le_rfl hb hc hd
  rw [← turn S (hp.trans_le ha) bp cp dp]
  exact le_trans (sub_le_sub_left sm _) (axis_tail M hm ha bp cp dp)

/-- At each side change multiply the previous lower bound by two and
subtract the original strip pressure. Four changes give 16 and 15. -/
theorem rect_floor (S : Symmetry g) (M : AxisMoments g) (hm : 0 < m)
    (ha : 2*m ≤ a) (hb : 2*m ≤ b) (hc : 2*m ≤ c) (hd : 2*m ≤ d) :
    16 * cube g (2*m) - 15 * strip g m ≤ pressure g a b c d := by
  have h : 2*m ≤ 2*m := le_rfl
  have h1 := next_lower S M hm ha h h h
  have h2 := next_lower S M hm hb h h ha
  have h3 := next_lower S M hm hc h ha hb
  have h4 := next_lower S M hm hd ha hb hc
  unfold cube
  linarith only [h1,h2,h3,h4]

theorem all_cubes (S : Symmetry g) (M : AxisMoments g)
    (hm : 0 < m) (hn : 0 < n) :
    16 * cube g (2*m) - 15 * strip g m ≤ cube g n := by
  let k := n + 2*m
  have h : 2*m ≤ k := by unfold k; omega
  exact le_trans (rect_floor S M hm h h h h) (cube_anti S M hn (by unfold k; omega : n ≤ k))

#print axioms rect_anti
#print axioms cube_anti
#print axioms next_lower
#print axioms rect_floor
#print axioms all_cubes

end YMR168
end
