import ConvexAxis

set_option autoImplicit false
set_option maxHeartbeats 1400000

noncomputable section
namespace YMR165
open YMR134 Real Finset Filter
open scoped Topology

variable {g : BoxLog} {m n c d h : ℕ}

def stretch (m n : ℕ) : ℝ := 2 * (n:ℝ) / m - 1

theorem stretch_ge (hm : 0 < m) (hmn : m ≤ n) : 1 ≤ stretch m n := by
  have a : (m:ℝ) ≤ n := by exact_mod_cast hmn
  unfold stretch
  rw [le_sub_iff_add_le, le_div_iff₀ (by positivity)]
  linarith

/-- Grow one side without a smallness assumption and rotate. -/
theorem rotate (S : Symmetry g) (M : AxisMoments g) (hm : 0 < m) (hmn : m ≤ n)
    (hc : 0 < c) (hd : 0 < d) :
    cost (axis g c d (2*n)) m ≤ stretch m n * cost (axis g (2*m) c d) m := by
  have hn := hm.trans_le hmn
  have rot : cost (axis g c d (2*n)) m = cost (axis g (2*n) c d) m := by
    simp only [cost, axis]
    rw [S.cycle m (2*n) c d hm (by positivity) hc hd,
        S.cycle (2*m) (2*n) c d (by positivity) (by positivity) hc hd]
  have u := even_ratio (M m c d hm hc hd) hm hmn
  have v := secant (M (2*m) c d (by positivity) hc hd) hm hmn
  unfold axis at u v
  rw [S.swap (2*m) m c d (by positivity) hm hc hd] at u
  rw [rot]
  unfold cost axis stretch
  rw [S.swap m (2*n) c d hm (by positivity) hc hd,
      S.swap (2*m) (2*n) c d (by positivity) (by positivity) hc hd]
  field_simp
  linarith only [u, v]

/-- Compare at arbitrary time at least m on the expanded spatial box. -/
theorem rectangle (S : Symmetry g) (M : AxisMoments g) (hm : 0 < m)
    (hmn : m ≤ n) (hmh : m ≤ h) :
    let f := axis g (2*n) (2*n) (2*n)
    0 ≤ cost f h ∧ cost f h ≤ stretch m n ^ 3 * boxCost g m := by
  intro f
  have hn := hm.trans_le hmn
  have mf : MomentLimit f := M _ _ _ (by positivity) (by positivity) (by positivity)
  refine ⟨(mf.rules classic).nn h (hm.trans_le hmh), (cost_time mf hm hmh).trans ?_⟩
  have hp : 0 ≤ stretch m n := zero_le_one.trans (stretch_ge hm hmn)
  have b1 : cost (axis g (2*m) (2*m) (2*n)) m ≤ stretch m n * boxCost g m :=
    rotate S M hm hmn (by positivity) (by positivity)
  have b2 : cost (axis g (2*m) (2*n) (2*n)) m ≤ stretch m n ^ 2 * boxCost g m := by
    refine (rotate S M hm hmn (by positivity) (by positivity)).trans ?_
    exact (mul_le_mul_of_nonneg_left b1 hp).trans_eq (by ring)
  refine (rotate S M hm hmn (by positivity) (by positivity)).trans ?_
  exact (mul_le_mul_of_nonneg_left b2 hp).trans_eq (by ring)

theorem diagonal (S : Symmetry g) (M : AxisMoments g) (hm : 0 < m) (hmn : m ≤ n) :
    0 ≤ boxCost g n ∧ boxCost g n ≤ stretch m n ^ 3 * boxCost g m :=
  rectangle S M hm hmn hmn

#print axioms stretch_ge
#print axioms rotate
#print axioms rectangle
#print axioms diagonal

end YMR165
end
