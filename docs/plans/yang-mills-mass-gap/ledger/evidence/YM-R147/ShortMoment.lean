import SliceMark

/-! Rotation of the short unnormalized trace and its exact Haar limit. -/
set_option autoImplicit false
set_option maxHeartbeats 2300000
noncomputable section
namespace YMR147
open Filter Matrix YM YM.GraphWilson YM.TimeKernel YMR134S YMR142
open scoped BigOperators Topology Classical ComplexOrder Matrix.Norms.Frobenius

variable {n : ℕ} {H : Gauge}

def raw (u : List (Pulse H n)) : ℂ :=
  closed (linksLaw (transverse n) H) (u.map SlicePulse.kernel)

def second (β : ℝ) (F : Test H n) : ℝ :=
  (raw (oneOrder β (n-1) (F.square.mark β)) /
      graphPart (G := H) (transverse n) β n).re

theorem square_limit (hn : 2 ≤ n) {β : ℝ} (hb : 0 ≤ β) (F : Test H n) :
    raw (twoOrder β 0 (n-(1+1)) (F.mark β) (F.mark β)) =
    raw (oneOrder β (n-1) (F.square.mark β)) := by
  have x := slice_words_limit (twoOrder β 0 (n-(1+1)) (F.mark β) (F.mark β)) (by simp [twoOrder])
  have y := slice_words_limit (oneOrder β (n-1) (F.square.mark β)) (by simp [oneOrder])
  refine tendsto_nhds_unique (x.congr ?_) y
  intro j
  have hk := (graph_positive (transverse n) H hb j).isHermitian
  simp only [read_two,read_one,Test.tag_mark]
  exact square_rotation _ (F.values j) hk hn

theorem short_second (hn : 2 ≤ n) {β : ℝ} (hb : 0 ≤ β) (F : Test H n) :
    normalized β (F.mark β) 1 = second β F := by
  unfold second
  rw [← square_limit hn hb F]
  rfl

#print axioms square_limit
#print axioms short_second
end YMR147
end
