import SamplePair

/-! Two long Haar words and one short word. The spatial sides remain
2n throughout and the extra unmarked cycle has length n. -/
set_option autoImplicit false
set_option maxHeartbeats 2500000
noncomputable section
namespace YMR142
open Filter Matrix YM YM.GraphWilson YMR134S
open scoped Topology BigOperators Classical ComplexOrder

variable {H : Gauge} {m n j d t u : ℕ} {q z : ℝ}

def longPair (β : ℝ) (A : Pulse H n) (d t : ℕ) : ℝ :=
  (closedRatio β (twoOrder β t (rest n d t) A A)).re

def shortCost (β : ℝ) (A : Pulse H n) (d : ℕ) : ℝ :=
  (closedRatio β (twoOrder β 0 (n-(d+d)) A A) *
    graphPart (G := H) (transverse n) β n).re

theorem long_limit (hn : 0 < n) (β : ℝ) (A : Pulse H n) (d t : ℕ) :
    Tendsto (fun l => ratio (graphSample (transverse n) H β l) (tag l A)
      n t (rest n d t)) atTop (𝓝 (longPair β A d t)) := by
  have h := graph_words_limit β (twoOrder β t (rest n d t) A A) (by simp [twoOrder]) hn
  simp only [read_two] at h
  exact Complex.continuous_re.continuousAt.tendsto.comp h

theorem short_limit (hn : 0 < n) (β : ℝ) (A : Pulse H n) (d : ℕ) :
    Tendsto (fun l => budget (graphSample (transverse n) H β l) (tag l A)
      n (n-(d+d))) atTop (𝓝 (shortCost β A d)) := by
  have h := (graph_words_limit β (twoOrder β 0 (n-(d+d)) A A) (by simp [twoOrder]) hn).mul
    (graph_trace_limit (transverse n) H β n hn)
  simp only [read_two, div_mul_eq_mul_div] at h
  exact Complex.continuous_re.continuousAt.tendsto.comp h

theorem haar_pair (hn : 0 < n) (β : ℝ) (A : Pulse H n) (room : Room m n j d t u)
    (edge : ∀ᶠ l in atTop, YMR134.Margin (graphSample (transverse n) H β l) m (2*n) q z) :
    longPair β A d t - longPair β A d u ≤ (q^2)^j * shortCost β A d := by
  apply le_of_tendsto_of_tendsto ((long_limit hn β A d t).sub (long_limit hn β A d u))
    ((short_limit hn β A d).const_mul ((q^2)^j))
  exact edge.mono fun l e => sample_pair (tag l A) room e

#print axioms long_limit
#print axioms short_limit
#print axioms haar_pair
end YMR142
end
