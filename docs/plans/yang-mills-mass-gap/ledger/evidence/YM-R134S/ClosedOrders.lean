import GraphWords
import SliceOrders

/-!
Normalized closed words in chronological order. In the reflected word
the slots read B*, A, A*, B. Every unmarked step is the actual isotropic
Wilson transfer at the given coupling.
-/
set_option autoImplicit false
set_option maxHeartbeats 800000
noncomputable section
namespace YMR134S

open Filter Matrix YM YM.GraphWilson YM.TimeKernel
open scoped Topology BigOperators Classical Matrix.Norms.Frobenius ComplexOrder

variable {ι : Type*} {H : Gauge} {a k L M P n : ℕ}

def firstWord (β : ℝ) (a M : ℕ) (A : Pulse H n) : ℂ :=
  closedRatio β (oneOrder β (2*n-a*M) A)

def pairWord (β : ℝ) (a L M : ℕ) (A B : Pulse H n) (z : Bool) : ℂ :=
  let t := delay L z * M
  closedRatio β (twoOrder β t (2*n-(a*M+t+a*M)) A B)

def fourthWord (β : ℝ) (a k L M P : ℕ) (A B : Pulse H n) (z : Bool) : ℂ :=
  closedRatio β (fourOrder β (delay L z * M) (middle a k M) (last a k L M P z) A B)

namespace Fits
variable (h : Fits a k L M P n) (β : ℝ) (A : ι → Pulse H n)

theorem first_limit (i : ι) :
    Tendsto (fun j => (h.slabs (fun u => tag j (A u))).mean
      (graphSample (transverse n) H β j) i) atTop (𝓝 (firstWord β a M (A i))) := by
  unfold firstWord
  refine (graph_words_limit β _ ?_ h.half_pos).congr ?_
  · simp [oneOrder]
  · intro j
    rw [read_one, h.mean]

theorem pair_limit (i l : ι) (z : Bool) :
    Tendsto (fun j => (h.slabs (fun u => tag j (A u))).pair
      (graphSample (transverse n) H β j) i l z)
      atTop (𝓝 (pairWord β a L M (A i) (A l) z)) := by
  unfold pairWord
  refine (graph_words_limit β _ ?_ h.half_pos).congr ?_
  · simp [twoOrder]
  · intro j
    rw [read_two, h.pair]

theorem fourth_limit (i l : ι) (z : Bool) :
    Tendsto (fun j => (h.slabs (fun u => tag j (A u))).four
      (graphSample (transverse n) H β j) i l z)
      atTop (𝓝 (fourthWord β a k L M P (A i) (A l) z)) := by
  unfold fourthWord
  refine (graph_words_limit β _ ?_ h.half_pos).congr ?_
  · simp [fourOrder]
  · intro j
    rw [read_four, h.four]

#print axioms first_limit
#print axioms pair_limit
#print axioms fourth_limit
end Fits
end YMR134S
end
