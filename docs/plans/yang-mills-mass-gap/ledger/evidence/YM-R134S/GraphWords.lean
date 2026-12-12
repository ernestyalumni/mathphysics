import WilsonRows
import NativeGeometry
import SliceWords

/-!
The denominator on the native Wilson slice has strictly positive real
part by the rectangular Wilson identification. The common tagged
quadratures converge for every nonempty insertion word.
-/
set_option autoImplicit false
set_option maxHeartbeats 750000
noncomputable section
namespace YMR134S

open Filter Matrix YM YM.GraphWilson YM.TimeKernel
open scoped Topology BigOperators Classical Matrix.Norms.Frobenius ComplexOrder

abbrev Pulse (H : Gauge) (n : ℕ) := SlicePulse (transverse n) H

variable {H : Gauge} {n : ℕ}

def closedRatio (β : ℝ) (u : List (Pulse H n)) : ℂ :=
  closed (linksLaw (transverse n) H) (u.map SlicePulse.kernel) /
    graphPart (G := H) (transverse n) β (2*n)

theorem part_real_pos (H : Gauge) (β : ℝ) (hn : 0 < n) :
    0 < (graphPart (G := H) (transverse n) β (2*n)).re := by
  have pos : 0 < 2*n := by omega
  rw [transverse, ← YMR134.wilson_time H β _ _ _ _ pos]
  exact YMR134.wilson_positive H β _ _ _ _ pos pos pos pos

theorem part_ne (H : Gauge) (β : ℝ) (hn : 0 < n) :
    graphPart (G := H) (transverse n) β (2*n) ≠ 0 := by
  intro h
  have p := part_real_pos H β hn
  rw [h,Complex.zero_re] at p
  exact lt_irrefl _ p

/-- Every nonempty chronological word converges at fixed regulator, with
the same denominator and quadrature sequence, including reflected pulses. -/
theorem graph_words_limit (β : ℝ) (u : List (Pulse H n)) (hu : u ≠ []) (hn : 0 < n) :
    Tendsto (fun j => ((u.map (tag j)).prod).trace /
      ((graphSample (transverse n) H β j)^(2*n)).trace)
      atTop (𝓝 (closedRatio β u)) := by
  exact (slice_words_limit u hu).div (graph_trace_limit (transverse n) H β (2*n) (by omega))
    (part_ne H β hn)

#print axioms part_real_pos
#print axioms part_ne
#print axioms graph_words_limit
end YMR134S
end
