import SpatialInsertions

/-!
An elementary spatial plaquette gives a gauge-invariant bounded observable.
Its normalized real trace uses exactly the representation defining the
Wilson price. The square can move as the lattice varies.
-/
set_option autoImplicit false
set_option maxHeartbeats 650000
noncomputable section
namespace YMR134B

open Filter Matrix MeasureTheory YM YM.Lattice YM.GraphWilson YM.TimeKernel YMR134S
open scoped Topology BigOperators Classical ComplexOrder Matrix.Norms.Frobenius

variable {I : Type*} [Fintype I] [LinearOrder I] {d : I → Side}

structure Square (d : I → Side) where
  x : Vertex d
  i : I
  j : I
  distinct : i ≠ j

namespace Square
variable (p : Square d) (H : Gauge)

def plaquette : Observable d H where
  value X := ((1 - H.price (loop X p.x p.i p.j) : ℝ) : ℂ)
  cont := by unfold loop; fun_prop

omit [Fintype I] in
theorem normalized_trace (X : Spatial d → H.El) :
    (p.plaquette H).value X =
      (((H.mat (loop X p.x p.i p.j)).trace.re / H.repDim : ℝ) : ℂ) := by
  simp only [plaquette, Gauge.price, sub_sub_cancel]

omit [Fintype I] in
theorem bounded (X : Spatial d → H.El) : ‖(p.plaquette H).value X‖ ≤ 1 := by
  obtain ⟨hp,hq⟩ := H.price_range (loop X p.x p.i p.j)
  simp only [plaquette, Complex.norm_real, Real.norm_eq_abs, abs_le]
  exact ⟨by linarith, by linarith⟩

omit [Fintype I] in
theorem invariant (X : Spatial d → H.El) (u : Vertex d → H.El) :
    (p.plaquette H).value (paint Prod.fst dest X u) = (p.plaquette H).value X := by
  have commute (x : Vertex d) (i j : I) : next (next x i) j = next (next x j) i := by
    unfold next
    abel
  have cell : loop (paint Prod.fst dest X u) p.x p.i p.j =
      u p.x * loop X p.x p.i p.j * (u p.x)⁻¹ := by
    simp [loop,paint,dest,commute p.x p.j p.i,mul_assoc]
  simp only [plaquette,cell,Gauge.price_conj]

#print axioms normalized_trace
#print axioms bounded
#print axioms invariant
end Square
end YMR134B
end
