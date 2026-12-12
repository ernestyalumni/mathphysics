import MomentBounds

/-!
Move the transfer in the reflected marked pulse around the trace. This
checks the actual separation of the two diagonal multipliers, including
zero lag. Every expression uses the same full-period denominator.
-/
set_option autoImplicit false
set_option maxHeartbeats 650000
noncomputable section
namespace YMR134B

open Filter Matrix MeasureTheory YM YM.Lattice YM.GraphWilson YM.TimeKernel YMR134S
open scoped Topology BigOperators Classical ComplexOrder Matrix.Norms.Frobenius

variable {s m n t N : ℕ} {H : Gauge}

def thermalMean (K : MatrixAt s) (N : ℕ) (v : Fin s → ℂ) :=
  (diagonal v * K^N).trace / (K^N).trace

def thermalPair (K : MatrixAt s) (N t : ℕ) (v w : Fin s → ℂ) :=
  ((diagonal v)ᴴ * K^t * diagonal w * K^(N-t)).trace / (K^N).trace

theorem rotate_mean (K D : MatrixAt s) (hn : 1 ≤ N) :
    D * K * K^(N-1) = D * K^N := by
  rw [Matrix.mul_assoc, ← pow_succ', Nat.sub_add_cancel hn]

theorem rotate_pair (K D E : MatrixAt s) (herm : K.IsHermitian) (ht : 1+t+1 ≤ N) :
    ((D*K)ᴴ * K^t * (E*K) * K^(N-(1+t+1))).trace =
    (Dᴴ * K^t * E * K^(N-t)).trace := by
  have count : N-t = N-(1+t+1)+1+1 := by omega
  rw [conjTranspose_mul, herm.eq, count, pow_succ K (N-(1+t+1)+1),
    pow_succ' K (N-(1+t+1))]
  simp only [Matrix.mul_assoc]
  rw [Matrix.trace_mul_comm K]
  simp only [Matrix.mul_assoc]

theorem zero_pair (K : MatrixAt s) (N : ℕ) (v w : Fin s → ℂ) :
    thermalPair K N 0 v w = thermalMean K N (fun i => star (v i) * w i) := by
  simp only [thermalPair, thermalMean, pow_zero, mul_one, Nat.sub_zero,
    Matrix.diagonal_conjTranspose, Matrix.diagonal_mul_diagonal, Pi.star_apply]

namespace Room
variable (h : Room m n) (β : ℝ)

include h in
theorem diagonal_mean (f : SiteFunction H n) :
    Tendsto (fun j => thermalMean (graphSample (transverse n) H β j) (2*n) (f.values j))
      atTop (𝓝 (unitMean β f)) := by
  have hn : 1 ≤ 2*n := by have := h.pos; omega
  refine (h.one_limit β (fun _ : Unit => f) ()).congr ?_
  intro j
  simp only [slabs,unitSlabs,Slabs.mean,Observable.tag_mark,thermalMean]
  rw [rotate_mean _ _ hn]

include h in
theorem diagonal_pair (bp : 0 ≤ β) (f g : SiteFunction H n) (z : Bool) :
    Tendsto (fun j => thermalPair (graphSample (transverse n) H β j) (2*n) (delay m z)
      (f.values j) (g.values j)) atTop (𝓝 (unitPair β m f g z)) := by
  refine (h.pair_limit β (fun i : Bool => if i then g else f) false true z).congr ?_
  intro j
  simp only [slabs,unitSlabs,Slabs.pair,Slabs.block,Bool.false_eq_true,↓reduceIte,
    Observable.tag_mark,thermalPair,span]
  rw [rotate_pair _ _ _ (graph_positive _ _ bp j).isHermitian (h.duration z)]

end Room

def Observable.cross {I : Type*} [Fintype I] [LinearOrder I] {d : I → Side}
    (f g : Observable d H) : Observable d H where
  value X := star (f.value X) * g.value X
  cont := f.cont.star.mul g.cont

theorem at_zero (room : Room m n) {β : ℝ} (bp : 0 ≤ β) (f g : SiteFunction H n) :
    unitPair β m f g false = unitMean β (f.cross g) := by
  refine tendsto_nhds_unique (room.diagonal_pair β bp f g false)
    ((room.diagonal_mean β (f.cross g)).congr ?_)
  intro j
  rw [show delay m false = 0 from rfl, zero_pair]
  rfl

#print axioms rotate_mean
#print axioms rotate_pair
#print axioms zero_pair
#print axioms Room.diagonal_mean
#print axioms Room.diagonal_pair
#print axioms at_zero
end YMR134B
end
