import OrdinaryNorm

/-! A unit-width mark with an actual continuous spatial function.
The tag formula and trace rotation adapt YM-R134B SpatialInsertions
and DiagonalWords. No common bound as the regulator varies. -/
set_option autoImplicit false
set_option maxHeartbeats 2000000
noncomputable section
namespace YMR147
open Filter Matrix YM YM.Lattice YM.GraphWilson YM.TimeKernel YMR134S YMR142
open scoped BigOperators Topology Classical ComplexOrder Matrix.Norms.Frobenius

variable {n s N t : ℕ} {H : Gauge}

structure Test (H : Gauge) (n : ℕ) where
  f : (Spatial (transverse n) → H.El) → ℂ
  cont : Continuous f

def Test.mark (F : Test H n) (β : ℝ) : Pulse H n where
  kernel x y := F.f x * transfer (transverse n) H β x y
  cont := (F.cont.comp continuous_fst).mul (transfer_cont β)

def Test.square (F : Test H n) : Test H n where
  f x := star (F.f x) * F.f x
  cont := F.cont.star.mul F.cont

def Test.values (F : Test H n) (j : ℕ) (i : Fin (graphQuad (transverse n) H j).size) : ℂ :=
  F.f ((graphQuad (transverse n) H j).tag i)

theorem Test.tag_mark (F : Test H n) (β : ℝ) (j : ℕ) :
    tag j (F.mark β) = diagonal (F.values j) * graphSample (transverse n) H β j := by
  ext1 i l
  rw [diagonal_mul]
  simp only [mark,values,tag,graphSample,sample,Matrix.of_apply]
  ring

theorem rotation (K D : MatrixAt s) (hk : K.IsHermitian) (ht : 1+t+1 ≤ N) :
    word K (D*K) t (N-(1+t+1)) = (Dᴴ * K^t * D * K^(N-t)).trace := by
  have count : N-t = N-(1+t+1)+1+1 := by omega
  rw [word,conjTranspose_mul,hk.eq,count,pow_succ K (N-(1+t+1)+1),
    pow_succ' K (N-(1+t+1))]
  simp only [Matrix.mul_assoc]
  rw [Matrix.trace_mul_comm K]
  simp only [Matrix.mul_assoc]

theorem square_rotation (K : MatrixAt s) (v : Fin s → ℂ) (hk : K.IsHermitian)
    (h : 2 ≤ N) :
    word K (diagonal v * K) 0 (N-2) =
      (diagonal (fun i => star (v i) * v i) * K * K^(N-1)).trace := by
  rw [rotation K (diagonal v) hk (t := 0) (N := N) (by omega)]
  simp only [pow_zero, mul_one, Nat.sub_zero, Matrix.diagonal_conjTranspose,
    Matrix.diagonal_mul_diagonal, Pi.star_apply, Matrix.mul_assoc]
  rw [← pow_succ', Nat.sub_add_cancel (show 1 ≤ N by omega)]

/-- The normalized two-point trace of spatial multipliers. -/
def corr (K : MatrixAt s) (v : Fin s → ℂ) (N t : ℕ) : ℝ :=
  (((diagonal v)ᴴ * K^t * diagonal v * K^(N-t)).trace / (K^N).trace).re

theorem actual_delay (F : Test H n) (hn : 0 < n) {β : ℝ} (hb : 0 ≤ β)
    (ht : 1+t+1 ≤ 2*n) :
    Tendsto (fun j => corr (graphSample (transverse n) H β j) (F.values j) (2*n) t)
      atTop (𝓝 (longPair β (F.mark β) 1 t)) := by
  refine (long_limit hn β (F.mark β) 1 t).congr ?_
  intro j
  have hk := (graph_positive (transverse n) H hb j).isHermitian
  rw [Test.tag_mark,ratio,rest,rotation _ _ hk ht]
  rfl

#print axioms Test.tag_mark
#print axioms rotation
#print axioms square_rotation
#print axioms actual_delay
end YMR147
end
