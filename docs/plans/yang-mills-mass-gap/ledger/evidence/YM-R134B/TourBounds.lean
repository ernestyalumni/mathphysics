import EntryBounds

/-!
The reflected word uses each individual amplitude twice. Concatenating
the two pair blocks and the two gaps consumes the whole native period.
-/
set_option autoImplicit false
set_option maxHeartbeats 650000
noncomputable section
namespace YMR134B

open Filter Matrix YMR134S
open scoped Topology BigOperators Classical ComplexOrder

variable {ι : Type*} {s m n : ℕ} {K : MatrixAt s} {B : ι → ℝ}
  (D : Slabs ι s m n) (h : Entries K) (herm : K.IsHermitian)
  (pulses : ∀ i, Dominated K D.width (B i) (D.A i))
include h herm pulses

theorem block_bound (i j : ι) (z : Bool) :
    Dominated K (span D.width m z) (B i * B j) (D.block K i j z) := by
  have r := ((pulses i).adjoint herm).mul h (Dominated.step K (delay m z))
  simpa only [span, Slabs.block, mul_one] using r.mul h (pulses j)

theorem fourth_bound (i j : ι) (z : Bool) :
    ‖D.four K i j z‖ ≤ (B i)^2 * (B j)^2 := by
  let e := span D.width m z
  let r := D.separation i j z
  have fit : e+r+e ≤ 2*n := by
    have room : 2*e + r ≤ 2*n := D.room i j z
    omega
  have left := block_bound D h herm pulses j i z
  have right := block_bound D h herm pulses i j z
  have word := (((left.mul h (Dominated.step K r)).mul h right).mul h
    (Dominated.step K (2*n-(e+r+e))))
  have total : e+r+e+(2*n-(e+r+e)) = 2*n := Nat.add_sub_of_le fit
  have cost : (B j*B i*1*(B i*B j))*1 = (B i)^2 * (B j)^2 := by ring
  rw [total,cost] at word
  exact word.norm_ratio h

#print axioms block_bound
#print axioms fourth_bound
end YMR134B
end
