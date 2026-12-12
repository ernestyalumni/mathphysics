import UnitSlice

/-!
The same domination controls ordinary means and pairs at every quadrature.
No common bound over an infinite alphabet is required. The proof for a
given pair uses only its two individual bounds.
-/
set_option autoImplicit false
set_option maxHeartbeats 650000
noncomputable section
namespace YMR134B

open Filter Matrix MeasureTheory YM YM.Lattice YM.GraphWilson YM.TimeKernel YMR134S
open scoped Topology BigOperators Classical ComplexOrder Matrix.Norms.Frobenius

variable {ι : Type*} {H : Gauge} {m n : ℕ} {B C : ℝ}
namespace Room
variable (h : Room m n) (β : ℝ) (f : ι → SiteFunction H n)

include h in
theorem duration (z : Bool) : span 1 m z ≤ 2*n := by
  unfold Room at h
  cases z <;> simp [span, delay] <;> omega

include h in
theorem exact_mean (i : ι) (nn : 0 ≤ B) (b : ∀ X, ‖(f i).value X‖ ≤ B) :
    ‖unitMean β (f i)‖ ≤ B := by
  apply le_of_tendsto (h.one_limit β f i).norm
  apply Eventually.of_forall
  intro j
  have e := graph_entries (transverse n) H β j
  have hN : 1 ≤ 2*n := by have := h.pos; omega
  have word := ((f i).dominated β j nn b).mul e (Dominated.step _ (2*n-1))
  rw [Nat.add_sub_of_le hN, mul_one] at word
  exact word.norm_ratio e

include h in
theorem exact_pair (bp : 0 ≤ β) (i l : ι) (z : Bool)
    (nn : 0 ≤ B) (bb : ∀ X, ‖(f i).value X‖ ≤ B)
    (nc : 0 ≤ C) (bc : ∀ X, ‖(f l).value X‖ ≤ C) :
    ‖unitPair β m (f i) (f l) z‖ ≤ B * C := by
  apply le_of_tendsto (h.pair_limit β f i l z).norm
  apply Eventually.of_forall
  intro j
  have e := graph_entries (transverse n) H β j
  have a := ((f i).dominated β j nn bb).adjoint (graph_positive _ _ bp j).isHermitian
  have b := (f l).dominated β j nc bc
  have block := (a.mul e (Dominated.step _ (delay m z))).mul e b
  have word := block.mul e (Dominated.step _ (2*n-span 1 m z))
  have total : 1 + delay m z + 1 + (2*n-span 1 m z) = 2*n :=
    Nat.add_sub_of_le (h.duration z)
  rw [total, mul_one, mul_one] at word
  exact word.norm_ratio e

#print axioms duration
#print axioms exact_mean
#print axioms exact_pair
end Room
end YMR134B
end
