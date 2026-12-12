import ReturningScale

/-!
The native period is P*M = 2*n. All ordered pairs can use the same
reflection distance for both shifts. The last gap in the tour is
determined, including its factor of M.
-/
set_option autoImplicit false
set_option maxHeartbeats 600000
noncomputable section
namespace YMR134S

open Filter Matrix
open scoped Topology BigOperators Classical

def middle (a k M : ℕ) := 2 * (k - a) * M
def last (a k L M P : ℕ) (z : Bool) := (P - 2 * (k + delay L z + a)) * M

structure Fits (a k L M P n : ℕ) : Prop where
  offset : a < k
  mesh : 0 < M
  period : 2 * n = P * M
  room : 2 * (k + 2*L + a) < P

variable {Γ ι : Type*} {a k L M P n s : ℕ}

theorem fits_eventually {F : Filter Γ} {M P n : Γ → ℕ} (hk : a < k)
    (hM : Tendsto M F atTop) (hP : Tendsto P F atTop)
    (period : ∀ᶠ r in F, 2 * n r = P r * M r) :
    ∀ᶠ r in F, Fits a k L (M r) (P r) (n r) := by
  filter_upwards [hM.eventually (eventually_gt_atTop 0), period,
    hP.eventually (eventually_gt_atTop (2*(k + 2*L + a)))] with r hm pe hp
  exact ⟨hk,hm,pe,hp⟩

theorem delay_mul (L M : ℕ) (z : Bool) : delay (L*M) z = delay L z * M := by
  cases z <;> simp [delay, mul_assoc]

namespace Fits

variable (h : Fits a k L M P n)
include h

theorem half_pos : 0 < n := by
  have hp : 0 < P := lt_of_le_of_lt (Nat.zero_le _) h.room
  have hw := Nat.mul_pos hp h.mesh
  rw [← h.period] at hw
  omega

theorem tour (z : Bool) :
    0 < middle a k M ∧ 0 < last a k L M P z ∧
    middle a k M + a*M + a*M = k*M + k*M ∧
    2 * span (a*M) (L*M) z + middle a k M + last a k L M P z = 2*n := by
  have hk := h.offset
  have hm := h.mesh
  have hp := h.room
  have hz : delay L z ≤ 2*L := by cases z <;> simp [delay]
  have hg : 2*(k + delay L z + a) < P := by omega
  have f : 2*(a + delay L z + a) + 2*(k-a) + (P-2*(k + delay L z + a)) = P := by omega
  have e : 2*(k-a) + a + a = k + k := by omega
  refine ⟨Nat.mul_pos (by omega) hm, Nat.mul_pos (by omega) hm, ?_, ?_⟩
  · simpa only [middle, Nat.add_mul] using congrArg (fun x => x*M) e
  · rw [h.period]
    simpa only [span, delay_mul, middle, last, Nat.add_mul, Nat.mul_assoc]
      using congrArg (fun x => x*M) f

theorem gap (z : Bool) :
    2*n - (span (a*M) (L*M) z + middle a k M + span (a*M) (L*M) z) = last a k L M P z := by
  have f := (h.tour z).2.2.2
  omega

def slabs (A : ι → MatrixAt s) : Slabs ι s (L*M) n where
  width := a*M
  A := A
  separation _ _ _ := middle a k M
  room _ _ z := by have f := (h.tour z).2.2.2; omega

theorem mean (A : ι → MatrixAt s) (K : MatrixAt s) (i : ι) :
    (h.slabs A).mean K i = (A i * K^(2*n-a*M)).trace / (K^(2*n)).trace := rfl

theorem pair (A : ι → MatrixAt s) (K : MatrixAt s) (i j : ι) (z : Bool) :
    (h.slabs A).pair K i j z =
      ((A i)ᴴ * K^(delay L z*M) * A j * K^(2*n-(a*M+delay L z*M+a*M))).trace /
        (K^(2*n)).trace := by
  simp only [Slabs.pair, Slabs.block, slabs, span, delay_mul]

theorem four (A : ι → MatrixAt s) (K : MatrixAt s) (i j : ι) (z : Bool) :
    (h.slabs A).four K i j z =
      ((A j)ᴴ * K^(delay L z*M) * A i * K^(middle a k M) *
        (A i)ᴴ * K^(delay L z*M) * A j * K^(last a k L M P z)).trace /
          (K^(2*n)).trace := by
  simp only [Slabs.four, Slabs.block, slabs, h.gap, delay_mul, Matrix.mul_assoc]

#print axioms half_pos
#print axioms tour
#print axioms gap
#print axioms mean
#print axioms pair
#print axioms four
end Fits
#print axioms fits_eventually
#print axioms delay_mul
end YMR134S
end
