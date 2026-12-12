import StrictDiagonal
import OddSquare
import StrictPowers

/-!
The marked and ordinary *finite* Wilson integrals satisfy a strict
inequality at every positive coupling and every positive time. This
last input is exactly the field needed in the A08 vortex reduction.
-/
set_option autoImplicit false
noncomputable section
namespace YM.GraphWilson.Seam

open Next.Foundations YMA07 YMA08

variable {G : Gauge} {β : ℝ}

theorem strict_partition (m : Minus G) (hb : 0 < β) (x : Box) (hx : PositiveBox x) :
    V G β x < Z G β x := by
  apply all_odd (attached m hb.le x) _ (hx 0)
  rw [v_time G β x 2 (by decide), z_time G β x 0 2 (by decide)]
  exact second_of_diagonal m firstMark (lengths (sides x) 0) hb.le
    (diagonal_strict m firstMark _ hb)

theorem strict_su_two (hb : 0 < β) (x : Box) (hx : PositiveBox x) :
    V SUtwo β x < Z SUtwo β x :=
  strict_partition su hb x hx

theorem vortex_hyp (m : Minus G) (hb : 0 < β) :
    YMR118.Hyp (lifted (Z G β)) (lifted (V G β)) (physicalFlux (Z G β) (V G β)) :=
  signed_hyp_of_strict m hb.le (strict_partition m hb)

theorem su_two_hyp (hb : 0 < β) :
    YMR112W.Hyp (lifted (Z SUtwo β)) ∧
    YMR118.Hyp (lifted (Z SUtwo β)) (lifted (V SUtwo β))
      (physicalFlux (Z SUtwo β) (V SUtwo β)) :=
  ⟨ordinary_hyp SUtwo hb.le, vortex_hyp su hb⟩

#print axioms strict_partition
#print axioms strict_su_two
#print axioms vortex_hyp
#print axioms su_two_hyp
end YM.GraphWilson.Seam
end
