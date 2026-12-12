import OnlyCubes

set_option autoImplicit false
set_option maxHeartbeats 2400000

noncomputable section
namespace YMR170
open YM YM.Lattice YM.GraphWilson YMR134 YMR168
open MeasureTheory Real Filter
open scoped Topology Classical Matrix.Norms.Frobenius

abbrev sides (m : ℕ) := natDims (rectangle m m m m)

variable (G : Gauge) (m : ℕ)

def cubeMean (t : ℝ) := YMR157.meanAction (sides m) G t

def difference (t : ℝ) := cubeMean G (2*m) t - 16 * cubeMean G m t

theorem continuous_difference : Continuous (difference G m) :=
  (YMR157.continuous_meanAction _ G).sub ((YMR157.continuous_meanAction _ G).const_mul 16)

theorem jump_deriv (t : ℝ) :
    HasDerivAt (fun z => jump G z m) (difference G m t) t := by
  have h := ((YMR157.log_box_deriv (sides m) G t).const_mul 16).sub
    (YMR157.log_box_deriv (sides (2*m)) G t)
  have eq : difference G m t =
      16 * -YMR157.meanAction (sides m) G t - -YMR157.meanAction (sides (2*m)) G t := by
    unfold difference cubeMean
    ring
  rw [eq]
  exact h

theorem jump_change (s t : ℝ) :
    (∫ z in s..t, difference G m z) = jump G t m - jump G s m :=
  intervalIntegral.integral_eq_sub_of_hasDerivAt
    (fun z _ => jump_deriv G m z) ((continuous_difference G m).intervalIntegrable s t)

theorem jump_zero : jump G 0 m = 0 := by
  have h (d : Axis → Side) : realBox d G 0 = 1 := by simp [realBox]
  simp [jump, logCube, wilson, h]

theorem jump_integral (t : ℝ) :
    (∫ z in (0:ℝ)..t, difference G m z) = jump G t m := by
  rw [jump_change, jump_zero, sub_zero]

def SignedCubes (t : ℝ) (m : ℕ) : Prop :=
  0 ≤ t ∧ (∫ z in (0:ℝ)..t, difference G m z) ≤ 1/20

variable {m} {t : ℝ}

theorem cubes_of_integral (hp : 0 < m) (test : SignedCubes G t m) : Cubes G t m :=
  cubes_of_jump G test.1 hp ((jump_integral G m t) ▸ test.2)

theorem integral_of_six (hm : 512 ≤ m) (seed : YMR168.Six G t m) :
    SignedCubes G t (1200*m) := by
  refine ⟨seed.1,?_⟩
  rw [jump_integral]
  exact jump_of_six G hm seed

#print axioms continuous_difference
#print axioms jump_deriv
#print axioms jump_change
#print axioms jump_zero
#print axioms jump_integral
#print axioms cubes_of_integral
#print axioms integral_of_six

end YMR170
end
