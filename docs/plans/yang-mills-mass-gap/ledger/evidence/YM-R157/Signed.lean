import Price

set_option autoImplicit false
set_option maxHeartbeats 2400000

noncomputable section
namespace YMR157
open YM YM.Lattice YM.GraphWilson YMR134
open MeasureTheory Real Set
open scoped Topology Classical Matrix.Norms.Frobenius

abbrev slab (b h : ℕ) := natDims (rectangle h (2*b) (2*b) (2*b))

/-- Both boxes use spatial side twice the short time extent and the same bare parameter. -/
def response (G : Gauge) (b : ℕ) (t : ℝ) :=
  meanAction (slab b (2*b)) G t - 2 * meanAction (slab b b) G t

variable (G : Gauge) (b : ℕ)

theorem continuous_response : Continuous (response G b) :=
  (continuous_meanAction _ G).sub ((continuous_meanAction _ G).const_mul 2)

theorem cost_deriv (t : ℝ) :
    HasDerivAt (fun z => kappa G z b) (response G b t) t := by
  have H := ((log_box_deriv (slab b b) G t).const_mul 2).sub
    (log_box_deriv (slab b (2*b)) G t)
  have eq : response G b t =
      2 * -meanAction (slab b b) G t - -meanAction (slab b (2*b)) G t := by
    unfold response
    ring
  rw [eq]
  exact H

theorem continuous_cost : Continuous fun z => kappa G z b :=
  continuous_iff_continuousAt.mpr fun z => (cost_deriv G b z).continuousAt

/-- Oriented integral with no restriction on how often the cost crosses a given value. -/
theorem signed_change (s t : ℝ) :
    (∫ z in s..t, response G b z) = kappa G t b - kappa G s b :=
  intervalIntegral.integral_eq_sub_of_hasDerivAt
    (fun z _ => cost_deriv G b z) ((continuous_response G b).intervalIntegrable s t)

theorem zero_cost : kappa G 0 b = 0 := by
  have h (d : Axis → Side) : realBox d G 0 = 1 := by
    simp [realBox]
  simp [kappa, wilson, h]

theorem cost_integral (t : ℝ) : (∫ z in (0:ℝ)..t, response G b z) = kappa G t b := by
  rw [signed_change, zero_cost, sub_zero]

#print axioms continuous_response
#print axioms cost_deriv
#print axioms continuous_cost
#print axioms signed_change
#print axioms zero_cost
#print axioms cost_integral
end YMR157
end
