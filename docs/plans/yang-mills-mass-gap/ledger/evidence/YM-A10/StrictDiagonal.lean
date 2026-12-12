import ElectricProjection

/-!
The positive coefficient of one separating moment suffices for a strict
diagonal inequality of the projected Wilson kernel. This uses no strict
positive definiteness assumption and no lower bound uniform in the size.
-/
set_option autoImplicit false
set_option maxHeartbeats 450000
noncomputable section
namespace YM.GraphWilson.Seam
open Function Filter Set MeasureTheory YM.Lattice Analysis
open scoped Topology BigOperators Classical Matrix.Norms.Frobenius ComplexOrder

variable {G : Gauge} {I : Type*} [Fintype I] [LinearOrder I] {d : I → Side}

theorem averaged_remainder (β : ℝ) (n : ℕ) (X Y : Spatial d → G.El) :
    averaged (remainder β n) X Y =
      averaged (fun r => Real.exp (β*r)) X Y - coeff β n * averaged (fun r => r^n) X Y := by
  have he : Continuous fun u => Real.exp (β * reward X Y u) :=
    Real.continuous_exp.comp ((reward_cont X Y).const_mul _)
  have hp : Continuous fun u => coeff β n * reward X Y u ^ n :=
    ((reward_cont X Y).pow n).const_mul _
  unfold averaged remainder
  rw [integral_sub (he.integrable_of_hasCompactSupport (HasCompactSupport.of_compactSpace _))
    (hp.integrable_of_hasCompactSupport (HasCompactSupport.of_compactSpace _)), integral_const_mul]

theorem electric_strict (a : Minus G) (k : I) (d : I → Side) {β : ℝ} (hb : 0 < β) :
    averaged (fun r => Real.exp (β*r)) (flip a k (1 : Spatial d → G.El)) 1 <
      averaged (fun r => Real.exp (β*r)) (1 : Spatial d → G.El) 1 := by
  obtain ⟨n,h⟩ := strict_moment a k d
  have cp : 0 < coeff β n := by unfold coeff; positivity
  have order := average_order a k d (remainder β n) (by unfold remainder; fun_prop)
    (remainder_score_positive G (Spatial d) hb.le n)
  rw [averaged_remainder, averaged_remainder] at order
  linarith only [order, mul_lt_mul_of_pos_left h cp]

theorem transfer_average (β : ℝ) (X Y : Spatial d → G.El) :
    (transfer d G β X Y).re =
      halfWeight β X * halfWeight β Y * Real.exp (-β * ceiling d) *
        averaged (fun r => Real.exp (β*r)) X Y := by
  rw [transfer_weight, integral_complex_ofReal, Complex.ofReal_re]
  unfold averaged
  rw [← integral_const_mul]
  apply integral_congr_ae
  filter_upwards with u
  unfold localWeight reward
  rw [mul_assoc (halfWeight β X * halfWeight β Y), ← Real.exp_add]
  rw [show -β * ceiling d + β * (ceiling d - priceAcross X Y u) = -β * priceAcross X Y u by ring]
  ring

theorem diagonal_strict (a : Minus G) (k : I) (d : I → Side) {β : ℝ} (hb : 0 < β) :
    (transfer d G β (flip a k 1) 1).re < (transfer d G β 1 1).re := by
  rw [transfer_average, transfer_average, flip_half]
  exact mul_lt_mul_of_pos_left (electric_strict a k d hb) (by unfold halfWeight; positivity)

#print axioms electric_strict
#print axioms diagonal_strict
end YM.GraphWilson.Seam
end
