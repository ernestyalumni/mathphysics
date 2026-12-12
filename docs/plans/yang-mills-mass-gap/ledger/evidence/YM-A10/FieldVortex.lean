import WilsonSeam
import AxisRotation

/-!
The full rectangular field integral and its based vortex stack. On the
marked plane, price plus the correction is exactly 1 + Re(trace)/dim.
The stack definition is independent of the eventual slicing direction.
-/
set_option autoImplicit false
set_option maxHeartbeats 400000
noncomputable section
namespace YM.GraphWilson.Seam

open Function Set MeasureTheory YM.Lattice YM.Slice
open scoped Topology BigOperators Classical Matrix.Norms.Frobenius

variable {G : Gauge} {I : Type*} [Fintype I] [LinearOrder I] {d : I → Side}

/-- Difference between the two Wilson prices, as a function of the
original price. In particular it has no constant offset on its own. -/
def delta (p : ℝ) := 2 * (1 - p)

theorem delta_price (g : G.El) :
    G.price g + delta (G.price g) = 1 + (G.mat g).trace.re / G.repDim := by
  unfold delta Gauge.price
  ring

def stack (k l : I) (X : Spatial d → G.El) : ℝ :=
  ∑ x, if x k = 0 ∧ x l = 0 then delta (G.price (loop X x k l)) else 0

/-- For distinct k and l this replaces one based stack of plaquettes. -/
def signedEnergy (k l : I) (X : Spatial d → G.El) := spaceEnergy X + stack k l X

theorem energy_cont (d : I → Side) (G : Gauge) : Continuous (spaceEnergy (G := G) (d := d)) := by
  refine continuous_finsetSum _ fun x _ => continuous_finsetSum _ fun i _ =>
    continuous_finsetSum _ fun j _ => ?_
  by_cases h : i < j
  · simp only [h, ↓reduceIte]
    unfold loop
    fun_prop
  · simp only [h, ↓reduceIte]
    exact continuous_const

theorem stack_cont (k l : I) (d : I → Side) (G : Gauge) :
    Continuous (stack (G := G) (d := d) k l) := by
  refine continuous_finsetSum _ fun x _ => ?_
  by_cases h : x k = 0 ∧ x l = 0
  · simp only [if_pos h]
    unfold delta loop
    fun_prop
  · simp only [h, ↓reduceIte]
    exact continuous_const

theorem signed_cont (k l : I) (d : I → Side) (G : Gauge) :
    Continuous (signedEnergy (G := G) (d := d) k l) :=
  (energy_cont d G).add (stack_cont k l d G)

theorem signed_invariant (k l : I) (X : Spatial d → G.El) (u : Vertex d → G.El) :
    signedEnergy k l (paint Prod.fst dest X u) = signedEnergy k l X := by
  have commute (x : Vertex d) (i j : I) : next (next x i) j = next (next x j) i := by
    unfold GraphWilson.next
    abel
  have cell (x : Vertex d) :
      loop (paint Prod.fst dest X u) x k l = u x * loop X x k l * (u x)⁻¹ := by
    simp [loop, paint, dest, commute x l k, mul_assoc]
  simp only [signedEnergy, torus_invariant, stack, cell, G.price_conj]

section Full
variable (d : Axis → Side) (G : Gauge) (β : ℝ)

def signedBox (k l : Axis) : ℂ :=
  ∫ U : FullField d G, ((Real.exp (-β * signedEnergy k l U) : ℝ) : ℂ) ∂fullLaw d G

theorem integral_positive (E : FullField d G → ℝ) (h : Continuous E) :
    0 < (∫ U, ((Real.exp (-β * E U) : ℝ) : ℂ) ∂fullLaw d G).re := by
  rw [integral_complex_ofReal, Complex.ofReal_re]
  let : Measure.IsHaarMeasure (fullLaw d G) := by constructor
  have C : Continuous fun U => Real.exp (-β * E U) :=
    Real.continuous_exp.comp (h.const_mul _)
  exact integral_pos_of_integrable_nonneg_nonzero (x := 1) C
    (C.integrable_of_hasCompactSupport (HasCompactSupport.of_compactSpace _))
    (fun _ => (Real.exp_pos _).le) (Real.exp_pos _).ne'

theorem box_pos : 0 < (boxPart d G β).re := integral_positive d G β _ (energy_cont d G)

theorem signed_pos (k l : Axis) : 0 < (signedBox d G β k l).re :=
  integral_positive d G β _ (signed_cont k l d G)

theorem rotation_law (σ : Equiv.Perm Axis) :
    MeasurePreserving (rotateField d σ) (fullLaw (d ∘ σ) G) (fullLaw d G) := by
  let e : FullField (d ∘ σ) G ≃* FullField d G := {
    toFun := rotateField d σ
    invFun := fun U i => U ((rotateEdge d σ).symm i)
    left_inv := fun U => by funext i; simp [rotateField]
    right_inv := fun U => by funext i; simp [rotateField]
    map_mul' := fun _ _ => rfl }
  let : Measure.IsHaarMeasure (fullLaw d G) := by constructor
  let : Measure.IsHaarMeasure (fullLaw (d ∘ σ) G) := by constructor
  have ce : Continuous (rotateField d σ (G := G)) := by unfold rotateField; fun_prop
  exact MonoidHom.measurePreserving (f := e.toMonoidHom) ce e.surjective (by simp)

theorem rotation_integral (σ : Equiv.Perm Axis) (E : FullField d G → ℝ) (h : Continuous E) :
    (∫ U, ((Real.exp (-β * E (rotateField d σ U)) : ℝ) : ℂ) ∂fullLaw (d ∘ σ) G) =
      ∫ U, ((Real.exp (-β * E U) : ℝ) : ℂ) ∂fullLaw d G := by
  let m := rotation_law d G σ
  let f := fun U => ((Real.exp (-β * E U) : ℝ) : ℂ)
  have hc : Continuous f := Complex.continuous_ofReal.comp (Real.continuous_exp.comp (h.const_mul _))
  have pull := integral_map (f := f) m.aemeasurable (by rw [m.map_eq]; exact hc.aestronglyMeasurable)
  rw [m.map_eq] at pull
  exact pull.symm

theorem rotation_box (σ : Equiv.Perm Axis) : boxPart (d ∘ σ) G β = boxPart d G β := by
  have p := rotation_integral d G β σ _ (energy_cont d G)
  simpa only [boxPart, rotate_energy] using p

theorem swap_signed (k l : Axis) (U : FullField (d ∘ Equiv.swap k l) G) :
    signedEnergy k l (rotateField d (Equiv.swap k l) U) = signedEnergy k l U := by
  unfold signedEnergy stack
  rw [rotate_energy]
  congr 1
  rw [← Equiv.sum_comp (rotateVertex d (Equiv.swap k l))
    (fun x => if x k = 0 ∧ x l = 0 then delta (G.price (loop U x k l)) else 0)]
  refine Finset.sum_congr rfl fun x _ => ?_
  have hk : rotateVertex d (Equiv.swap k l) x k = 0 ↔ x l = 0 := by
    change x (Equiv.swap k l k) = 0 ↔ x l = 0
    rw [Equiv.swap_apply_left]
  have hl : rotateVertex d (Equiv.swap k l) x l = 0 ↔ x k = 0 := by
    change x (Equiv.swap k l l) = 0 ↔ x k = 0
    rw [Equiv.swap_apply_right]
  simp only [rotated_loop, Equiv.symm_swap, Equiv.swap_apply_left, Equiv.swap_apply_right,
    loop_price_swap U _ k l, hk, hl, and_comm]

theorem swap_box (k l : Axis) :
    signedBox (d ∘ Equiv.swap k l) G β k l = signedBox d G β k l := by
  have p := rotation_integral d G β (Equiv.swap k l) _ (signed_cont k l d G)
  simpa only [signedBox, swap_signed] using p

end Full

#print axioms delta_price
#print axioms signed_invariant
#print axioms box_pos
#print axioms signed_pos
#print axioms rotation_box
#print axioms swap_box
end YM.GraphWilson.Seam
end
