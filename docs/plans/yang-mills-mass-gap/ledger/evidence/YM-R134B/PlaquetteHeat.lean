import UnitHeat
import SquareLoop

/-!
The same gauge representation, plaquette choice and normalization are
used at both shifts and on all supports. Scaling, nondegeneracy and
existence of the limits remain separate questions.
-/
set_option autoImplicit false
set_option maxHeartbeats 650000
noncomputable section
namespace YMR134B

open Filter Matrix MeasureTheory YM YM.Lattice YM.GraphWilson YM.TimeKernel YMR134S
open scoped Topology BigOperators Classical ComplexOrder Matrix.Norms.Frobenius

variable {Γ ι : Type*} {F : Filter Γ} {H : Gauge} {β : Γ → ℝ}
  {m n : Γ → ℕ} {μ : ι → ℂ} {G : ι → ι → Bool → ℂ}

/-- Exact finite-volume fourth bound at unit width and separation. -/
theorem plaquette_fourth {m n : ℕ} (room : Room m n) {β : ℝ} (bp : 0 ≤ β)
    (p : ι → Square (transverse n)) (i l : ι) (z : Bool) :
    ‖unitFourth β m ((p i).plaquette H) ((p l).plaquette H) z‖ ≤ 1 := by
  simpa only [one_pow,one_mul] using
    room.exact_fourth β (fun a => (p a).plaquette H) (B := fun _ => 1)
      bp (fun _ => zero_le_one) (fun a => (p a).bounded H) i l z

/-- No fourth ratio appears among the assumptions. The plaquette loop
and its normalized real trace are specified before taking limits. -/
theorem plaquette_heat (scale : SeparatedScales F m n) (seed : RawSeed F H β m)
    (p : (r : Γ) → ι → Square (transverse (n r)))
    (data : FirstPair F β m n (fun r i => (p r i).plaquette H) μ G) (c : ι →₀ ℂ) :
    (sourceHeat G c true).re - ‖sourceVac μ c‖^2 ≤
      (99/100:ℝ)^2 * ((sourceHeat G c false).re - ‖sourceVac μ c‖^2) :=
  bounded_support_heat scale seed (B := fun _ => 1) (fun _ => zero_le_one)
    (fun i => Eventually.of_forall fun r => (p r i).bounded H) data c

#print axioms plaquette_fourth
#print axioms plaquette_heat
end YMR134B
end
