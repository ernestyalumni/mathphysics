import WilsonSeam

/-!
The vortex action changes the normalized trace sign on just the marked
mixed plaquettes at time zero. The unnormalized local factor stays
exp(-β * price). We transform the first argument of the first transfer,
so there is no separate argument translating a closing face.
-/
set_option autoImplicit false
set_option maxHeartbeats 400000
noncomputable section
namespace YM.GraphWilson.Seam

open Function Filter MeasureTheory YM.Lattice TimeKernel Analysis
open scoped Topology BigOperators Classical Matrix.Norms.Frobenius

variable {G : Gauge} {I : Type*} [Fintype I] [LinearOrder I] {d : I → Side}
variable (a : Minus G) (k : I)

/-- Cost of the mixed plaquettes of the marked layer. The sign is on the
trace alone, with a constant 1 for every plaquette in either sector. -/
def markedCost (X Y : Spatial d → G.El) (u : Vertex d → G.El) :=
  ∑ e, let P := X e * u (dest e) * (Y e)⁻¹ * (u e.1)⁻¹
       if onCut k e then 1 + (G.mat P).trace.re / G.repDim else G.price P

def cost (r : ℕ) (X Y : Spatial d → G.El) (u : Vertex d → G.El) :=
  if r = 0 then markedCost k X Y u else priceAcross X Y u

/-- Product Haar integral, defined independently of the transfer or seam. -/
def vortex (d : I → Side) (β : ℝ) (t : ℕ) : ℂ :=
  ∫ X : Fin t → Spatial d → G.El, (∫ u : Fin t → Vertex d → G.El,
    ((Real.exp (-β * ∑ i, (spaceEnergy (X i) +
      cost k i.val (X i) (X (finRotate t i)) (u i))) : ℝ) : ℂ)
    ∂Measure.pi (fun _ => vertexLaw d G)) ∂Measure.pi (fun _ => linksLaw d G)

theorem marked (X Y : Spatial d → G.El) (u : Vertex d → G.El) :
    priceAcross (flip a k X) Y u = markedCost k X Y u := by
  refine Finset.sum_congr rfl fun e _ => ?_
  by_cases he : onCut k e
  · simp only [flip, Pi.mul_apply, sign, he, ↓reduceIte, mul_assoc, z_price]
  · simp only [flip, Pi.mul_apply, sign, he, ↓reduceIte, one_mul]

def headArg (r : ℕ) (X : Spatial d → G.El) :=
  if r = 0 then flip a k X else X

theorem head_half (r : ℕ) (β : ℝ) (X : Spatial d → G.El) :
    halfWeight β (headArg a k r X) = halfWeight β X := by
  by_cases h : r = 0 <;> simp [headArg, h, flip_half]

theorem head_across (r : ℕ) (X Y : Spatial d → G.El) (u : Vertex d → G.El) :
    priceAcross (headArg a k r X) Y u = cost k r X Y u := by
  by_cases h : r = 0 <;> simp [headArg, h, cost, marked]

def headKernel (d : I → Side) (β : ℝ) : K (Spatial d → G.El) :=
  fun X Y => transfer d G β (flip a k X) Y

private theorem pull_first {X : Type*} [TopologicalSpace X]
    (W : K X) (c : X → X) (hc : Continuous c)
    (hw : Continuous (fun p : X × X => W p.1 p.2)) :
    Continuous (Function.uncurry (fun x y => W (c x) y)) :=
  hw.comp ((hc.comp continuous_fst).prodMk continuous_snd)

theorem head_cont (d : I → Side) (β : ℝ) :
    Continuous (Function.uncurry (headKernel a k d β)) := by
  unfold headKernel
  exact pull_first (transfer d G β) (flip a k) (flip_cont a k) (transfer_cont β)

/-- The signed trace on t=n+1 slices. This includes the one-slice case. -/
theorem signed_cycle (d : I → Side) (β : ℝ) (n : ℕ) :
    vortex (G := G) k d β (n+1) = closed (linksLaw d G)
      (headKernel a k d β :: List.replicate n (transfer d G β)) := by
  let V : Fin (n+1) → K (Spatial d → G.El) :=
    fun i X Y => transfer d G β (headArg a k i.val X) Y
  have eval {b : ℕ} {ks : List (K (Spatial d → G.El))} (eq : ks.length = b)
      (v : Fin b → K (Spatial d → G.El))
      (hv : ∀ i, ks.get i = v (Fin.cast eq i)) :
      closed (linksLaw d G) ks = ∫ x, cycle v x ∂(Measure.pi fun _ : Fin b => linksLaw d G) := by
    subst b
    unfold closed
    rw [show ks.get = v from funext hv]
  rw [eval (by simp : (headKernel a k d β :: List.replicate n (transfer d G β)).length = n+1) V
    (by rintro ⟨_|m,h⟩ <;> simp [V, headArg, headKernel, funext_iff])]
  unfold vortex
  apply integral_congr_ae
  filter_upwards with X
  have weight (u : Fin (n+1) → Vertex d → G.El) :
      Real.exp (-β * ∑ i, (spaceEnergy (X i) +
        cost k i.val (X i) (X (finRotate (n+1) i)) (u i))) =
      ∏ i, localWeight β (headArg a k i.val (X i)) (X (finRotate (n+1) i)) (u i) := by
    simp only [localWeight, head_half, head_across]
    unfold halfWeight
    simp_rw [← Real.exp_add, ← Real.exp_sum]
    congr 1
    have shift : ∑ i, spaceEnergy (X (finRotate (n+1) i)) = ∑ i, spaceEnergy (X i) :=
      Equiv.sum_comp (finRotate (n+1)) (fun j => spaceEnergy (X j))
    simp only [Finset.sum_add_distrib, ← Finset.sum_div, ← Finset.mul_sum, shift]
    ring
  simp_rw [weight, Complex.ofReal_prod]
  unfold cycle
  simp only [V, transfer_weight]
  exact integral_fintype_prod_eq_prod (μ := fun _ : Fin (n+1) => vertexLaw d G)
    (fun i u => ((localWeight β (headArg a k i.val (X i)) (X (finRotate (n+1) i)) u : ℝ) : ℂ))

#print axioms marked
#print axioms head_cont
#print axioms signed_cycle
end YM.GraphWilson.Seam
end
