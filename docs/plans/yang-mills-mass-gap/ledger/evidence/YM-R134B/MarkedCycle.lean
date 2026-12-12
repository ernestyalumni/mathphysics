import UnitSlice

/-!
A single marked pulse inserts its value at the first spatial slice in the
exact closed Wilson integral. The pointwise calculation with the half
weights follows the unmarked identity in R54 GraphTrace.
-/
set_option autoImplicit false
set_option maxHeartbeats 1800000
noncomputable section
namespace YMR134B

open Set Function Filter Matrix MeasureTheory YM YM.Lattice YM.Slice YM.GraphWilson YM.TimeKernel
open scoped Topology BigOperators Classical ComplexOrder Matrix.Norms.Frobenius

namespace Cold
open YMR134S

variable {I : Type*} [Fintype I] [LinearOrder I] {H : Gauge} {d : I → Side}

def insertion (β : ℝ) (T : ℕ) (f : Observable d H) : ℂ :=
  closed (linksLaw d H) ((oneOrder β (T-1) (f.mark β)).map SlicePulse.kernel)

theorem closed_eval {X : Type*} [MeasurableSpace X] (μ : Measure X)
    {n : ℕ} (ks : List (K X)) (v : Fin n → K X) (e : ks.length = n)
    (hv : ∀ i, ks.get i = v (Fin.cast e i)) :
    closed μ ks = ∫ x, cycle v x ∂(Measure.pi fun _ : Fin n => μ) := by
  subst n
  unfold closed
  rw [show ks.get = v from funext hv]

theorem ordered_first (β : ℝ) {T : ℕ} (ht : 0 < T) (f : Observable d H) :
    insertion β T f =
      ∫ X, f.value (X ⟨0,ht⟩) * cycle (fun _ : Fin T => transfer d H β) X
        ∂(Measure.pi fun _ : Fin T => linksLaw d H) := by
  cases T with
  | zero => omega
  | succ n =>
    let v : Fin (n+1) → K (Spatial d → H.El) := fun i x y =>
      (if i = 0 then f.value x else 1) * transfer d H β x y
    let ks := ((oneOrder β (n+1-1) (f.mark β)).map SlicePulse.kernel)
    have len : ks.length = n+1 := by simp [ks,oneOrder]
    have hv (i) : ks.get i = v (Fin.cast len i) := by
      obtain ⟨i,hi⟩ := i
      cases i with
      | zero => rfl
      | succ l =>
        funext x y
        have ne : Fin.cast len ⟨l+1,hi⟩ ≠ (0 : Fin (n+1)) := by
          intro e
          exact Nat.succ_ne_zero l (congrArg Fin.val e)
        simp only [v,ne,↓reduceIte,one_mul]
        simp [ks,oneOrder,step]
    unfold insertion
    rw [closed_eval _ ks v len hv]
    apply integral_congr_ae
    filter_upwards with X
    simp only [cycle,v]
    rw [Finset.prod_mul_distrib]
    simp

theorem cycle_weight (β : ℝ) {T : ℕ} (X : Fin T → Spatial d → H.El) :
    cycle (fun _ : Fin T => transfer d H β) X =
      ∫ u : Fin T → Vertex d → H.El,
        ((Real.exp (-β*∑ i, (spaceEnergy (X i) +
          priceAcross (X i) (X (finRotate T i)) (u i))) : ℝ) : ℂ)
        ∂Measure.pi (fun _ => vertexLaw d H) := by
  have weight (u : Fin T → Vertex d → H.El) :
      Real.exp (-β*∑ i, (spaceEnergy (X i)+priceAcross (X i) (X (finRotate T i)) (u i))) =
      ∏ i, localWeight β (X i) (X (finRotate T i)) (u i) := by
    unfold localWeight halfWeight
    simp_rw [←Real.exp_add, ←Real.exp_sum]
    congr 1
    have shift : ∑ i, spaceEnergy (X (finRotate T i)) = ∑ i, spaceEnergy (X i) :=
      Equiv.sum_comp (finRotate T) (fun j => spaceEnergy (X j))
    simp only [Finset.sum_add_distrib,←Finset.sum_div,←Finset.mul_sum,shift]
    ring
  simp_rw [weight,Complex.ofReal_prod]
  unfold cycle
  simp only [transfer_weight]
  exact (integral_fintype_prod_eq_prod (μ := fun _ : Fin T => vertexLaw d H)
    (fun i u => ((localWeight β (X i) (X (finRotate T i)) u : ℝ) : ℂ))).symm

#print axioms ordered_first
#print axioms cycle_weight
end Cold
end YMR134B
end
