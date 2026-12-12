import SliceLimit

/-! Expose the exact normalized Wilson integral. The one-mark
calculation and the temporal disintegration are adapted from
YM-R134B MarkedCycle and the October GraphTrace proof. -/
set_option autoImplicit false
set_option maxHeartbeats 2200000
noncomputable section
namespace YMR147
open Set Function Filter Matrix MeasureTheory YM YM.Lattice YM.Slice YM.GraphWilson YM.TimeKernel
open YMR134S YMR142
open scoped Topology BigOperators Classical ComplexOrder Matrix.Norms.Frobenius

variable {n : ℕ} {H : Gauge} {I : Type*} [Fintype I] [LinearOrder I] {d : I → Side}

theorem closed_eval {X : Type*} [MeasurableSpace X] (μ : Measure X)
    {n : ℕ} (ks : List (K X)) (v : Fin n → K X) (e : ks.length = n)
    (hv : ∀ i, ks.get i = v (Fin.cast e i)) :
    closed μ ks = ∫ x, cycle v x ∂(Measure.pi fun _ : Fin n => μ) := by
  subst n
  unfold closed
  rw [show ks.get = v from funext hv]

theorem ordered_first (β : ℝ) {T : ℕ} (ht : 0 < T) (f : Test H n) :
    raw (oneOrder β (T-1) (f.mark β)) =
      ∫ X, f.f (X ⟨0,ht⟩) * cycle (fun _ : Fin T => transfer (transverse n) H β) X
        ∂(Measure.pi fun _ : Fin T => linksLaw (transverse n) H) := by
  cases T with
  | zero => omega
  | succ l =>
    let v : Fin (l+1) → K (Spatial (transverse n) → H.El) := fun i x y =>
      (if i = 0 then f.f x else 1) * transfer (transverse n) H β x y
    let ks := ((oneOrder β (l+1-1) (f.mark β)).map SlicePulse.kernel)
    have len : ks.length = l+1 := by simp [ks,oneOrder]
    have hv (i) : ks.get i = v (Fin.cast len i) := by
      obtain ⟨i,hi⟩ := i
      cases i with
      | zero => rfl
      | succ k =>
        funext x y
        have ne : Fin.cast len ⟨k+1,hi⟩ ≠ (0 : Fin (l+1)) := by
          intro e
          exact Nat.succ_ne_zero k (congrArg Fin.val e)
        simp only [v,ne,↓reduceIte,one_mul]
        simp [ks,oneOrder,step]
    unfold raw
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


def meanOn (H : Gauge) (β : ℝ) (n T : ℕ)
    (F : (Fin T → Spatial (transverse n) → H.El) → ℂ) : ℝ :=
  ((∫ X, F X * (∫ u : Fin T → Vertex (transverse n) → H.El,
    ((Real.exp (-β*∑ i, (spaceEnergy (X i) +
        priceAcross (X i) (X (finRotate T i)) (u i))) : ℝ) : ℂ)
        ∂Measure.pi (fun _ => vertexLaw (transverse n) H))
    ∂Measure.pi (fun _ : Fin T => linksLaw (transverse n) H)) /
      graphPart (G := H) (transverse n) β T).re

theorem second_integral (β : ℝ) (F : Test H n) (hn : 0 < n) :
    second β F = meanOn H β n n (fun X =>
      star (F.f (X ⟨0,hn⟩)) * F.f (X ⟨0,hn⟩)) := by
  unfold second
  rw [ordered_first β hn F.square]
  simp_rw [cycle_weight]
  rfl

#print axioms ordered_first
#print axioms cycle_weight
#print axioms second_integral
end YMR147
end
