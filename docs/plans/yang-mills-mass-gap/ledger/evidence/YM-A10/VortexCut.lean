import FieldVortex
import WilsonTwist

/-!
Cut the single full-field integral in a direction belonging to the
marked plane, or in a direction transverse to that plane. The measure
identification is the ordinary, unsigned cut_volume equivalence.
-/
set_option autoImplicit false
set_option maxHeartbeats 500000
noncomputable section
namespace YM.GraphWilson.Seam
open Function Filter Set MeasureTheory YM.Lattice YM.Slice
open scoped Topology BigOperators Classical Matrix.Norms.Frobenius

variable {G : Gauge}

section Mixed
variable {I : Type*} [Fintype I] [LinearOrder I] {d : I → Side}

/-- Single-layer correction in the mixed plane after summing over
the marked edge direction. -/
theorem cost_delta (k : I) (r : ℕ) (X Y : Spatial d → G.El) (u : Vertex d → G.El) :
    cost k r X Y u = priceAcross X Y u +
      ∑ x : Vertex d, if r = 0 ∧ x k = 0 then
        delta (G.price (X (x,k) * u (next x k) * (Y (x,k))⁻¹ * (u x)⁻¹)) else 0 := by
  by_cases h : r = 0
  · simp only [cost, ite_eq_left h, markedCost, priceAcross, Fintype.sum_prod_type]
    rw [← Finset.sum_add_distrib]
    refine Finset.sum_congr rfl fun x _ => ?_
    let P := fun i => X (x,i) * u (next x i) * (Y (x,i))⁻¹ * (u x)⁻¹
    have correction :
        (if r = 0 ∧ x k = 0 then delta (G.price (P k)) else 0) =
          ∑ i, if i = k ∧ x k = 0 then delta (G.price (P i)) else 0 := by
      rw [Finset.sum_eq_single_of_mem k (Finset.mem_univ _)]
      · simp [h]
      · intro i _ hi
        simp [hi]
    rw [correction, ← Finset.sum_add_distrib]
    refine Finset.sum_congr rfl fun i _ => ?_
    by_cases e : i = k ∧ x k = 0
    · have ec : onCut k (x,i) := e
      simp only [ite_eq_left ec, ite_eq_left e, dest, P, delta_price]
    · have ec : ¬onCut k (x,i) := e
      simp only [ite_eq_right ec, ite_eq_right e, add_zero]
  · simp [cost, h]

end Mixed

section Cut
variable {d : Axis → Side}

theorem clock_zero (n : Side) (t : Fin n.val) : ZMod.finEquiv n.val t = 0 ↔ t.val = 0 := by
  rw [← map_zero (ZMod.finEquiv n.val), (ZMod.finEquiv n.val).injective.eq_iff]
  exact Fin.val_eq_zero_iff.symm

theorem cut_mixed (a : Axis) (k : Flat a) (U : FullField d G) :
    signedEnergy a k.val U =
      ∑ t, (spaceEnergy ((cutting d a U).1 t) +
        cost k t.val ((cutting d a U).1 t) ((cutting d a U).1 (finRotate _ t)) ((cutting d a U).2 t)) := by
  unfold signedEnergy stack
  rw [full_energy a U, ← Equiv.sum_comp (siteCut d a).symm
    (fun x => if x a = 0 ∧ x k.val = 0 then delta (G.price (loop U x a k.val)) else 0),
    Fintype.sum_prod_type]
  simp only [cost_delta, Finset.sum_add_distrib]
  rw [add_assoc]
  congr 2
  refine Finset.sum_congr rfl fun t _ => ?_
  change (∑ v : RowAt d a, if vertexAt d a t v a = 0 ∧ vertexAt d a t v k.val = 0 then
    delta (G.price (loop U (vertexAt d a t v) a k.val)) else 0) = _
  simp only [vertexAt_time, vertexAt_space, clock_zero, loop_price_swap U _ k.val a, mixed_price, atCost]
  congr!

theorem cut_transverse (a : Axis) (k l : Flat a) (U : FullField d G) :
    signedEnergy k.val l.val U =
      ∑ t, (signedEnergy k l ((cutting d a U).1 t) +
        priceAcross ((cutting d a U).1 t) ((cutting d a U).1 (finRotate _ t)) ((cutting d a U).2 t)) := by
  have corr : stack k.val l.val U = ∑ t, stack k l ((cutting d a U).1 t) := by
    unfold stack
    rw [← Equiv.sum_comp (siteCut d a).symm
      (fun x => if x k.val = 0 ∧ x l.val = 0 then delta (G.price (loop U x k.val l.val)) else 0),
      Fintype.sum_prod_type]
    refine Finset.sum_congr rfl fun t _ => ?_
    change (∑ v : RowAt d a, if vertexAt d a t v k.val = 0 ∧ vertexAt d a t v l.val = 0 then
      delta (G.price (loop U (vertexAt d a t v) k.val l.val)) else 0) = _
    simp only [vertexAt_space, transverse_price]
    congr!
  simp only [signedEnergy, corr, full_energy a U, Finset.sum_add_distrib]
  ring

theorem sew_cont (d : Axis → Side) (a : Axis) (G : Gauge) :
    Continuous (sewing d a (G := G)) := by
  refine continuous_pi fun p => ?_
  unfold sewing
  by_cases h : p.2 = a
  · simp only [dite_eq_left h]
    fun_prop
  · simp only [dite_eq_right h]
    fun_prop

theorem cut_integral (d : Axis → Side) (a : Axis) (β : ℝ)
    (E : FullField d G → ℝ) (F : SliceFields d a G → ℝ)
    (h : Continuous E) (e : ∀ U, E U = F (cutting d a U)) :
    (∫ U, ((Real.exp (-β * E U) : ℝ) : ℂ) ∂fullLaw d G) =
    ∫ X, (∫ u, ((Real.exp (-β * F (X,u)) : ℝ) : ℂ)
      ∂Measure.pi (fun _ => vertexLaw (lengths d a) G))
      ∂Measure.pi (fun _ => linksLaw (lengths d a) G) := by
  have cf : Continuous F := by
    have eq : F = E ∘ sewing d a := by
      funext p
      rw [comp_apply, e]
      exact congrArg F ((fieldCut d a G).apply_symm_apply p).symm
    rw [eq]
    exact h.comp (sew_cont d a G)
  let W := fun p => ((Real.exp (-β * F p) : ℝ) : ℂ)
  have hc : Continuous W := Complex.continuous_ofReal.comp (Real.continuous_exp.comp (cf.const_mul _))
  have hi := hc.integrable_of_hasCompactSupport (μ := cutLaw d a G) (HasCompactSupport.of_compactSpace _)
  have m := cut_volume d a G
  have pull := integral_map (f := W) m.aemeasurable (by rw [m.map_eq]; exact hi.aestronglyMeasurable)
  rw [m.map_eq] at pull
  calc
    _ = ∫ U, W (cutting d a U) ∂fullLaw d G := by simp only [W, e]
    _ = ∫ p, W p ∂cutLaw d a G := pull.symm
    _ = _ := integral_prod _ hi

theorem signed_axis (d : Axis → Side) (a : Axis) (k : Flat a) (G : Gauge) (β : ℝ) :
    signedBox d G β a k.val = vortex (G := G) k (lengths d a) β (d a).val :=
  cut_integral d a β _ (fun p => ∑ t, (spaceEnergy (p.1 t) +
    cost k t.val (p.1 t) (p.1 (finRotate _ t)) (p.2 t)))
    (signed_cont a k.val d G) (cut_mixed a k)

end Cut
#print axioms cost_delta
#print axioms cut_mixed
#print axioms cut_transverse
#print axioms cut_integral
#print axioms signed_axis
end YM.GraphWilson.Seam
end
