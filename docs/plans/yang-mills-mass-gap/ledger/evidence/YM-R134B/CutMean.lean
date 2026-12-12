import MarkedCycle
import TranslateAction
import SquareLoop

/-!
Transport a marked pulse through the same product-Haar cut as the Wilson
partition function. The cut identifies its spatial plaquette with one
full-field plaquette at the first time.
-/
set_option autoImplicit false
set_option maxHeartbeats 1800000
noncomputable section
namespace YMR134B

open Set Function Filter Matrix MeasureTheory YM YM.Lattice YM.Slice YM.GraphWilson YM.TimeKernel
open scoped Topology BigOperators Classical ComplexOrder Matrix.Norms.Frobenius

namespace Cold
open YMR134S
variable {d : Axis → Side} {H : Gauge} {δ β : ℝ}

theorem cut_marked (a : Axis) (β : ℝ) (f : Observable (lengths d a) H) :
    insertion β (d a).val f =
      ∫ U : FullField d H, f.value ((cutting d a U).1 ⟨0,(d a).property⟩) *
        (density β U : ℂ) ∂fullLaw d H := by
  let z : Clock d a := ⟨0,(d a).property⟩
  let W := fun p : SliceFields d a H =>
    ((Real.exp (-β*∑ t, (spaceEnergy (p.1 t) +
      priceAcross (p.1 t) (p.1 (finRotate _ t)) (p.2 t))) : ℝ) : ℂ)
  let F := fun p : SliceFields d a H => f.value (p.1 z) * W p
  have cw : Continuous W := by
    unfold W spaceEnergy priceAcross
    apply Complex.continuous_ofReal.comp
    apply Real.continuous_exp.comp
    apply Continuous.const_mul
    apply continuous_finsetSum
    intro t _
    apply Continuous.add
    · apply continuous_finsetSum
      intro x _
      apply continuous_finsetSum
      intro i _
      apply continuous_finsetSum
      intro j _
      by_cases h : i < j <;> simp only [h,ite_true,ite_false] <;>
        first | exact continuous_const | unfold loop; fun_prop
    · fun_prop
  have cf : Continuous F := (f.cont.comp ((continuous_apply z).comp continuous_fst)).mul cw
  have hi := cf.integrable_of_hasCompactSupport (μ := cutLaw d a H) (HasCompactSupport.of_compactSpace _)
  have m := cut_volume d a H
  have pull := integral_map (f := F) m.aemeasurable
    (by rw [m.map_eq]; exact hi.aestronglyMeasurable)
  rw [m.map_eq] at pull
  refine (ordered_first β (T := (d a).val) (d a).property f).trans ?_
  calc
    _ = ∫ p, F p ∂cutLaw d a H := by
      rw [integral_prod _ hi]
      apply integral_congr_ae
      filter_upwards with X
      rw [cycle_weight]
      exact (integral_const_mul _ _).symm
    _ = ∫ U, F (cutting d a U) ∂fullLaw d H := pull
    _ = _ := by
      apply integral_congr_ae
      filter_upwards with U
      simp only [F, W, z, density, full_energy a U]

theorem cut_price (a : Axis) (H : Gauge) (β : ℝ) (p : Square (lengths d a)) :
    insertion β (d a).val (p.plaquette H) /
      graphPart (G := H) (lengths d a) β (d a).val =
      1 - (meanPrice H β (vertexAt d a ⟨0,(d a).property⟩ p.x) p.i.val p.j.val : ℂ) := by
  let z : Clock d a := ⟨0,(d a).property⟩
  let y := vertexAt d a z p.x
  have factor (U : FullField d H) :
      (p.plaquette H).value ((cutting d a U).1 z) * (density β U : ℂ) =
        ((density β U - markedCost β y p.i.val p.j.val U : ℝ) : ℂ) := by
    simp only [Square.plaquette,markedCost,y,transverse_price,
      Complex.ofReal_sub,Complex.ofReal_one,Complex.ofReal_mul]
    ring
  have hm : Integrable (markedCost β y p.i.val p.j.val) (fullLaw d H) :=
    (cost_cont H β y p.i.val p.j.val).integrable_of_hasCompactSupport
      (HasCompactSupport.of_compactSpace _)
  rw [cut_marked, ← box_axis, box_real]
  change (∫ U : FullField d H, (p.plaquette H).value ((cutting d a U).1 z) *
    (density β U : ℂ) ∂fullLaw d H) / (realBox d H β : ℂ) = _
  simp_rw [factor]
  rw [integral_complex_ofReal, integral_sub (density_integrable d H β) hm]
  change (((realBox d H β - numerator H β y p.i.val p.j.val : ℝ) : ℂ) /
    (realBox d H β : ℂ)) = 1 - ((numerator H β y p.i.val p.j.val / realBox d H β : ℝ) : ℂ)
  rw [Complex.ofReal_sub, Complex.ofReal_div, sub_div,
    div_self (Complex.ofReal_ne_zero.mpr (realBox_pos d H β).ne')]

theorem marked_bound (a : Axis) (H : Gauge) (p : Square (lengths d a))
    (hp : 0 < δ) (bp : 0 < β) :
    ‖1 - insertion β (d a).val (p.plaquette H) /
      graphPart (G := H) (lengths d a) β (d a).val‖ ≤ 16*δ + cost H δ / β := by
  rw [cut_price, sub_sub_cancel, Complex.norm_of_nonneg (price_nonneg _ _ _ _ _)]
  exact uniform_price H _ (fun e => p.distinct (Subtype.ext e)) hp bp

theorem unit_bound (H : Gauge) {n : ℕ} (hn : 0 < n) (p : Square (transverse n))
    (hp : 0 < δ) (bp : 0 < β) :
    ‖1 - unitMean β (p.plaquette H)‖ ≤ 16*δ + cost H δ / β := by
  let x := YMR134.rectangle 1 (2*n) (2*n) (2*n)
  let y := natDims (Function.update x 0 (2*n))
  have e : lengths y 0 = transverse n := by
    change lengths y 0 = lengths (natDims x) 0
    funext i
    apply Subtype.ext
    simp [y,lengths,natDims,i.property]
  have et : (y 0).val = 2*n := by
    change max 1 (Function.update x 0 (2*n) 0) = 2*n
    rw [Function.update_self,max_eq_right (show 1 ≤ 2*n by omega)]
  have h : ∀ q : Square (lengths y 0), ‖1 - insertion β (y 0).val (q.plaquette H) /
      graphPart (G := H) (lengths y 0) β (y 0).val‖ ≤ 16*δ + cost H δ / β :=
    fun q => marked_bound (d := y) 0 H q hp bp
  rw [et,e] at h
  exact h p

#print axioms cut_marked
#print axioms cut_price
#print axioms marked_bound
#print axioms unit_bound
end Cold
end YMR134B
end
