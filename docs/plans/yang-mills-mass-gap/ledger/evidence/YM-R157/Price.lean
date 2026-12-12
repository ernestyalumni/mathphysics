import Realization

set_option autoImplicit false
set_option maxHeartbeats 4000000

noncomputable section
namespace YMR157
open YM YM.GraphWilson YM.Lattice YM.Slice YMR134
open MeasureTheory Real Filter Set
open scoped Topology Classical Matrix.Norms.Frobenius

variable (d : Axis → Side) (G : Gauge)

abbrev action : FullField d G → ℝ := spaceEnergy (d := d) (G := G)

theorem continuous_action : Continuous (action d G) := by
  unfold action spaceEnergy
  apply continuous_finsetSum
  intro x _
  apply continuous_finsetSum
  intro i _
  apply continuous_finsetSum
  intro j _
  by_cases h : i < j <;> simp only [h, ite_true, ite_false] <;>
    first | exact continuous_const | unfold loop; fun_prop

/-- Integral with a real, parameter-independent mark and the original Haar reference. -/
def tilt (w : FullField d G → ℝ) (t : ℝ) :=
  ∫ U, exp (-t * action d G U) * w U ∂fullLaw d G

theorem tilt_deriv (w : FullField d G → ℝ) (hw : Continuous w) (t : ℝ) :
    HasDerivAt (tilt d G w) (-tilt d G (fun U => w U * action d G U) t) t := by
  let F := fun s U => exp (-s * action d G U) * w U
  let D := fun s U => -(exp (-s * action d G U) * (w U * action d G U))
  have hS := continuous_action d G
  have hf (s : ℝ) : Continuous (F s) := by unfold F; fun_prop
  have hd : Continuous (fun z : ℝ × FullField d G => D z.1 z.2) := by unfold D; fun_prop
  have hm : Continuous (D t) := by unfold D; fun_prop
  let I := Icc (t-1) (t+1)
  have hI : I ∈ 𝓝 t := Icc_mem_nhds (by linarith) (by linarith)
  have hc : IsCompact (I ×ˢ (univ : Set (FullField d G))) :=
    isCompact_Icc.prod isCompact_univ
  obtain ⟨C, hC⟩ := hc.exists_bound_of_continuousOn hd.continuousOn
  have bound : ∀ᵐ U ∂fullLaw d G, ∀ s ∈ I, ‖D s U‖ ≤ C :=
    ae_of_all _ fun U s hs => hC (s,U) ⟨hs, mem_univ _⟩
  have hdiff : ∀ᵐ U ∂fullLaw d G, ∀ s ∈ I, HasDerivAt (fun y => F y U) (D s U) s := by
    apply ae_of_all
    intro U s _
    have h := (((hasDerivAt_id' s).neg.mul_const (action d G U)).exp).mul_const (w U)
    convert h using 1
    simp only [D, Pi.neg_apply]
    ring
  have h := (hasDerivAt_integral_of_dominated_loc_of_deriv_le
    (μ := fullLaw d G) (F := F) (F' := D) (bound := fun _ => C) hI
    (Eventually.of_forall fun s => (hf s).aestronglyMeasurable)
    ((hf t).integrable_of_hasCompactSupport (HasCompactSupport.of_compactSpace _))
    hm.aestronglyMeasurable bound (integrable_const C) hdiff).2
  unfold tilt
  simpa only [F, D, integral_neg] using! h

/-- Total price under the normalized Wilson law. -/
def meanAction (t : ℝ) := tilt d G (action d G) t / realBox d G t

theorem box_deriv (t : ℝ) :
    HasDerivAt (realBox d G) (-tilt d G (action d G) t) t := by
  have h := tilt_deriv d G (fun _ => 1) continuous_const t
  have base : tilt d G (fun _ => 1) = realBox d G := by
    funext z
    simp only [tilt, realBox, action, mul_one]
  rw [base] at h
  simpa only [one_mul] using h

theorem continuous_meanAction : Continuous (meanAction d G) := by
  have ha : Continuous (tilt d G (action d G)) := continuous_iff_continuousAt.mpr fun t =>
    (tilt_deriv d G _ (continuous_action d G) t).continuousAt
  have hz : Continuous (realBox d G) := continuous_iff_continuousAt.mpr fun t =>
    (box_deriv d G t).continuousAt
  exact ha.div hz fun t => (realBox_pos d G t).ne'

theorem log_box_deriv (t : ℝ) :
    HasDerivAt (fun s => log (realBox d G s)) (-meanAction d G t) t := by
  simpa only [meanAction, neg_div] using (box_deriv d G t).log (realBox_pos d G t).ne'

#print axioms continuous_action
#print axioms tilt_deriv
#print axioms box_deriv
#print axioms continuous_meanAction
#print axioms log_box_deriv
end YMR157
end
