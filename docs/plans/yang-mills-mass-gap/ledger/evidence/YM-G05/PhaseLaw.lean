import YangMills.Phases

set_option autoImplicit false
noncomputable section
open MeasureTheory
namespace YangMills
variable {g : GaugeGroup}

/-- Properties of the public character space and its actual probability law. -/
def SinglePhase {family : WilsonFamily g} (T : Hierarchy family) : Prop :=
  Subsingleton T.Character ∧ T.phaseMeasure = Measure.dirac T.selected

/-- A probability on an inhabited subsingleton is the point mass at its given point. -/
theorem dirac_of_single_phase {X : Type*} [MeasurableSpace X] [Subsingleton X]
    (μ : Measure X) [IsProbabilityMeasure μ] (x : X) : μ = Measure.dirac x := by
  ext s hs
  by_cases hx : x ∈ s
  · have hall : s = Set.univ := Set.eq_univ_of_forall (fun y => (Subsingleton.elim x y) ▸ hx)
    simp [hall]
  · have hnone : s = ∅ := Set.eq_empty_iff_forall_notMem.mpr
      (fun y hy => hx ((Subsingleton.elim y x) ▸ hy))
    simp [hnone]

#print axioms dirac_of_single_phase
end YangMills
end
