import PhaseLaw
import FinalSeed
import YangMills.WilsonProof.Hierarchy

/-! Conditional phase collapse in the November Wilson hierarchy. -/
set_option autoImplicit false
noncomputable section

open MeasureTheory
open scoped NNReal

namespace YangMills
variable {g : GaugeGroup} {C : YM.Family g.core} {f : YM.Extraction.Order} {S : YM.Table C.book}

/-- The scalar-centered mixed heat estimate in the rectangle proof forces a single phase. -/
theorem singlePhase_of_ordered_rectangles (F : YM.Spec.Final C f S)
    (Q : YM.OPE.Orbits.Reader F.sector.derivatives F.sector.turns F.room.kernel.spin)
    (o : YM.Extraction.Order) (ordered : o.Ordered C S)
    (L : ℕ) (rect : YM.Extraction.Banks.RectanglesAtScale C o timeAxis L) :
    SinglePhase (hierarchy F Q) := by
  have source := YM.Extraction.Banks.source_gap_from_rectangles C o L rect
    F.room.cutoff S ordered F.room.kernel.laws.toSymmetric F.room.kernel.smooth
  have one := F.α.room.cutoff_unique_heat F.room.kernel.laws (L : ℝ≥0) (44/45)
    (by norm_num) (by norm_num)
    (fun z => F.α.room.centered_from_source_integrals F.room.kernel.laws.toSymmetric
      F.room.kernel.smooth ((L : ℝ≥0) + L) ((44/45 : ℝ)^2) source (F.α.room.GNS.stems z))
  letI := F.α.space.spectrum_subsingleton F.phase.phase.decomposition one
  letI := F.phase.phase.decomposition.normalized
  exact ⟨inferInstanceAs (Subsingleton F.α.space.X), dirac_of_single_phase F.α.space.μ F.α.atPoint⟩

theorem singlePhase_of_rectangles (F : YM.Spec.Final C f S)
    (Q : YM.OPE.Orbits.Reader F.sector.derivatives F.sector.turns F.room.kernel.spin)
    (L : ℕ) (rect : YM.Extraction.Banks.RectanglesAtScale C f timeAxis L) :
    SinglePhase (hierarchy F Q) :=
  singlePhase_of_ordered_rectangles F Q f F.room.ordered L rect

theorem singlePhase_of_wilson_seed (F : YM.Spec.Final C f S)
    (Q : YM.OPE.Orbits.Reader F.sector.derivatives F.sector.turns F.room.kernel.spin)
    {L : ℕ} (hL : 0 < L) (shape : YM.GraphWilson.DyadicPeriods C f L)
    (seed : YM.GraphWilson.SeedAtScale C f L) : SinglePhase (hierarchy F Q) :=
  singlePhase_of_rectangles F Q L (YM.GraphWilson.rectangles_from_seed C f timeAxis hL shape seed)

#print axioms singlePhase_of_ordered_rectangles
#print axioms singlePhase_of_rectangles
#print axioms singlePhase_of_wilson_seed
end YangMills
end
