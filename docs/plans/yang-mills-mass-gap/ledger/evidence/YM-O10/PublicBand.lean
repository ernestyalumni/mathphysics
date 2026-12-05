import Solution.PhaseReconstruction
import FinalSeed

/-!
# The energy band of the public vacuum sectors

The November existence proof exposes, for every character of the limiting hierarchy, a public
Wightman theory `(phases F Q A valid).phaseTheory i`. Its energy-momentum projection is the
projection-valued measure `(A.actors i).momentum.region` of the internal theory attached to the
same character by the almanac `A`. The band statements of `FinalBand` and `FinalSeed` therefore
hold for the public theory of every vacuum sector.
-/
set_option autoImplicit false
noncomputable section
namespace YM.EveryPhase
open Function Set Filter MeasureTheory Measure Boundary Probe Spec Next.BOUNDARY
open Spectral OS Extraction.Banks GraphWilson
open scoped NNReal InnerProductSpace
variable {g : YangMills.GaugeGroup} {C : YM.Family g.core} {f : YM.Extraction.Order}
  {S : YM.Table C.book}

/-- Under the rectangle premise at physical length `L`, the public Wightman theory of every
vacuum sector has no spectrum in the band `0 < E ≤ b`, for every `b < log(45/44)/L` when `L > 0`
(for `L = 0` the premise is false). -/
theorem public_phase_band_from_rectangles (F : YM.Spec.Final C f S)
    (Q : YM.OPE.Orbits.Reader F.sector.derivatives F.sector.turns F.room.kernel.spin)
    (A : YM.EveryPhase.Almanac F) (valid : YM.EveryPhase.Completed F A) (i : F.α.space.X)
    (L : ℕ) (seed : RectanglesAtScale C f timeAxis L)
    (b : ℝ) (hb : (44/45:ℝ)<Real.exp (-(L:ℝ)*b)) :
    ((IssuedExistencePhase.VacuumReconstruction.phases F Q A valid).phaseTheory
        i).2.energyMomentum.projection (energyBand b)=0 :=
  almanac_band_from_rectangles F A i L seed b hb

/-- The same conclusion from dyadic periods and the short-side seed at physical length `L`. -/
theorem public_phase_band_from_wilson_seed (F : YM.Spec.Final C f S)
    (Q : YM.OPE.Orbits.Reader F.sector.derivatives F.sector.turns F.room.kernel.spin)
    (A : YM.EveryPhase.Almanac F) (valid : YM.EveryPhase.Completed F A) (i : F.α.space.X)
    {L : ℕ} (hL : 0<L) (shape : DyadicPeriods C f L) (seed : SeedAtScale C f L)
    (b : ℝ) (hb : (44/45:ℝ)<Real.exp (-(L:ℝ)*b)) :
    ((IssuedExistencePhase.VacuumReconstruction.phases F Q A valid).phaseTheory
        i).2.energyMomentum.projection (energyBand b)=0 :=
  public_phase_band_from_rectangles F Q A valid i L
    (rectangles_from_seed C f timeAxis hL shape seed) b hb

#print axioms public_phase_band_from_rectangles
#print axioms public_phase_band_from_wilson_seed
end YM.EveryPhase
end
