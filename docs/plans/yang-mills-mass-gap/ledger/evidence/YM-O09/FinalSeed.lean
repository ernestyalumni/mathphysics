import FinalBand
import WilsonSeedBand

/-!
# The short-side seed applied to the original construction

The seed-to-band theorem of `WilsonSeedBand`, with its regularity, order and attachment
hypotheses discharged by the original record `Spec.Final`.
-/
set_option autoImplicit false
noncomputable section
namespace YM.EveryPhase
open Function Set Filter MeasureTheory Measure Boundary Probe Spec Next.BOUNDARY
open Spectral OS Extraction.Banks GraphWilson
open scoped NNReal InnerProductSpace
variable {G : Gauge} {C : Family G} {f : Extraction.Order} {S : Table C.book}

/-- On the original family and order, dyadic periods and the short-side seed at physical
length `L` empty the band `0 < E ≤ b` of the reconstructed Wightman theory for every
`b < log(45/44)/L`. -/
theorem final_band_from_wilson_seed (F : Spec.Final C f S) {L : ℕ} (hL : 0<L)
    (shape : DyadicPeriods C f L) (seed : SeedAtScale C f L)
    (b : ℝ) (hb : (44/45:ℝ)<Real.exp (-(L:ℝ)*b)) :
    F.action.momentum.region (energyBand b)=0 :=
  final_band_from_rectangles F L (rectangles_from_seed C f timeAxis hL shape seed) b hb

#print axioms final_band_from_wilson_seed
end YM.EveryPhase
end
