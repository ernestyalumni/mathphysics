import RectangleBand
import YM.EveryPhase.Pack

/-!
# The rectangle premise applied to the original construction

`Spec.Final C f S` is the original development's record of one Wilson family, one extraction
order and one limiting table, with the phase selection and the reconstructed Wightman theory.
`EveryPhase.Almanac F` attaches a Wightman theory to every character of its phase resolution,
and `EveryPhase.almanac` proves that one exists. Every hypothesis of
`boundary_band_from_rectangles` other than the rectangle premise is a field of these records.
-/
set_option autoImplicit false
noncomputable section
namespace YM.EveryPhase
open Function Set Filter MeasureTheory Measure Boundary Probe Spec Next.BOUNDARY
open Spectral OS Extraction.Banks
open scoped NNReal InnerProductSpace
variable {G : Gauge} {C : Family G} {f : Extraction.Order} {S : Table C.book}

/-- For every character of the original phase resolution, the rectangle premise on the original
family and order empties the energy band of the Wightman theory attached to that character. -/
theorem almanac_band_from_rectangles (F : Spec.Final C f S) (A : Almanac F) (i : F.α.space.X)
    (L : ℕ) (seed : RectanglesAtScale C f timeAxis L)
    (b : ℝ) (hb : (44/45:ℝ)<Real.exp (-(L:ℝ)*b)) :
    (A.actors i).momentum.region (energyBand b)=0 :=
  boundary_band_from_rectangles F.α.room F.α.space F.phase.phase.decomposition F.α.ensemble
    F.phase.phase.chosen F.room.kernel.laws F.room.kernel.smooth F.room.kernel.translations
    i (A.chambers i) (A.J i) (A.links i) (A.cores i) f F.room.ordered F.room.cutoff L seed b hb

/-- The same conclusion for the Wightman theory `F.action` that the original construction
reconstructs at its selected character. No hypothesis remains besides the rectangle premise. -/
theorem final_band_from_rectangles (F : Spec.Final C f S)
    (L : ℕ) (seed : RectanglesAtScale C f timeAxis L)
    (b : ℝ) (hb : (44/45:ℝ)<Real.exp (-(L:ℝ)*b)) :
    F.action.momentum.region (energyBand b)=0 := by
  obtain ⟨A⟩ := almanac F
  have h := almanac_band_from_rectangles F A F.α.atPoint L seed b hb
  rwa [A.baseR] at h

#print axioms almanac_band_from_rectangles
#print axioms final_band_from_rectangles
end YM.EveryPhase
end
