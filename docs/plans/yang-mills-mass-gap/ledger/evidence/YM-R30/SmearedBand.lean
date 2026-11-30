import BoundaryGap
import SmearedWords

set_option autoImplicit false
noncomputable section
namespace YM.EveryPhase
open Function Set Filter MeasureTheory Measure Boundary Probe Spec Next.BOUNDARY
open Spectral OS
open scoped NNReal InnerProductSpace
variable {G : Gauge} {F : Family G} {U : Table F.book} {X : Wightman U}
    {R : U.Rotation} {W : Surface U} {s : U.RealSpin}

/-- The input consists solely of scalar integrals of arbitrary finite combinations
of strictly positive smooth sources against the original mixed Euclidean table. -/
theorem boundary_band_from_source_integrals {B : Table F.book} (C : Chamber B timeAxis)
    {P : Spread C} (res : P.Resolution) (out : res.Out) (ens : res.X → Table F.book)
    (receives : ∀ i, res.receives (ens i) i) (basic : B.Basic) (sm : B.Smooth) (hom : B.Homogeneous)
    (i : res.X) (D : Chamber (ens i) timeAxis) (K : X.operators.H →L[ℂ] D.H)
    (att : Attachment X D K) (core : FieldCore W R s X)
    (t : ℝ≥0) (q b : ℝ) (hq : 0 ≤ q) (h1 : q < 1) (hb : q < Real.exp (-(t:ℝ)*b))
    (bound : ∀ c : Table.PastTest F.book timeAxis →₀ ℂ,
      (Chamber.sourceHeat (S := B) (t+t) c).re - ‖Chamber.sourceVac (S := B) c‖^2 ≤
        q^2*((Chamber.sourceHeat (S := B) 0 c).re - ‖Chamber.sourceVac (S := B) c‖^2)) :
    X.momentum.region (energyBand b) = 0 :=
  boundary_band_from_mixed_words C res out ens receives basic hom i D K att core t q b hq h1 hb
    (fun z => C.centered_from_source_integrals basic.toSymmetric sm (t+t) (q^2) bound (C.GNS.stems z))

#print axioms boundary_band_from_source_integrals
end YM.EveryPhase
