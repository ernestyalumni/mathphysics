import SingleOpen

set_option autoImplicit false
noncomputable section
namespace YM.GraphWilson
open Set Function Filter Lattice Extraction YMFormal
open scoped Topology BigOperators Classical
variable {G : Gauge}

/-- The dressing can be chosen independently for each regulator. -/
def OpenAtScale (C : Family G) (order : Extraction.Order) (a : Axis) (L : ℕ) (hL : 0<L) : Prop :=
  ∃ᶠ i : ℕ × ℕ in order.fuse,
    let β := C.beta i.1 i.2
    let t := L*(C.S.denominator i.1).val
    0≤β ∧ ∃ s,Real.exp (-(1/90:ℝ))≤openRatio G a β s t (Nat.mul_pos hL (C.S.denominator i.1).property)

theorem seed_from_open (C : Family G) (order : Extraction.Order) (a : Axis) {L : ℕ} (hL : 0<L)
    (openTest : OpenAtScale C order a L hL) : SeedAtScale C order L := by
  apply openTest.mono
  rintro i ⟨bp,s,hs⟩
  exact ⟨bp,single_open_seed G a bp (Nat.mul_pos hL (C.S.denominator i.1).property) s hs⟩

#print axioms seed_from_open
end YM.GraphWilson
namespace YM.EveryPhase
open Function Set Filter MeasureTheory Measure Boundary Probe Spec Next.BOUNDARY
open Spectral OS Extraction.Banks GraphWilson
open scoped NNReal InnerProductSpace
variable {G : Gauge} {F : Family G} {U : Table F.book} {X : Wightman U}
    {R : U.Rotation} {W : Surface U} {s : U.RealSpin}

theorem boundary_band_from_one_open_ratio {B : Table F.book} (C : Chamber B timeAxis)
    {P : Spread C} (res : P.Resolution) (out : res.Out) (ens : res.X → Table F.book)
    (receives : ∀ i, res.receives (ens i) i) (basic : B.Basic) (sm : B.Smooth) (hom : B.Homogeneous)
    (i : res.X) (D : Chamber (ens i) timeAxis) (K : X.operators.H →L[ℂ] D.H)
    (att : Attachment X D K) (core : FieldCore W R s X)
    (order : Extraction.Order) (ord : order.Ordered F B) (makes : F.Makes)
    {L : ℕ} (hL : 0<L) (shape : DyadicPeriods F order L) (a : Axis) (test : OpenAtScale F order a L hL)
    (b : ℝ) (hb : (44/45:ℝ)<Real.exp (-(L:ℝ)*b)) :
    X.momentum.region (energyBand b)=0 :=
  boundary_band_from_wilson_seed C res out ens receives basic sm hom i D K att core order ord makes
    hL shape (seed_from_open F order a hL test) b hb

#print axioms boundary_band_from_one_open_ratio
end YM.EveryPhase
end
