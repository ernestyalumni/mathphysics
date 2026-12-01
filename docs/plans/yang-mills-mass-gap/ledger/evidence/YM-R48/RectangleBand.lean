import SelectedRows
import SmearedBand

set_option autoImplicit false
set_option format.width 200
noncomputable section
namespace YM.Extraction.Banks
open Set Filter Function MeasureTheory Lattice Wilson Slice Matrix Word
open YM.Independent.FiniteTransfer
open scoped Topology BigOperators Classical NNReal
variable {G : Gauge} {a : Axis} (C : Family G)

theorem support_vac (S : Table C.book) (c : Table.PastTest C.book a →₀ ℂ) :
    (∑ u : c.support, c u.val*mixedMean C u.val S)=OS.Chamber.sourceVac (S:=S) c := by
  exact Finset.sum_coe_sort c.support (fun u => c u*mixedMean C u S)

theorem support_heat (S : Table C.book) (c : Table.PastTest C.book a →₀ ℂ) (s : ℕ) :
    (∑ u : c.support, ∑ v : c.support, star (c u.val)*c v.val*mixedPair C S u.val v.val s) =
      OS.Chamber.sourceHeat (S:=S) (s:ℝ≥0) c := by
  rw [Finset.sum_comm,OS.Chamber.sourceHeat]
  simp only [Finsupp.sum,Finset.mul_sum]
  rw [←Finset.sum_coe_sort c.support]
  apply Finset.sum_congr rfl
  intro v _
  rw [←Finset.sum_coe_sort c.support]
  apply Finset.sum_congr rfl
  intro u _
  rw [mixedPair,shifted_pair]
  ring

theorem source_gap_from_rectangles (order : Order) (L : ℕ) (seed : RectanglesAtScale C order a L)
    (H : C.Makes) (S : Table C.book) (ord : order.Ordered C S) (sym : S.Symmetric) (sm : S.Smooth)
    (c : Table.PastTest C.book a →₀ ℂ) :
    (OS.Chamber.sourceHeat (S:=S) ((L:ℝ≥0)+L) c).re-‖OS.Chamber.sourceVac (S:=S) c‖^2 ≤
      (44/45:ℝ)^2*((OS.Chamber.sourceHeat (S:=S) 0 c).re-‖OS.Chamber.sourceVac (S:=S) c‖^2) := by
  let f := fun u : c.support => u.val
  obtain ⟨B,J,r⟩ := selected_rows C order L seed H S ord sym sm f
  have h := limit_from_rows _ _ B J _ r (fun u : c.support => c u)
  simp only [ite_true,Bool.false_eq_true,ite_false,f] at h
  rw [support_heat,support_heat,support_vac] at h
  simpa only [Nat.cast_mul,Nat.cast_ofNat,two_mul,Nat.cast_add,Nat.cast_zero] using h

#print axioms support_vac
#print axioms support_heat
#print axioms source_gap_from_rectangles
end YM.Extraction.Banks
namespace YM.EveryPhase
open Function Set Filter MeasureTheory Measure Boundary Probe Spec Next.BOUNDARY
open Spectral OS Extraction.Banks
open scoped NNReal InnerProductSpace
variable {G : Gauge} {F : Family G} {U : Table F.book} {X : Wightman U}
    {R : U.Rotation} {W : Surface U} {s : U.RealSpin}

/-- Every physical input below the existing hierarchy and attachment hypotheses
is a scalar ratio of normalized Wilson partition functions. -/
theorem boundary_band_from_rectangles {B : Table F.book} (C : Chamber B timeAxis)
    {P : Spread C} (res : P.Resolution) (out : res.Out) (ens : res.X → Table F.book)
    (receives : ∀ i, res.receives (ens i) i) (basic : B.Basic) (sm : B.Smooth) (hom : B.Homogeneous)
    (i : res.X) (D : Chamber (ens i) timeAxis) (K : X.operators.H →L[ℂ] D.H)
    (att : Attachment X D K) (core : FieldCore W R s X)
    (order : Extraction.Order) (ord : order.Ordered F B) (makes : F.Makes)
    (L : ℕ) (seed : RectanglesAtScale F order timeAxis L)
    (b : ℝ) (hb : (44/45:ℝ)<Real.exp (-(L:ℝ)*b)) :
    X.momentum.region (energyBand b)=0 := by
  apply boundary_band_from_source_integrals C res out ens receives basic sm hom i D K att core (L:ℝ≥0) (44/45) b
    (by norm_num) (by norm_num) (by simpa using hb)
  exact source_gap_from_rectangles F order L seed makes B ord basic.toSymmetric sm

#print axioms boundary_band_from_rectangles
end YM.EveryPhase
end
