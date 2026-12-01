import WilsonDyadic
import RectangleBand

set_option autoImplicit false
noncomputable section
namespace YM.GraphWilson
open Set Function Filter Lattice Slice YMFormal Extraction Extraction.Banks
open scoped Topology BigOperators Classical
variable {G : Gauge}

def SeedAtScale (C : Family G) (order : Extraction.Order) (L : ℕ) : Prop :=
  ∃ᶠ i : ℕ × ℕ in order.fuse,
    let β := C.beta i.1 i.2
    let b := L*(C.S.denominator i.1).val
    0≤β ∧ ∀ a,shortCost (logBox G β) b a≤1/45

def DyadicPeriods (C : Family G) (order : Extraction.Order) (L : ℕ) : Prop :=
  ∃ j : ℕ → ℕ, Tendsto j atTop atTop ∧
    ∀ᶠ k : ℕ in atTop, (C.S.period (order.per k)).val=2*2^(j k)*L

theorem allowance_vanishes : Tendsto (fun j : ℕ => (3*allowance j)^2) atTop (𝓝 0) := by
  have h : Tendsto (fun j : ℕ => (44/45:ℝ)^(2^j)) atTop (𝓝 0) :=
    (tendsto_pow_atTop_nhds_zero_of_lt_one (by norm_num : (0:ℝ)≤44/45) (by norm_num)).comp
      (tendsto_pow_atTop_atTop_of_one_lt (by norm_num : 1<(2:ℕ)))
  simpa only [allowance,zero_div,mul_zero,zero_pow (by decide : 2≠0)] using (((h.div_const 44).const_mul 3).pow 2)

theorem rectangles_from_seed (C : Family G) (order : Extraction.Order) (a : Axis) {L : ℕ} (hL : 0<L)
    (shape : DyadicPeriods C order L) (seed : SeedAtScale C order L) :
    RectanglesAtScale C order a L := by
  obtain ⟨J,diverges,period⟩ := shape
  intro δ hδ
  have small : ∀ᶠ k : ℕ in atTop,(3*allowance (J k))^2≤δ :=
    ((allowance_vanishes.comp diverges).eventually (ge_mem_nhds hδ))
  have dims : ∀ᶠ i : ℕ × ℕ in order.fuse, ∃ j : ℕ,
      2*(2^j*(L*(C.S.denominator i.1).val))=(C.side i.1 i.2).val ∧ (3*allowance j)^2≤δ := by
    change ∀ᶠ i : ℕ × ℕ in Filter.map _ (atTop.curry atTop), _
    rw [Filter.eventually_map,Filter.eventually_curry_iff]
    filter_upwards [period,small] with k hp hs
    apply Eventually.of_forall
    intro m
    refine ⟨J k,?_,hs⟩
    change 2*(2^(J k)*(L*(C.S.denominator (order.mesh m)).val))=
      (C.S.period (order.per k)).val*(C.S.denominator (order.mesh m)).val
    rw [hp]
    ring
  apply (seed.and_eventually dims).mono
  rintro i ⟨⟨bp,sp⟩,⟨j,eq,sm⟩⟩
  exact ⟨bp,j,eq,sm,seed_original_ratio G bp (Nat.mul_pos hL (C.S.denominator i.1).property) sp j eq a⟩

#print axioms allowance_vanishes
#print axioms rectangles_from_seed
end YM.GraphWilson
namespace YM.EveryPhase
open Function Set Filter MeasureTheory Measure Boundary Probe Spec Next.BOUNDARY
open Spectral OS Extraction.Banks GraphWilson
open scoped NNReal InnerProductSpace
variable {G : Gauge} {F : Family G} {U : Table F.book} {X : Wightman U}
    {R : U.Rotation} {W : Surface U} {s : U.RealSpin}

theorem boundary_band_from_wilson_seed {B : Table F.book} (C : Chamber B timeAxis)
    {P : Spread C} (res : P.Resolution) (out : res.Out) (ens : res.X → Table F.book)
    (receives : ∀ i, res.receives (ens i) i) (basic : B.Basic) (sm : B.Smooth) (hom : B.Homogeneous)
    (i : res.X) (D : Chamber (ens i) timeAxis) (K : X.operators.H →L[ℂ] D.H)
    (att : Attachment X D K) (core : FieldCore W R s X)
    (order : Extraction.Order) (ord : order.Ordered F B) (makes : F.Makes)
    {L : ℕ} (hL : 0<L) (shape : DyadicPeriods F order L) (seed : SeedAtScale F order L)
    (b : ℝ) (hb : (44/45:ℝ)<Real.exp (-(L:ℝ)*b)) :
    X.momentum.region (energyBand b)=0 :=
  boundary_band_from_rectangles C res out ens receives basic sm hom i D K att core order ord makes
    L (rectangles_from_seed F order timeAxis hL shape seed) b hb

#print axioms boundary_band_from_wilson_seed
end YM.EveryPhase
end
