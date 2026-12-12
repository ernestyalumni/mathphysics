import PinTrace

/-!
An equivariant choice of labeled quadratures on a compact space with a
continuous free involution. The two labels in an orbit have equal mass
by the symmetry of the measure. Zero masses and repeated tags are allowed.
-/
set_option autoImplicit false
noncomputable section
namespace YM.Analysis.OrbitQuad

open Function Filter Set MeasureTheory TimeKernel
open scoped Topology Classical

variable {X : Type*} [MeasurableSpace X] (c : X → X)

structure Selector where
  side : X → Bool
  meas : Measurable side
  flip : ∀ x, side (c x) = !(side x)

section Compact
variable [MetricSpace X] [BorelSpace X] [CompactSpace X] [Nonempty X]

/-- One finite measurable partition separates each point from its mate.
Only this auxiliary partition is used to orient the pairs. -/
theorem separating (hc : Continuous c) (hf : ∀ x, c x ≠ x) :
    ∃ B : Quad X, ∀ x, B.slice x ≠ B.slice (c x) := by
  obtain ⟨y, _, hy⟩ := isCompact_univ.exists_isMinOn univ_nonempty (continuous_id.dist hc).continuousOn
  have hy0 : 0 < dist y (c y) := dist_pos.mpr (hf y).symm
  obtain ⟨B, hB⟩ := Quad.refine_ (X := X) (dist y (c y) / 2) (by positivity)
  refine ⟨B, fun x h => ?_⟩
  have hmap : B.map x = B.map (c x) := congrArg B.tag h
  have hl : dist y (c y) ≤ dist x (c x) := hy (mem_univ x)
  have ht := dist_triangle x (B.map x) (c x)
  rw [dist_comm (B.map x) (c x), hmap] at ht
  have hx := hB x
  rw [hmap] at hx
  linarith [hB (c x)]

def orient (hc : Continuous c) (hi : Involutive c) (hf : ∀ x, c x ≠ x) :
    Selector c := by
  let B := (separating c hc hf).choose
  have hB : ∀ x, B.slice x ≠ B.slice (c x) := (separating c hc hf).choose_spec
  let cmp : Fin B.size × Fin B.size → Bool := fun p => decide (p.1 < p.2)
  refine ⟨fun x => cmp (B.slice x, B.slice (c x)),
    (measurable_of_finite cmp).comp (B.cuts.prodMk (B.cuts.comp hc.measurable)), ?_⟩
  intro x
  simp only [cmp, hi x]
  rcases lt_or_gt_of_ne (hB x) with h|h <;> simp [h, h.not_gt]

end Compact

variable {c} (s : Selector c)

abbrev Pair (Q : Quad X) := Fin Q.size × Bool

def relabel (Q : Quad X) := Fintype.equivFin (Pair Q)

def mate (Q : Quad X) (i : Fin (Fintype.card (Pair Q))) :=
  relabel Q (((relabel Q).symm i).1, !((relabel Q).symm i).2)

theorem mate_pair (Q : Quad X) (b : Pair Q) :
    mate Q (relabel Q b) = relabel Q (b.1, !b.2) := by simp [mate]

theorem mate_inv (Q : Quad X) : Involutive (mate Q) := by
  intro i
  obtain ⟨b, rfl⟩ := (relabel Q).surjective i
  simp [mate_pair]

theorem mate_free (Q : Quad X) (i) : mate Q i ≠ i := by
  obtain ⟨⟨i,b⟩, rfl⟩ := (relabel Q).surjective i
  cases b <;> simp [mate_pair]

variable (hm : Measurable c)

def reprPt (x : X) := if s.side x then x else c x

theorem repr_invariant (hi : Involutive c) (x : X) : reprPt s (c x) = reprPt s x := by
  cases h : s.side x <;> simp [reprPt, s.flip, h, hi x]

def paired (Q : Quad X) (hm : Measurable c) : Quad X where
  size := Fintype.card (Pair Q)
  slice := fun x => relabel Q (Q.slice (reprPt s x), s.side x)
  tag := fun i =>
    let p := (relabel Q).symm i
    if p.2 then Q.tag p.1 else c (Q.tag p.1)
  cuts := by
    have hr : Measurable (reprPt s) :=
      Measurable.ite (s.meas (measurableSet_singleton true)) measurable_id hm
    exact (measurable_of_finite (relabel Q)).comp ((Q.cuts.comp hr).prodMk s.meas)

theorem slice_flip (hi : Involutive c) (Q : Quad X) (x : X) :
    (paired s Q hm).slice (c x) = mate Q ((paired s Q hm).slice x) := by
  simp only [paired, repr_invariant s hi, s.flip, mate_pair]

theorem tag_flip (hi : Involutive c) (Q : Quad X) (i : Fin (paired s Q hm).size) :
    (paired s Q hm).tag (mate Q i) = c ((paired s Q hm).tag i) := by
  obtain ⟨⟨i,b⟩, rfl⟩ := (relabel Q).surjective i
  cases b <;> simp [paired, mate_pair, hi _]

theorem tile_flip (hi : Involutive c) (Q : Quad X) (i : Fin (paired s Q hm).size) :
    (paired s Q hm).tile (mate Q i) = c ⁻¹' (paired s Q hm).tile i := by
  ext x
  change (paired s Q hm).slice x = mate Q i ↔ (paired s Q hm).slice (c x) = i
  rw [slice_flip s hm hi Q x]
  exact ⟨fun h => (congrArg (mate Q) h).trans (mate_inv Q i),
    fun h => (mate_inv Q _).symm.trans (congrArg (mate Q) h)⟩

theorem same_mass {μ : Measure X} (hi : Involutive c) (hp : MeasurePreserving c μ μ)
    (Q : Quad X) (i : Fin (paired s Q hm).size) :
    (paired s Q hm).mass μ (mate Q i) = (paired s Q hm).mass μ i := by
  simp only [Quad.mass, measureReal_def, tile_flip s hm hi]
  rw [hp.measure_preimage ((paired s Q hm).tile_meas i).nullMeasurableSet]

variable [MetricSpace X] [BorelSpace X] [CompactSpace X]

theorem converges (hc : Continuous c) (hi : Involutive c) (x : X) :
    Tendsto (fun n => (paired s (Quad.shrink X n) hm).map x) atTop (𝓝 x) := by
  cases h : s.side x
  · simpa only [Quad.map, paired, reprPt, h, Bool.false_eq_true, ↓reduceIte,
      Equiv.symm_apply_apply, Function.comp_def, hi x] using
      (hc.tendsto (c x)).comp (Quad.along (c x))
  · simpa only [Quad.map, paired, reprPt, h, ↓reduceIte, Equiv.symm_apply_apply] using
      Quad.along x

#print axioms orient
#print axioms same_mass
#print axioms converges
end YM.Analysis.OrbitQuad
end
