import Compound

set_option autoImplicit false
noncomputable section
namespace YM.Extraction.Banks
open Function Set Filter MeasureTheory Lattice Wilson Cells Table.Pairing
open scoped Topology BigOperators Classical NNReal
variable {G : Gauge} (C : Family G) {a : Axis}

def compoundField (f g : Table.PastTest C.book a) (s k N p : ℕ)
    (U : Config G (C.side N p)) : ℂ :=
  let V := translate (wrap (C.side N p) (timeCover C.S N k a)) U
  star (stem C f N p ((plane C N p a).pullC G V)) *
    stem C g N p (translate (wrap (C.side N p) (timeCover C.S N s a)) V)

private lemma fits (order : Order) {n : ℕ} (f : Test n) :
    ∀ᶠ i : ℕ × ℕ in order.fuse, suitable C.S i.2 f := by
  rw [Order.fused,Order.late]
  filter_upwards [order.per.cofinal.eventually (reading C.S f)] with p h
  exact Eventually.of_forall fun _ => h

/-- Select one integer physical translation before choosing the meshes or volumes.
The relocated doubled source is itself a genuine pinned smooth positive-time source. -/
theorem compound_admitted (H : C.Makes) (order : Order) (f g : Table.PastTest C.book a)
    (s : ℕ) : ∀ᶠ k : ℕ in atTop, ∃ R : Table.PastTest C.book a,
    ∀ᶠ i : ℕ × ℕ in order.fuse, stem C R i.1 i.2 = compoundField C f g s k i.1 i.2 := by
  let g' := forwardTest g (s:ℝ≥0)
  let h := withOther f g'
  filter_upwards [eventual_room h a] with k hk
  let v := tied f.v g'.v a
  let R := raised v h a k hk
  refine ⟨R,?_⟩
  filter_upwards [fits C order h, fits C order (translatedTest h a k),
    fits C order f.f, Order.witnesses (C := C) f.v order,
    stem_time_shift_eventually C g s order] with i h0 h1 hf hw shift
  funext U
  rw [show stem C R i.1 i.2 U = _ from raised_is_translate C v h k i.1 i.2 hk h0 h1 U]
  rw [show marked C v h i.1 i.2 = _ from funext (marked_pair C H f g' i.1 i.2 hw hf)]
  unfold compoundField
  rw [show stem C g' i.1 i.2 = _ from funext shift]

/-- A reflected separated copy of the actual whole compound has finite ordered
limit, without assuming a uniform bound on any microscopic source norm. -/
theorem reflected_compound_limit (H : C.Makes) (order : Order) (S : Table C.book)
    (ord : order.Ordered C S) (sym : S.Symmetric) (sm : S.Smooth)
    (f g : Table.PastTest C.book a) (s : ℕ) :
    ∀ᶠ k : ℕ in atTop, ∃ R : Table.PastTest C.book a,
    Tendsto (fun i : ℕ × ℕ =>
      form (C.beta i.1 i.2) (plane C i.1 i.2 a)
        (compoundField C f g s k i.1 i.2) (compoundField C f g s k i.1 i.2)) order.fuse
      (𝓝 (∫ z, S.smeared a R R z)) := by
  filter_upwards [compound_admitted C H order f g s] with k hk
  obtain ⟨R,eq⟩ := hk
  refine ⟨R,?_⟩
  have lim := Order.along (ord.reads _ (tied R.v R.v a) (withOther R R))
  rw [at_integral S sym sm R R] at lim
  apply lim.congr'
  filter_upwards [eq, fits C order R.f, Order.witnesses (C := C) R.v order] with i he hs hw
  simpa only [← he] using (at_cut C R R hw hs H)

#print axioms compound_admitted
#print axioms reflected_compound_limit
end YM.Extraction.Banks
end
