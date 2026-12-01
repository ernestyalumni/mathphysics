import AnyControl

set_option autoImplicit false
set_option format.width 200
noncomputable section
namespace YM.Extraction.Banks
open Set Filter Function MeasureTheory Lattice Wilson Slice Word
open scoped Topology BigOperators Classical NNReal
variable {G : Gauge} {a : Axis} (C : Family G)

abbrev MomentSlot (ι : Type*) := (ι × ι) × Bool
def slotTime {ι : Type*} (s : ℕ) (z : MomentSlot ι) := if z.2 then s else 0

def meanClose (S : Table C.book) (f : Table.PastTest C.book a) (ε : ℝ) (i : ℕ × ℕ)
    (D : Brick a G (C.side i.1 i.2)) (q : ℕ) :=
  dist (nativeMean (C.beta i.1 i.2) D ((C.side i.1 i.2).val-D.width) q)
    (∫ y, f.f y*S.expect (realize f.v y))<ε

def pairClose (S : Table C.book) (f g : Table.PastTest C.book a) (s : ℕ) (ε : ℝ)
    (i : ℕ × ℕ) (D E : Brick a G (C.side i.1 i.2)) (q : ℕ) :=
  let t := s*(C.S.denominator i.1).val
  dist (nativePair (C.beta i.1 i.2) D E t ((C.side i.1 i.2).val-(D.width+t+E.width)) q)
    (∫ z, S.smeared a f (forwardTest g (s:ℝ≥0)) z)<ε

/-- Each smooth word has one slab shared with every other word and both
physical shifts. All first, second, and reflected fourth moments share one q. -/
theorem joint_source_choices {ι : Type*} [Fintype ι]
    (H : C.Makes) (order : Order) (S : Table C.book) (ord : order.Ordered C S)
    (sym : S.Symmetric) (sm : S.Smooth) (f : ι → Table.PastTest C.book a) (s : ℕ) :
    ∀ᶠ d : ℕ in atTop, ∀ᶠ k : ℕ in atTop, ∃ R : MomentSlot ι → Table.PastTest C.book a,
      ∀ ε : ℝ, 0<ε → ∀ᶠ i : ℕ × ℕ in order.fuse,
        ∃ D : ι → Brick a G (C.side i.1 i.2),
          (∀ u, (D u).width=d*(C.S.denominator i.1).val ∧ stem C (f u) i.1 i.2=(D u).value 0) ∧
          ∀ᶠ q : ℕ in atTop, ∀ z : MomentSlot ι,
            meanClose C S (f z.1.1) ε i (D z.1.1) q ∧
            meanClose C S (f z.1.2) ε i (D z.1.2) q ∧
            pairClose C S (f z.1.1) (f z.1.2) (slotTime s z) ε i (D z.1.1) (D z.1.2) q ∧
            fourClose C S (R z) (slotTime s z) d k ε i (D z.1.1) (D z.1.2) q := by
  classical
  have widths := Filter.eventually_all.mpr (fun u : ι => stem_brick_common_width C order (f u))
  have pairs := Filter.eventually_all.mpr (fun z : MomentSlot ι =>
    nested_first_pair C H order S ord sym sm (f z.1.1) (f z.1.2) (slotTime s z))
  filter_upwards [widths,pairs] with d wd pd
  have fours := Filter.eventually_all.mpr (fun z : MomentSlot ι =>
    four_any C H order S ord sym sm (f z.1.1) (f z.1.2) (slotTime s z) d)
  filter_upwards [fours] with k fk
  choose R RR using fk
  refine ⟨R,?_⟩
  intro ε he
  have bx := Filter.eventually_all.mpr wd
  have ps := Filter.eventually_all.mpr (fun z : MomentSlot ι => pd z ε he)
  have fs := Filter.eventually_all.mpr (fun z : MomentSlot ι => RR z ε he)
  filter_upwards [bx,ps,fs] with i bxs pairSources fourSources
  choose D prop using bxs
  refine ⟨D,prop,Filter.eventually_all.mpr ?_⟩
  intro z
  obtain ⟨_,_,p⟩ := pairSources z
  have left := prop z.1.1
  have right := prop z.1.2
  have both := p (D z.1.1) (D z.1.2) left.1 right.1 left.2 right.2
  have four := fourSources z (D z.1.1) (D z.1.2) left.1 right.1 left.2 right.2
  filter_upwards [both,four] with q b h
  exact ⟨b.1,b.2.1,b.2.2.2,h⟩

#print axioms joint_source_choices
end YM.Extraction.Banks
end
