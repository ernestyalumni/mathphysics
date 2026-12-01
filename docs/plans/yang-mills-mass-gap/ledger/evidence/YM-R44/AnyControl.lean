import Joined

set_option autoImplicit false
set_option format.width 200
noncomputable section
namespace YM.Extraction.Banks
open Set Filter Function MeasureTheory Lattice Wilson Slice Word
open scoped Topology BigOperators Classical NNReal
variable {G : Gauge} {a : Axis} (C : Family G)

def fourClose (S : Table C.book) (R : Table.PastTest C.book a) (s d k : ℕ)
    (ε : ℝ) (i : ℕ × ℕ) (D E : Brick a G (C.side i.1 i.2)) (q : ℕ) :=
  let M := (C.S.denominator i.1).val
  let P := (C.S.period i.2).val
  dist (nativeFour (C.beta i.1 i.2) D E (s*M) ((2*(k-d))*M) ((P-2*(k+s+d))*M) q)
    (∫ z, S.smeared a R R z) < ε

/-- The reflected moment is independent of which continuous slab representatives
were used for both original finite Wilson field functions. -/
theorem four_any (H : C.Makes) (order : Order) (S : Table C.book) (ord : order.Ordered C S)
    (sym : S.Symmetric) (sm : S.Smooth) (f g : Table.PastTest C.book a) (s d : ℕ) :
    ∀ᶠ k : ℕ in atTop, ∃ R : Table.PastTest C.book a,
      ∀ ε : ℝ, 0<ε → ∀ᶠ i : ℕ × ℕ in order.fuse, ∀ D E : Brick a G (C.side i.1 i.2),
        D.width=d*(C.S.denominator i.1).val → E.width=d*(C.S.denominator i.1).val →
        stem C f i.1 i.2=D.value 0 → stem C g i.1 i.2=E.value 0 →
        ∀ᶠ q : ℕ in atTop, fourClose C S R s d k ε i D E q := by
  filter_upwards [reflected_compound_limit C H order S ord sym sm f g s,eventually_gt_atTop d] with k kr hk
  obtain ⟨R,lim⟩ := kr
  refine ⟨R,?_⟩
  intro ε he
  filter_upwards [period_room C order (2*(k+s+d)),(Metric.tendsto_nhds.mp lim) (ε/2) (half_pos he)] with i pi near
  intro D E dw ew df eg
  let M := (C.S.denominator i.1).val
  let P := (C.S.period i.2).val
  let r := (2*(k-d))*M
  let h := (P-2*(k+s+d))*M
  obtain ⟨_,_,rg,ft⟩ := tour_room hk pi (C.S.denominator i.1).property
  have gap : r+D.width+D.width=k*M+k*M := by rw [dw]; exact rg
  have fit : ∑ j, ((fourBricks D E j).width+fourGaps (s*M) r h j) = (C.side i.1 i.2).val := by
    change _ = P*M
    simp [Fin.sum_univ_four,fourBricks,fourGaps,dw,ew,r,h,M,P,add_assoc] at ft ⊢
    exact ft
  have row := four_matrix_limit C f g i.1 i.2 s k D E df eg r h gap fit
  filter_upwards [(Metric.tendsto_nhds.mp row) (ε/2) (half_pos he)] with q inner
  exact (dist_triangle _ _ _).trans_lt ((add_lt_add inner near).trans_eq (add_halves ε))

#print axioms four_any
end YM.Extraction.Banks
end
