import FourTrace

set_option autoImplicit false
noncomputable section
namespace YM.Extraction.Banks
open Set Filter Function MeasureTheory Lattice Wilson Slice Slice.Time TimeKernel Analysis
open scoped Topology BigOperators Classical Matrix.Norms.Frobenius
variable {G : Gauge} {a : Axis} (C : Family G)

/-- A fixed positive physical interval fits on all late volumes, before choosing mesh. -/
lemma period_room (order : Order) (B : ℕ) :
    ∀ᶠ i : ℕ × ℕ in order.fuse, B < (C.S.period i.2).val := by
  rw [Order.fused, Order.late]
  filter_upwards [(C.S.period_strict.tendsto_atTop.comp order.per.cofinal).eventually (eventually_gt_atTop B)] with p hp
  exact Eventually.of_forall fun _ => hp

/-- Return gap and complementary gap are positive, in native steps. -/
theorem tour_room {P d k s M : ℕ} (hk : d<k) (hp : 2*(k+s+d)<P) (hm : 0<M) :
    let r := (2*(k-d))*M
    let h := (P-2*(k+s+d))*M
    0<r ∧ 0<h ∧ r+d*M+d*M=k*M+k*M ∧
      d*M+s*M+d*M+r+d*M+s*M+d*M+h=P*M := by
  intro r h
  have mid : 2*(k-d)+d+d=k+k := by omega
  have endgap : d+s+d+2*(k-d)+d+s+d+(P-2*(k+s+d))=P := by omega
  refine ⟨Nat.mul_pos (by omega) hm,Nat.mul_pos (by omega) hm,?_,?_⟩
  · simpa only [r,Nat.add_mul] using congrArg (fun t => t*M) mid
  · simpa only [r,h,Nat.add_mul] using congrArg (fun t => t*M) endgap

/-- Normalized chronological four-source matrix word for one tagged quadrature. -/
def nativeFour {n : Side} (β : ℝ) (D E : Brick a G n) (t r h q : ℕ) : ℂ :=
  let μ := trans n G a
  let Q := wilsonQuad G a n q
  let K := sample μ Q (heat a β)
  let A := sample μ Q (D.pulse β)
  let B := sample μ Q (E.pulse β)
  (B.conjTranspose*K^t*A*K^r*A.conjTranspose*K^t*B*K^h).trace / (K^n.val).trace

/-- The same smeared four-source control required by the thermal variance
inequality converges with volume outside mesh and quadrature inside both. -/
theorem nested_four_source (H : C.Makes) (order : Order) (S : Table C.book)
    (ord : order.Ordered C S) (sym : S.Symmetric) (sm : S.Smooth)
    (f g : Table.PastTest C.book a) (s : ℕ) :
    ∀ᶠ d : ℕ in atTop, ∀ᶠ k : ℕ in atTop, ∃ R : Table.PastTest C.book a,
    ∀ ε : ℝ, 0<ε → ∀ᶠ i : ℕ × ℕ in order.fuse,
      let M := (C.S.denominator i.1).val
      let P := (C.S.period i.2).val
      let r := (2*(k-d))*M
      let h := (P-2*(k+s+d))*M
      0<r ∧ 0<h ∧ ∃ D E : Brick a G (C.side i.1 i.2),
        (D.width=d*M ∧ stem C f i.1 i.2=D.value 0) ∧
        (E.width=d*M ∧ stem C g i.1 i.2=E.value 0) ∧
        ∀ᶠ q : ℕ in atTop, dist (nativeFour (C.beta i.1 i.2) D E (s*M) r h q)
          (∫ z, S.smeared a R R z) < ε := by
  filter_upwards [stem_brick_common_width C order f,stem_brick_common_width C order g] with d fd gd
  filter_upwards [reflected_compound_limit C H order S ord sym sm f g s,eventually_gt_atTop d] with k kr hk
  obtain ⟨R,hR⟩ := kr
  refine ⟨R,?_⟩
  intro ε he
  filter_upwards [fd,gd,period_room C order (2*(k+s+d)),(Metric.tendsto_nhds.mp hR) (ε/2) (half_pos he)] with i fi gi pi near
  intro M P r h
  obtain ⟨D,dw,df⟩ := fi
  obtain ⟨E,ew,eg⟩ := gi
  obtain ⟨rp,hp,rg,ft⟩ := tour_room hk pi (C.S.denominator i.1).property
  refine ⟨rp,hp,D,E,⟨dw,df⟩,⟨ew,eg⟩,?_⟩
  have gap : r+D.width+D.width=k*M+k*M := by
    rw [dw]
    exact rg
  have fit : ∑ j, ((fourBricks D E j).width+fourGaps (s*M) r h j) = (C.side i.1 i.2).val := by
    change _ = P*M
    simp [Fin.sum_univ_four,fourBricks,fourGaps,dw,ew,r,h,M,P,add_assoc] at ft ⊢
    exact ft
  have lim := four_matrix_limit C f g i.1 i.2 s k D E df eg r h gap fit
  have close := (Metric.tendsto_nhds.mp lim) (ε/2) (half_pos he)
  filter_upwards [close] with q hq
  exact (dist_triangle _ _ _).trans_lt ((add_lt_add hq near).trans_eq (add_halves ε))

#print axioms period_room
#print axioms tour_room
#print axioms nested_four_source
end YM.Extraction.Banks
end
