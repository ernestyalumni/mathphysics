import ScalarMoments

set_option autoImplicit false
noncomputable section
namespace YM.Extraction.Banks
open Set Filter Function MeasureTheory Lattice Wilson Slice Word
open scoped Topology BigOperators Classical NNReal
variable {G : Gauge} {a : Axis} (C : Family G)

private lemma triangle_row {J : Type*} {X : Type*} [PseudoMetricSpace X] {F : Filter J}
    {f : J → X} {p x : X} {ε : ℝ} (he : 0<ε) (near : dist p x<ε/2)
    (lim : Tendsto f F (𝓝 p)) : ∀ᶠ j in F, dist (f j) x<ε := by
  filter_upwards [(Metric.tendsto_nhds.mp lim) (ε/2) (half_pos he)] with j hj
  exact (dist_triangle _ _ _).trans_lt ((add_lt_add hj near).trans_eq (add_halves ε))

/-- On the same finite source blocks: both vacuum amplitudes and the
zero- and positive-time Gram entries have their original outer limits. -/
theorem nested_first_pair (H : C.Makes) (order : Order) (S : Table C.book) (ord : order.Ordered C S)
    (sym : S.Symmetric) (sm : S.Smooth) (f g : Table.PastTest C.book a) (s : ℕ) :
    ∀ᶠ d : ℕ in atTop, ∀ ε : ℝ, 0<ε → ∀ᶠ i : ℕ × ℕ in order.fuse,
      let M := (C.S.denominator i.1).val
      let B := (C.side i.1 i.2).val
      let β := C.beta i.1 i.2
      (∃ D : Brick a G (C.side i.1 i.2), D.width=d*M ∧ stem C f i.1 i.2=D.value 0) ∧
      (∃ E : Brick a G (C.side i.1 i.2), E.width=d*M ∧ stem C g i.1 i.2=E.value 0) ∧
      ∀ D E : Brick a G (C.side i.1 i.2), D.width=d*M → E.width=d*M →
        stem C f i.1 i.2=D.value 0 → stem C g i.1 i.2=E.value 0 →
        ∀ᶠ q : ℕ in atTop,
          dist (nativeMean β D (B-D.width) q) (∫ y, f.f y*S.expect (realize f.v y)) < ε ∧
          dist (nativeMean β E (B-E.width) q) (∫ y, g.f y*S.expect (realize g.v y)) < ε ∧
          dist (nativePair β D E 0 (B-(D.width+0+E.width)) q) (∫ z, S.smeared a f (forwardTest g ((0:ℕ):ℝ≥0)) z)<ε ∧
          dist (nativePair β D E (s*M) (B-(D.width+s*M+E.width)) q) (∫ z, S.smeared a f (forwardTest g (s:ℝ≥0)) z)<ε := by
  filter_upwards [stem_brick_common_width C order f,stem_brick_common_width C order g] with d fd gd
  intro ε he
  have hf := Metric.tendsto_nhds.mp (original_mean_limit C order S ord f) (ε/2) (half_pos he)
  have hg := Metric.tendsto_nhds.mp (original_mean_limit C order S ord g) (ε/2) (half_pos he)
  have zero := Metric.tendsto_nhds.mp (original_pair_limit C H order S ord sym sm f g 0) (ε/2) (half_pos he)
  have shift := Metric.tendsto_nhds.mp (original_pair_limit C H order S ord sym sm f g s) (ε/2) (half_pos he)
  filter_upwards [fd,gd,hf,hg,zero,shift,period_room C order (d+s+d)] with i fi gi fr gr zr sr room
  intro M B β
  refine ⟨fi,gi,?_⟩
  intro D E dw ew df eg
  have width : D.width+s*M+E.width ≤ B := by
    have ar := Nat.mul_le_mul_right M room.le
    rw [dw,ew]
    change _ ≤ (C.S.period i.2).val*M
    simpa only [Nat.add_mul] using ar
  have af := triangle_row he fr (mean_at_brick C f i.1 i.2 D df (B-D.width) (by omega))
  have ag := triangle_row he gr (mean_at_brick C g i.1 i.2 E eg (B-E.width) (by omega))
  have az := triangle_row he zr (pair_at_bricks C f g i.1 i.2 0 D E df eg
    (B-(D.width+0+E.width)) (by simp only [zero_mul]; change D.width+0+E.width+_=B; omega))
  have atime := triangle_row he sr (pair_at_bricks C f g i.1 i.2 s D E df eg
    (B-(D.width+s*M+E.width)) (by change D.width+s*M+E.width+_=B; omega))
  filter_upwards [af,ag,az,atime] with q u v w y
  refine ⟨u,v,?_,y⟩
  simp only [zero_mul] at w
  exact w

#print axioms nested_first_pair
end YM.Extraction.Banks
end
