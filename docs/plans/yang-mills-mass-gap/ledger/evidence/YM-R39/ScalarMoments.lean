import Nested

set_option autoImplicit false
noncomputable section
namespace YM.Extraction.Banks
open Set Filter Function MeasureTheory Lattice Wilson Cells Table.Pairing Slice Slice.Time TimeKernel Analysis Word
open scoped Topology BigOperators Classical NNReal Matrix.Norms.Frobenius
variable {G : Gauge} {a : Axis} (C : Family G)

theorem stem_mean (g : Table.PastTest C.book a) (N p : ℕ) :
    moment (C.beta N p) (stem C g N p) = Order.smears C N p g.v g.f := by
  unfold moment stem Order.smears
  rw [integral_finsetSum Finset.univ (fun r _ => (elementary C g r).integrable_of_hasCompactSupport (HasCompactSupport.of_compactSpace _)),Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro r _
  unfold base weightValue
  rw [integral_const_mul, C.num]
  ring

theorem original_mean_limit (order : Order) (S : Table C.book) (ord : order.Ordered C S)
    (g : Table.PastTest C.book a) :
    Tendsto (fun i : ℕ × ℕ => moment (C.beta i.1 i.2) (stem C g i.1 i.2)) order.fuse
      (𝓝 (∫ y, g.f y * S.expect (realize g.v y))) := by
  have lim := Order.along (ord.reads _ g.v g.f)
  rw [show g.f.applyTo (fun x => S.read x g.v) = ∫ y, g.f y * S.expect (realize g.v y) by simp only [Test.applyTo,Table.readAt]] at lim
  exact lim.congr' (Eventually.of_forall fun i => (stem_mean C g i.1 i.2).symm)

theorem original_pair_limit (H : C.Makes) (order : Order) (S : Table C.book) (ord : order.Ordered C S)
    (sym : S.Symmetric) (sm : S.Smooth) (f g : Table.PastTest C.book a) (s : ℕ) :
    Tendsto (fun i : ℕ × ℕ => moment (C.beta i.1 i.2) (compoundField C f g s 0 i.1 i.2)) order.fuse
      (𝓝 (∫ z, S.smeared a f (forwardTest g (s:ℝ≥0)) z)) := by
  let g' := forwardTest g (s:ℝ≥0)
  have lim := Order.along (ord.reads _ (tied f.v g'.v a) (withOther f g'))
  rw [at_integral S sym sm f g'] at lim
  apply lim.congr'
  have hs : ∀ᶠ i : ℕ × ℕ in order.fuse, supported C f i.2 := by
    rw [Order.fused,Order.late]
    filter_upwards [order.per.cofinal.eventually (reading C.S f.f)] with p hp
    exact Eventually.of_forall fun _ => hp
  filter_upwards [hs,Order.witnesses (C := C) f.v order,stem_time_shift_eventually C g s order] with i hs hw time
  rw [at_cut C f g' hw hs H]
  unfold form
  congr 1
  funext U
  rw [show stem C g' i.1 i.2 U = _ from time U]
  have zero : translate (fun _ : Axis => (0:Per (C.side i.1 i.2))) U = U := by
    funext e
    change U (e.1+0,e.2) = U e
    simp
  simp [compoundField,timeCover,wrap,zero,mul_comm]

def nativeMean {n : Side} (β : ℝ) (D : Brick a G n) (h q : ℕ) : ℂ :=
  let μ := trans n G a
  let Q := wilsonQuad G a n q
  let K := sample μ Q (heat a β)
  let A := sample μ Q (D.pulse β)
  (A*K^h).trace / (K^n.val).trace

def nativePair {n : Side} (β : ℝ) (D E : Brick a G n) (t h q : ℕ) : ℂ :=
  let μ := trans n G a
  let Q := wilsonQuad G a n q
  let K := sample μ Q (heat a β)
  let A := sample μ Q (D.pulse β)
  let B := sample μ Q (E.pulse β)
  (A.conjTranspose*K^t*B*K^h).trace / (K^n.val).trace

theorem mean_at_brick (g : Table.PastTest C.book a) (N p : ℕ) (D : Brick a G (C.side N p))
    (eq : stem C g N p=D.value 0) (h : ℕ) (fit : D.width+h=(C.side N p).val) :
    Tendsto (nativeMean (C.beta N p) D h) atTop (𝓝 (moment (C.beta N p) (stem C g N p))) := by
  rw [eq]
  exact single_matrix_limit (C.beta N p) D h fit

theorem pair_at_bricks (f g : Table.PastTest C.book a) (N p s : ℕ) (D E : Brick a G (C.side N p))
    (df : stem C f N p=D.value 0) (eg : stem C g N p=E.value 0) (h : ℕ)
    (fit : D.width+s*(C.S.denominator N).val+E.width+h=(C.side N p).val) :
    Tendsto (nativePair (C.beta N p) D E (s*(C.S.denominator N).val) h) atTop
      (𝓝 (moment (C.beta N p) (compoundField C f g s 0 N p))) := by
  rw [compound_brick C f g N p s 0 D E df eg]
  have lim := pair_matrix_limit (C.beta N p) D E (s*(C.S.denominator N).val) h fit
  simp only [zero_mul] at *
  change Tendsto _ _ (𝓝 (moment _ (fun U => _ * _)))
  simp only [Nat.cast_zero,zero_sub,zero_add] at lim ⊢
  convert lim using 1
  rfl

#print axioms stem_mean
#print axioms original_mean_limit
#print axioms original_pair_limit
#print axioms mean_at_brick
#print axioms pair_at_bricks
end YM.Extraction.Banks
end
