import Rows
import NativeError
import Simultaneous

set_option autoImplicit false
set_option format.width 200
noncomputable section
namespace YM.Extraction.Banks
open Set Filter Function MeasureTheory Lattice Wilson Slice Slice.Time TimeKernel Analysis Matrix Unitary Word
open YM.Independent.FiniteTransfer
open scoped Topology BigOperators Classical ComplexOrder NNReal
variable {G : Gauge} {a : Axis} (C : Family G)

def mixedMean (f : Table.PastTest C.book a) (S : Table C.book) : ℂ :=
  ∫ y, f.f y*S.expect (realize f.v y)
def mixedPair (S : Table C.book) (f g : Table.PastTest C.book a) (t : ℕ) : ℂ :=
  ∫ z, S.smeared a f (forwardTest g (t:ℝ≥0)) z

/-- The only new physical hypothesis. It involves an original compact Wilson
integral on arbitrarily late boxes in the original ordered family. -/
def RectanglesAtScale (order : Order) (a : Axis) (L : ℕ) : Prop :=
  ∀ δ : ℝ, 0<δ → ∃ᶠ i : ℕ × ℕ in order.fuse,
    let n := C.side i.1 i.2
    let β := C.beta i.1 i.2
    let b := L*(C.S.denominator i.1).val
    0≤β ∧ ∃ j : ℕ, 2*(2^j*b)=n.val ∧
      (3*((44/45:ℝ)^(2^j)/44))^2≤δ ∧
      ((stripPartition (n:=n) (G:=G) a β (2^j*b))^2/(partition G n β:ℂ)).re-1 ≤ 2*((44/45:ℝ)^(2^j)/44)

private lemma scaled_error {x X : ℂ} {y u ε : ℝ} (up : 0≤u) (us : u≤ε)
    (h : y≤u*x.re) (near : dist x X<ε) (tiny : ε≤1) : y≤ε*(‖X‖+1) := by
  have tri := dist_triangle x X 0
  simp only [dist_zero_right] at tri
  have bound : x.re≤‖X‖+1 := by linarith [Complex.re_le_norm x]
  exact h.trans ((mul_le_mul_of_nonneg_left bound up).trans (mul_le_mul_of_nonneg_right us (by positivity)))

theorem selected_rows {ι : Type*} [Fintype ι] (order : Order) (L : ℕ) (seed : RectanglesAtScale C order a L)
    (H : C.Makes) (S : Table C.book) (ord : order.Ordered C S)
    (sym : S.Symmetric) (sm : S.Smooth) (f : ι → Table.PastTest C.book a) :
    let μ := fun u => mixedMean C (f u) S
    let Gp := fun u v (z : Bool) => mixedPair C S (f u) (f v) (if z then 2*L else 0)
    ∃ (B : ι → ℝ) (J : ι → ι → Bool → ℝ), ∀ ε : ℝ, 0<ε → ε≤1 →
      Nonempty (SourceRow ι μ Gp B J ε (44/45)) := by
  intro μ Gp
  classical
  obtain ⟨d,hd⟩ := (joint_source_choices C H order S ord sym sm f (2*L)).exists
  obtain ⟨k,hk,hdk⟩ := (hd.and (eventually_gt_atTop d)).exists
  obtain ⟨R,controls⟩ := hk
  let B := fun u => ‖Gp u u false‖+1
  let RE := fun u v (z : Bool) => ∫ y, S.smeared a (R ((u,v),z)) (R ((u,v),z)) y
  let J := fun u v z => ‖RE u v z‖+1
  refine ⟨B,J,?_⟩
  intro ε he small
  obtain ⟨i,seedI,choices,room⟩ := ((seed ε he).and_eventually
    ((controls ε he).and (period_room C order (2*(k+2*L+d))))).exists
  obtain ⟨bp,j,period,tail,ratio⟩ := seedI
  obtain ⟨D,width,quadrature⟩ := choices
  let n := C.side i.1 i.2
  let β := C.beta i.1 i.2
  let M := (C.S.denominator i.1).val
  let P := (C.S.period i.2).val
  have nm : n.val=P*M := rfl
  change 2*(2^j*(L*M))=n.val at period
  have even : 2*(n.val/2)=n.val := by rw [←period]; omega
  obtain ⟨q,hq,⟨U,w,o,l,lp,wo,range,diag,margin,weight⟩⟩ := (quadrature.and
    (wilson_sample_margin (n:=n) (G:=G) a β bp j (L*M) period ratio)).exists
  let A := fun u => brickCoordinate β l⁻¹ (D u) q U
  let t := fun z : Bool => (if z then 2*L else 0)*M
  let W := fun u v z => (D u).width+t z+(D v).width
  let p := fun u => nativeMean β (D u) (n.val-(D u).width) q
  let pair := fun u v z => nativePair β (D u) (D v) (t z) (n.val-W u v z) q
  have up : 0≤oddsTail w o n.val := Finset.sum_nonneg fun j _ => pow_nonneg (range j).1 _
  have us := weight.trans tail
  have wd (u : ι) : (D u).width=d*M := (width u).1
  have obs (u v : ι) (z : Bool) := hq ((u,v),z)
  have pn (u v : ι) (z : Bool) : dist (pair u v z) (Gp u v z)<ε := (obs u v z).2.2.1
  refine ⟨{ size := (wilsonQuad G a n q).size, D := A, w := w, o := o, t := L*M,
            weight := ⟨wo,fun j => (range j).1,margin⟩, p := p, pair := pair,
            meanNear := fun u => (obs u u false).1, pairNear := pn,
            meanErr := ?_, pairErr := ?_ }⟩
  · intro u
    have room0 : 2*d<P := by change 2*(k+2*L+d)<P at room; omega
    have size := Nat.mul_le_mul_right M room0.le
    rw [Nat.mul_assoc] at size
    have half : 2*((D u).width+(n.val/2-(D u).width))=n.val := by rw [wd]; omega
    have h := native_mean_error β (D u) q U l⁻¹ (inv_ne_zero lp.ne') w o wo (fun j => (range j).1)
      diag (n.val/2-(D u).width) 0 (by omega) half
    apply scaled_error up us h _ small
    simpa only [pair,W,t,Bool.false_eq_true,ite_false,zero_mul] using pn u u false
  · intro u v z
    let s : ℕ := if z then 2*L else 0
    let r := (2*(k-d))*M
    let h := (P-2*(k+s+d))*M
    have sl : s≤2*L := by cases z <;> simp [s]
    have pspace : 2*(k+s+d)<P := by change 2*(k+2*L+d)<P at room; omega
    obtain ⟨_,_,_,fit⟩ := tour_room hdk pspace (C.S.denominator i.1).property
    change d*M+s*M+d*M+r+d*M+s*M+d*M+h=P*M at fit
    have we : W u v z=d*M+s*M+d*M := by dsimp only [W,t,s]; rw [wd,wd]
    have sum : W u v z+r+W u v z+h=n.val := by rw [we,nm]; omega
    let b := n.val/2-W u v z
    have fb : 2*(W u v z+b)=n.val := by dsimp [b]; omega
    have rb : r≤2*b := by omega
    have rem : n.val-(W u v z+r+W u v z)=h := by omega
    have hv := native_pair_error β (D u) (D v) q U l⁻¹ (inv_ne_zero lp.ne') w o wo (fun j => (range j).1)
      diag (t z) b r rb fb
    change ‖groundPair w o (t z) (A u) (A v)-pair u v z‖^2 ≤
      oddsTail w o n.val*(nativeFour β (D u) (D v) (t z) r (n.val-(W u v z+r+W u v z)) q).re at hv
    rw [rem] at hv
    have step : (if z then 2*(L*M) else 0)=t z := by cases z <;> simp [t,Nat.mul_assoc]
    rw [step]
    exact scaled_error up us hv (obs u v z).2.2.2 small

#print axioms selected_rows
end YM.Extraction.Banks
end
