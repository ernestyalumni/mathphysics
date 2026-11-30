import SourceBrick
import CompoundLimit

set_option autoImplicit false
noncomputable section
namespace YM.Extraction.Banks
open Set Filter Function MeasureTheory Lattice Wilson Slice Slice.Time TimeKernel Analysis
open scoped Topology BigOperators Classical Matrix.Norms.Frobenius
variable {G : Gauge} {a : Axis} {n : Side}

abbrev twoBricks (D E : Brick a G n) : Fin 2 → Brick a G n := ![D.reflect,E]
abbrev twoGaps (s r : ℕ) : Fin 2 → ℕ := ![s,r]
abbrev twoStarts (D : Brick a G n) (s : ℕ) : Fin 2 → Per n := ![-(D.width:Per n),s]

/-- With the reflected first word running from -d to zero, the s-step
empty interval touches the near ends of both original source kernels. -/
theorem two_word (D E : Brick a G n) (s r : ℕ) (U : Config G n) :
    Time.word (drive (twoBricks D E) (twoGaps s r)) (-(D.width:Per n)) U =
      D.reflect.value (-(D.width:Per n)) U * E.value (s:Per n) U := by
  have h (i : Fin 1) :
      twoStarts D s i.succ = twoStarts D s i.castSucc + ((twoBricks D E i.castSucc).width:Per n) +
        ((twoGaps s r i.castSucc:ℕ):Per n) := by
    fin_cases i
    simp [twoStarts,twoBricks,twoGaps]
  have e := Time.success (B := twoBricks D E) (Y := twoGaps s r) (b := twoStarts D s) h U
  simpa [twoStarts,twoBricks,Fin.prod_univ_two] using e

theorem two_cyclic (β : ℝ) (D E : Brick a G n) (s r : ℕ)
    (fit : D.width+s+E.width+r=n.val) :
    (partition G n β:ℂ) * moment β (fun U => D.reflect.value (-(D.width:Per n)) U * E.value s U) =
    closed (trans n G a) (along (heat a β) (fun i => (twoBricks D E i).pulse β) (twoGaps s r)) := by
  have full : duration (drive (twoBricks D E) (twoGaps s r))=n.val := by
    rw [drive_time,Fin.sum_univ_two]
    simpa [twoBricks,twoGaps,add_assoc] using fit
  have h := closed_eval (drive (twoBricks D E) (twoGaps s r)) β (-(D.width:Per n)) full
  simpa only [funext (two_word D E s r), B_start] using h


def positive_brick_pair (D E : Brick a G n) (s k : ℕ) (U : Config G n) : ℂ :=
  D.reflect.value ((k:Per n)-(D.width:Per n)) U * E.value ((k:Per n)+s) U

lemma brick_double_flip (B : Brick a G n) (t : Per n) (U : Config G n) :
    B.reflect.reflect.value t U = B.value t U := by
  simp [Brick.value,Brick.reflect,starred]

abbrev fourBricks (D E : Brick a G n) : Fin 4 → Brick a G n := ![E.reflect,D,D.reflect,E]
abbrev fourGaps (s r h : ℕ) : Fin 4 → ℕ := ![s,r,s,h]
abbrev fourStarts (D E : Brick a G n) (s k : ℕ) : Fin 4 → Per n :=
  ![-((k:Per n)+s)-(E.width:Per n), -(k:Per n), (k:Per n)-(D.width:Per n), (k:Per n)+s]

/-- Both factors of the doubled reflected test, written in chronological
order on the original configuration. One near-end gap is twice k-d. -/
theorem four_word (P : Cells.Cut n) (site : P.kind=.site) (zero : P.baseLine=0)
    (D E : Brick P.pos G n) (s k r h : ℕ) (gap : r+D.width+D.width=k+k)
    (U : Config G n) :
    word (drive (fourBricks D E) (fourGaps s r h)) (fourStarts D E s k 0) U =
    positive_brick_pair D E s k U * star (positive_brick_pair D E s k (P.pullC G U)) := by
  have rel (i : Fin 3) : fourStarts D E s k i.succ = fourStarts D E s k i.castSucc +
      ((fourBricks D E i.castSucc).width : Per n) + ((fourGaps s r h i.castSucc:ℕ):Per n) := by
    have gr : (r:Per n)+D.width+D.width=(k:Per n)+k := by
      simpa only [Nat.cast_add] using congrArg (fun t : ℕ => (t : Per n)) gap
    fin_cases i <;> simp [fourStarts,fourBricks,fourGaps]
    linear_combination -gr
  rw [Time.success rel U]
  have level0 (t : Per n) : Slice.level P t = -t := by simp [Slice.level,site,zero,Cells.Kind.shift]
  simp only [positive_brick_pair,star_mul',reverse_brick P,level0,Brick.reflect_width]
  simp [Fin.prod_univ_four,fourBricks,fourStarts,brick_double_flip,add_comm,add_assoc,
    sub_eq_add_neg]
  ring

/-- Both brick insertions come from the very stems that define the pinned compound. -/
theorem compound_brick (C : Family G) (f g : Table.PastTest C.book a) (N p s k : ℕ)
    (D E : Brick a G (C.side N p)) (df : stem C f N p = D.value 0)
    (eg : stem C g N p = E.value 0) :
    compoundField C f g s k N p = positive_brick_pair D E
      (s*(C.S.denominator N).val) (k*(C.S.denominator N).val) := by
  funext U
  unfold compoundField positive_brick_pair
  simp only [df,eg,time_offset]
  erw [reverse_brick (plane C N p a) D 0 (translate (offset a ((k*(C.S.denominator N).val:ℕ):Per _)) U)]
  simp only [Time.translation]
  simp [Slice.level,plane,Cells.Kind.shift,add_comm,sub_eq_add_neg]
  left
  rw [Time.translation]
  congr 1
  abel

#print axioms two_word
#print axioms two_cyclic
#print axioms compound_brick
#print axioms brick_double_flip
#print axioms four_word
end YM.Extraction.Banks
end
