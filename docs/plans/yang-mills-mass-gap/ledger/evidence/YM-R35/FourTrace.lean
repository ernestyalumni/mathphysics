import BrickTrace

set_option autoImplicit false
noncomputable section
namespace YM.Extraction.Banks
open Set Filter Function MeasureTheory Lattice Wilson Slice Slice.Time TimeKernel Analysis
open scoped Topology BigOperators Classical Matrix.Norms.Frobenius
variable {G : Gauge} {a : Axis} {n : Side}

/-- The one-source trace uses the same tags as the two-source and reflected four-source moments. -/
theorem single_matrix_limit (β : ℝ) (D : Brick a G n) (h : ℕ) (fit : D.width+h=n.val) :
    let μ := trans n G a
    let Q := wilsonQuad G a n
    Tendsto (fun q => ((sample μ (Q q) (D.pulse β)) * (sample μ (Q q) (heat a β))^h).trace /
      ((sample μ (Q q) (heat a β))^n.val).trace) atTop (𝓝 (moment β (D.value 0))) := by
  intro μ Q
  let B : Fin 1 → Brick a G n := fun _ => D
  let Y : Fin 1 → ℕ := fun _ => h
  have size : ∑ i, ((B i).width+Y i)=n.val := by simpa [B,Y] using fit
  have W : word (drive B Y) 0 = D.value 0 := by
    funext U
    have rel (i : Fin 0) : (0 : Per n)=0 + ((B i.castSucc).width:Per n)+((Y i.castSucc:ℕ):Per n) := Fin.elim0 i
    simpa [B] using Time.success (b := fun _ => 0) rel U
  have lim := normalized_drive_limit β B Y 0 size
  rw [W] at lim
  simpa [B,Y,μ,Q,Holder.combine,List.ofFn_succ] using lim

/-- The reflected four-source moment on the pinned plane is a limit of products
of four separately sampled elementary source matrices, in chronological order. -/
theorem four_matrix_limit (C : Family G) (f g : Table.PastTest C.book a) (N p s k : ℕ)
    (D E : Brick a G (C.side N p)) (df : stem C f N p = D.value 0) (eg : stem C g N p = E.value 0)
    (r h : ℕ) (gap : r+D.width+D.width=k*(C.S.denominator N).val+k*(C.S.denominator N).val)
    (fit : ∑ i, ((fourBricks D E i).width+fourGaps (s*(C.S.denominator N).val) r h i) = (C.side N p).val) :
    let n := C.side N p
    let μ := trans n G a
    let Q := wilsonQuad G a n
    let β := C.beta N p
    let K := fun q => sample μ (Q q) (heat a β)
    let A := fun q => sample μ (Q q) (D.pulse β)
    let B := fun q => sample μ (Q q) (E.pulse β)
    let t := s*(C.S.denominator N).val
    Tendsto (fun q => ((B q).conjTranspose * K q ^ t * A q * K q ^ r * (A q).conjTranspose *
      K q ^ t * B q * K q ^ h).trace / ((K q ^ n.val).trace)) atTop
      (𝓝 (Cells.form β (plane C N p a) (compoundField C f g s k N p) (compoundField C f g s k N p))) := by
  intro n μ Q β K A B t
  let l := k*(C.S.denominator N).val
  have W := four_word (plane C N p a) rfl rfl D E t l r h gap
  have e := compound_brick C f g N p s k D E df eg
  have lim := normalized_drive_limit β (fourBricks D E) (fourGaps t r h) (fourStarts D E t l 0) fit
  erw [funext W] at lim
  rw [Cells.form,e]
  simp [A,B,K,Q,μ,β,n,t,l,Holder.combine,fourBricks,fourGaps,List.ofFn_succ,←TimeKernel.oriented,mul_assoc] at lim ⊢
  convert lim using 1
  rfl

#print axioms single_matrix_limit
#print axioms four_matrix_limit
end YM.Extraction.Banks
end
