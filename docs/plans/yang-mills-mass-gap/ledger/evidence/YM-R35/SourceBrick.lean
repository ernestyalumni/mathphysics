import FixedWidth
import YM.Slice.Resident
import YM.Slice.Ordered

set_option autoImplicit false
noncomputable section
namespace YM.Extraction.Banks
open Set Filter Function MeasureTheory Lattice Wilson Wilson.Slab Slice
open scoped Topology BigOperators Classical
variable {G : Gauge} (C : Family G) {a : Axis} {N p : ℕ}

/-- A band of dD native steps reads only sites of its closed physical interval.
One extra native point allows use of the source project's strict cylinder constructor. -/
lemma from_band {d : ℕ} {f : Config G (C.side N p) → ℂ}
    (hf : supportedIn a (finiteBand C N p d) f) :
    LocalOn {x : Site (C.side N p) | (x a).val < d*(C.S.denominator N).val+1} f := by
  intro U V agree
  apply hf U V
  intro e he
  obtain ⟨t,ht,h⟩ := he
  have ht' : t.val < d*(C.S.denominator N).val := (Finset.mem_filter.mp ht).2
  have nxt : (t+1).val ≤ t.val+1 := by
    have one : (1:Per (C.side N p)).val ≤ 1 := by
      rw [ZMod.val_one_eq_one_mod]
      exact Nat.mod_le _ _
    exact (ZMod.val_add_le t 1).trans (Nat.add_le_add_left one _)
  apply agree
  · change (e.1 a).val < _
    rcases h with h|⟨_,h⟩ <;> rw [h] <;> omega
  · change (e.1 a + (step e.2 : Site (C.side N p)) a).val < _
    rcases h with h|⟨hne,h⟩
    · rw [h,step_apply]
      split
      · exact Nat.lt_succ_of_le (nxt.trans ht')
      · simpa only [add_zero] using Nat.lt_succ_of_lt ht'
    · rw [h,step_apply,if_neg (Ne.symm hne),add_zero]
      omega

/-- A common integer physical duration can be chosen for a finite collection
of words before picking period or mesh, with no extra lattice slice. -/
theorem stem_brick_common_width (order : Order) (g : Table.PastTest C.book a) :
    ∀ᶠ d : ℕ in atTop, ∀ᶠ i : ℕ × ℕ in order.fuse,
      ∃ B : Brick a G (C.side i.1 i.2),
        B.width = d*(C.S.denominator i.1).val ∧ stem C g i.1 i.2 = B.value 0 := by
  obtain ⟨D,hD⟩ := stem_fixed_width C order g
  filter_upwards [eventually_ge_atTop (D+1)] with d hd
  have room : ∀ᶠ i : ℕ × ℕ in order.fuse, d < (C.S.period i.2).val := by
    rw [Order.fused, Order.late]
    filter_upwards [(C.S.period_strict.tendsto_atTop.comp order.per.cofinal).eventually (eventually_gt_atTop d)] with p hp
    exact Eventually.of_forall fun _ => hp
  filter_upwards [hD,room] with i hb hv
  let width := d*(C.S.denominator i.1).val
  have den := (C.S.denominator i.1).property
  have small : D*(C.S.denominator i.1).val < width := Nat.mul_lt_mul_of_pos_right (by omega) den
  have hwidth : width-1+1=width := by omega
  have fit : width-1+1 < (C.side i.1 i.2).val := by
    rw [hwidth]
    exact Nat.mul_lt_mul_of_pos_right hv den
  have loc := from_band C hb
  have H : LocalOn {x : Site (C.side i.1 i.2) | (x a - 0).val < (width-1)+1} (stem C g i.1 i.2) := by
    intro U V agree
    apply loc U V
    intro e he ht
    apply agree e
    · simp only [mem_setOf_eq,sub_zero,hwidth] at *
      omega
    · simp only [mem_setOf_eq,sub_zero,hwidth] at *
      omega
  obtain ⟨B,bw,eq⟩ := Slice.Time.selects (stem C g i.1 i.2)
    (continuous_finsetSum _ fun _ _ => elementary C g _) 0 fit H
  exact ⟨B,bw.trans hwidth,eq⟩

lemma time_offset (N p k : ℕ) :
    wrap (C.side N p) (timeCover C.S N k a) =
      Slice.Time.offset a ((k*(C.S.denominator N).val:ℕ):Per (C.side N p)) := by
  ext j
  by_cases ej : j=a
  · subst j; simp [timeCover,wrap]
  · simp [timeCover,wrap,ej,Slice.Time.offOffset]

/-- Reflect a general source brick back to the other side of a site seam.
The start moves from t to its reflected far end. -/
theorem reverse_brick {n : Side} (P : Cells.Cut n) (B : Brick P.pos G n)
    (t : Per n) (U : Config G n) :
    star (B.value t (P.pullC G U)) = B.reflect.value (Slice.level P t - (B.width : Per n)) U := by
  have ht : U = chain P.pos (leaves P.pos U) := ((slice P.pos).left_inv _).symm
  have hz : leaves P.pos (P.pullC G U) = opposite P (leaves P.pos U) := by
    conv_lhs => rw [ht, mirrors]
    exact (slice P.pos).apply_symm_apply _
  have hc : crop P.pos t B.joints (leaves P.pos (P.pullC G U)) =
      reverseF (crop P.pos (Slice.level P t - (B.width : Per n)) B.joints (leaves P.pos U)) := by
    rw [hz]; apply Prod.ext
    · ext1 i
      have h : i.val ≤ B.joints+1 := by have := i.isLt; omega
      have idx : Slice.level P (t+(i.val:Per n)) = Slice.level P t - (B.width : Per n) + ((i.rev.val:ℕ):Per n) := by
        simp [Slice.level,Brick.width,Fin.val_rev,Nat.cast_sub h]; ring
      simp only [crop,opposite,reverseF,Function.comp_apply,idx]
    · ext1 i
      have h : i.val ≤ B.joints := by have := i.isLt; omega
      have idx : Slice.level P (t+(i.val:Per n)) - 1 = Slice.level P t - (B.width : Per n) + ((i.rev.val:ℕ):Per n) := by
        simp [Slice.level,Brick.width,Fin.val_rev,Nat.cast_sub h]; ring
      simp only [crop,opposite,reverseF,idx]
  change star (B.symbol _) = star (B.symbol _)
  rw [hc]
  rfl

#print axioms from_band
#print axioms stem_brick_common_width
#print axioms time_offset
#print axioms reverse_brick
end YM.Extraction.Banks
end
