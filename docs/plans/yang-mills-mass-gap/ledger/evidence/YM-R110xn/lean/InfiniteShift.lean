import InfiniteBox
/-!
# YM-R110x: the state on a finite box does not change under translations of the long plane

For functions that do not depend on the links that the center symmetry of the other long direction changes.

* `stp b`: the translation by one step of the time on the pairs (slices, links between the slices).  In class b the slice that
  passes the stack of flipped plaquettes gets a center transformation.  `action_stp`: the action of the class `b` does not
  change; `stp_mp`: the measure does not change.
* `state_step`: the state of `F` and of `F ∘ move 1 0` agree on every box with `v < y`.
* `state_move`: the state of `F` and of `F ∘ move t s` agree for all `t, s ≥ 0`, on every box with `u < x` and `v + s < y`.
-/
set_option autoImplicit false
set_option maxHeartbeats 800000
noncomputable section
namespace OnePage
open MeasureTheory Filter Topology
open YMR110x (Space Tim Slice spm tmm sd glue nxt flip gact dis pt e3 cf links)

section Step
variable {M : Fin 3 → ℕ} {n : ℕ}

/-- One step of the time; in class b the slice that passes the stack gets a center transformation. -/
def stp (b : Bool) (p : (ZMod n → Space M) × (ZMod n → Tim M)) : (ZMod n → Space M) × (ZMod n → Tim M) :=
  (nxt b p.1, fun t => p.2 (t + 1))

variable [∀ i, NeZero (M i)] [NeZero n]

theorem action_stp (b : Bool) (p : (ZMod n → Space M) × (ZMod n → Tim M)) :
    YMR110x.action b (glue (stp b p)) = YMR110x.action b (glue p) := by
  obtain ⟨V, g⟩ := p
  rw [YMR110x.action_split, YMR110x.action_split]
  rw [← Equiv.sum_comp (Equiv.addRight (1 : ZMod n)) fun t => YMR110x.ins (V t) + dis (V t) (gact (g t) (nxt b V t))]
  refine Finset.sum_congr rfl fun t _ => ?_
  change YMR110x.ins (nxt b V t) + dis (nxt b V t) (gact (g (t+1)) (nxt b (nxt b V) t)) =
    YMR110x.ins (V (t+1)) + dis (V (t+1)) (gact (g (t+1)) (nxt b V (t+1)))
  by_cases h : b = true ∧ t = -1
  · have e1 : nxt b V t = flip (V (t+1)) := if_pos h
    have e2 : nxt b (nxt b V) t = flip (nxt b V (t+1)) := if_pos h
    rw [e1, e2, YMR110x.ins_flip, YMR110x.gact_flip, YMR110x.dis_flip]
  · have e1 : nxt b V t = V (t+1) := if_neg h
    have e2 : nxt b (nxt b V) t = nxt b V (t+1) := if_neg h
    rw [e1, e2]

omit [∀ i, NeZero (M i)] [NeZero n] in
/-- A shift of the index as a homomorphism. -/
def shiftHom (X : Type) [Group X] : (ZMod n → X) →* (ZMod n → X) where
  toFun V := fun t => V (t + 1)
  map_one' := rfl
  map_mul' _ _ := rfl

omit [∀ i, NeZero (M i)] in
theorem shift_mp (X : Type) [Group X] [TopologicalSpace X] [IsTopologicalGroup X] [CompactSpace X]
    [SecondCountableTopology X] [MeasurableSpace X] [BorelSpace X] (μ : Measure X) [Measure.IsHaarMeasure μ]
    [IsProbabilityMeasure μ] :
    MeasurePreserving (fun (V : ZMod n → X) t => V (t + 1)) (Measure.pi fun _ => μ) (Measure.pi fun _ => μ) := by
  haveI : Measure.IsHaarMeasure (Measure.pi fun _ : ZMod n => μ) := Measure.pi.isHaarMeasure _
  exact MonoidHom.measurePreserving (f := shiftHom X) (continuous_pi fun t => continuous_apply _)
    (fun V => ⟨fun t => V (t - 1), funext fun t => by change V (t + 1 - 1) = V t; rw [add_sub_cancel_right]⟩)
    rfl

theorem stp_mp (b : Bool) : MeasurePreserving (stp (M := M) (n := n) b)
    ((Measure.pi fun _ : ZMod n => spm M).prod (Measure.pi fun _ : ZMod n => tmm M))
    ((Measure.pi fun _ : ZMod n => spm M).prod (Measure.pi fun _ : ZMod n => tmm M)) := by
  have h1 : MeasurePreserving (nxt (n := n) (M := M) b) (Measure.pi fun _ => spm M) (Measure.pi fun _ => spm M) := by
    have h2 := measurePreserving_pi (fun _ : ZMod n => spm M) (fun _ : ZMod n => spm M)
      (f := fun t => if b = true ∧ t = -1 then YMR110x.flip else id) (fun t => by
        by_cases h : b = true ∧ t = -1
        · simp only [if_pos h]; exact YMR110x.flip_mp
        · simp only [if_neg h]; exact MeasurePreserving.id _)
    have h3 := h2.comp (shift_mp (n := n) (Space M) (spm M))
    have e : nxt (n := n) (M := M) b = (fun a i => (fun t => if b = true ∧ t = -1 then YMR110x.flip else id) i (a i)) ∘
        fun (V : ZMod n → Space M) t => V (t + 1) := by
      funext V t
      change (if b = true ∧ t = -1 then flip (V (t+1)) else V (t+1)) =
        (if b = true ∧ t = -1 then YMR110x.flip else id) (V (t + 1))
      split_ifs <;> rfl
    rw [e]; exact h3
  exact h1.prod (shift_mp (n := n) (Tim M) (tmm M))
end Step

section State
variable {x y l : ℕ}

/-- The field after one step of the time is the field moved by one step, up to the links that the center symmetry changes. -/
theorem unwrap_stp {u v : ℕ} {F : ZField → ℝ} (hF : On u v F) (hy : v < y) (b : Bool)
    (p : (ZMod x → Space ![y, l, l]) × (ZMod x → Tim ![y, l, l])) :
    F (unwrap (L := sd x ![y, l, l]) (glue (stp b p))) = F (move 1 0 (unwrap (L := sd x ![y, l, l]) (glue p))) := by
  obtain ⟨V, g⟩ := p
  refine hF _ _ fun q hq => ?_
  obtain ⟨z, i⟩ := q
  obtain ⟨h1, h2, h3, h4⟩ := hq
  have es : (fun j : Fin 3 => (((z + ![(1 : ℤ), 0, 0, 0]) j.succ : ℤ) : ZMod (![y, l, l] j))) =
      fun j : Fin 3 => ((z j.succ : ℤ) : ZMod (![y, l, l] j)) := by
    funext j
    have e : (z + ![(1 : ℤ), 0, 0, 0]) j.succ = z j.succ := by fin_cases j <;> simp
    rw [e]
  have et : (((z + ![(1 : ℤ), 0, 0, 0]) 0 : ℤ) : ZMod x) = ((z 0 : ℤ) : ZMod x) + 1 := by
    have e : (z + ![(1 : ℤ), 0, 0, 0]) 0 = z 0 + 1 := by simp
    rw [e]; push_cast; rfl
  revert h2 h4
  refine Fin.cases ?_ (fun j => ?_) i
  · intro _ _
    change g (((z 0 : ℤ) : ZMod x) + 1) (fun j : Fin 3 => ((z j.succ : ℤ) : ZMod (![y, l, l] j))) =
      g (((z + ![(1 : ℤ), 0, 0, 0]) 0 : ℤ) : ZMod x) (fun j : Fin 3 => (((z + ![(1 : ℤ), 0, 0, 0]) j.succ : ℤ) : ZMod (![y, l, l] j)))
    rw [es, et]
  · intro _ h4
    change nxt b V ((z 0 : ℤ) : ZMod x) (fun j : Fin 3 => ((z j.succ : ℤ) : ZMod (![y, l, l] j)), j) =
      V (((z + ![(1 : ℤ), 0, 0, 0]) 0 : ℤ) : ZMod x)
        (fun j : Fin 3 => (((z + ![(1 : ℤ), 0, 0, 0]) j.succ : ℤ) : ZMod (![y, l, l] j)), j)
    rw [es, et]
    unfold nxt
    split_ifs
    · change cf ![y, l, l] (fun j : Fin 3 => ((z j.succ : ℤ) : ZMod (![y, l, l] j)), j) * _ = _
      unfold cf
      rw [if_neg, one_mul]
      rintro ⟨hj, hs⟩
      change j = 0 at hj
      subst hj
      change (if (0 : Fin 3).succ = 1 then z 1 + 1 else z 1) ≤ (v : ℤ) at h4
      rw [if_pos (by rfl)] at h4
      change ((z 1 : ℤ) : ZMod y) = -1 at hs
      change 0 ≤ z 1 at h3
      have h5 : ((z 1 + 1 : ℤ) : ZMod y) = 0 := by push_cast; rw [hs]; ring
      rw [ZMod.intCast_zmod_eq_zero_iff_dvd] at h5
      have h6 := Int.le_of_dvd (by linarith) h5
      have h7 : (v : ℤ) < y := by exact_mod_cast hy
      linarith
    · rfl

theorem num_step [NeZero x] [NeZero y] [NeZero l] (b : Bool) (β : ℝ) {u v : ℕ} {F : ZField → ℝ} (hm : Measurable F)
    (hF : On u v F) (hy : v < y) :
    num (bx x y l) b β F = num (bx x y l) b β fun U => F (move 1 0 U) := by
  have key : ∀ Φ : ZField → ℝ, Measurable Φ → num (bx x y l) b β Φ =
      ∫ p : (ZMod x → Space ![y, l, l]) × (ZMod x → Tim ![y, l, l]),
        Φ (unwrap (L := sd x ![y, l, l]) (glue p)) * Real.exp (-β * YMR110x.action b (glue p))
          ∂((Measure.pi fun _ : ZMod x => spm ![y, l, l]).prod (Measure.pi fun _ : ZMod x => tmm ![y, l, l])) := by
    intro Φ hΦ
    have hc : Continuous fun U : Field (sd x ![y, l, l]) => Real.exp (-β * YMR110x.action b U) :=
      Real.continuous_exp.comp (continuous_const.mul (YMR110x.continuous_action b))
    have hms : Measurable fun U : Field (sd x ![y, l, l]) => Φ (unwrap U) * Real.exp (-β * YMR110x.action b U) :=
      (hΦ.comp unwrap_meas).mul hc.measurable
    change ∫ U : Field (sd x ![y, l, l]), Φ (unwrap U) * Real.exp (-β * YMR110x.action b U) ∂links (sd x ![y, l, l]) = _
    rw [← (YMR110x.glue_mp (n := x) (M := ![y, l, l])).map_eq, integral_map YMR110x.glue_cont.measurable.aemeasurable
      hms.stronglyMeasurable.aestronglyMeasurable]
  rw [key F hm, key (fun U => F (move 1 0 U)) (hm.comp (move_meas 1 0))]
  have h1 := stp_mp (M := ![y, l, l]) (n := x) b
  have hms : Measurable fun p : (ZMod x → Space ![y, l, l]) × (ZMod x → Tim ![y, l, l]) =>
      F (unwrap (L := sd x ![y, l, l]) (glue p)) * Real.exp (-β * YMR110x.action b (glue p)) := by
    have hc : Continuous fun U : Field (sd x ![y, l, l]) => Real.exp (-β * YMR110x.action b U) :=
      Real.continuous_exp.comp (continuous_const.mul (YMR110x.continuous_action b))
    exact ((hm.comp unwrap_meas).comp YMR110x.glue_cont.measurable).mul (hc.comp YMR110x.glue_cont).measurable
  conv_lhs => rw [← h1.map_eq]
  rw [integral_map h1.measurable.aemeasurable hms.stronglyMeasurable.aestronglyMeasurable]
  refine integral_congr_ae (Eventually.of_forall fun p => ?_)
  change F (unwrap (L := sd x ![y, l, l]) (glue (stp b p))) * Real.exp (-β * YMR110x.action b (glue (stp b p))) = _
  rw [action_stp, unwrap_stp hF hy b p]

theorem state_step (β : ℝ) (hx : x ≠ 0) (hl : l ≠ 0) {u v : ℕ} {F : ZField → ℝ} (hm : Measurable F) (hF : On u v F)
    (hy : v < y) : state l β x y (fun U => F (unwrap U)) = state l β x y fun U => F (move 1 0 (unwrap U)) := by
  haveI : NeZero x := ⟨hx⟩
  haveI : NeZero y := ⟨by omega⟩
  haveI : NeZero l := ⟨hl⟩
  rw [state_num, num_step false β hm hF hy, num_step true β hm hF hy]
  exact (state_num l β x y fun U => F (move 1 0 U)).symm

theorem state_move_time (β : ℝ) (hx : x ≠ 0) (hl : l ≠ 0) {u v : ℕ} {F : ZField → ℝ} (hm : Measurable F) (hF : On u v F)
    (hy : v < y) (t : ℕ) : state l β x y (fun U => F (move t 0 (unwrap U))) = state l β x y fun U => F (unwrap U) := by
  induction t with
  | zero =>
    have e : ∀ U : ZField, move ((0 : ℕ) : ℤ) 0 U = U := fun U => by rw [Nat.cast_zero, move_zero]
    simp only [e]
  | succ t ih =>
    have hF' : On (u + t) v fun U => F (move t 0 U) := by
      have := hF.move t 0
      simpa using this
    have h1 := state_step (x := x) (y := y) (l := l) (F := fun U => F (move t 0 U)) β hx hl (hm.comp (move_meas t 0)) hF' hy
    have e : ∀ U : ZField, move (t : ℤ) 0 (move 1 0 U) = move ((t + 1 : ℕ) : ℤ) 0 U := fun U => by
      rw [move_move, add_zero, Nat.cast_add, Nat.cast_one]
    simp only [e] at h1
    rw [← h1]; exact ih

/-- **Translations of the long plane on a finite box.** -/
theorem state_move (β : ℝ) (hl : l ≠ 0) {u v : ℕ} {F : ZField → ℝ} (hm : Measurable F) (hF : On u v F) (hx : u < x)
    (t s : ℕ) (hy : v + s < y) :
    state l β x y (fun U => F (move t s (unwrap U))) = state l β x y fun U => F (unwrap U) := by
  have hFs : On u (v + s) fun U => F (move 0 s U) := by
    have := hF.move 0 s
    simpa using this
  -- the first direction
  have h1 := state_move_time (x := x) (y := y) (l := l) (F := fun U => F (move 0 s U)) β (by omega) hl
    (hm.comp (move_meas 0 s)) hFs hy t
  have e1 : ∀ U : ZField, move 0 (s : ℤ) (move t 0 U) = move t s U := fun U => by rw [move_move, zero_add, add_zero]
  simp only [e1] at h1
  rw [h1]
  -- the second direction, by the exchange
  rw [state_turn l β x y (Φ := fun U => F (move 0 s U)) (hm.comp (move_meas 0 s)), state_turn l β x y hm]
  have h3 := state_move_time (x := y) (y := x) (l := l) (F := fun U => F (turn U)) β (by omega) hl (hm.comp turn_meas)
    hF.turn hx s
  have e : ∀ U : ZField, turn (move (s : ℤ) 0 U) = move 0 s (turn U) := fun U => turn_move _ _ _
  simp only [e] at h3
  exact h3
end State

end OnePage
#print axioms OnePage.state_step
#print axioms OnePage.state_move
