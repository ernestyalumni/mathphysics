import InfinitePage
import SliceState
/-!
# YM-R110x: functions on `ℤ⁴`, the exchange of the two long directions, and functions on the strip

* `num L b β Φ`: the integral of `Φ (unwrap U)` with the weight of the class `b`;  `state_num`: `state` as a quotient of these.
* `turn`, `state_turn`: the exchange of the two long directions: the state on the box `(x, y)` of `F` is the state on the box
  `(y, x)` of `F ∘ turn`.
* `wrapS`: a field on the strip, read as a field on `ℤ⁴`;  `On.strip`: a function of the links in `rect u v` is a function of
  `ClusterPage.window y l u` on every strip with `v < y`.
* `move_move`, `On.move`, `On.turn`, `On.mul`, `On.mono`: rules for `On`.
-/
set_option autoImplicit false
noncomputable section
namespace OnePage
open MeasureTheory Filter Topology
open YMR110x (links sw tf tb)

/-! ### The exchange of the two long directions -/

/-- The integral of a function with the weight of the class `b`. -/
def num (L : Fin 4 → ℕ) [∀ i, NeZero (L i)] (b : Bool) (β : ℝ) (Φ : ZField → ℝ) : ℝ :=
  ∫ U : Field L, Φ (unwrap U) * Real.exp (-β * action b U) ∂links L

theorem state_num (l : ℕ) (β : ℝ) (x y : ℕ) [hx : NeZero x] [hy : NeZero y] [hl : NeZero l] (Φ : ZField → ℝ) :
    state l β x y (fun U => Φ (unwrap U)) =
      (num (bx x y l) false β Φ + num (bx x y l) true β Φ) / (Z (bx x y l) false β + Z (bx x y l) true β) := by
  unfold state
  rw [dif_pos ⟨hx.out, hy.out, hl.out⟩]
  rfl

theorem num_congr {L L' : Fin 4 → ℕ} [∀ i, NeZero (L i)] [∀ i, NeZero (L' i)] (h : L = L') (b : Bool) (β : ℝ)
    (Φ : ZField → ℝ) : num L b β Φ = num L' b β Φ := by subst h; rfl

/-- The exchange of the two long directions. -/
def turn (U : ZField) : ZField := fun q => U (fun i => q.1 (sw i), sw.symm q.2)

theorem unwrap_cont {L : Fin 4 → ℕ} : Continuous (unwrap (L := L)) := continuous_pi fun _ => continuous_apply _
theorem turn_cont : Continuous turn := continuous_pi fun _ => continuous_apply _
theorem move_cont (t s : ℤ) : Continuous (move t s) := continuous_pi fun _ => continuous_apply _
theorem unwrap_meas {L : Fin 4 → ℕ} : Measurable (unwrap (L := L)) := measurable_pi_lambda _ fun _ => measurable_pi_apply _
theorem turn_meas : Measurable turn := measurable_pi_lambda _ fun _ => measurable_pi_apply _
theorem move_meas (t s : ℤ) : Measurable (move t s) := measurable_pi_lambda _ fun _ => measurable_pi_apply _

theorem num_turn (L : Fin 4 → ℕ) [∀ i, NeZero (L i)] (b : Bool) (β : ℝ) {Φ : ZField → ℝ} (hΦ : Measurable Φ) :
    num L b β Φ = num (fun i => L (sw i)) b β fun U => Φ (turn U) := by
  unfold num
  have hc : Continuous fun U : Field L => Real.exp (-β * action b U) :=
    Real.continuous_exp.comp (continuous_const.mul (YMR110x.continuous_action b))
  have hm : Measurable fun U : Field L => Φ (unwrap U) * Real.exp (-β * action b U) :=
    (hΦ.comp unwrap_meas).mul hc.measurable
  rw [← (YMR110x.tf_mp (L := L) sw).map_eq, integral_map (YMR110x.tf_cont sw).measurable.aemeasurable
    hm.stronglyMeasurable.aestronglyMeasurable]
  refine integral_congr_ae (Eventually.of_forall fun U => ?_)
  change Φ (unwrap (tf sw U)) * Real.exp (-β * YMR110x.action b (tf sw U)) = Φ (turn (unwrap U)) * Real.exp (-β * action b U)
  rw [YMR110x.action_sw b U]
  rfl

theorem state_turn (l : ℕ) (β : ℝ) (x y : ℕ) {Φ : ZField → ℝ} (hΦ : Measurable Φ) :
    state l β x y (fun U => Φ (unwrap U)) = state l β y x fun U => Φ (turn (unwrap U)) := by
  by_cases h : x ≠ 0 ∧ y ≠ 0 ∧ l ≠ 0
  · haveI : NeZero x := ⟨h.1⟩
    haveI : NeZero y := ⟨h.2.1⟩
    haveI : NeZero l := ⟨h.2.2⟩
    have e : ∀ b, num (bx x y l) b β Φ = num (bx y x l) b β fun U => Φ (turn U) := fun b => by
      rw [num_turn (bx x y l) b β hΦ]
      refine num_congr ?_ b β _
      funext i; fin_cases i <;> rfl
    have e2 : ∀ b, Z (bx x y l) b β = Z (bx y x l) b β := fun b => YMR110x.Z_swap x y l b β
    rw [state_num, e, e, e2, e2]
    exact (state_num l β y x fun U => Φ (turn U)).symm
  · unfold state
    rw [dif_neg h, dif_neg fun h' => h ⟨h'.2.1, h'.1, h'.2.2⟩]

/-! ### Rules for `On` -/

theorem move_move (t s t' s' : ℤ) (U : ZField) : move t s (move t' s' U) = move (t + t') (s + s') U := by
  funext q
  change U (q.1 + ![t, s, 0, 0] + ![t', s', 0, 0], q.2) = U (q.1 + ![t + t', s + s', 0, 0], q.2)
  have e : (![t, s, 0, 0] : Fin 4 → ℤ) + ![t', s', 0, 0] = ![t + t', s + s', 0, 0] := by
    funext i; fin_cases i <;> rfl
  rw [add_assoc, e]

theorem move_zero (U : ZField) : move 0 0 U = U := by
  funext q
  change U (q.1 + ![0, 0, 0, 0], q.2) = U (q.1, q.2)
  have e : q.1 + ![(0:ℤ), 0, 0, 0] = q.1 := by
    funext i
    have h : (![(0:ℤ), 0, 0, 0] : Fin 4 → ℤ) i = 0 := by fin_cases i <;> rfl
    rw [Pi.add_apply, h, add_zero]
  rw [e]

theorem turn_turn (U : ZField) : turn (turn U) = U := by
  funext q
  change U (fun i => q.1 (sw (sw i)), sw.symm (sw.symm q.2)) = U (q.1, q.2)
  have h : ∀ i, sw (sw i) = i := by decide
  have h' : ∀ i, sw.symm (sw.symm i) = i := by decide
  rw [h' q.2]; congr 2; funext i; rw [h]

theorem turn_move (t s : ℤ) (U : ZField) : turn (move t s U) = move s t (turn U) := by
  funext q
  change U ((fun i => q.1 (sw i)) + ![t, s, 0, 0], sw.symm q.2) = U (fun i => (q.1 + ![s, t, 0, 0]) (sw i), sw.symm q.2)
  congr 2
  funext i
  have h0 : sw 0 = 1 := by decide
  have h1 : sw 1 = 0 := by decide
  have h2 : sw 2 = 2 := by decide
  have h3 : sw 3 = 3 := by decide
  fin_cases i
  · change q.1 (sw 0) + t = q.1 (sw 0) + ![s, t, 0, 0] (sw 0); rw [h0]; rfl
  · change q.1 (sw 1) + s = q.1 (sw 1) + ![s, t, 0, 0] (sw 1); rw [h1]; rfl
  · change q.1 (sw 2) + 0 = q.1 (sw 2) + ![s, t, 0, 0] (sw 2); rw [h2]; rfl
  · change q.1 (sw 3) + 0 = q.1 (sw 3) + ![s, t, 0, 0] (sw 3); rw [h3]; rfl

theorem rect_mono {u v u' v' : ℕ} (hu : u ≤ u') (hv : v ≤ v') : rect u v ⊆ rect u' v' := by
  rintro q ⟨h1, h2, h3, h4⟩
  exact ⟨h1, h2.trans (by exact_mod_cast hu), h3, h4.trans (by exact_mod_cast hv)⟩

theorem On.mono {u v u' v' : ℕ} {F : ZField → ℝ} (h : On u v F) (hu : u ≤ u') (hv : v ≤ v') : On u' v' F :=
  fun U U' hU => h U U' fun q hq => hU q (rect_mono hu hv hq)

theorem On.mul {u v : ℕ} {F G : ZField → ℝ} (h : On u v F) (h' : On u v G) : On u v fun U => F U * G U :=
  fun U U' hU => by change F U * G U = F U' * G U'; rw [h U U' hU, h' U U' hU]

theorem On.move {u v : ℕ} {F : ZField → ℝ} (h : On u v F) (t s : ℕ) : On (u + t) (v + s) fun U => F (move t s U) := by
  intro U U' hU
  refine h _ _ fun q hq => hU _ ?_
  obtain ⟨h1, h2, h3, h4⟩ := hq
  refine ⟨?_, ?_, ?_, ?_⟩
  · change 0 ≤ q.1 0 + (t : ℤ); positivity
  · change (if q.2 = 0 then q.1 0 + (t : ℤ) + 1 else q.1 0 + (t : ℤ)) ≤ ((u + t : ℕ) : ℤ)
    push_cast
    split_ifs at h2 ⊢ <;> linarith
  · change 0 ≤ q.1 1 + (s : ℤ); positivity
  · change (if q.2 = 1 then q.1 1 + (s : ℤ) + 1 else q.1 1 + (s : ℤ)) ≤ ((v + s : ℕ) : ℤ)
    push_cast
    split_ifs at h4 ⊢ <;> linarith

theorem On.turn {u v : ℕ} {F : ZField → ℝ} (h : On u v F) : On v u fun U => F (turn U) := by
  intro U U' hU
  refine h _ _ fun q hq => hU _ ?_
  obtain ⟨h1, h2, h3, h4⟩ := hq
  have e0 : sw.symm q.2 = 0 ↔ q.2 = 1 := (by decide : ∀ i : Fin 4, sw.symm i = 0 ↔ i = 1) q.2
  have e1 : sw.symm q.2 = 1 ↔ q.2 = 0 := (by decide : ∀ i : Fin 4, sw.symm i = 1 ↔ i = 0) q.2
  refine ⟨h3, ?_, h1, ?_⟩
  · change (if sw.symm q.2 = 0 then q.1 1 + 1 else q.1 1) ≤ (v : ℤ)
    simp only [e0]; exact h4
  · change (if sw.symm q.2 = 1 then q.1 0 + 1 else q.1 0) ≤ (u : ℤ)
    simp only [e1]; exact h2

/-! ### Functions on the strip -/

/-- A field on the strip, read as a field on `ℤ⁴`. -/
def wrapS {y l : ℕ} (W : StripField y l) : ZField :=
  fun q => W ((q.1 0, fun i => ((q.1 i.succ : ℤ) : ZMod (![y, l, l] i))), q.2)

theorem wrapS_meas {y l : ℕ} : Measurable (wrapS (y := y) (l := l)) :=
  measurable_pi_lambda _ fun _ => measurable_pi_apply _

theorem wrapS_unroll {x y l : ℕ} (U : Field (bx x y l)) : wrapS (unroll U) = unwrap U := by
  funext q
  change U (site ((q.1 0 : ℤ) : ZMod x) (fun i => ((q.1 i.succ : ℤ) : ZMod (![y, l, l] i))), q.2) =
    U (fun i => ((q.1 i : ℤ) : ZMod (bx x y l i)), q.2)
  congr 2
  funext i
  refine Fin.cases ?_ (fun j => ?_) i <;> rfl

theorem wrapS_shift {y l : ℕ} (t : ℕ) (W : StripField y l) : wrapS (shift t W) = move t 0 (wrapS W) := by
  funext q
  change W ((q.1 0 + (t : ℤ), fun i => ((q.1 i.succ : ℤ) : ZMod (![y, l, l] i))), q.2) =
    W ((q.1 0 + (t : ℤ), fun i => (((q.1 + ![(t : ℤ), 0, 0, 0]) i.succ : ℤ) : ZMod (![y, l, l] i))), q.2)
  congr 3
  funext i
  have e : (q.1 + ![(t : ℤ), 0, 0, 0]) i.succ = q.1 i.succ := by
    fin_cases i <;> simp
  rw [e]

/-- A function of the links in `rect u v` is a function of the window of the time slices `0, …, u` of the strip. -/
theorem On.strip {u v : ℕ} {F : ZField → ℝ} (h : On u v F) {y l : ℕ} (hy : v < y) :
    OnlyOn (fun W : StripField y l => F (wrapS W)) (window y l u) := by
  intro W W' hW
  refine h _ _ fun q hq => hW _ ?_
  obtain ⟨h1, h2, h3, h4⟩ := hq
  refine ⟨h1, h2, ?_⟩
  rintro ⟨hi, hs⟩
  change q.2 = 1 at hi
  rw [if_pos hi] at h4
  change ((q.1 1 : ℤ) : ZMod y) = -1 at hs
  have h5 : ((q.1 1 + 1 : ℤ) : ZMod y) = 0 := by push_cast; rw [hs]; ring
  rw [ZMod.intCast_zmod_eq_zero_iff_dvd] at h5
  have h6 := Int.le_of_dvd (by linarith) h5
  have h7 : (v : ℤ) < y := by exact_mod_cast hy
  linarith

end OnePage
#print axioms OnePage.state_turn
#print axioms OnePage.On.strip
#print axioms OnePage.On.turn
