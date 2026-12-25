import InfiniteShift
import InfiniteWindow
import InfiniteNum
/-!
# YM-R110x: the limit of both long sides, for one function at a time

* `strip_of_box`: the inequality `OneBox` for the sector `ε` gives the strip and the cost of `Criterion.lean`.
* `om l β F`: the limit of the states of `F` on the boxes `(n, n)`.
* `om_spec`: `|state l β x y F - om l β F| ≤ 3 a exp (-(13/40) min (x, y) / l)` for a function of the links in `rect u v` with
  the bound `a`, as soon as `min (x, y) ≥ 6 l` and `≥ 4 max (u, v)`.
* `om_move`, `om_turn`: `om` does not change under translations and under the exchange of the long directions.  (`om_le` in
  `InfiniteDecay.lean`: it is bounded by the bound of the function.)
-/
set_option autoImplicit false
noncomputable section
namespace OnePage
open MeasureTheory Filter Topology
open YMR110x (exc)

variable {l : ℕ} {β : ℝ}

theorem strip_of_box (hl : l ≠ 0) (hβ : 0 ≤ β) (h : OneBox l β) {ε : ℝ} (hε : ε = 1 ∨ ε = -1) :
    YMR110x.Strip (YMR110x.Abox l ε β) ∧ YMR110x.cost (YMR110x.Abox l ε β) (3*l) (6*l) ≤ 84/10000 := by
  haveI : NeZero l := ⟨hl⟩
  obtain ⟨h1, h2⟩ := h ε hε
  change 0 < YMR110x.Abox l ε β (3*l) (6*l) at h1
  change YMR110x.Abox l ε β (3*l) (6*l) ^ 2 ≤ Real.exp (84/10000) * YMR110x.Abox l ε β (6*l) (6*l) at h2
  have hl1 : 1 ≤ l := Nat.one_le_iff_ne_zero.2 hl
  have hD : 0 < YMR110x.Abox l ε β (6*l) (6*l) := by
    by_contra hn
    have h4 := mul_nonpos_of_nonneg_of_nonpos (Real.exp_pos (84/10000)).le (not_lt.1 hn)
    nlinarith [pow_pos h1 2]
  refine ⟨YMR110x.strip hβ hε l (show 2 ≤ 3*l by omega) (show 2 ≤ 6*l by omega) h1.ne', ?_⟩
  unfold YMR110x.cost
  rw [show 2*(3*l) = 6*l by ring]
  have h4 := Real.log_le_log (pow_pos h1 2) h2
  rw [Real.log_mul (Real.exp_pos _).ne' hD.ne', Real.log_exp, Real.log_pow] at h4
  push_cast at h4
  linarith

/-- The expectations of a function on the boxes, in the form that the numeric part needs. -/
theorem oneWay (hl : l ≠ 0) (hβ : 0 ≤ β) {w : ℕ} {F : ZField → ℝ} {a : ℝ} (hm : Measurable F) (ha : ∀ U, |F U| ≤ a)
    (hF : On w w F) : YMR110x.OneWay (YMR110x.Abox l 1 β) (fun x y => state l β x y fun U => F (unwrap U)) a w := by
  intro y hy ι lam top hr
  obtain ⟨g, -, hg⟩ := window_bound l β hl hβ w y (fun W => F (wrapS W)) a (by omega) (hm.comp wrapS_meas) (fun W => ha _)
    (hF.strip (by omega)) ι lam top hr
  simp only [wrapS_unroll] at hg
  exact ⟨g, hg⟩

/-- **The limit of both long sides.** -/
theorem two_sides (hl : l ≠ 0) (hβ : 0 ≤ β) (hbox : OneBox l β) {u v : ℕ} {F : ZField → ℝ} {a : ℝ} (hm : Measurable F)
    (ha : ∀ U, |F U| ≤ a) (hF : On u v F) : ∃ ω : ℝ, ∀ x y : ℕ, 6*l ≤ min x y → 4 * max u v ≤ min x y →
      |state l β x y (fun U => F (unwrap U)) - ω| ≤ 3 * a * Real.exp (-(13/40) * ((min x y : ℕ) : ℝ) / l) := by
  obtain ⟨hS, hk⟩ := strip_of_box hl hβ hbox (Or.inl rfl)
  have ha0 : 0 ≤ a := (abs_nonneg _).trans (ha fun _ => 1)
  have hF' : On (max u v) (max u v) F := hF.mono (le_max_left _ _) (le_max_right _ _)
  have h1 := oneWay hl hβ hm ha hF'
  have h2 : YMR110x.OneWay (YMR110x.Abox l 1 β) (fun x y => state l β y x fun U => F (unwrap U)) a (max u v) := by
    have h3 := oneWay (F := fun U => F (turn U)) hl hβ (hm.comp turn_meas) (fun U => ha _) hF'.turn
    have e : ∀ x y : ℕ, state l β y x (fun U => F (unwrap U)) = state l β x y fun U => F (turn (unwrap U)) :=
      fun x y => state_turn l β y x hm
    simp only [e]
    exact h3
  exact YMR110x.plane_limit hS (Nat.one_le_iff_ne_zero.2 hl) hk ha0 h1 h2

/-- The limit of the states on the boxes `(n, n)`. -/
def om (l : ℕ) (β : ℝ) (F : ZField → ℝ) : ℝ := limUnder atTop fun n : ℕ => state l β n n fun U => F (unwrap U)

/-- The error at the size `n`. -/
def err (l n : ℕ) : ℝ := 3 * Real.exp (-(13/40) * (n : ℝ) / l)

theorem err_nonneg (l n : ℕ) : 0 ≤ err l n := mul_nonneg (by norm_num) (Real.exp_pos _).le

theorem err_tendsto (hl : l ≠ 0) : Tendsto (err l) atTop (𝓝 0) := by
  have hl0 : (0:ℝ) < l := Nat.cast_pos.2 (Nat.pos_of_ne_zero hl)
  have h1 : Tendsto (fun n : ℕ => -(13/40) * (n : ℝ) / l) atTop atBot := by
    have h2 : Tendsto (fun n : ℕ => (13/40 / l : ℝ) * (n : ℝ)) atTop atTop :=
      tendsto_natCast_atTop_atTop.const_mul_atTop (by positivity)
    refine (tendsto_neg_atTop_atBot.comp h2).congr fun n => ?_
    change -((13/40 / l : ℝ) * (n : ℝ)) = _
    ring
  have h3 := (Real.tendsto_exp_atBot.comp h1).const_mul 3
  rw [mul_zero] at h3
  exact h3

section Om
variable (hl : l ≠ 0) (hβ : 0 ≤ β) (hbox : OneBox l β) {u v : ℕ} {F : ZField → ℝ} {a : ℝ} (hm : Measurable F)
  (ha : ∀ U, |F U| ≤ a) (hF : On u v F)
include hl hβ hbox hm ha hF

theorem om_spec {x y : ℕ} (h6 : 6*l ≤ min x y) (h4 : 4 * max u v ≤ min x y) :
    |state l β x y (fun U => F (unwrap U)) - om l β F| ≤ a * err l (min x y) := by
  obtain ⟨ω, hω⟩ := two_sides hl hβ hbox hm ha hF
  have h1 : Tendsto (fun n : ℕ => state l β n n fun U => F (unwrap U)) atTop (𝓝 ω) := by
    rw [tendsto_iff_norm_sub_tendsto_zero]
    have h2 := (err_tendsto hl).const_mul a
    rw [mul_zero] at h2
    refine squeeze_zero' (Eventually.of_forall fun n => norm_nonneg _) ?_ h2
    filter_upwards [eventually_ge_atTop (6*l), eventually_ge_atTop (4 * max u v)] with n hn1 hn2
    have h3 := hω n n (by rwa [min_self]) (by rwa [min_self])
    rw [min_self] at h3
    rw [Real.norm_eq_abs]
    refine h3.trans (le_of_eq ?_)
    unfold err; ring
  have h2 : om l β F = ω := h1.limUnder_eq
  rw [h2]
  refine (hω x y h6 h4).trans (le_of_eq ?_)
  unfold err; ring

theorem om_tendsto : Tendsto (fun n : ℕ => state l β n n fun U => F (unwrap U)) atTop (𝓝 (om l β F)) := by
  rw [tendsto_iff_norm_sub_tendsto_zero]
  have h2 := (err_tendsto hl).const_mul a
  rw [mul_zero] at h2
  refine squeeze_zero' (Eventually.of_forall fun n => norm_nonneg _) ?_ h2
  filter_upwards [eventually_ge_atTop (6*l), eventually_ge_atTop (4 * max u v)] with n hn1 hn2
  have h3 := om_spec hl hβ hbox hm ha hF (x := n) (y := n) (by rwa [min_self]) (by rwa [min_self])
  rwa [min_self] at h3

theorem om_move (t s : ℕ) : om l β (fun U => F (move t s U)) = om l β F := by
  have h1 := om_tendsto hl hβ hbox hm ha hF
  have h2 := om_tendsto (F := fun U => F (move t s U)) hl hβ hbox (hm.comp (move_meas t s)) (fun U => ha _) (hF.move t s)
  refine tendsto_nhds_unique (h2.congr' ?_) h1
  filter_upwards [eventually_gt_atTop (u + v + s)] with n hn
  exact state_move β hl hm hF (by omega) t s (by omega)

theorem om_turn : om l β (fun U => F (turn U)) = om l β F := by
  have h1 := om_tendsto hl hβ hbox hm ha hF
  have h2 := om_tendsto (F := fun U => F (turn U)) hl hβ hbox (hm.comp turn_meas) (fun U => ha _) hF.turn
  exact tendsto_nhds_unique (h2.congr fun n => (state_turn l β n n hm).symm) h1
end Om

end OnePage
#print axioms OnePage.two_sides
#print axioms OnePage.om_spec
#print axioms OnePage.om_move
#print axioms OnePage.om_turn
