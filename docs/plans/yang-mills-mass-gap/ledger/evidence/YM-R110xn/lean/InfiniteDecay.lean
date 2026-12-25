import InfiniteMeasure
import Decay0
/-!
# YM-R110x: decay of correlations in the infinite long plane, and one box is enough

* `decay_time`: `Decays` on every circle `y ≥ 6 l` (`ClusterPage.lean`) passes to the limit `y → ∞`.
* `decorrelates_of`: the decay for the limit measure, in both long directions and for all displacements.
* **`box_plane_slice`**: the inequality `OneBox` on one lattice gives the limit measure, with its translation invariance and the
  rate of convergence, and the decay of correlations for the functions of one slice.
* `box_plane_of`: with `GapClusters` (functions of several slices) the decay holds for all functions of finitely many links.
-/
set_option autoImplicit false
set_option maxHeartbeats 800000
noncomputable section
namespace OnePage
open MeasureTheory Filter Topology

variable {l : ℕ} {β : ℝ}

theorem om_le (hl : l ≠ 0) (hβ : 0 ≤ β) (hbox : OneBox l β) {u v : ℕ} {F : ZField → ℝ} {a : ℝ} (hm : Measurable F)
    (ha : ∀ U, |F U| ≤ a) (hF : On u v F) : |om l β F| ≤ a := by
  have h1 := (om_tendsto hl hβ hbox hm ha hF).abs
  refine le_of_tendsto h1 ?_
  filter_upwards [eventually_ge_atTop 1] with n hn
  exact state_le (by omega) (by omega) hl hm ha

/-- If the expectations on the circle `y` converge for `x → ∞`, the limit is close to the limit of both sides. -/
theorem circle_near (hl : l ≠ 0) (hβ : 0 ≤ β) (hbox : OneBox l β) {u v : ℕ} {F : ZField → ℝ} {a : ℝ} (hm : Measurable F)
    (ha : ∀ U, |F U| ≤ a) (hF : On u v F) {y : ℕ} (h6 : 6*l ≤ y) (h4 : 4 * max u v ≤ y) {f : ℝ}
    (hf : Tendsto (fun x => state l β x y fun U => F (unwrap U)) atTop (𝓝 f)) :
    |f - om l β F| ≤ a * err l y ∧ |f| ≤ a := by
  constructor
  · refine le_of_tendsto (hf.sub_const (om l β F)).abs ?_
    filter_upwards [eventually_ge_atTop y] with x hx
    have h := om_spec hl hβ hbox hm ha hF (x := x) (y := y) (by rwa [min_eq_right hx]) (by rwa [min_eq_right hx])
    rwa [min_eq_right hx] at h
  · refine le_of_tendsto hf.abs ?_
    filter_upwards [eventually_ge_atTop 1] with x hx
    exact state_le (by omega) (by omega) hl hm ha

/-- **Decay in the direction 0** for functions of a rectangle at the origin. -/
theorem decay_time (hl : l ≠ 0) (hβ : 0 ≤ β) (hbox : OneBox l β) {u v : ℕ} {F G : ZField → ℝ} {a b : ℝ} (hFm : Measurable F)
    (hGm : Measurable G) (ha : ∀ U, |F U| ≤ a) (hb : ∀ U, |G U| ≤ b) (hF : On u v F) (hG : On u v G) {ρ : ℝ}
    (hD : ∀ y, 6*l ≤ y → Decays l β y ρ u) {t : ℕ} (ht : u ≤ t) :
    |om l β (fun U => F U * G (move t 0 U)) - om l β F * om l β G| ≤ a * b * ρ ^ (t - u) := by
  have ha0 : 0 ≤ a := (abs_nonneg _).trans (ha fun _ => 1)
  have hb0 : 0 ≤ b := (abs_nonneg _).trans (hb fun _ => 1)
  have hGt : On (u + t) v fun U => G (move t 0 U) := by
    have := hG.move t 0
    simpa using this
  have hH : On (u + t) v fun U => F U * G (move t 0 U) := (hF.mono (Nat.le_add_right _ _) le_rfl).mul hGt
  have hHm : Measurable fun U => F U * G (move t 0 U) := hFm.mul (hGm.comp (move_meas t 0))
  have hHb : ∀ U, |F U * G (move t 0 U)| ≤ a * b := fun U => by
    rw [abs_mul]; exact mul_le_mul (ha _) (hb _) (abs_nonneg _) ha0
  have key : ∀ y, 6*l + 4 * (u + t + v) + 1 ≤ y →
      |om l β (fun U => F U * G (move t 0 U)) - om l β F * om l β G| ≤ a * b * ρ ^ (t - u) + 3 * (a * b) * err l y := by
    intro y hy
    obtain ⟨f, g, c, T1, T2, T3⟩ := hD y (by omega) (fun W => F (wrapS W)) (fun W => G (wrapS W)) a b (hFm.comp wrapS_meas)
      (hGm.comp wrapS_meas) (fun _ => ha _) (fun _ => hb _) (hF.strip (by omega)) (hG.strip (by omega))
    obtain ⟨T4, T5⟩ := T3 t ht
    have T2' := T2 0
    simp only [wrapS_unroll] at T1
    simp only [wrapS_shift, wrapS_unroll, Nat.cast_zero, move_zero] at T2'
    simp only [wrapS_shift, wrapS_unroll] at T4
    have m1 : max u v ≤ u + t + v := max_le (by omega) (by omega)
    have m2 : max (u + t) v ≤ u + t + v := max_le (by omega) (by omega)
    obtain ⟨n1, -⟩ := circle_near hl hβ hbox hFm ha hF (y := y) (by omega) (by omega) T1
    obtain ⟨n2, n2'⟩ := circle_near hl hβ hbox hGm hb hG (y := y) (by omega) (by omega) T2'
    obtain ⟨n3, -⟩ := circle_near hl hβ hbox hHm hHb hH (y := y) (by omega) (by omega) T4
    have n4 := om_le hl hβ hbox hFm ha hF
    have he := err_nonneg l y
    have e : om l β (fun U => F U * G (move t 0 U)) - om l β F * om l β G =
        -(c t - om l β fun U => F U * G (move t 0 U)) + (c t - f * g) + (f - om l β F) * g + om l β F * (g - om l β G) := by
      ring
    rw [e]
    have p1 : |(f - om l β F) * g| ≤ a * err l y * b := by
      rw [abs_mul]; exact mul_le_mul n1 n2' (abs_nonneg _) (mul_nonneg ha0 he)
    have p2 : |om l β F * (g - om l β G)| ≤ a * (b * err l y) := by
      rw [abs_mul]; exact mul_le_mul n4 n2 (abs_nonneg _) ha0
    refine (abs_add_le _ _).trans ((add_le_add ((abs_add_le _ _).trans (add_le_add (abs_add_le _ _) le_rfl)) le_rfl).trans ?_)
    rw [abs_neg]
    linarith
  have h1 : Tendsto (fun y => a * b * ρ ^ (t - u) + 3 * (a * b) * err l y) atTop (𝓝 (a * b * ρ ^ (t - u) + 3 * (a * b) * 0)) :=
    ((err_tendsto hl).const_mul _).const_add _
  rw [mul_zero, add_zero] at h1
  refine ge_of_tendsto h1 ?_
  filter_upwards [eventually_ge_atTop (6*l + 4 * (u + t + v) + 1)] with y hy
  exact key y hy

/-- The decay for all displacements in the first quadrant; the rectangles are separated in the direction 0. -/
theorem decay_om (hl : l ≠ 0) (hβ : 0 ≤ β) (hbox : OneBox l β) {u v : ℕ} {F G : ZField → ℝ} {a b : ℝ} (hFm : Measurable F)
    (hGm : Measurable G) (ha : ∀ U, |F U| ≤ a) (hb : ∀ U, |G U| ≤ b) (hF : On u v F) (hG : On u v G) {ρ : ℝ} (hρ0 : 0 ≤ ρ)
    (hρ1 : ρ ≤ 1) (hD : ∀ y, 6*l ≤ y → Decays l β y ρ u) {t₁ t₂ s₁ s₂ r : ℕ} (h0 : t₁ = 0 ∨ t₂ = 0)
    (hr : u + r ≤ t₁ + t₂) :
    |om l β (fun U => F (move t₁ s₁ U) * G (move t₂ s₂ U)) - om l β F * om l β G| ≤ a * b * ρ ^ r := by
  have ha0 : 0 ≤ a := (abs_nonneg _).trans (ha fun _ => 1)
  have hb0 : 0 ≤ b := (abs_nonneg _).trans (hb fun _ => 1)
  have hF' : On u (v + s₁ + s₂) fun U => F (move 0 s₁ U) := by
    have h1 := hF.move 0 s₁
    simp only [add_zero, Nat.cast_zero] at h1
    exact h1.mono le_rfl (by omega)
  have hG' : On u (v + s₁ + s₂) fun U => G (move 0 s₂ U) := by
    have h1 := hG.move 0 s₂
    simp only [add_zero, Nat.cast_zero] at h1
    exact h1.mono le_rfl (by omega)
  have eF : om l β (fun U => F (move 0 s₁ U)) = om l β F := by
    have h1 := om_move hl hβ hbox hFm ha hF 0 s₁
    simpa only [Nat.cast_zero] using h1
  have eG : om l β (fun U => G (move 0 s₂ U)) = om l β G := by
    have h1 := om_move hl hβ hbox hGm hb hG 0 s₂
    simpa only [Nat.cast_zero] using h1
  rcases h0 with rfl | rfl
  · have h1 := decay_time hl hβ hbox (hFm.comp (move_meas 0 s₁)) (hGm.comp (move_meas 0 s₂)) (fun _ => ha _) (fun _ => hb _)
      hF' hG' hD (t := t₂) (by omega)
    have e : (fun U : ZField => F (move ((0 : ℕ) : ℤ) s₁ U) * G (move t₂ s₂ U)) =
        fun U => F (move 0 s₁ U) * G (move 0 s₂ (move t₂ 0 U)) := by
      funext U; rw [move_move, zero_add, add_zero, Nat.cast_zero]
    rw [e, ← eF, ← eG]
    refine h1.trans (mul_le_mul_of_nonneg_left (pow_le_pow_of_le_one hρ0 hρ1 (by omega)) (mul_nonneg ha0 hb0))
  · have h1 := decay_time hl hβ hbox (hGm.comp (move_meas 0 s₂)) (hFm.comp (move_meas 0 s₁)) (fun _ => hb _) (fun _ => ha _)
      hG' hF' hD (t := t₁) (by omega)
    have e : (fun U : ZField => F (move t₁ s₁ U) * G (move ((0 : ℕ) : ℤ) s₂ U)) =
        fun U => G (move 0 s₂ U) * F (move 0 s₁ (move t₁ 0 U)) := by
      funext U; rw [move_move, zero_add, add_zero, Nat.cast_zero, mul_comm]
    rw [e, ← eF, ← eG, mul_comm (om l β fun U => F (move 0 s₁ U)), mul_comm a b]
    refine h1.trans (mul_le_mul_of_nonneg_left (pow_le_pow_of_le_one hρ0 hρ1 (by omega)) (mul_nonneg hb0 ha0))

/-- **The decay of correlations for the limit measure.** -/
theorem decorrelates_of (hl : l ≠ 0) (hβ : 0 ≤ β) (hbox : OneBox l β) {μ : Measure ZField}
    (h : ∀ (u v : ℕ) (F : ZField → ℝ) (a : ℝ), Measurable F → (∀ U, |F U| ≤ a) → On u v F → ∀ t s : ℤ,
      ∫ U, F (move t s U) ∂μ = om l β F) {w : ℕ}
    (hD : ∀ u, u ≤ w → ∀ y, 6*l ≤ y → Decays l β y (Real.exp (-(13/10) / l)) u) : Decorrelates l μ w := by
  intro u v F G a b hFm hGm ha hb hF hG t s r hr
  have hl0 : (0:ℝ) < l := Nat.cast_pos.2 (Nat.pos_of_ne_zero hl)
  have ha0 : 0 ≤ a := (abs_nonneg _).trans (ha fun _ => 1)
  have hρ1 : Real.exp (-(13/10) / l) ≤ 1 := by
    rw [Real.exp_le_one_iff, neg_div]
    have : (0:ℝ) < 13/10 / l := by positivity
    linarith
  have hρr : Real.exp (-(13/10) / l) ^ r = Real.exp (-(13/10) * (r : ℝ) / l) := by
    rw [← Real.exp_nat_mul]; congr 1; ring
  obtain ⟨t₁, t₂, ht0, ht, hta⟩ : ∃ t₁ t₂ : ℕ, (t₁ = 0 ∨ t₂ = 0) ∧ (t₂ : ℤ) - t₁ = t ∧ ((t₁ + t₂ : ℕ) : ℤ) = |t| :=
    ⟨(-t).toNat, t.toNat, by omega, by omega, by rcases abs_cases t with h | h <;> push_cast <;> omega⟩
  obtain ⟨s₁, s₂, hs0, hs, hsa⟩ : ∃ s₁ s₂ : ℕ, (s₁ = 0 ∨ s₂ = 0) ∧ (s₂ : ℤ) - s₁ = s ∧ ((s₁ + s₂ : ℕ) : ℤ) = |s| :=
    ⟨(-s).toNat, s.toNat, by omega, by omega, by rcases abs_cases s with h | h <;> push_cast <;> omega⟩
  -- the product as a function of a rectangle at the origin
  have hK : On (u + t₁ + t₂) (v + s₁ + s₂) fun U => F (move t₁ s₁ U) * G (move t₂ s₂ U) :=
    ((hF.move t₁ s₁).mono (by omega) (by omega)).mul ((hG.move t₂ s₂).mono (by omega) (by omega))
  have hKm : Measurable fun U => F (move t₁ s₁ U) * G (move t₂ s₂ U) :=
    (hFm.comp (move_meas _ _)).mul (hGm.comp (move_meas _ _))
  have hKb : ∀ U : ZField, |F (move t₁ s₁ U) * G (move t₂ s₂ U)| ≤ a * b := fun U => by
    rw [abs_mul]; exact mul_le_mul (ha _) (hb _) (abs_nonneg _) ha0
  have e1 := h _ _ _ _ hKm hKb hK (-t₁) (-s₁)
  have e2 : ∀ U : ZField, F (move t₁ s₁ (move (-t₁) (-s₁) U)) * G (move t₂ s₂ (move (-t₁) (-s₁) U)) = F U * G (move t s U) := by
    intro U
    rw [move_move, move_move, add_neg_cancel, add_neg_cancel, move_zero, ← sub_eq_add_neg, ← sub_eq_add_neg, ht, hs]
  simp only [e2] at e1
  have e3 := h _ _ _ _ hFm ha hF 0 0
  have e4 := h _ _ _ _ hGm hb hG 0 0
  simp only [move_zero] at e3 e4
  rw [e1, e3, e4, ← hρr]
  rcases hr with ⟨hw, hr⟩ | ⟨hw, hr⟩
  · exact decay_om hl hβ hbox hFm hGm ha hb hF hG (Real.exp_pos _).le hρ1 (hD u hw) ht0 (by omega)
  · -- the other direction, by the exchange
    rw [← om_turn hl hβ hbox hKm hKb hK, ← om_turn hl hβ hbox hFm ha hF, ← om_turn hl hβ hbox hGm hb hG]
    have e5 : (fun U : ZField => F (move t₁ s₁ (turn U)) * G (move t₂ s₂ (turn U))) =
        fun U => F (turn (move s₁ t₁ U)) * G (turn (move s₂ t₂ U)) := by
      funext U; rw [turn_move, turn_move]
    rw [e5]
    exact decay_om (F := fun U => F (turn U)) (G := fun U => G (turn U)) hl hβ hbox (hFm.comp turn_meas) (hGm.comp turn_meas)
      (fun _ => ha _) (fun _ => hb _) hF.turn hG.turn (Real.exp_pos _).le hρ1 (hD v hw) hs0 (by omega)

/-! ### One box is enough -/

theorem reads_iff (F : ℕ → ℕ → ℝ) (y : ℕ) {ι : Type} (lam : ι → ℝ) (top : ι) :
    Reads F y lam top ↔ YMR110x.Reads F y lam top :=
  ⟨fun h => ⟨⟨h.1.1, h.1.2.1, h.1.2.2.1, h.1.2.2.2⟩, h.2⟩,
    fun h => ⟨⟨h.1.top_pos, h.1.nonneg, h.1.le_top, h.1.summable⟩, h.2⟩⟩

/-- The gap on every circle, from one box. -/
theorem gap_of_box (hl : l ≠ 0) (hβ : 0 ≤ β) (hbox : OneBox l β) {ε : ℝ} (hε : ε = 1 ∨ ε = -1) {y : ℕ} (hy : 6*l ≤ y)
    {ι : Type} {lam : ι → ℝ} {top : ι} (hr : Reads (Abox l ε β) y lam top) {j : ι} (hj : j ≠ top) :
    lam j ≤ Real.exp (-(13/10) / l) * lam top := by
  obtain ⟨hS, hk⟩ := strip_of_box hl hβ hbox hε
  exact YMR110x.gap_of_cost hS (Nat.one_le_iff_ne_zero.2 hl) hk hy ((reads_iff _ _ _ _).1 hr) hj

theorem rate_lt_one (hl : l ≠ 0) : Real.exp (-(13/10) / l) < 1 := by
  have hl0 : (0:ℝ) < l := Nat.cast_pos.2 (Nat.pos_of_ne_zero hl)
  rw [Real.exp_lt_one_iff, neg_div]
  have : (0:ℝ) < 13/10 / l := by positivity
  linarith

theorem plane_state_of (hl : l ≠ 0) (hβ : 0 ≤ β) (hbox : OneBox l β) {μ : Measure ZField} (hμ : IsProbabilityMeasure μ)
    (h : ∀ (u v : ℕ) (F : ZField → ℝ) (a : ℝ), Measurable F → (∀ U, |F U| ≤ a) → On u v F → ∀ t s : ℤ,
      ∫ U, F (move t s U) ∂μ = om l β F) : PlaneState l β μ where
  prob := hμ
  inv := state_inv h
  limit := by
    intro u v F a hm ha hF x y h6 h4
    have e := h u v F a hm ha hF 0 0
    simp only [move_zero] at e
    rw [e]
    refine (om_spec hl hβ hbox hm ha hF h6 h4).trans (le_of_eq ?_)
    unfold err; ring

/-- **One box is enough**, with the decay for the functions of one slice. -/
theorem box_plane_slice (l : ℕ) (β : ℝ) (hl : l ≠ 0) (hβ : 0 ≤ β) (hbox : OneBox l β) :
    ∃ μ : Measure ZField, PlaneState l β μ ∧ Decorrelates l μ 0 := by
  haveI : NeZero l := ⟨hl⟩
  obtain ⟨μ, hμ, h⟩ := exists_state hβ hbox
  refine ⟨μ, plane_state_of hl hβ hbox hμ h, decorrelates_of hl hβ hbox h fun u hu y hy => ?_⟩
  obtain rfl : u = 0 := by omega
  exact decays_zero l y β _ hl (by omega) hβ (Real.exp_pos _).le (rate_lt_one hl)
    fun ι lam top hr j hj => gap_of_box hl hβ hbox (Or.inl rfl) hy hr hj

/-- **One box is enough**, if `GapClusters` holds. -/
theorem box_plane_of (hG : GapClusters) : BoxPlane := by
  intro l β hl hβ hbox
  haveI : NeZero l := ⟨hl⟩
  obtain ⟨μ, hμ, h⟩ := exists_state hβ hbox
  refine ⟨μ, plane_state_of hl hβ hbox hμ h, fun w => decorrelates_of hl hβ hbox h fun u _ y hy => ?_⟩
  exact hG l y β _ hl (by omega) hβ (Real.exp_pos _).le (rate_lt_one hl)
    (fun ι lam top hr j hj => gap_of_box hl hβ hbox (Or.inl rfl) hy hr hj) u

end OnePage
#print axioms OnePage.decorrelates_of
#print axioms OnePage.box_plane_slice
#print axioms OnePage.box_plane_of
