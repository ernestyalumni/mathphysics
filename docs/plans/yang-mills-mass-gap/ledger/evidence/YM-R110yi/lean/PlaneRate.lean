import InfiniteOne
import JointImplies
import PlaneRatePage
/-!
# YM-R110yi: correlations on the infinite plane decay with the rate of the lowest mass, the proof

* `decay_time_seq`, `decay_om_seq`, `decorrelatesAt_of`: the theorems `decay_time`, `decay_om`, `decorrelates_of` of `InfiniteDecay.lean`, with the
  same proofs.  There the decay in the time is asked for on **every** circle `y ≥ 6 l` and has the rate `exp (-1.3 / l)`.  The proofs use it on
  long circles only, because the state on the plane is the limit `y → ∞`.  Here it is asked for on a sequence of circles that get long, with any
  rate `exp (-m / l)`, `m ≥ 0`.
* `plane_eq_om`: a measure with the properties `PlaneState` has the integrals `om`, the limits of the states on the boxes.
* `decays_of_gap`: on one circle, the gap of the sector without flux gives the decay in the time (`gapClusters`, YM-R110xm).
* **`box_plane_rate : BoxPlaneRate`**, **`joint_plane_rate_one : JointPlaneRate`** (the statements of `PlaneRatePage.lean`).
* `joint_plane_rate`: the same on every lattice of a sequence as in `TheoremJoint`; the hypotheses are clauses of `TheoremJoint`, word for word,
  with `0 < a` and `0 ≤ β 0`.
-/
set_option autoImplicit false
set_option maxHeartbeats 800000
noncomputable section
namespace OnePage
open MeasureTheory Filter Topology

variable {l : ℕ} {β : ℝ}

/-- **Decay in the direction 0** for functions of a rectangle at the origin, from the decay on a sequence of circles that get long.
(`decay_time` of `InfiniteDecay.lean`, where the decay is asked for on every circle `y ≥ 6 l`; the proof is the same.) -/
theorem decay_time_seq (hl : l ≠ 0) (hβ : 0 ≤ β) (hbox : OneBox l β) {u v : ℕ} {F G : ZField → ℝ} {a b : ℝ} (hFm : Measurable F)
    (hGm : Measurable G) (ha : ∀ U, |F U| ≤ a) (hb : ∀ U, |G U| ≤ b) (hF : On u v F) (hG : On u v G) {ρ : ℝ}
    {φ : ℕ → ℕ} (hφ : Tendsto φ atTop atTop) (hD : ∀ n, Decays l β (φ n) ρ u) {t : ℕ} (ht : u ≤ t) :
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
  have key : ∀ n, 6*l + 4 * (u + t + v) + 1 ≤ φ n →
      |om l β (fun U => F U * G (move t 0 U)) - om l β F * om l β G| ≤ a * b * ρ ^ (t - u) + 3 * (a * b) * err l (φ n) := by
    intro n hy
    obtain ⟨f, g, c, T1, T2, T3⟩ := hD n (fun W => F (wrapS W)) (fun W => G (wrapS W)) a b (hFm.comp wrapS_meas)
      (hGm.comp wrapS_meas) (fun _ => ha _) (fun _ => hb _) (hF.strip (by omega)) (hG.strip (by omega))
    obtain ⟨T4, T5⟩ := T3 t ht
    have T2' := T2 0
    simp only [wrapS_unroll] at T1
    simp only [wrapS_shift, wrapS_unroll, Nat.cast_zero, move_zero] at T2'
    simp only [wrapS_shift, wrapS_unroll] at T4
    have m1 : max u v ≤ u + t + v := max_le (by omega) (by omega)
    have m2 : max (u + t) v ≤ u + t + v := max_le (by omega) (by omega)
    obtain ⟨n1, -⟩ := circle_near hl hβ hbox hFm ha hF (y := φ n) (by omega) (by omega) T1
    obtain ⟨n2, n2'⟩ := circle_near hl hβ hbox hGm hb hG (y := φ n) (by omega) (by omega) T2'
    obtain ⟨n3, -⟩ := circle_near hl hβ hbox hHm hHb hH (y := φ n) (by omega) (by omega) T4
    have n4 := om_le hl hβ hbox hFm ha hF
    have he := err_nonneg l (φ n)
    have e : om l β (fun U => F U * G (move t 0 U)) - om l β F * om l β G =
        -(c t - om l β fun U => F U * G (move t 0 U)) + (c t - f * g) + (f - om l β F) * g + om l β F * (g - om l β G) := by
      ring
    rw [e]
    have p1 : |(f - om l β F) * g| ≤ a * err l (φ n) * b := by
      rw [abs_mul]; exact mul_le_mul n1 n2' (abs_nonneg _) (mul_nonneg ha0 he)
    have p2 : |om l β F * (g - om l β G)| ≤ a * (b * err l (φ n)) := by
      rw [abs_mul]; exact mul_le_mul n4 n2 (abs_nonneg _) ha0
    refine (abs_add_le _ _).trans ((add_le_add ((abs_add_le _ _).trans (add_le_add (abs_add_le _ _) le_rfl)) le_rfl).trans ?_)
    rw [abs_neg]
    linarith
  have h1 : Tendsto (fun n => a * b * ρ ^ (t - u) + 3 * (a * b) * err l (φ n)) atTop (𝓝 (a * b * ρ ^ (t - u) + 3 * (a * b) * 0)) :=
    (((err_tendsto hl).comp hφ).const_mul _).const_add _
  rw [mul_zero, add_zero] at h1
  refine ge_of_tendsto h1 ?_
  filter_upwards [hφ.eventually (eventually_ge_atTop (6*l + 4 * (u + t + v) + 1))] with n hn
  exact key n hn

/-- The decay for all displacements in the first quadrant; the rectangles are separated in the direction 0. -/
theorem decay_om_seq (hl : l ≠ 0) (hβ : 0 ≤ β) (hbox : OneBox l β) {u v : ℕ} {F G : ZField → ℝ} {a b : ℝ} (hFm : Measurable F)
    (hGm : Measurable G) (ha : ∀ U, |F U| ≤ a) (hb : ∀ U, |G U| ≤ b) (hF : On u v F) (hG : On u v G) {ρ : ℝ} (hρ0 : 0 ≤ ρ)
    (hρ1 : ρ ≤ 1) {φ : ℕ → ℕ} (hφ : Tendsto φ atTop atTop) (hD : ∀ n, Decays l β (φ n) ρ u) {t₁ t₂ s₁ s₂ r : ℕ}
    (h0 : t₁ = 0 ∨ t₂ = 0)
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
  · have h1 := decay_time_seq hl hβ hbox (hFm.comp (move_meas 0 s₁)) (hGm.comp (move_meas 0 s₂)) (fun _ => ha _) (fun _ => hb _)
      hF' hG' hφ hD (t := t₂) (by omega)
    have e : (fun U : ZField => F (move ((0 : ℕ) : ℤ) s₁ U) * G (move t₂ s₂ U)) =
        fun U => F (move 0 s₁ U) * G (move 0 s₂ (move t₂ 0 U)) := by
      funext U; rw [move_move, zero_add, add_zero, Nat.cast_zero]
    rw [e, ← eF, ← eG]
    refine h1.trans (mul_le_mul_of_nonneg_left (pow_le_pow_of_le_one hρ0 hρ1 (by omega)) (mul_nonneg ha0 hb0))
  · have h1 := decay_time_seq hl hβ hbox (hGm.comp (move_meas 0 s₂)) (hFm.comp (move_meas 0 s₁)) (fun _ => hb _) (fun _ => ha _)
      hG' hF' hφ hD (t := t₁) (by omega)
    have e : (fun U : ZField => F (move t₁ s₁ U) * G (move ((0 : ℕ) : ℤ) s₂ U)) =
        fun U => G (move 0 s₂ U) * F (move 0 s₁ (move t₁ 0 U)) := by
      funext U; rw [move_move, zero_add, add_zero, Nat.cast_zero, mul_comm]
    rw [e, ← eF, ← eG, mul_comm (om l β fun U => F (move 0 s₁ U)), mul_comm a b]
    refine h1.trans (mul_le_mul_of_nonneg_left (pow_le_pow_of_le_one hρ0 hρ1 (by omega)) (mul_nonneg hb0 ha0))

/-- **The decay of correlations for the limit measure, with the rate `m / l`.** -/
theorem decorrelatesAt_of (hl : l ≠ 0) (hβ : 0 ≤ β) (hbox : OneBox l β) {μ : Measure ZField}
    (h : ∀ (u v : ℕ) (F : ZField → ℝ) (a : ℝ), Measurable F → (∀ U, |F U| ≤ a) → On u v F → ∀ t s : ℤ,
      ∫ U, F (move t s U) ∂μ = om l β F) {w : ℕ} {m : ℝ} (hm0 : 0 ≤ m) {φ : ℕ → ℕ} (hφ : Tendsto φ atTop atTop)
    (hD : ∀ u, u ≤ w → ∀ n, Decays l β (φ n) (Real.exp (-m / l)) u) : DecorrelatesAt l μ w m := by
  intro u v F G a b hFm hGm ha hb hF hG t s r hr
  have hl0 : (0:ℝ) < l := Nat.cast_pos.2 (Nat.pos_of_ne_zero hl)
  have ha0 : 0 ≤ a := (abs_nonneg _).trans (ha fun _ => 1)
  have hρ1 : Real.exp (-m / l) ≤ 1 := by
    rw [Real.exp_le_one_iff, neg_div]
    have : (0:ℝ) ≤ m / l := div_nonneg hm0 hl0.le
    linarith
  have hρr : Real.exp (-m / l) ^ r = Real.exp (-m * (r : ℝ) / l) := by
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
  · exact decay_om_seq hl hβ hbox hFm hGm ha hb hF hG (Real.exp_pos _).le hρ1 hφ (hD u hw) ht0 (by omega)
  · -- the other direction, by the exchange
    rw [← om_turn hl hβ hbox hKm hKb hK, ← om_turn hl hβ hbox hFm ha hF, ← om_turn hl hβ hbox hGm hb hG]
    have e5 : (fun U : ZField => F (move t₁ s₁ (turn U)) * G (move t₂ s₂ (turn U))) =
        fun U => F (turn (move s₁ t₁ U)) * G (turn (move s₂ t₂ U)) := by
      funext U; rw [turn_move, turn_move]
    rw [e5]
    exact decay_om_seq (F := fun U => F (turn U)) (G := fun U => G (turn U)) hl hβ hbox (hFm.comp turn_meas) (hGm.comp turn_meas)
      (fun _ => ha _) (fun _ => hb _) hF.turn hG.turn (Real.exp_pos _).le hρ1 hφ (hD v hw) hs0 (by omega)

/-- The integrals of a state of the plane are the limits `om` of the states on the boxes. -/
theorem plane_eq_om (hl : l ≠ 0) (hβ : 0 ≤ β) (hbox : OneBox l β) {μ : Measure ZField} (hμ : PlaneState l β μ)
    (u v : ℕ) (F : ZField → ℝ) (a : ℝ) (hm : Measurable F) (ha : ∀ U, |F U| ≤ a) (hF : On u v F) (t s : ℤ) :
    ∫ U, F (move t s U) ∂μ = om l β F := by
  have e1 : ∫ U, F (move t s U) ∂μ = ∫ U, F U ∂μ := by
    have h1 : ∫ U, F U ∂(μ.map (move t s)) = ∫ U, F (move t s U) ∂μ :=
      integral_map (move_meas t s).aemeasurable hm.stronglyMeasurable.aestronglyMeasurable
    rw [← h1, hμ.inv t s]
  rw [e1]
  have h1 := om_tendsto hl hβ hbox hm ha hF
  have h2 : Tendsto (fun n : ℕ => state l β n n fun U => F (unwrap U)) atTop (𝓝 (∫ U, F U ∂μ)) := by
    rw [tendsto_iff_norm_sub_tendsto_zero]
    have h3 := (err_tendsto hl).const_mul a
    rw [mul_zero] at h3
    refine squeeze_zero' (Eventually.of_forall fun n => norm_nonneg _) ?_ h3
    filter_upwards [eventually_ge_atTop (6*l), eventually_ge_atTop (4 * max u v)] with n hn1 hn2
    have h4 := hμ.limit u v F a hm ha hF n n (by rwa [min_self]) (by rwa [min_self])
    rw [min_self] at h4
    rw [Real.norm_eq_abs]
    refine h4.trans (le_of_eq ?_)
    unfold err; ring
  exact tendsto_nhds_unique h2 h1

/-- The decay in the time on one circle, from the gap of the sector without flux. -/
theorem decays_of_gap (hl : l ≠ 0) (hβ : 0 ≤ β) {y : ℕ} (hy : y ≠ 0) {m : ℝ} (hm : 0 < m)
    (h : ∀ (ι : Type) (lam : ι → ℝ) (top : ι), Reads (Abox l 1 β) y lam top → ∀ j, j ≠ top → lam j ≤ Real.exp (-m / l) * lam top)
    (u : ℕ) : Decays l β y (Real.exp (-m / l)) u := by
  have hl0 : (0:ℝ) < l := Nat.cast_pos.2 (Nat.pos_of_ne_zero hl)
  have hρ : Real.exp (-m / l) < 1 := by
    rw [Real.exp_lt_one_iff, neg_div]
    have : (0:ℝ) < m / l := div_pos hm hl0
    linarith
  exact gapClusters l y β _ hl hy hβ (Real.exp_pos _).le hρ h u

/-- **One lattice: the rate of the decay on the plane is the gap of the long circles.** -/
theorem box_plane_rate : BoxPlaneRate := by
  intro l β m μ hl hβ hm hbox hμ hgap w
  choose φ hφ1 hφ2 using hgap
  have hψ : Tendsto (fun n : ℕ => φ (n + 1)) atTop atTop :=
    tendsto_atTop_atTop.2 fun b => ⟨b, fun n hn => le_trans hn (le_trans (Nat.le_add_right n 1) (hφ1 (n + 1)))⟩
  refine decorrelatesAt_of hl hβ hbox (plane_eq_om hl hβ hbox hμ) hm.le hψ ?_
  intro u _ n
  have hy : φ (n + 1) ≠ 0 := by
    have := hφ1 (n + 1)
    omega
  exact decays_of_gap hl hβ hy hm (hφ2 (n + 1)) u

/-- **A lattice of the joint theorem**: the correlations on the infinite plane decay with the rate `a / l`. -/
theorem joint_plane_rate_one : JointPlaneRate := by
  intro a b l β σ μ hl hβ ha h w
  have hgap : ∀ k : ℕ, ∃ y : ℕ, k ≤ y ∧ ∀ (ι : Type) (lam : ι → ℝ) (top : ι), Reads (Abox l 1 β) y lam top →
      ∀ j, j ≠ top → lam j ≤ Real.exp (-a / l) * lam top := by
    intro k
    refine ⟨(k + 1) * l, ?_, fun ι lam top hr => ((h.mass (k + 1) (Nat.le_add_left 1 k) 1 (Or.inl rfl)).2 ι lam top hr).1⟩
    calc k ≤ k + 1 := Nat.le_add_right k 1
      _ = (k + 1) * 1 := (Nat.mul_one _).symm
      _ ≤ (k + 1) * l := Nat.mul_le_mul le_rfl (Nat.one_le_iff_ne_zero.2 hl)
  exact box_plane_rate l β a μ hl hβ ha h.box h.plane hgap w

/-- **The decay with the rate of the lowest mass on every lattice of the joint theorem.** -/
theorem joint_plane_rate {a b : ℝ} {P : ℕ} {d : ℕ → ℕ} {β σ : ℕ → ℝ} {μ : ℕ → Measure ZField} (ha : 0 < a) (h0 : 0 ≤ β 0)
    (hd : ∀ N, 3 ^ N ≤ d N)
    (hw : ∀ N, |β N - β 0 - 11 / (3 * Real.pi ^ 2) * Real.log (d N)| ≤ Real.log (d N) / 10 ^ 6)
    (hl : ∀ N, OnLattice a b (P * d N) (β N) (σ N) (μ N)) (N w : ℕ) : DecorrelatesAt (P * d N) (μ N) w a := by
  have l0 : P * d N ≠ 0 := (Nat.lt_of_lt_of_le Nat.zero_lt_one (tensionBox_side (hl N).flux)).ne'
  have d1 : (1 : ℝ) ≤ d N := by exact_mod_cast (Nat.one_le_pow N 3 (by norm_num)).trans (hd N)
  have b0 : 0 ≤ β N := by
    have h1 := coupling_low (hd N) (hw N)
    have h2 : 0 ≤ Real.log (d N : ℝ) := Real.log_nonneg d1
    linarith
  exact joint_plane_rate_one a b (P * d N) (β N) (σ N) (μ N) l0 b0 ha (hl N) w

end OnePage
#print axioms OnePage.decorrelatesAt_of
#print axioms OnePage.box_plane_rate
#print axioms OnePage.joint_plane_rate_one
#print axioms OnePage.joint_plane_rate
