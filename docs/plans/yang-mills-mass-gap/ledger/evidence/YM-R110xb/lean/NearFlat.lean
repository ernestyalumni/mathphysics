import Mathlib
import Box
import Gauss
import Quat
import Flat
import NFQuat
import NFGauge

/-!
# YM-R110xb, part 3: Lemma 9 of the small-torus text (almost flat is near flat)

* `near_flat`: a field of the class a whose plaquettes are all within `δ` of their signs is gauge
  equivalent, to within `1000 Λ² δ`, to one of the four flat fields `flat s`.
* `no_flat_b`: in the class b this cannot happen: `1 ≤ 1000 Λ² δ`.
* `stabilizer`: a gauge transformation that maps `flat s` to within `δ` of `flat s'` has
  `s = s'` and is within `1000 Λ² δ` of the constant `1` or of the constant `-1`.

The gauge transformation of `near_flat` is the axial gauge of `NFGauge.lean` followed by the
constant conjugation of `pair_lemma`.  The hypothesis `C Λ^k δ ≤ 1` is not used in `near_flat`.
-/

set_option maxHeartbeats 1000000
set_option autoImplicit false

noncomputable section

namespace YMR110x

/-! ### Small tools -/

theorem one_sub_a0_mul_inv (u v : SU2) : 1 - a0 (u * v⁻¹) = dq u v ^ 2 / 2 := by
  rw [one_sub_a0]
  have h := dq_mul_right (u * v⁻¹) 1 v
  rw [inv_mul_cancel_right, one_mul] at h
  rw [h]

theorem dq_of_a0_mul_inv {u v : SU2} {δ : ℝ} (hδ : 0 ≤ δ) (h : 1 - a0 (u * v⁻¹) ≤ δ ^ 2) :
    dq u v ≤ √2 * δ := by
  have h1 := dq_le_of_a0 hδ h
  have h2 := dq_mul_right (u * v⁻¹) 1 v
  rw [inv_mul_cancel_right, one_mul] at h2
  rw [h2]; exact h1

theorem a0_mul_inv_le {u v : SU2} {r : ℝ} (h : dq u v ≤ √2 * r) :
    1 - a0 (u * v⁻¹) ≤ r ^ 2 := by
  rw [one_sub_a0_mul_inv]
  have h1 := pow_le_pow_left₀ (dq_nonneg u v) h 2
  rw [mul_pow, Real.sq_sqrt (by norm_num)] at h1
  linarith

theorem dq_conj_one (g u : SU2) : dq (g * u * g⁻¹) 1 = dq u 1 := by
  have h := dq_conj g u 1
  rwa [mul_one, mul_inv_cancel] at h

theorem conj_mone (g : SU2) : g * mone * g⁻¹ = mone := by
  rw [← mone_comm, mul_inv_cancel_right]

theorem dq_conj_mone (g u : SU2) : dq (g * u * g⁻¹) mone = dq u mone := by
  have h := dq_conj g u mone
  rwa [conj_mone] at h

theorem sqrt_two_le : √2 ≤ 3 / 2 := by
  have h : √2 ≤ √((3 / 2 : ℝ) ^ 2) := Real.sqrt_le_sqrt (by norm_num)
  rwa [Real.sqrt_sq (by norm_num)] at h

/-- If `a` almost commutes with `c`, and a conjugate of `c` is near `q`, then the conjugate of
`a` almost commutes with `q`. -/
theorem conj_comm_bound (g0 a c q : SU2) :
    dq (g0 * a * g0⁻¹ * q) (q * (g0 * a * g0⁻¹))
      ≤ 2 * dq (g0 * c * g0⁻¹) q + dq (a * c * a⁻¹ * c⁻¹) 1 := by
  have t1 : dq (g0 * a * g0⁻¹ * q) (g0 * a * g0⁻¹ * (g0 * c * g0⁻¹)) = dq (g0 * c * g0⁻¹) q := by
    rw [dq_mul_left, dq_comm]
  have t3 : dq (g0 * c * g0⁻¹ * (g0 * a * g0⁻¹)) (q * (g0 * a * g0⁻¹)) = dq (g0 * c * g0⁻¹) q := by
    rw [dq_mul_right]
  have t2 : dq (g0 * a * g0⁻¹ * (g0 * c * g0⁻¹)) (g0 * c * g0⁻¹ * (g0 * a * g0⁻¹))
      = dq (a * c * a⁻¹ * c⁻¹) 1 := by
    have e1 : g0 * a * g0⁻¹ * (g0 * c * g0⁻¹) = g0 * (a * c) * g0⁻¹ := by group
    have e2 : g0 * c * g0⁻¹ * (g0 * a * g0⁻¹) = g0 * (c * a) * g0⁻¹ := by group
    rw [e1, e2, dq_conj]
    have h := dq_mul_right (a * c) (c * a) (c * a)⁻¹
    have e3 : a * c * (c * a)⁻¹ = a * c * a⁻¹ * c⁻¹ := by group
    rw [e3, mul_inv_cancel] at h
    exact h.symm
  have h1 := dq_triangle (g0 * a * g0⁻¹ * q) (g0 * a * g0⁻¹ * (g0 * c * g0⁻¹))
    (q * (g0 * a * g0⁻¹))
  have h2 := dq_triangle (g0 * a * g0⁻¹ * (g0 * c * g0⁻¹)) (g0 * c * g0⁻¹ * (g0 * a * g0⁻¹))
    (q * (g0 * a * g0⁻¹))
  linarith

variable {L : Fin 4 → ℕ}

theorem sign_corner_23 (b : Bool) : sign b (corner 2 3 : Box L) 2 3 = -1 := by
  unfold sign
  rw [if_pos]
  left
  refine ⟨rfl, rfl, ?_, ?_⟩ <;> simp [corner]

theorem sign_corner_01 : sign true (corner 0 1 : Box L) 0 1 = -1 := by
  unfold sign
  rw [if_pos]
  right
  refine ⟨rfl, rfl, rfl, ?_, ?_⟩ <;> simp [corner]

theorem sign_corner_one {b : Bool} {i j : Fin 4} (h23 : ¬(i = 2 ∧ j = 3))
    (h01 : ¬(b = true ∧ i = 0 ∧ j = 1)) : sign b (corner i j : Box L) i j = 1 := by
  unfold sign
  rw [if_neg]
  rintro (⟨h1, h2, -, -⟩ | ⟨h1, h2, h3, -, -⟩)
  · exact h23 ⟨h1, h2⟩
  · exact h01 ⟨h1, h2, h3⟩

theorem flat_wall (r : Fin 2 → Bool) (x : Box L) (i : Fin 4) (hx : x i = -1) :
    flat r (x, i) = wall r i := by
  show (if x i = -1 then wall r i else 1) = wall r i
  rw [if_pos hx]

theorem flat_one (r : Fin 2 → Bool) (x : Box L) (i : Fin 4) (hx : x i ≠ -1) :
    flat r (x, i) = 1 := by
  show (if x i = -1 then wall r i else 1) = 1
  rw [if_neg hx]

variable [∀ i, NeZero (L i)]

theorem one_le_side {Λ : ℕ} (hΛ : ∀ i, L i ≤ Λ) : (1 : ℝ) ≤ Λ := by
  have h1 : 0 < L 0 := Nat.pos_of_ne_zero (NeZero.ne (L 0))
  have h2 := hΛ 0
  exact_mod_cast (by omega : 1 ≤ Λ)

/-! ### The holonomies -/

/-- After a gauge transformation the links that do not wrap are near 1, the links that wrap in
the direction `i` are near `Ω i`, and the `Ω i` are near `±1`, `±1`, `q1`, `q2`. -/
theorem holonomies {Λ : ℕ} (hΛ : ∀ i, L i ≤ Λ) (b : Bool) (U : Field L) {δ : ℝ} (hδ : 0 ≤ δ)
    (hU : Hyp b U δ) :
    ∃ (g : Box L → SU2) (Ω : Fin 4 → SU2) (s0 s1 : Bool),
      (∀ x i, x i ≠ -1 → dq (gt g U (x, i)) 1 ≤ 3 * Λ * (√2 * δ)) ∧
      (∀ x i, x i = -1 → dq (gt g U (x, i)) (Ω i) ≤ 4 * Λ * ((1 + 6 * Λ) * (√2 * δ))) ∧
      dq (Ω 0) (sgq s0) ≤ 5 * ((8 * Λ * (1 + 6 * Λ) + 1) * (√2 * δ)) ∧
      dq (Ω 1) (sgq s1) ≤ 5 * ((8 * Λ * (1 + 6 * Λ) + 1) * (√2 * δ)) ∧
      dq (Ω 2) q1 ≤ 2 * ((8 * Λ * (1 + 6 * Λ) + 1) * (√2 * δ)) ∧
      dq (Ω 3) q2 ≤ (8 * Λ * (1 + 6 * Λ) + 1) * (√2 * δ) ∧
      (b = true → dq (Ω 0 * Ω 1 * (Ω 0)⁻¹ * (Ω 1)⁻¹) mone
        ≤ (8 * Λ * (1 + 6 * Λ) + 1) * (√2 * δ)) := by
  obtain ⟨g1, hT⟩ := exists_tree U
  have hV := hU.gt g1
  obtain ⟨η, hη⟩ : ∃ η : ℝ, η = (8 * Λ * (1 + 6 * Λ) + 1) * (√2 * δ) := ⟨_, rfl⟩
  rw [← hη]
  have hη0 : 0 ≤ η := by rw [hη]; positivity
  -- the commutators of the wrapping links
  have hc : ∀ i j : Fin 4, i < j →
      (sign b (corner i j : Box L) i j = 1 →
        dq (gt g1 U (wsite i, i) * gt g1 U (wsite j, j) * (gt g1 U (wsite i, i))⁻¹
          * (gt g1 U (wsite j, j))⁻¹) 1 ≤ η) ∧
      (sign b (corner i j : Box L) i j = -1 →
        dq (gt g1 U (wsite i, i) * gt g1 U (wsite j, j) * (gt g1 U (wsite i, i))⁻¹
          * (gt g1 U (wsite j, j))⁻¹) mone ≤ η) := by
    intro i j hij
    have h1 := corner_comm hΛ hδ hV hT hij
    have e1 : η = 8 * Λ * ((1 + 6 * Λ) * (√2 * δ)) + √2 * δ := by rw [hη]; ring
    constructor
    · intro hs
      have h2 := hV.pos hδ hij hs
      have h3 := dq_triangle (gt g1 U (wsite i, i) * gt g1 U (wsite j, j)
        * (gt g1 U (wsite i, i))⁻¹ * (gt g1 U (wsite j, j))⁻¹) (plaq (gt g1 U) (corner i j) i j) 1
      linarith
    · intro hs
      have h2 := hV.neg hδ hij hs
      have h3 := dq_triangle (gt g1 U (wsite i, i) * gt g1 U (wsite j, j)
        * (gt g1 U (wsite i, i))⁻¹ * (gt g1 U (wsite j, j))⁻¹) (plaq (gt g1 U) (corner i j) i j)
        mone
      linarith
  have h23 := (hc 2 3 (by decide)).2 (sign_corner_23 b)
  obtain ⟨g0, hg1, hg2⟩ := pair_lemma (gt g1 U (wsite 2, 2)) (gt g1 U (wsite 3, 3))
  have hcen : ∀ i : Fin 4, i = 0 ∨ i = 1 →
      ∃ s : Bool, dq (g0 * gt g1 U (wsite i, i) * g0⁻¹) (sgq s) ≤ 5 * η := by
    intro i hi
    have hi2 : i < 2 := by rcases hi with rfl | rfl <;> decide
    have hi3 : i < 3 := by rcases hi with rfl | rfl <;> decide
    have c2 := (hc i 2 hi2).1 (sign_corner_one
      (by rintro ⟨h, -⟩; rcases hi with rfl | rfl <;> exact absurd h (by decide))
      (by rintro ⟨-, -, h⟩; exact absurd h (by decide)))
    have c3 := (hc i 3 hi3).1 (sign_corner_one
      (by rintro ⟨h, -⟩; rcases hi with rfl | rfl <;> exact absurd h (by decide))
      (by rintro ⟨-, -, h⟩; exact absurd h (by decide)))
    have k1 := conj_comm_bound g0 (gt g1 U (wsite i, i)) (gt g1 U (wsite 2, 2)) q1
    have k2 := conj_comm_bound g0 (gt g1 U (wsite i, i)) (gt g1 U (wsite 3, 3)) q2
    obtain ⟨s, hs⟩ := center_lemma (g0 * gt g1 U (wsite i, i) * g0⁻¹) (ρ1 := 5 * η) (ρ2 := 3 * η)
      (by linarith) (by linarith)
    refine ⟨s, ?_⟩
    have h17 : dq (g0 * gt g1 U (wsite i, i) * g0⁻¹) (sgq s) ^ 2 ≤ (5 * η) ^ 2 := by
      nlinarith [sq_nonneg η]
    exact (le_abs_self _).trans (abs_le_of_sq_le_sq h17 (by positivity))
  obtain ⟨s0, hs0⟩ := hcen 0 (Or.inl rfl)
  obtain ⟨s1, hs1⟩ := hcen 1 (Or.inr rfl)
  have hconj : ∀ x i, gt (fun x => g0 * g1 x) U (x, i) = g0 * gt g1 U (x, i) * g0⁻¹ := by
    intro x i
    simp only [gt_apply]
    group
  refine ⟨fun x => g0 * g1 x, fun i => g0 * gt g1 U (wsite i, i) * g0⁻¹, s0, s1, ?_, ?_, hs0, hs1,
    by linarith, by linarith, ?_⟩
  · intro x i hx
    rw [hconj, dq_conj_one]
    exact nonwrap hΛ hδ hV hT i x hx
  · intro x i hx
    rw [hconj, dq_conj]
    exact wrap hΛ hδ hV hT i x hx
  · intro hb
    have h01 := (hc 0 1 (by decide)).2 (by rw [hb]; exact sign_corner_01)
    have e2 : g0 * gt g1 U (wsite 0, 0) * g0⁻¹ * (g0 * gt g1 U (wsite 1, 1) * g0⁻¹)
          * (g0 * gt g1 U (wsite 0, 0) * g0⁻¹)⁻¹ * (g0 * gt g1 U (wsite 1, 1) * g0⁻¹)⁻¹
        = g0 * (gt g1 U (wsite 0, 0) * gt g1 U (wsite 1, 1) * (gt g1 U (wsite 0, 0))⁻¹
          * (gt g1 U (wsite 1, 1))⁻¹) * g0⁻¹ := by group
    rw [e2, dq_conj_mone]
    exact h01

theorem const_bound {Λ z : ℝ} (hΛ : 1 ≤ Λ) (hz : 0 ≤ z) :
    4 * Λ * ((1 + 6 * Λ) * z) + 5 * ((8 * Λ * (1 + 6 * Λ) + 1) * z) ≤ 1000 * Λ ^ 2 * z := by
  nlinarith [mul_nonneg (mul_nonneg hz (by linarith : (0 : ℝ) ≤ Λ)) (sub_nonneg.mpr hΛ),
    mul_nonneg hz (sub_nonneg.mpr hΛ)]

end YMR110x

namespace YMR110x

/-- **Lemma 9, class a.**  Almost flat is near flat. -/
theorem near_flat : ∃ (C : ℝ) (k : ℕ), 0 < C ∧
    ∀ (L : Fin 4 → ℕ) [∀ i, NeZero (L i)] (Λ : ℕ), (∀ i, L i ≤ Λ) →
    ∀ (U : Field L) (δ : ℝ), 0 ≤ δ →
      (∀ x i j, i < j → 1 - sign false x i j * a0 (plaq U x i j) ≤ δ ^ 2) →
      C * Λ ^ k * δ ≤ 1 →
      ∃ (g : Box L → SU2) (s : Fin 2 → Bool), ∀ x i,
        1 - a0 (g x * U (x, i) * (g (x + e i))⁻¹ * (flat s (x, i))⁻¹) ≤ (C * Λ ^ k * δ) ^ 2 := by
  refine ⟨1000, 2, by norm_num, ?_⟩
  intro L _ Λ hΛ U δ hδ hU _
  have hΛ1 := one_le_side hΛ
  have hz : 0 ≤ √2 * δ := by positivity
  obtain ⟨g, Ω, s0, s1, hN, hW, h0, h1, h2, h3, -⟩ := holonomies hΛ false U hδ hU
  refine ⟨g, ![s0, s1], fun x i => ?_⟩
  apply a0_mul_inv_le
  have hcb := const_bound hΛ1 hz
  have e1 : √2 * (1000 * (Λ : ℝ) ^ 2 * δ) = 1000 * (Λ : ℝ) ^ 2 * (√2 * δ) := by ring
  rw [e1]
  have hη0 : 0 ≤ (8 * (Λ : ℝ) * (1 + 6 * Λ) + 1) * (√2 * δ) := by positivity
  show dq (gt g U (x, i)) (flat ![s0, s1] (x, i)) ≤ 1000 * (Λ : ℝ) ^ 2 * (√2 * δ)
  by_cases hx : x i = -1
  · rw [flat_wall _ x i hx]
    have hw := hW x i hx
    have key : dq (Ω i) (wall ![s0, s1] i) ≤ 5 * ((8 * (Λ : ℝ) * (1 + 6 * Λ) + 1) * (√2 * δ)) := by
      fin_cases i
      · exact h0
      · exact h1
      · show dq (Ω 2) q1 ≤ _
        linarith
      · show dq (Ω 3) q2 ≤ _
        linarith
    have htri := dq_triangle (gt g U (x, i)) (Ω i) (wall ![s0, s1] i)
    linarith
  · rw [flat_one _ x i hx]
    have hn := hN x i hx
    have h4 : 3 * (Λ : ℝ) * (√2 * δ) ≤ 1000 * (Λ : ℝ) ^ 2 * (√2 * δ) := by
      nlinarith [mul_nonneg (mul_nonneg hz (by linarith : (0 : ℝ) ≤ Λ)) (sub_nonneg.mpr hΛ1),
        mul_nonneg hz (sub_nonneg.mpr hΛ1)]
    linarith

/-- **Lemma 9, class b.**  No field of the class b is almost flat. -/
theorem no_flat_b : ∃ (C : ℝ) (k : ℕ), 0 < C ∧
    ∀ (L : Fin 4 → ℕ) [∀ i, NeZero (L i)] (Λ : ℕ), (∀ i, L i ≤ Λ) →
    ∀ (U : Field L) (δ : ℝ), 0 ≤ δ →
      (∀ x i j, i < j → 1 - sign true x i j * a0 (plaq U x i j) ≤ δ ^ 2) →
      1 ≤ C * Λ ^ k * δ := by
  refine ⟨1000, 2, by norm_num, ?_⟩
  intro L _ Λ hΛ U δ hδ hU
  have hΛ1 := one_le_side hΛ
  have hΛ0 : (0 : ℝ) ≤ Λ := by linarith
  obtain ⟨g, Ω, s0, s1, -, -, h0, h1, -, -, hb⟩ := holonomies hΛ true U hδ hU
  have hcomm := hb rfl
  have hfar := comm_signs_far (Ω 0) (Ω 1) s0 s1 h0 h1
  have e1 : (8 * (Λ : ℝ) * (1 + 6 * Λ) + 1) * δ ≤ 57 * (Λ : ℝ) ^ 2 * δ := by
    nlinarith [mul_nonneg hδ (sub_nonneg.mpr hΛ1),
      mul_nonneg (mul_nonneg hδ hΛ0) (sub_nonneg.mpr hΛ1)]
  have hX : 0 ≤ (8 * (Λ : ℝ) * (1 + 6 * Λ) + 1) * δ := by positivity
  have e2 : (8 * (Λ : ℝ) * (1 + 6 * Λ) + 1) * (√2 * δ)
      = √2 * ((8 * (Λ : ℝ) * (1 + 6 * Λ) + 1) * δ) := by ring
  have e3 := mul_le_mul_of_nonneg_right sqrt_two_le hX
  rw [e2] at hcomm hfar
  have hy : 0 ≤ (Λ : ℝ) ^ 2 * δ := by positivity
  linarith

/-- **The stabilizer of a flat field.** -/
theorem stabilizer : ∃ (C : ℝ) (k : ℕ), 0 < C ∧
    ∀ (L : Fin 4 → ℕ) [∀ i, NeZero (L i)] (Λ : ℕ), (∀ i, L i ≤ Λ) →
    ∀ (t : Box L → SU2) (s s' : Fin 2 → Bool) (δ : ℝ), 0 ≤ δ →
      (∀ x i, 1 - a0 (t x * flat s (x, i) * (t (x + e i))⁻¹ * (flat s' (x, i))⁻¹) ≤ δ ^ 2) →
      C * Λ ^ k * δ ≤ 1 →
      s = s' ∧ ((∀ x, 1 - a0 (t x) ≤ (C * Λ ^ k * δ) ^ 2)
        ∨ (∀ x, 1 - a0 (mone * t x) ≤ (C * Λ ^ k * δ) ^ 2)) := by
  refine ⟨1000, 2, by norm_num, ?_⟩
  intro L _ Λ hΛ t s s' δ hδ hH hsmall
  have hΛ1 := one_le_side hΛ
  have hΛ0 : (0 : ℝ) ≤ Λ := by linarith
  have hz : 0 ≤ √2 * δ := by positivity
  have hH' : ∀ x i, dq (t x * flat s (x, i) * (t (x + e i))⁻¹) (flat s' (x, i)) ≤ √2 * δ :=
    fun x i => dq_of_a0_mul_inv hδ (hH x i)
  have hstep : ∀ (x : Box L) (i : Fin 4), x i ≠ -1 → dq (t (x + e i)) (t x) ≤ √2 * δ := by
    intro x i hx
    have h1 := hH' x i
    rw [flat_one s x i hx, flat_one s' x i hx, mul_one] at h1
    have h2 := dq_mul_right (t x * (t (x + e i))⁻¹) 1 (t (x + e i))
    rw [inv_mul_cancel_right, one_mul] at h2
    rw [dq_comm, h2]; exact h1
  have hline : ∀ (x : Box L) (j : Fin 4),
      dq (t x) (t (Function.update x j 0)) ≤ Λ * (√2 * δ) := by
    intro x j
    have h1 := line_bound t x j (c := √2 * δ) (fun k hk => by
      have hyj : Function.update x j ((k : ℕ) : ZMod (L j)) j ≠ -1 := by
        rw [Function.update_self]; exact natCast_ne_neg_one hk
      have hsucc : Function.update x j ((k + 1 : ℕ) : ZMod (L j))
          = Function.update x j ((k : ℕ) : ZMod (L j)) + e j := by
        rw [update_add_e]; push_cast; rfl
      rw [hsucc]; exact hstep _ j hyj)
    have hval : ((x j).val : ℝ) ≤ Λ := by
      have h5 := ZMod.val_lt (x j)
      have h6 := hΛ j
      exact_mod_cast (by omega : (x j).val ≤ Λ)
    exact h1.trans (mul_le_mul_of_nonneg_right hval hz)
  have hall : ∀ x : Box L, dq (t x) (t 0) ≤ 4 * (Λ * (√2 * δ)) := by
    intro x
    have a0' := hline x 0
    have a1 := hline (Function.update x 0 0) 1
    have a2 := hline (Function.update (Function.update x 0 0) 1 0) 2
    have a3 := hline (Function.update (Function.update (Function.update x 0 0) 1 0) 2 0) 3
    have hzero : Function.update (Function.update (Function.update (Function.update x 0 0) 1 0)
        2 0) 3 0 = (0 : Box L) := by
      funext l
      fin_cases l
      · show Function.update (Function.update (Function.update (Function.update x 0 0) 1 0)
            2 0) 3 0 0 = 0
        rw [Function.update_of_ne (by decide), Function.update_of_ne (by decide),
          Function.update_of_ne (by decide), Function.update_self]
      · show Function.update (Function.update (Function.update (Function.update x 0 0) 1 0)
            2 0) 3 0 1 = 0
        rw [Function.update_of_ne (by decide), Function.update_of_ne (by decide),
          Function.update_self]
      · show Function.update (Function.update (Function.update (Function.update x 0 0) 1 0)
            2 0) 3 0 2 = 0
        rw [Function.update_of_ne (by decide), Function.update_self]
      · show Function.update (Function.update (Function.update (Function.update x 0 0) 1 0)
            2 0) 3 0 3 = 0
        rw [Function.update_self]
    rw [hzero] at a3
    have b1 := dq_triangle (t x) (t (Function.update x 0 0)) (t 0)
    have b2 := dq_triangle (t (Function.update x 0 0))
      (t (Function.update (Function.update x 0 0) 1 0)) (t 0)
    have b3 := dq_triangle (t (Function.update (Function.update x 0 0) 1 0))
      (t (Function.update (Function.update (Function.update x 0 0) 1 0) 2 0)) (t 0)
    linarith
  have hwsite : ∀ i : Fin 4, (wsite i : Box L) + e i = 0 := by
    intro i
    funext l
    unfold wsite
    by_cases hl : l = i
    · subst hl; simp [e]
    · simp [e, Pi.single_eq_of_ne hl]
  have hwi : ∀ i : Fin 4, (wsite i : Box L) i = -1 := by
    intro i; unfold wsite; simp
  obtain ⟨ε, hε⟩ : ∃ ε : ℝ, ε = (4 * Λ + 1) * (√2 * δ) := ⟨_, rfl⟩
  have hε0 : 0 ≤ ε := by rw [hε]; positivity
  have hwall : ∀ i : Fin 4, dq (t 0 * wall s i * (t 0)⁻¹) (wall s' i) ≤ ε := by
    intro i
    have h1 := hH' (wsite i) i
    rw [flat_wall s _ i (hwi i), flat_wall s' _ i (hwi i), hwsite i] at h1
    have h2 := hall (wsite i)
    have h3 : dq (t 0 * wall s i * (t 0)⁻¹) (t (wsite i) * wall s i * (t 0)⁻¹)
        = dq (t (wsite i)) (t 0) := by rw [dq_mul_right, dq_mul_right, dq_comm]
    have h4 := dq_triangle (t 0 * wall s i * (t 0)⁻¹) (t (wsite i) * wall s i * (t 0)⁻¹)
      (wall s' i)
    rw [hε]
    linarith
  have c1 : dq (t 0 * q1) (q1 * t 0) ≤ ε := by
    have h : dq (t 0 * q1 * (t 0)⁻¹) q1 ≤ ε := hwall 2
    have h2 := dq_mul_right (t 0 * q1 * (t 0)⁻¹) q1 (t 0)
    rw [inv_mul_cancel_right] at h2
    rw [h2]; exact h
  have c2 : dq (t 0 * q2) (q2 * t 0) ≤ ε := by
    have h : dq (t 0 * q2 * (t 0)⁻¹) q2 ≤ ε := hwall 3
    have h2 := dq_mul_right (t 0 * q2 * (t 0)⁻¹) q2 (t 0)
    rw [inv_mul_cancel_right] at h2
    rw [h2]; exact h
  obtain ⟨σ, hσ⟩ := center_lemma (t 0) c1 c2
  have hτ : dq (t 0) (sgq σ) ≤ ε := by
    have h17 : dq (t 0) (sgq σ) ^ 2 ≤ ε ^ 2 := by linarith
    exact (le_abs_self _).trans (abs_le_of_sq_le_sq h17 hε0)
  have hy : 0 ≤ (Λ : ℝ) ^ 2 * δ := by positivity
  have hε2 : ε < 2 := by
    have e3 := mul_le_mul_of_nonneg_right sqrt_two_le
      (by positivity : (0 : ℝ) ≤ (4 * (Λ : ℝ) + 1) * δ)
    have e4 : (4 * (Λ : ℝ) + 1) * δ ≤ 5 * (Λ : ℝ) ^ 2 * δ := by
      nlinarith [mul_nonneg hδ (sub_nonneg.mpr hΛ1),
        mul_nonneg (mul_nonneg hδ hΛ0) (sub_nonneg.mpr hΛ1)]
    have e5 : ε = √2 * ((4 * (Λ : ℝ) + 1) * δ) := by rw [hε]; ring
    linarith
  have hsgn : ∀ a b : Bool, dq (sgq a) (sgq b) ≤ ε → a = b := by
    intro a b h
    cases a <;> cases b
    · rfl
    · exfalso
      have h5 : dq (sgq false) (sgq true) = 2 := dq_one_mone
      linarith
    · exfalso
      have h5 : dq (sgq true) (sgq false) = 2 := by rw [dq_comm]; exact dq_one_mone
      linarith
    · rfl
  have e0 : s 0 = s' 0 := by
    have h : dq (t 0 * sgq (s 0) * (t 0)⁻¹) (sgq (s' 0)) ≤ ε := hwall 0
    rw [← sgq_comm, mul_inv_cancel_right] at h
    exact hsgn _ _ h
  have e1 : s 1 = s' 1 := by
    have h : dq (t 0 * sgq (s 1) * (t 0)⁻¹) (sgq (s' 1)) ≤ ε := hwall 1
    rw [← sgq_comm, mul_inv_cancel_right] at h
    exact hsgn _ _ h
  have hss : s = s' := by
    funext k
    fin_cases k
    · exact e0
    · exact e1
  refine ⟨hss, ?_⟩
  have hx : ∀ x : Box L, dq (t x) (sgq σ) ≤ √2 * ((8 * Λ + 1) * δ) := by
    intro x
    have h1 := dq_triangle (t x) (t 0) (sgq σ)
    have h2 := hall x
    have e6 : √2 * ((8 * (Λ : ℝ) + 1) * δ) = 4 * (Λ * (√2 * δ)) + (4 * Λ + 1) * (√2 * δ) := by
      ring
    rw [e6, ← hε]
    linarith
  have hfin : ((8 * (Λ : ℝ) + 1) * δ) ^ 2 ≤ (1000 * (Λ : ℝ) ^ 2 * δ) ^ 2 := by
    apply pow_le_pow_left₀ (by positivity)
    nlinarith [mul_nonneg hδ (sub_nonneg.mpr hΛ1),
      mul_nonneg (mul_nonneg hδ hΛ0) (sub_nonneg.mpr hΛ1)]
  cases σ
  · left
    intro x
    have h2 := a0_mul_inv_le (u := t x) (v := 1) (r := (8 * Λ + 1) * δ) (hx x)
    rw [inv_one, mul_one] at h2
    exact h2.trans hfin
  · right
    intro x
    have h2 := a0_mul_inv_le (u := t x) (v := mone) (r := (8 * Λ + 1) * δ) (hx x)
    rw [mone_inv, ← mone_comm] at h2
    exact h2.trans hfin

end YMR110x

end
