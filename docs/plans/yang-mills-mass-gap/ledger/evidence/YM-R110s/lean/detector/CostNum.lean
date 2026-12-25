import QuadForm
/-!
# YM-R110sd, Lemma 2: the numbers

`y = n²`, `K₂` is the bound of the curvature of the vortex, `K₃` that of its change from site to site, `τ'` the bound of the plaquettes of the
given field.  If `y K₂ ≤ P` and everything else is at most a small number `η`, then the total cost is at most `20 P² b / κ`.  The constant does
not depend on the number `κ` of the copies; `η` does.
-/
set_option autoImplicit false
set_option maxHeartbeats 400000
noncomputable section
namespace YMR110sd

/-- The constant in front of the small number. -/
def Zc (σ A P : ℝ) : ℝ := 12 * A ^ 2 * (2 / σ + P) ^ 2 + 4 * A * (1 + P ^ 2) + P ^ 2 + 4 * A + 9

variable {κ y b β σ A Λ η P K₂ K₃ τ' ts Lb : ℝ} {r : ℕ}

theorem sq_le_of {x z : ℝ} (h0 : 0 ≤ x) (h : x ≤ z) : x ^ 2 ≤ z ^ 2 := pow_le_pow_left₀ h0 h 2

theorem div_le_self' (hκ : 1 ≤ κ) {x : ℝ} (hx : 0 ≤ x) : x / κ ≤ x := div_le_self hx hκ

theorem yT (hκ : 1 ≤ κ) (hy : 0 ≤ y) (K20 : 0 ≤ K₂) (τ0 : 0 ≤ τ') (ha : y * τ' ≤ η) (hb : y * K₂ ≤ P) :
    y ^ 2 * Real.sqrt (τ' ^ 2 + K₂ ^ 2 / κ) ^ 2 ≤ η ^ 2 + P ^ 2 / κ := by
  have κ0 : 0 < κ := by linarith
  rw [Real.sq_sqrt (by positivity)]
  have h1 := sq_le_of (mul_nonneg hy τ0) ha
  have h2 := div_le_div_of_nonneg_right (sq_le_of (mul_nonneg hy K20) hb) κ0.le
  calc y ^ 2 * (τ' ^ 2 + K₂ ^ 2 / κ) = (y * τ') ^ 2 + (y * K₂) ^ 2 / κ := by ring
    _ ≤ _ := add_le_add h1 h2

theorem ym (hκ : 1 ≤ κ) (hy : 0 ≤ y) (K20 : 0 ≤ K₂) (hb : y * K₂ ≤ P) : y ^ 2 * (K₂ / Real.sqrt κ) ^ 2 ≤ P ^ 2 / κ := by
  have κ0 : 0 < κ := by linarith
  rw [div_pow, Real.sq_sqrt κ0.le]
  have h2 := div_le_div_of_nonneg_right (sq_le_of (mul_nonneg hy K20) hb) κ0.le
  calc y ^ 2 * (K₂ ^ 2 / κ) = (y * K₂) ^ 2 / κ := by ring
    _ ≤ _ := h2

theorem yell (hκ : 1 ≤ κ) (hy : 0 ≤ y) (hσ : 0 < σ) (hA : 0 ≤ A) (η0 : 0 < η) (P1 : 1 ≤ P) (K20 : 0 ≤ K₂) (K30 : 0 ≤ K₃) (τ0 : 0 ≤ τ')
    (ha : y * τ' ≤ η) (hb : y * K₂ ≤ P) (hc : y * K₃ ≤ η) (hd : Real.exp (-(σ * r)) ≤ η) :
    y * ellErr σ A r (K₂ / Real.sqrt κ) (Real.sqrt (τ' ^ 2 + K₃ ^ 2 / κ)) ≤ η * (A * (2 / σ + P)) := by
  have κ0 : 0 < κ := by linarith
  have h1 : y * Real.sqrt (τ' ^ 2 + K₃ ^ 2 / κ) ≤ 2 * η := by
    refine le_of_sq_le_sq ?_ (by linarith)
    have h2 := yT hκ hy K30 τ0 ha hc
    have h3 := div_le_self' hκ (sq_nonneg η)
    rw [mul_pow]; nlinarith
  have h4 : y * (K₂ / Real.sqrt κ) ≤ P := by
    refine le_of_sq_le_sq ?_ (by linarith)
    have h2 := ym hκ hy K20 hb
    have h3 := div_le_self' hκ (sq_nonneg P)
    rw [mul_pow]; linarith
  have h5 : 0 ≤ y * (K₂ / Real.sqrt κ) := mul_nonneg hy (div_nonneg K20 (Real.sqrt_nonneg _))
  have h6 : Real.exp (-(σ * r)) * (y * (K₂ / Real.sqrt κ)) ≤ η * P := mul_le_mul hd h4 h5 η0.le
  have h7 : y * Real.sqrt (τ' ^ 2 + K₃ ^ 2 / κ) / σ ≤ 2 * η / σ := div_le_div_of_nonneg_right h1 hσ.le
  unfold ellErr
  calc y * (A * (Real.sqrt (τ' ^ 2 + K₃ ^ 2 / κ) / σ + Real.exp (-(σ * r)) * (K₂ / Real.sqrt κ)))
      = A * (y * Real.sqrt (τ' ^ 2 + K₃ ^ 2 / κ) / σ + Real.exp (-(σ * r)) * (y * (K₂ / Real.sqrt κ))) := by ring
    _ ≤ A * (2 * η / σ + η * P) := mul_le_mul_of_nonneg_left (add_le_add h7 h6) hA
    _ = _ := by ring

/-- The terms of higher order and the loops. -/
theorem rest_num (hA : 0 ≤ A) (hΛ0 : 0 ≤ Λ) (b0 : 0 ≤ b) (hβ0 : 0 ≤ β) (hβ : β ≤ 2 * b) (η0 : 0 < η) (η1 : η ≤ 1) (hΛ : Λ ≤ η * b) {T Q : ℝ}
    (T0 : 0 ≤ T) (hT : T ≤ η) (hQ : y ^ 2 * T ^ 2 ≤ Q) : y ^ 2 * restCost A Λ β T ≤ η * b * (4 * A * Q + Q) := by
  have q0 : 0 ≤ y ^ 2 * T ^ 2 := by positivity
  have Q0 := q0.trans hQ
  have h1 : T + T ^ 2 ≤ 2 * η := by nlinarith
  have h2 : (y ^ 2 * T ^ 2) * (T + T ^ 2) ≤ Q * (2 * η) := mul_le_mul hQ h1 (by positivity) Q0
  have h3 : β * (A * ((y ^ 2 * T ^ 2) * (T + T ^ 2))) ≤ 2 * b * (A * (Q * (2 * η))) :=
    mul_le_mul hβ (mul_le_mul_of_nonneg_left h2 hA) (by positivity) (by linarith)
  have h4 : Λ * (y ^ 2 * T ^ 2) ≤ η * b * Q := mul_le_mul hΛ hQ q0 (by positivity)
  unfold restCost
  calc y ^ 2 * (β * (A * T ^ 3 + A * T ^ 4) + Λ * T ^ 2) = β * (A * ((y ^ 2 * T ^ 2) * (T + T ^ 2))) + Λ * (y ^ 2 * T ^ 2) := by ring
    _ ≤ 2 * b * (A * (Q * (2 * η))) + η * b * Q := add_le_add h3 h4
    _ = _ := by ring

/-- **The total cost.** -/
theorem cost_num (hκ : 1 ≤ κ) (hy : 0 ≤ y) (hσ : 0 < σ) (hA : 0 ≤ A) (hΛ0 : 0 ≤ Λ) (b0 : 0 ≤ b)
    (hβ0 : 0 ≤ β) (hβ : β ≤ 2 * b) (η0 : 0 < η) (η1 : η ≤ 1) (P1 : 1 ≤ P) (K20 : 0 ≤ K₂) (K30 : 0 ≤ K₃) (τ0 : 0 ≤ τ') (ts0 : 0 ≤ ts)
    (ha : y * τ' ≤ η) (hb : y * K₂ ≤ P) (hc : y * K₃ ≤ η) (hd : Real.exp (-(σ * r)) ≤ η)
    (hT : Real.sqrt (τ' ^ 2 + K₂ ^ 2 / κ) ≤ η) (hts : ts ≤ η) (hyts : y * ts ≤ η) (hΛ : Λ ≤ η * b) (hLb : Lb ≤ η * b)
    (hη : η * Zc σ A P ≤ 2 * P ^ 2 / κ) :
    y ^ 2 * restCost A Λ β ts + Lb + y ^ 2 * siteCost σ A Λ β r (K₂ / Real.sqrt κ) (Real.sqrt (τ' ^ 2 + K₃ ^ 2 / κ)) (Real.sqrt (τ' ^ 2 + K₂ ^ 2 / κ)) ≤
      20 * P ^ 2 * b / κ := by
  have κ0 : 0 < κ := by linarith
  have e1 := yT hκ hy K20 τ0 ha hb
  have e2 := ym hκ hy K20 hb
  have e3 := yell hκ hy hσ hA η0 P1 K20 K30 τ0 ha hb hc hd
  have P0 : 0 ≤ P ^ 2 / κ := by positivity
  have P2 := div_le_self' hκ (sq_nonneg P)
  have η2 : η ^ 2 ≤ η := by nlinarith
  obtain ⟨T, hTd⟩ : ∃ T, T = Real.sqrt (τ' ^ 2 + K₂ ^ 2 / κ) := ⟨_, rfl⟩
  have T0 : 0 ≤ T := hTd ▸ Real.sqrt_nonneg _
  rw [← hTd] at e1 hT ⊢
  obtain ⟨m, hm⟩ : ∃ m, m = K₂ / Real.sqrt κ := ⟨_, rfl⟩
  rw [← hm] at e2 e3 ⊢
  obtain ⟨F, hF⟩ : ∃ F, F = ellErr σ A r m (Real.sqrt (τ' ^ 2 + K₃ ^ 2 / κ)) := ⟨_, rfl⟩
  have F0 : 0 ≤ F := by
    rw [hF, hm]; unfold ellErr; positivity
  rw [← hF] at e3
  obtain ⟨S, hS⟩ : ∃ S, S = A * (2 / σ + P) := ⟨_, rfl⟩
  rw [← hS] at e3
  have e4 : y ^ 2 * F ^ 2 ≤ η * S ^ 2 := by
    have h1 := sq_le_of (mul_nonneg hy F0) e3
    have h2 : η ^ 2 * S ^ 2 ≤ η * S ^ 2 := mul_le_mul_of_nonneg_right η2 (sq_nonneg _)
    calc y ^ 2 * F ^ 2 = (y * F) ^ 2 := by ring
      _ ≤ (η * S) ^ 2 := h1
      _ = η ^ 2 * S ^ 2 := by ring
      _ ≤ _ := h2
  have e5 : y ^ 2 * T ^ 2 ≤ 1 + P ^ 2 := by nlinarith
  have r1 := rest_num (y := y) hA hΛ0 b0 hβ0 hβ η0 η1 hΛ T0 hT e5
  have e6 : y ^ 2 * ts ^ 2 ≤ 1 := by
    have h1 := sq_le_of (mul_nonneg hy ts0) hyts
    calc y ^ 2 * ts ^ 2 = (y * ts) ^ 2 := by ring
      _ ≤ η ^ 2 := h1
      _ ≤ 1 := by nlinarith
  have r2 := rest_num (y := y) hA hΛ0 b0 hβ0 hβ η0 η1 hΛ ts0 hts e6
  have q1 : 3 * (y ^ 2 * T ^ 2) + 6 * (y ^ 2 * m ^ 2) + 6 * (y ^ 2 * F ^ 2) ≤ 9 * (P ^ 2 / κ) + η * (3 + 6 * S ^ 2) := by nlinarith
  have q2 : 0 ≤ 3 * (y ^ 2 * T ^ 2) + 6 * (y ^ 2 * m ^ 2) + 6 * (y ^ 2 * F ^ 2) := by positivity
  have r3 : β * (3 * (y ^ 2 * T ^ 2) + 6 * (y ^ 2 * m ^ 2) + 6 * (y ^ 2 * F ^ 2)) ≤ 2 * b * (9 * (P ^ 2 / κ) + η * (3 + 6 * S ^ 2)) :=
    mul_le_mul hβ q1 q2 (by linarith)
  have r4 : η * Zc σ A P * b ≤ 2 * P ^ 2 / κ * b := mul_le_mul_of_nonneg_right hη b0
  have ez : Zc σ A P = 12 * S ^ 2 + 4 * A * (1 + P ^ 2) + P ^ 2 + 4 * A + 9 := by unfold Zc; rw [hS]; ring
  unfold siteCost
  rw [← hF]
  calc y ^ 2 * restCost A Λ β ts + Lb + y ^ 2 * (β * (3 * T ^ 2 + 6 * m ^ 2 + 6 * F ^ 2) + restCost A Λ β T)
      = y ^ 2 * restCost A Λ β ts + Lb + β * (3 * (y ^ 2 * T ^ 2) + 6 * (y ^ 2 * m ^ 2) + 6 * (y ^ 2 * F ^ 2)) + y ^ 2 * restCost A Λ β T := by ring
    _ ≤ η * b * (4 * A * 1 + 1) + η * b + 2 * b * (9 * (P ^ 2 / κ) + η * (3 + 6 * S ^ 2)) + η * b * (4 * A * (1 + P ^ 2) + (1 + P ^ 2)) :=
        add_le_add (add_le_add (add_le_add r2 hLb) r3) r1
    _ = 18 * (P ^ 2 / κ) * b + η * Zc σ A P * b := by rw [ez]; ring
    _ ≤ 18 * (P ^ 2 / κ) * b + 2 * P ^ 2 / κ * b := by linarith
    _ = _ := by ring
end YMR110sd
#print axioms YMR110sd.cost_num
