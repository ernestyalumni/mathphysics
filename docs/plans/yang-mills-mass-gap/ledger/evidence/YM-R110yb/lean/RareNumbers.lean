import Numbers
/-!
# YM-R110yb, part 3 (C3): growth estimates

`mm b = exp ((log log b)²)`.  Its square root is larger than every power of `log b`, for large `b`.

* `ev_sqrt_mm`: `K₁ + K₂ log b + (log b)^k ≤ s √(mm b)` for all large `b`;
* `ev_power`: `K (log b)^q < b^(1/8)` for all large `b`.
-/
set_option autoImplicit false
noncomputable section
namespace YM.Rare
open Filter Real
open YMR110x (mm)

/-- `√(exp (y²)) = exp (y²/2)`, `y = log log b`, grows faster than every power of `log b = exp y`. -/
theorem ev_sqrt_mm (K₁ K₂ s : ℝ) (hs : 0 < s) (k : ℕ) :
    ∀ᶠ b : ℝ in atTop, K₁ + K₂ * log b + log b ^ k ≤ s * √(mm b) := by
  obtain ⟨Q, hQ⟩ : ∃ Q : ℝ, Q = |K₁| + |K₂| + 1 := ⟨_, rfl⟩
  have hQ1 : 1 ≤ Q := by rw [hQ]; linarith [abs_nonneg K₁, abs_nonneg K₂]
  obtain ⟨M, hM⟩ : ∃ M : ℝ, M = |log (Q / s)| := ⟨_, rfl⟩
  have hM0 : 0 ≤ M := by rw [hM]; exact abs_nonneg _
  have h1 : ∀ᶠ b : ℝ in atTop, 2 * ((k : ℝ) + 1) + 2 * M + 1 ≤ log (log b) :=
    (tendsto_log_atTop.comp tendsto_log_atTop).eventually_ge_atTop _
  filter_upwards [h1, tendsto_log_atTop.eventually_gt_atTop 0] with b hy hb
  obtain ⟨y, e⟩ : ∃ y : ℝ, y = log (log b) := ⟨_, rfl⟩
  rw [← e] at hy
  have hx : log b = exp y := by rw [e, exp_log hb]
  have hk : (0 : ℝ) ≤ k := Nat.cast_nonneg k
  have hy1 : 1 ≤ y := by linarith
  have hr : √(mm b) = exp (y ^ 2 / 2) := by
    unfold mm
    have e2 : exp (y ^ 2) = exp (y ^ 2 / 2) * exp (y ^ 2 / 2) := by rw [← exp_add, add_halves]
    rw [← e, e2, sqrt_mul_self (exp_pos _).le]
  rw [hr, hx, ← exp_nat_mul]
  have a0 : 0 ≤ ((k : ℝ) + 1) * y := by positivity
  have a1 : 1 ≤ exp (((k : ℝ) + 1) * y) := one_le_exp a0
  have a2 : exp y ≤ exp (((k : ℝ) + 1) * y) := exp_le_exp.2 (by nlinarith)
  have a3 : exp ((k : ℝ) * y) ≤ exp (((k : ℝ) + 1) * y) := exp_le_exp.2 (by nlinarith)
  have b1 : K₁ ≤ |K₁| * exp (((k : ℝ) + 1) * y) := (le_abs_self _).trans (le_mul_of_one_le_right (abs_nonneg _) a1)
  have b2 : K₂ * exp y ≤ |K₂| * exp (((k : ℝ) + 1) * y) :=
    (mul_le_mul_of_nonneg_right (le_abs_self _) (exp_pos _).le).trans (mul_le_mul_of_nonneg_left a2 (abs_nonneg _))
  have b3 : Q ≤ s * exp M := by
    have h2 : Q / s ≤ exp M := by
      rw [← exp_log (div_pos (by linarith) hs : 0 < Q / s), hM]
      exact exp_le_exp.2 (le_abs_self _)
    rwa [div_le_iff₀' hs] at h2
  have b4 : M + ((k : ℝ) + 1) * y ≤ y ^ 2 / 2 := by
    have c1 := mul_nonneg (by linarith : 0 ≤ y) (by linarith : 0 ≤ y - (2 * ((k : ℝ) + 1) + 2 * M + 1))
    have c2 := mul_nonneg hM0 (by linarith : 0 ≤ y - 1)
    nlinarith
  calc K₁ + K₂ * exp y + exp ((k : ℝ) * y) ≤ Q * exp (((k : ℝ) + 1) * y) := by rw [hQ]; linarith
    _ ≤ s * exp M * exp (((k : ℝ) + 1) * y) := mul_le_mul_of_nonneg_right b3 (exp_pos _).le
    _ = s * exp (M + ((k : ℝ) + 1) * y) := by rw [mul_assoc, ← exp_add]
    _ ≤ s * exp (y ^ 2 / 2) := mul_le_mul_of_nonneg_left (exp_le_exp.2 b4) hs.le

/-- A power of the logarithm is smaller than a small power. -/
theorem ev_power (K : ℝ) (q : ℕ) : ∀ᶠ b : ℝ in atTop, K * log b ^ q < b ^ (1 / 8 : ℝ) := by
  obtain ⟨Q, hQ⟩ : ∃ Q : ℝ, Q = |K| + 1 := ⟨_, rfl⟩
  have hQ1 : 0 < Q := by rw [hQ]; linarith [abs_nonneg K]
  have h1 := (isLittleO_log_rpow_rpow_atTop (q : ℝ) (by norm_num : (0 : ℝ) < 1 / 8)).def (inv_pos.2 hQ1)
  filter_upwards [h1, eventually_gt_atTop (1 : ℝ)] with b hb hb1
  have hl : 0 < log b := log_pos hb1
  have hr : 0 < b ^ (1 / 8 : ℝ) := rpow_pos_of_pos (by linarith) _
  rw [rpow_natCast, norm_of_nonneg (by positivity), norm_of_nonneg hr.le, inv_mul_eq_div, le_div_iff₀ hQ1] at hb
  have hlq : 0 < log b ^ q := by positivity
  calc K * log b ^ q ≤ |K| * log b ^ q := mul_le_mul_of_nonneg_right (le_abs_self _) hlq.le
    _ < log b ^ q * Q := by rw [hQ]; linarith
    _ ≤ b ^ (1 / 8 : ℝ) := hb
end YM.Rare
#print axioms YM.Rare.ev_sqrt_mm
#print axioms YM.Rare.ev_power
