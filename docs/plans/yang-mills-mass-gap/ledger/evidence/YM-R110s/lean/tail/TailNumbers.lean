import Mathlib
/-!
# YM-R110s: the two limits behind the bound (M)

`mm b = exp ((log log b) ^ 2)` grows faster than every power of `log b` (`log_small`) and slower than every power of `b`
(`power_small`).  The second statement is needed with `2 b` in place of `b`, because the couplings of the first stage lie between
`b` and `2 b`.
-/
set_option autoImplicit false
noncomputable section
namespace YM.Sectors.TailNumbers
open Filter

def mm (b : ℝ) : ℝ := Real.exp ((Real.log (Real.log b)) ^ 2)

theorem mm_one (b : ℝ) : 1 ≤ mm b := Real.one_le_exp (sq_nonneg _)

theorem mm_mono {a b : ℝ} (ha : Real.exp 1 ≤ a) (h : a ≤ b) : mm a ≤ mm b := by
  have a0 : 0 < a := (Real.exp_pos 1).trans_le ha
  have h1 : 1 ≤ Real.log a := by rw [Real.le_log_iff_exp_le a0]; exact ha
  have h2 : Real.log a ≤ Real.log b := Real.log_le_log a0 h
  have h3 : 0 ≤ Real.log (Real.log a) := Real.log_nonneg h1
  have h4 : Real.log (Real.log a) ≤ Real.log (Real.log b) := Real.log_le_log (by linarith) h2
  exact Real.exp_le_exp.2 (pow_le_pow_left₀ h3 h4 2)

/-- `log log y` is as large as one wants. -/
theorem ev_loglog (W : ℝ) : ∀ᶠ y : ℝ in atTop, W ≤ Real.log (Real.log y) ∧ 2 ≤ Real.log y ∧ 0 < y := by
  have h := Real.tendsto_log_atTop
  filter_upwards [(h.comp h).eventually_ge_atTop W, h.eventually_ge_atTop 2, eventually_gt_atTop 0] with y h1 h2 h3
  exact ⟨h1, h2, h3⟩

theorem power_small (k j : ℕ) {α ε : ℝ} (hα : 0 < α) (hε : 0 < ε) :
    ∀ᶠ y : ℝ in atTop, mm (2*y) ^ k * (1 + Real.log y) ^ j * y ^ (-α) ≤ ε := by
  obtain ⟨Q, hQ⟩ : ∃ Q : ℝ, Q = 4 * (k:ℝ) + 2 * (j:ℝ) + |Real.log ε| := ⟨_, rfl⟩
  have Q0 : 0 ≤ Q := by rw [hQ]; positivity
  filter_upwards [ev_loglog (1 + 6 / α * Q)] with y ⟨hv, hu, hy⟩
  obtain ⟨u, hu'⟩ : ∃ u, u = Real.log y := ⟨_, rfl⟩
  rw [← hu'] at hu hv
  obtain ⟨v, hv'⟩ : ∃ v, v = Real.log u := ⟨_, rfl⟩
  rw [← hv'] at hv
  have u0 : 0 < u := by linarith
  have q0 : 0 ≤ 6 / α * Q := by positivity
  have v1 : 1 ≤ v := by linarith
  have eu : Real.exp v = u := by rw [hv', Real.exp_log u0]
  have m1 : mm (2*y) ≤ Real.exp ((v+1)^2) := by
    have a1 : Real.log (2*y) = Real.log 2 + u := by rw [Real.log_mul two_ne_zero hy.ne', hu']
    have a2 : Real.log 2 < 1 := by linarith [Real.log_two_lt_d9]
    have a2' : 0 < Real.log 2 := Real.log_pos one_lt_two
    have a3 : Real.log (Real.log (2*y)) ≤ v + 1 := by
      rw [a1, Real.log_le_iff_le_exp (by linarith), Real.exp_add, eu]
      have a5 : (2:ℝ) ≤ Real.exp 1 := by linarith [Real.add_one_le_exp (1:ℝ)]
      nlinarith
    have a4 : 0 ≤ Real.log (Real.log (2*y)) := Real.log_nonneg (by rw [a1]; linarith)
    exact Real.exp_le_exp.2 (pow_le_pow_left₀ a4 a3 2)
  have m2 : 1 + u ≤ Real.exp (2*v) := by
    rw [two_mul, Real.exp_add, eu]; nlinarith
  have m3 : y ^ (-α) = Real.exp (-(α * u)) := by
    rw [Real.rpow_def_of_pos hy, ← hu']; congr 1; ring
  have m4 : v^3/6 ≤ u := by
    have h := Real.pow_div_factorial_le_exp v (by linarith) 3
    rw [eu] at h
    norm_num [Nat.factorial] at h
    exact h
  have m5 : (k:ℝ) * (v+1)^2 + j * (2*v) - Real.log ε ≤ α * u := by
    have b0 : 1 ≤ v^2 := one_le_pow₀ v1
    have b1 : (k:ℝ) * (v+1)^2 ≤ k * (4*v^2) := mul_le_mul_of_nonneg_left (by nlinarith) (Nat.cast_nonneg k)
    have b2 : (j:ℝ) * (2*v) ≤ j * (2*v^2) := mul_le_mul_of_nonneg_left (by nlinarith) (Nat.cast_nonneg j)
    have b3 : -Real.log ε ≤ |Real.log ε| * v^2 := by
      have h1 := neg_abs_le (Real.log ε)
      have h2 := le_mul_of_one_le_right (abs_nonneg (Real.log ε)) b0
      linarith
    have b4 : Q ≤ α * v / 6 := by
      have h6 : 6 / α * Q ≤ v := by linarith
      have h7 := mul_le_mul_of_nonneg_left h6 (by positivity : 0 ≤ α / 6)
      have h8 : α / 6 * (6 / α * Q) = Q := by field_simp
      rw [h8] at h7
      linarith
    have b5 : Q * v^2 ≤ α * v / 6 * v^2 := mul_le_mul_of_nonneg_right b4 (by positivity)
    have b6 : α * (v^3/6) ≤ α * u := mul_le_mul_of_nonneg_left m4 hα.le
    have b7 : α * v / 6 * v^2 = α * (v^3/6) := by ring
    rw [hQ] at b5
    linarith
  rw [← hu', m3]
  calc mm (2*y) ^ k * (1 + u) ^ j * Real.exp (-(α * u))
      ≤ Real.exp ((v+1)^2) ^ k * Real.exp (2*v) ^ j * Real.exp (-(α * u)) := by
        refine mul_le_mul_of_nonneg_right ?_ (Real.exp_pos _).le
        exact mul_le_mul (pow_le_pow_left₀ (zero_le_one.trans (mm_one _)) m1 k) (pow_le_pow_left₀ (by linarith) m2 j)
          (pow_nonneg (by linarith) j) (pow_nonneg (Real.exp_pos _).le k)
    _ = Real.exp ((k:ℝ) * (v+1)^2 + j * (2*v) - α * u) := by
        rw [← Real.exp_nat_mul, ← Real.exp_nat_mul, ← Real.exp_add, ← Real.exp_add]; exact congrArg Real.exp (by ring)
    _ ≤ Real.exp (Real.log ε) := Real.exp_le_exp.2 (by linarith)
    _ = ε := Real.exp_log hε

theorem log_small (K : ℝ) (j : ℕ) {ε : ℝ} (hε : 0 < ε) : ∀ᶠ y : ℝ in atTop, K * (1 + Real.log y) ^ j ≤ ε * mm y := by
  obtain ⟨k, hk⟩ : ∃ k : ℝ, k = |K| + 1 := ⟨_, rfl⟩
  have k0 : 0 < k := by rw [hk]; positivity
  filter_upwards [ev_loglog (1 + 2 * j + |Real.log k| + |Real.log ε|)] with y ⟨hv, hu, hy⟩
  obtain ⟨u, hu'⟩ : ∃ u, u = Real.log y := ⟨_, rfl⟩
  rw [← hu'] at hu hv
  obtain ⟨v, hv'⟩ : ∃ v, v = Real.log u := ⟨_, rfl⟩
  rw [← hv'] at hv
  have u0 : 0 < u := by linarith
  have j0 : (0:ℝ) ≤ j := Nat.cast_nonneg j
  have p1 := abs_nonneg (Real.log k)
  have p2 := abs_nonneg (Real.log ε)
  have v1 : 1 ≤ v := by linarith
  have eu : Real.exp v = u := by rw [hv', Real.exp_log u0]
  have m2 : 1 + u ≤ Real.exp (2*v) := by
    rw [two_mul, Real.exp_add, eu]; nlinarith
  have em : mm y = Real.exp (v^2) := by unfold mm; rw [← hu', ← hv']
  have m5 : Real.log k + j * (2*v) ≤ Real.log ε + v^2 := by
    have h1 := le_abs_self (Real.log k)
    have h2 := neg_abs_le (Real.log ε)
    have h3 := mul_le_mul_of_nonneg_right hv (by linarith : 0 ≤ v)
    have h4 := le_mul_of_one_le_right p1 v1
    have h5 := le_mul_of_one_le_right p2 v1
    nlinarith
  rw [← hu', em]
  calc K * (1 + u) ^ j ≤ k * Real.exp (2*v) ^ j := by
        refine mul_le_mul (by rw [hk]; linarith [le_abs_self K]) (pow_le_pow_left₀ (by linarith) m2 j) (pow_nonneg (by linarith) j) k0.le
    _ = Real.exp (Real.log k + j * (2*v)) := by rw [Real.exp_add, Real.exp_log k0, ← Real.exp_nat_mul]
    _ ≤ Real.exp (Real.log ε + v^2) := Real.exp_le_exp.2 m5
    _ = ε * Real.exp (v^2) := by rw [Real.exp_add, Real.exp_log hε]

end YM.Sectors.TailNumbers
#print axioms YM.Sectors.TailNumbers.power_small
#print axioms YM.Sectors.TailNumbers.log_small
