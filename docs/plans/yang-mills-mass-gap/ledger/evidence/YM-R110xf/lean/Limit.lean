import Mathlib
/-!
# YM-R110x, for Section 6: the three limits of Proposition 10

`b` is the coupling of the coarsest lattice, `μ(b) = exp ((log log b)²)` (the number `YM.RG.mu` of the source), and `l` is
a side with `0 ≤ l ≤ C (log b)^q`.  For all `b ≥ b₀`:

* `lim_small`: `K l^k μ^m / √b ≤ ε`;
* `lim_large`: `K l^k (1 + log b) ≤ ε μ`;
* `lim_gas`: `K l^k exp (-μ^a) ≤ ε` for a real `a > 0`.

`K` and `C` may have any sign.  The proofs are explicit: `μ ≥ (log b)^N` as soon as `log log b ≥ N`
(`mu_ge_pow`), `μ^m ≤ exp (log b / 4)` as soon as `log log b ≥ 108 m` (`mu_pow_le`), `μ^a ≥ log b` as soon as
`log log b ≥ 1/a` (`mu_rpow_ge`), and `A L^n exp (-c L) ≤ ε` for large `L` (`pow_exp_small`).
-/
set_option autoImplicit false
noncomputable section
namespace YMR110x
namespace Limit
open Real

/-- A power times a decaying exponential is small. -/
theorem pow_exp_small (A : ℝ) {ε c : ℝ} (hε : 0 < ε) (hc : 0 < c) (n : ℕ) :
    ∃ L₀ : ℝ, 1 ≤ L₀ ∧ ∀ L, L₀ ≤ L → A * L ^ n * exp (-(c * L)) ≤ ε := by
  have hn : (0:ℝ) < (n:ℝ) + 1 := by positivity
  obtain ⟨d, hd⟩ : ∃ d : ℝ, d = (c / ((n:ℝ) + 1)) ^ (n + 1) := ⟨_, rfl⟩
  have hd0 : 0 < d := by rw [hd]; exact pow_pos (div_pos hc hn) _
  have hεd : 0 < ε * d := mul_pos hε hd0
  refine ⟨max 1 (A / (ε * d)), le_max_left _ _, fun L hL => ?_⟩
  have hL1 : 1 ≤ L := (le_max_left _ _).trans hL
  have hL0 : 0 < L := by linarith
  have hL2 : A ≤ ε * d * L := by
    have h := (div_le_iff₀ hεd).1 ((le_max_right 1 (A / (ε * d))).trans hL)
    calc A ≤ L * (ε * d) := h
      _ = ε * d * L := by ring
  have key : L ^ (n + 1) * d ≤ exp (c * L) := by
    have h0 : 0 ≤ c * L / ((n:ℝ) + 1) := div_nonneg (mul_nonneg hc.le hL0.le) hn.le
    have h1 : c * L / ((n:ℝ) + 1) ≤ exp (c * L / ((n:ℝ) + 1)) := by
      linarith [add_one_le_exp (c * L / ((n:ℝ) + 1))]
    have h2 : (c * L / ((n:ℝ) + 1)) ^ (n + 1) ≤ exp (c * L / ((n:ℝ) + 1)) ^ (n + 1) := pow_le_pow_left₀ h0 h1 _
    have h3 : exp (c * L / ((n:ℝ) + 1)) ^ (n + 1) = exp (c * L) := by
      rw [← exp_nat_mul]
      congr 1
      push_cast
      field_simp
    have h4 : (c * L / ((n:ℝ) + 1)) ^ (n + 1) = L ^ (n + 1) * d := by
      rw [hd, div_pow, div_pow, mul_pow]; ring
    rw [← h4, ← h3]; exact h2
  rw [exp_neg, ← div_eq_mul_inv, div_le_iff₀ (exp_pos _)]
  calc A * L ^ n ≤ ε * d * L * L ^ n := mul_le_mul_of_nonneg_right hL2 (pow_nonneg hL0.le n)
    _ = ε * (L ^ (n + 1) * d) := by ring
    _ ≤ ε * exp (c * L) := mul_le_mul_of_nonneg_left key hε.le

/-- `exp ((log L)²)` is above every power of `L`. -/
theorem mu_ge_pow {L : ℝ} (hL : 0 < L) (N : ℕ) (hN : (N : ℝ) ≤ log L) : L ^ N ≤ exp (log L ^ 2) := by
  have h0 : (0:ℝ) ≤ N := Nat.cast_nonneg N
  have h1 : (N:ℝ) * log L ≤ log L ^ 2 := by nlinarith [mul_nonneg (sub_nonneg.2 hN) (h0.trans hN)]
  calc L ^ N = exp (N * log L) := by rw [exp_nat_mul, exp_log hL]
    _ ≤ exp (log L ^ 2) := exp_le_exp.2 h1

/-- A power of `exp ((log L)²)` is at most `exp (L / 4)`. -/
theorem mu_pow_le {L : ℝ} (hL : 0 < L) (m : ℕ) (hm : 108 * (m : ℝ) ≤ log L) :
    exp (log L ^ 2) ^ m ≤ exp (L / 4) := by
  have hm0 : (0:ℝ) ≤ 108 * (m:ℝ) := by positivity
  have hs : 0 ≤ log L := hm0.trans hm
  rw [← exp_nat_mul]
  refine exp_le_exp.2 ?_
  have h1 : log L / 3 ≤ exp (log L / 3) := by linarith [add_one_le_exp (log L / 3)]
  have h2 : (log L / 3) ^ 3 ≤ exp (log L / 3) ^ 3 := pow_le_pow_left₀ (div_nonneg hs (by norm_num)) h1 3
  have h3 : exp (log L / 3) ^ 3 = L := by
    rw [← exp_nat_mul, show ((3:ℕ):ℝ) * (log L / 3) = log L by push_cast; ring, exp_log hL]
  rw [h3] at h2
  have h4 : (log L / 3) ^ 3 = log L ^ 3 / 27 := by ring
  rw [h4] at h2
  have h5 : 0 ≤ log L ^ 2 * (log L - 108 * (m:ℝ)) := mul_nonneg (sq_nonneg _) (sub_nonneg.2 hm)
  nlinarith [h5, h2]

/-- A real power of `exp ((log L)²)` is at least `L`. -/
theorem mu_rpow_ge {L a : ℝ} (hL : 0 < L) (ha : 0 < a) (h : 1 / a ≤ log L) : L ≤ exp (log L ^ 2) ^ a := by
  have hs : 0 < log L := lt_of_lt_of_le (one_div_pos.2 ha) h
  have h1 : 1 ≤ a * log L := by
    have h2 := mul_le_mul_of_nonneg_left h ha.le
    rwa [mul_one_div_cancel ha.ne'] at h2
  have h3 : log L ≤ log L ^ 2 * a := by nlinarith [mul_nonneg (sub_nonneg.2 h1) hs.le]
  rw [← exp_mul]
  calc L = exp (log L) := (exp_log hL).symm
    _ ≤ exp (log L ^ 2 * a) := exp_le_exp.2 h3

theorem sqrt_eq_exp {b : ℝ} (hb : 0 < b) : √b = exp (log b / 2) := by
  have h := sqrt_sq (exp_pos (log b / 2)).le
  rwa [← exp_nat_mul, show ((2:ℕ):ℝ) * (log b / 2) = log b by push_cast; ring, exp_log hb] at h

theorem core_small {A ε : ℝ} (hA : 0 ≤ A) (hε : 0 < ε) (n m : ℕ) :
    ∃ b₀ : ℝ, 1 ≤ b₀ ∧ ∀ b, b₀ ≤ b → A * log b ^ n * exp (log (log b) ^ 2) ^ m * (√b)⁻¹ ≤ ε := by
  obtain ⟨L₁, hL₁, hE⟩ := pow_exp_small A hε (by norm_num : (0:ℝ) < 1 / 4) n
  refine ⟨exp (max L₁ (exp (108 * (m:ℝ)))), ?_, fun b hb => ?_⟩
  · exact one_le_exp ((zero_le_one.trans hL₁).trans (le_max_left _ _))
  have hb0 : 0 < b := lt_of_lt_of_le (exp_pos _) hb
  have hL : max L₁ (exp (108 * (m:ℝ))) ≤ log b := (le_log_iff_exp_le hb0).2 hb
  have hL1 : L₁ ≤ log b := (le_max_left _ _).trans hL
  have hL0 : 0 < log b := by linarith
  have hm : 108 * (m:ℝ) ≤ log (log b) := (le_log_iff_exp_le hL0).2 ((le_max_right _ _).trans hL)
  have h1 := mu_pow_le hL0 m hm
  have h2 := hE (log b) hL1
  have hA' : 0 ≤ A * log b ^ n := mul_nonneg hA (pow_nonneg hL0.le n)
  have e : exp (log b / 4) * exp (-(log b / 2)) = exp (-(1 / 4 * log b)) := by
    rw [← exp_add]; congr 1; ring
  rw [sqrt_eq_exp hb0, ← exp_neg]
  calc A * log b ^ n * exp (log (log b) ^ 2) ^ m * exp (-(log b / 2))
      ≤ A * log b ^ n * exp (log b / 4) * exp (-(log b / 2)) :=
        mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left h1 hA') (exp_pos _).le
    _ = A * log b ^ n * exp (-(1 / 4 * log b)) := by rw [mul_assoc, e]
    _ ≤ ε := h2

theorem core_large {A ε : ℝ} (hA : 0 ≤ A) (hε : 0 < ε) (n : ℕ) :
    ∃ b₀ : ℝ, 1 ≤ b₀ ∧ ∀ b, b₀ ≤ b → A * log b ^ n * (1 + log b) ≤ ε * exp (log (log b) ^ 2) := by
  refine ⟨exp (max (max 1 (2 * A / ε)) (exp ((n + 2 : ℕ) : ℝ))), ?_, fun b hb => ?_⟩
  · exact one_le_exp ((zero_le_one.trans (le_max_left _ _)).trans (le_max_left _ _))
  have hb0 : 0 < b := lt_of_lt_of_le (exp_pos _) hb
  have hL : max (max 1 (2 * A / ε)) (exp ((n + 2 : ℕ) : ℝ)) ≤ log b := (le_log_iff_exp_le hb0).2 hb
  have hL1 : 1 ≤ log b := ((le_max_left _ _).trans (le_max_left _ _)).trans hL
  have hL0 : 0 < log b := by linarith
  have hA2 : 2 * A ≤ ε * log b := by
    have h := (div_le_iff₀ hε).1 (((le_max_right 1 (2 * A / ε)).trans (le_max_left _ _)).trans hL)
    calc 2 * A ≤ log b * ε := h
      _ = ε * log b := mul_comm _ _
  have hN : ((n + 2 : ℕ) : ℝ) ≤ log (log b) := (le_log_iff_exp_le hL0).2 ((le_max_right _ _).trans hL)
  have hM := mu_ge_pow hL0 (n + 2) hN
  have hp : 0 ≤ log b ^ n := pow_nonneg hL0.le n
  calc A * log b ^ n * (1 + log b) ≤ A * log b ^ n * (2 * log b) :=
        mul_le_mul_of_nonneg_left (by linarith) (mul_nonneg hA hp)
    _ = 2 * A * log b ^ (n + 1) := by ring
    _ ≤ ε * log b * log b ^ (n + 1) := mul_le_mul_of_nonneg_right hA2 (pow_nonneg hL0.le _)
    _ = ε * log b ^ (n + 2) := by ring
    _ ≤ ε * exp (log (log b) ^ 2) := mul_le_mul_of_nonneg_left hM hε.le

theorem core_gas {A ε a : ℝ} (hA : 0 ≤ A) (hε : 0 < ε) (ha : 0 < a) (n : ℕ) :
    ∃ b₀ : ℝ, 1 ≤ b₀ ∧ ∀ b, b₀ ≤ b → A * log b ^ n * exp (-(exp (log (log b) ^ 2) ^ a)) ≤ ε := by
  obtain ⟨L₁, hL₁, hE⟩ := pow_exp_small A hε one_pos n
  refine ⟨exp (max L₁ (exp (1 / a))), ?_, fun b hb => ?_⟩
  · exact one_le_exp ((zero_le_one.trans hL₁).trans (le_max_left _ _))
  have hb0 : 0 < b := lt_of_lt_of_le (exp_pos _) hb
  have hL : max L₁ (exp (1 / a)) ≤ log b := (le_log_iff_exp_le hb0).2 hb
  have hL1 : L₁ ≤ log b := (le_max_left _ _).trans hL
  have hL0 : 0 < log b := by linarith
  have h1 : 1 / a ≤ log (log b) := (le_log_iff_exp_le hL0).2 ((le_max_right _ _).trans hL)
  have h2 := mu_rpow_ge hL0 ha h1
  have h3 := hE (log b) hL1
  rw [one_mul] at h3
  calc A * log b ^ n * exp (-(exp (log (log b) ^ 2) ^ a)) ≤ A * log b ^ n * exp (-(log b)) :=
        mul_le_mul_of_nonneg_left (exp_le_exp.2 (neg_le_neg h2)) (mul_nonneg hA (pow_nonneg hL0.le n))
    _ ≤ ε := h3

/-- The side to a power, in terms of `log b`. -/
theorem pow_bound {C l L : ℝ} {q : ℕ} (hL : 0 ≤ L) (hl0 : 0 ≤ l) (hl : l ≤ C * L ^ q) (k : ℕ) :
    l ^ k ≤ |C| ^ k * L ^ (q * k) := by
  have h1 : l ≤ |C| * L ^ q := hl.trans (mul_le_mul_of_nonneg_right (le_abs_self C) (pow_nonneg hL q))
  calc l ^ k ≤ (|C| * L ^ q) ^ k := pow_le_pow_left₀ hl0 h1 k
    _ = |C| ^ k * L ^ (q * k) := by rw [mul_pow, ← pow_mul]

end Limit
open Limit

/-- Powers of the side and of `μ` against `1/√b`. -/
theorem lim_small (C K ε : ℝ) (q k m : ℕ) (hε : 0 < ε) : ∃ b₀ : ℝ, ∀ b, b₀ ≤ b → ∀ l : ℝ, 0 ≤ l → l ≤ C * Real.log b ^ q →
    K * l ^ k * Real.exp ((Real.log (Real.log b)) ^ 2) ^ m * (√b)⁻¹ ≤ ε := by
  obtain ⟨b₀, hb₀, h⟩ := core_small (A := |K| * |C| ^ k) (mul_nonneg (abs_nonneg K) (pow_nonneg (abs_nonneg C) k)) hε (q * k) m
  refine ⟨b₀, fun b hb l hl0 hl => ?_⟩
  have hL : 0 ≤ Real.log b := Real.log_nonneg (hb₀.trans hb)
  have hlk := pow_bound hL hl0 hl k
  have hX : 0 ≤ Real.exp ((Real.log (Real.log b)) ^ 2) ^ m := pow_nonneg (Real.exp_pos _).le m
  have hY : 0 ≤ (√b)⁻¹ := inv_nonneg.2 (Real.sqrt_nonneg b)
  calc K * l ^ k * Real.exp ((Real.log (Real.log b)) ^ 2) ^ m * (√b)⁻¹
      ≤ |K| * (|C| ^ k * Real.log b ^ (q * k)) * Real.exp ((Real.log (Real.log b)) ^ 2) ^ m * (√b)⁻¹ :=
        mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_right
          (mul_le_mul (le_abs_self K) hlk (pow_nonneg hl0 k) (abs_nonneg K)) hX) hY
    _ = |K| * |C| ^ k * Real.log b ^ (q * k) * Real.exp ((Real.log (Real.log b)) ^ 2) ^ m * (√b)⁻¹ := by ring
    _ ≤ ε := h b hb

/-- Powers of the side times `log b` against `μ`. -/
theorem lim_large (C K ε : ℝ) (q k : ℕ) (hε : 0 < ε) : ∃ b₀ : ℝ, ∀ b, b₀ ≤ b → ∀ l : ℝ, 0 ≤ l → l ≤ C * Real.log b ^ q →
    K * l ^ k * (1 + Real.log b) ≤ ε * Real.exp ((Real.log (Real.log b)) ^ 2) := by
  obtain ⟨b₀, hb₀, h⟩ := core_large (A := |K| * |C| ^ k) (mul_nonneg (abs_nonneg K) (pow_nonneg (abs_nonneg C) k)) hε (q * k)
  refine ⟨b₀, fun b hb l hl0 hl => ?_⟩
  have hL : 0 ≤ Real.log b := Real.log_nonneg (hb₀.trans hb)
  have hlk := pow_bound hL hl0 hl k
  calc K * l ^ k * (1 + Real.log b) ≤ |K| * (|C| ^ k * Real.log b ^ (q * k)) * (1 + Real.log b) :=
        mul_le_mul_of_nonneg_right (mul_le_mul (le_abs_self K) hlk (pow_nonneg hl0 k) (abs_nonneg K)) (by linarith)
    _ = |K| * |C| ^ k * Real.log b ^ (q * k) * (1 + Real.log b) := by ring
    _ ≤ ε * Real.exp ((Real.log (Real.log b)) ^ 2) := h b hb

/-- Powers of the side against the weight of the gas, `exp (-μ^a)`. -/
theorem lim_gas (C K ε a : ℝ) (q k : ℕ) (hε : 0 < ε) (ha : 0 < a) : ∃ b₀ : ℝ, ∀ b, b₀ ≤ b → ∀ l : ℝ, 0 ≤ l → l ≤ C * Real.log b ^ q →
    K * l ^ k * Real.exp (-(Real.exp ((Real.log (Real.log b)) ^ 2) ^ a)) ≤ ε := by
  obtain ⟨b₀, hb₀, h⟩ := core_gas (A := |K| * |C| ^ k) (mul_nonneg (abs_nonneg K) (pow_nonneg (abs_nonneg C) k)) hε ha (q * k)
  refine ⟨b₀, fun b hb l hl0 hl => ?_⟩
  have hL : 0 ≤ Real.log b := Real.log_nonneg (hb₀.trans hb)
  have hlk := pow_bound hL hl0 hl k
  calc K * l ^ k * Real.exp (-(Real.exp ((Real.log (Real.log b)) ^ 2) ^ a))
      ≤ |K| * (|C| ^ k * Real.log b ^ (q * k)) * Real.exp (-(Real.exp ((Real.log (Real.log b)) ^ 2) ^ a)) :=
        mul_le_mul_of_nonneg_right (mul_le_mul (le_abs_self K) hlk (pow_nonneg hl0 k) (abs_nonneg K)) (Real.exp_pos _).le
    _ = |K| * |C| ^ k * Real.log b ^ (q * k) * Real.exp (-(Real.exp ((Real.log (Real.log b)) ^ 2) ^ a)) := by ring
    _ ≤ ε := h b hb

end YMR110x
#print axioms YMR110x.lim_small
#print axioms YMR110x.lim_large
#print axioms YMR110x.lim_gas
