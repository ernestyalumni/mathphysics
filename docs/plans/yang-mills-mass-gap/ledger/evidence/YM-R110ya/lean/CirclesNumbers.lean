import Mathlib
import Circles
import MassCore
/-!
# YM-R110ya, part 2: the numbers

`circles_near_pi`: let `q ≥ 16`.  If the cost at the time `3 q l` on the circle `6 q l` is at most `101 q e^(-3πq)`, and if on the circle
`48 q l` one excited ratio is at least `e^(-(π + (4 + log (8q))/(3q))/l)`, then on **every** circle `y ≥ 48 q l` the lowest mass `m` satisfies

  `π - log (243 q) / (3 q) ≤ m l ≤ π + (2 log q + 14) / q`.

Real analysis only.
-/
set_option autoImplicit false
noncomputable section
namespace YMR110x
open Real

/-! ### Logarithms -/

theorem exp_pow_ge {x : ℝ} {k : ℕ} (h : x ≤ (2.7:ℝ)^k) : x ≤ exp k := by
  have h1 : (2.7:ℝ) ≤ exp 1 := by linarith [exp_one_gt_d9]
  have h2 : exp (k:ℝ) = exp 1 ^ k := by rw [← exp_nat_mul, mul_one]
  rw [h2]
  exact h.trans (pow_le_pow_left₀ (by norm_num) h1 k)

theorem log_243 : log 243 ≤ 6 := by
  have h : (243:ℝ) ≤ exp (6:ℕ) := exp_pow_ge (by norm_num)
  have h1 := log_le_log (by norm_num) h
  rw [log_exp] at h1
  exact_mod_cast h1

theorem log_80 : log 80 ≤ 5 := by
  have h : (80:ℝ) ≤ exp (5:ℕ) := exp_pow_ge (by norm_num)
  have h1 := log_le_log (by norm_num) h
  rw [log_exp] at h1
  exact_mod_cast h1

theorem log_8 : log 8 ≤ 2.08 := by
  have e : log 8 = 3 * log 2 := by
    rw [show (8:ℝ) = 2^3 by norm_num, log_pow]; norm_num
  rw [e]; linarith [log_two_lt_d9]

/-- `log q ≤ q / 16 + 1.78`. -/
theorem log_q {q : ℕ} (hq : 0 < q) : log q ≤ q / 16 + 1.78 := by
  have q0 : (0:ℝ) < q := Nat.cast_pos.2 hq
  have e : log q = log (q / 16) + 4 * log 2 := by
    have e1 : (q:ℝ) = q / 16 * 2^4 := by ring
    have e2 : log ((q:ℝ) / 16 * 2^4) = log (q / 16) + 4 * log 2 := by
      rw [log_mul (by positivity) (by norm_num), log_pow]; norm_num
    rw [← e2, ← e1]
  have h1 := log_le_sub_one_of_pos (show (0:ℝ) < q / 16 by positivity)
  rw [e]; linarith [log_two_lt_d9]

/-- **All long circles.** -/
theorem circles_near_pi {Z : ℕ → ℕ → ℝ} (h : Strip Z) {q l : ℕ} (hq : 16 ≤ q) (hl : 0 < l)
    (hk : cost Z (3*q*l) (6*q*l) ≤ 101 * q * exp (-(3 * π * q)))
    (hb : ∀ (ι : Type) (lam : ι → ℝ) (top : ι), Reads Z (6*(8*q)*l) lam top →
      ∃ j, j ≠ top ∧ exp (-(π + (4 + log ((8*q : ℕ) : ℝ)) / (3 * q)) / l) * lam top ≤ lam j)
    {y : ℕ} (hy : 48*q*l ≤ y) {ι : Type} {lam : ι → ℝ} {top : ι} (hr : Reads Z y lam top) :
    (∀ j, j ≠ top → lam j ≤ exp (-(π - log (243 * q) / (3 * q)) / l) * lam top) ∧
      ∃ j, j ≠ top ∧ exp (-(π + (2 * log q + 14) / q) / l) * lam top ≤ lam j := by
  have l0 : (0:ℝ) < l := Nat.cast_pos.2 hl
  have q0 : (0:ℝ) < q := Nat.cast_pos.2 (by omega)
  have q16 : (16:ℝ) ≤ q := by exact_mod_cast hq
  have hql : 1 ≤ q * l := Nat.mul_pos (by omega) hl
  -- the logarithms
  obtain ⟨g, hg⟩ : ∃ g : ℝ, g = log q := ⟨_, rfl⟩
  have g0 : 0 ≤ g := by rw [hg]; exact log_nonneg (by linarith)
  have g1 : g ≤ q / 16 + 1.78 := by rw [hg]; exact log_q (by omega)
  have eA : log (243 * q) = log 243 + g := by rw [hg, log_mul (by norm_num) q0.ne']
  have eB : log ((8*q : ℕ) : ℝ) = log 8 + g := by push_cast; rw [hg, log_mul (by norm_num) q0.ne']
  have a0 : 0 ≤ log 243 := log_nonneg (by norm_num)
  have b0 : 0 ≤ log 8 := log_nonneg (by norm_num)
  have d0 : 0 ≤ log 80 := log_nonneg (by norm_num)
  have a1 := log_243
  have b1 := log_8
  have d1 := log_80
  have hpi := pi_gt_three
  have hpi2 : 3.14 < π := pi_gt_d2
  have hpq : 3.14 * (q:ℝ) ≤ π * q := mul_le_mul_of_nonneg_right hpi2.le q0.le
  -- the bound from below and the losses, in units of `1 / l`
  obtain ⟨w, hw⟩ : ∃ w : ℝ, w = π - log (243 * q) / (3 * q) := ⟨_, rfl⟩
  obtain ⟨u, hu⟩ : ∃ u : ℝ, u = (4 + log ((8*q : ℕ) : ℝ) + log (243 * q)) / (3 * q) := ⟨_, rfl⟩
  obtain ⟨v, hv⟩ : ∃ v : ℝ, v = log 80 / (12 * q) := ⟨_, rfl⟩
  have wq : w * (3 * q) = 3 * π * q - (log 243 + g) := by rw [hw, eA]; field_simp
  have uq : u * (3 * q) = 4 + log 8 + log 243 + 2 * g := by
    rw [hu, eA, eB, div_mul_cancel₀ _ (by positivity)]; ring
  have vq : v * (12 * q) = log 80 := by rw [hv]; exact div_mul_cancel₀ _ (by positivity)
  have u0 : 0 ≤ u := by rw [hu, eA, eB]; positivity
  have v0 : 0 ≤ v := by rw [hv]; positivity
  -- the numbers of `circles_core`
  obtain ⟨n, hn⟩ : ∃ n : ℕ, n = 3*q*l := ⟨_, rfl⟩
  have nr : (n:ℝ) = 3 * q * l := by rw [hn]; push_cast; ring
  have hn2 : 2 ≤ n := by rw [hn, Nat.mul_assoc]; omega
  have mn : w / l * n = 3 * π * q - (log 243 + g) := by
    rw [nr, ← wq]; field_simp
  have mn32 : 32 ≤ w / l * n := by rw [mn]; linarith
  have h3 : 3 ≤ w / l * n := by linarith
  have hm : 12/5 * kap Z n ≤ exp (-(w / l * n)) := by
    have e1 : kap Z n = cost Z (3*q*l) (6*q*l) := by unfold kap; rw [hn]; congr 1; ring
    have e2 : exp (-(w / l * n)) = 243 * q * exp (-(3 * π * q)) := by
      rw [mn, ← eA, show -(3 * π * q - log (243 * q)) = log (243 * q) + -(3 * π * q) by ring, exp_add, exp_log (by positivity)]
    rw [e1, e2]
    have h1 : 0 ≤ (q:ℝ) * exp (-(3 * π * q)) := by positivity
    linarith
  have hL4 : 4 * ((8:ℕ):ℝ) ≤ exp (w / l * n) := by
    have := add_one_le_exp (w / l * n)
    push_cast; linarith
  have hD : v / l * ((n:ℝ) * (8:ℕ)) = 2 * log (10 * (8:ℕ)) := by
    have e1 : (10:ℝ) * ((8:ℕ):ℝ) = 80 := by norm_num
    rw [e1, nr, ← vq]
    push_cast
    field_simp
    ring
  have hs : 3 * (u / l + v / l) ≤ w / l / 2 := by
    have h1 : 3 * (u + v) ≤ w / 2 := by
      have h2 : 3 * (u + v) * (12 * q) ≤ w / 2 * (12 * q) := by linarith
      exact le_of_mul_le_mul_right h2 (by positivity)
    calc 3 * (u / l + v / l) = 3 * (u + v) / l := by ring
      _ ≤ w / 2 / l := div_le_div_of_nonneg_right h1 l0.le
      _ = w / l / 2 := by ring
  have base : ∀ (ι : Type) (lam : ι → ℝ) (top : ι), Reads Z (2*n*8) lam top →
      ∃ j, j ≠ top ∧ exp (-(w / l + u / l)) * lam top ≤ lam j := by
    intro ι lam top hr
    have e1 : 2*n*8 = 6*(8*q)*l := by rw [hn]; ring
    rw [e1] at hr
    have e2 : -(w / l + u / l) = -(π + (4 + log ((8*q : ℕ) : ℝ)) / (3 * q)) / l := by
      rw [hw, hu]; ring
    rw [e2]
    exact hb ι lam top hr
  have hy1 : 2*n*8 ≤ y := by
    refine le_trans (le_of_eq ?_) hy
    rw [hn]; ring
  have hy2 : 2*n ≤ y := le_trans (by omega) hy1
  constructor
  · intro j hj
    have h1 := ratio_circ h hn2 h3 hm hy2 hr hj
    have h2 := (div_le_iff₀ hr.1.top_pos).1 h1
    have e : -(π - log (243 * q) / (3 * q)) / l = -(w / l) := by rw [← hw]; ring
    rw [e]; exact h2
  · obtain ⟨j, hj, h1⟩ := circles_core h hn2 (le_refl 8) h3 hm hL4 (div_nonneg u0 l0.le) hD hs base y hy1 ι lam top hr
    refine ⟨j, hj, le_trans (mul_le_mul_of_nonneg_right (exp_le_exp.2 ?_) hr.1.top_pos.le) h1⟩
    have h2 : w + 3 * (u + v) ≤ π + (2 * log q + 14) / q := by
      have h3 : (w + 3 * (u + v)) * (12 * q) ≤ (π + (2 * g + 14) / q) * (12 * q) := by
        have e : (π + (2 * g + 14) / q) * (12 * q) = 12 * (π * q) + 12 * (2 * g + 14) := by field_simp
        rw [e]; linarith
      rw [← hg]
      exact le_of_mul_le_mul_right h3 (by positivity)
    have h3 := div_le_div_of_nonneg_right h2 l0.le
    calc -(π + (2 * log q + 14) / q) / l = -((π + (2 * log q + 14) / q) / l) := by ring
      _ ≤ -((w + 3 * (u + v)) / l) := neg_le_neg h3
      _ = -(w / l + 3 * (u / l + v / l)) := by ring
end YMR110x
#print axioms YMR110x.circles_near_pi
