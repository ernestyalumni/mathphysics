import Criterion
/-!
# YM-R110xu, part 5: from the costs at two times to the lowest mass, from both sides

`Criterion.lean` bounds the excited eigenvalues from above.  For a bound from below one needs the trace at two times: if all ratios
`lam i / lam top`, `i ≠ top`, are at most `ρ`, then `exc (2 x) ≤ ρ ^ x * exc x` (`exc_two`).  So if `exc (2 x)` is not small compared
with `exc x`, one of the ratios is large.

**`mass_core`**: let the cost at the time `3 q l` be at most `101 p e^(-3πq)`, a number `≤ 1/9`, and let the cost at the time `6 q l` be
between `5/2 e^(-6πq)` and `101 p e^(-6πq)`.  Then every excited eigenvalue is at most `e^(-(π - (4 + log p)/(6q))/l)` times the largest
one, and one excited eigenvalue is at least `e^(-(π + (4 + log p)/(3q))/l)` times the largest one.

Real analysis only.
-/
set_option autoImplicit false
noncomputable section
namespace YMR110x
open Real

/-- If all excited ratios are at most `ρ`, the trace at the double time is at most `ρ ^ x` times the trace at the time `x`. -/
theorem exc_two {ι : Type*} {lam : ι → ℝ} {top : ι} {x : ℕ} {ρ : ℝ} (h : Spectrum lam top) (hx : 2 ≤ x)
    (hρ : ∀ i, i ≠ top → lam i / lam top ≤ ρ) : exc lam top (2*x) ≤ ρ ^ x * exc lam top x := by
  classical
  have h1 : ∀ j, (if j = top then 0 else (lam j / lam top) ^ (2*x)) ≤ ρ ^ x * (if j = top then 0 else (lam j / lam top) ^ x) := by
    intro j
    split_ifs with hj
    · rw [mul_zero]
    · rw [two_mul, pow_add]
      exact mul_le_mul_of_nonneg_right (pow_le_pow_left₀ (ratio_nonneg h j) (hρ j hj) x) (pow_nonneg (ratio_nonneg h j) x)
  have h2 := (summable_exc h (show 2 ≤ 2*x by omega)).tsum_le_tsum h1 ((summable_exc h hx).mul_left _)
  rw [tsum_mul_left] at h2
  exact h2

/-- `27/50 * 101 ≤ e⁴`. -/
theorem num_e4 : 27/50 * 101 ≤ exp 4 := by
  have h := exp_one_gt_d9
  have e : exp 4 = exp 1 ^ 4 := by rw [← exp_nat_mul]; norm_num
  rw [e]
  calc (27/50 * 101 : ℝ) ≤ 2.7182818283 ^ 4 := by norm_num
    _ ≤ exp 1 ^ 4 := pow_le_pow_left₀ (by norm_num) h.le 4

/-- **The lowest mass from both sides**, from the costs at the times `3 q l` and `6 q l`. -/
theorem mass_core {F : ℕ → ℕ → ℝ} {l p q y : ℕ} {ι : Type} {lam : ι → ℝ} {top : ι} (hl : 0 < l) (hp : 0 < p) (hq : 0 < q)
    (hpq : 101 * p * exp (-(3 * π * q)) ≤ 1/9) (hr : Reads F y lam top)
    (u1 : cost F (3*q*l) y ≤ 101 * p * exp (-(3 * π * q)))
    (v0 : 5/2 * exp (-(3 * π * ((2*q : ℕ) : ℝ))) ≤ cost F (2*(3*q*l)) y)
    (v1 : cost F (2*(3*q*l)) y ≤ 101 * p * exp (-(3 * π * ((2*q : ℕ) : ℝ)))) :
    (∀ i, i ≠ top → lam i ≤ exp (-(π - (4 + log p) / (6 * q)) / l) * lam top) ∧
      ∃ i, i ≠ top ∧ exp (-(π + (4 + log p) / (3 * q)) / l) * lam top ≤ lam i := by
  obtain ⟨x, hx⟩ : ∃ x : ℕ, x = 3*q*l := ⟨_, rfl⟩
  have hql : 1 ≤ q * l := Nat.mul_pos hq hl
  have hx2 : 2 ≤ x := by rw [hx, Nat.mul_assoc]; omega
  have h2x : 2 ≤ 2*x := by omega
  have l0 : (0:ℝ) < l := Nat.cast_pos.2 hl
  have q0 : (0:ℝ) < q := Nat.cast_pos.2 hq
  have p0 : (0:ℝ) < p := Nat.cast_pos.2 hp
  have xr : (x:ℝ) = 3 * q * l := by rw [hx]; push_cast; ring
  obtain ⟨E, hE⟩ : ∃ E : ℝ, E = exp (-(3 * π * q)) := ⟨_, rfl⟩
  have E0 : 0 < E := by rw [hE]; exact exp_pos _
  have E1 : E ≤ 1 := by
    rw [hE, exp_le_one_iff]
    have : 0 < 3 * π * q := by positivity
    linarith
  have EE : exp (-(3 * π * ((2*q : ℕ) : ℝ))) = E * E := by
    rw [hE, ← exp_add]; congr 1; push_cast; ring
  rw [← hx] at u1 v0 v1
  rw [EE] at v0 v1
  rw [← hE] at u1 hpq
  have e4 := num_e4
  have elog : exp (log p) = p := exp_log p0
  have s1 := exc_nonneg hr.1 x
  have s2 := exc_nonneg hr.1 (2*x)
  have s4 := exc_nonneg hr.1 (2*(2*x))
  -- the traces at the two times
  have t1 : exc lam top x ≤ exp 4 * p * E := by
    refine (hr.exc_le hx2 (u1.trans hpq)).trans ?_
    calc 27/50 * cost F x y ≤ 27/50 * (101 * p * E) := mul_le_mul_of_nonneg_left u1 (by norm_num)
      _ = 27/50 * 101 * (p * E) := by ring
      _ ≤ exp 4 * (p * E) := mul_le_mul_of_nonneg_right e4 (by positivity)
      _ = exp 4 * p * E := by ring
  have hEE : E * E ≤ E := by
    have := mul_le_mul_of_nonneg_left E1 E0.le
    linarith
  have hv : 101 * p * (E * E) ≤ 101 * p * E := mul_le_mul_of_nonneg_left hEE (by positivity)
  have t2 : exc lam top (2*x) ≤ exp 4 * p * (E * E) := by
    refine (hr.exc_le h2x (v1.trans (hv.trans hpq))).trans ?_
    calc 27/50 * cost F (2*x) y ≤ 27/50 * (101 * p * (E * E)) := mul_le_mul_of_nonneg_left v1 (by norm_num)
      _ = 27/50 * 101 * (p * (E * E)) := by ring
      _ ≤ exp 4 * (p * (E * E)) := mul_le_mul_of_nonneg_right e4 (by positivity)
      _ = exp 4 * p * (E * E) := by ring
  have t3 : 5/4 * (E * E) ≤ exc lam top (2*x) := by
    rw [hr.cost_eq h2x] at v0
    have a1 := log_le_sub_one_of_pos (show 0 < 1 + exc lam top (2*x) by linarith)
    have a2 : 0 ≤ log (1 + exc lam top (2*(2*x))) := log_nonneg (by linarith)
    linarith
  constructor
  · -- all excited eigenvalues from above
    intro i hi
    have b1 := (ratio_le_exc hr.1 h2x hi).trans t2
    have b2 : exp (-(π - (4 + log p) / (6 * q)) / l) ^ (2*x) = exp 4 * p * (E * E) := by
      have e1 : exp 4 * p * (E * E) = exp (4 + log p + (-(3 * π * q) + -(3 * π * q))) := by
        rw [exp_add, exp_add, elog, exp_add, hE]
      rw [e1, ← exp_nat_mul]
      congr 1
      push_cast
      rw [xr]
      field_simp
      ring
    rw [← b2] at b1
    have b3 := (pow_le_pow_iff_left₀ (ratio_nonneg hr.1 i) (exp_pos _).le (by omega : 2*x ≠ 0)).1 b1
    exact (div_le_iff₀ hr.1.top_pos).1 b3
  · -- one excited eigenvalue from below
    by_contra hc
    have hc' : ∀ i, i ≠ top → lam i / lam top ≤ exp (-(π + (4 + log p) / (3 * q)) / l) := fun i hi => by
      refine (div_le_iff₀ hr.1.top_pos).2 (le_of_lt ?_)
      by_contra hn
      exact hc ⟨i, hi, not_lt.1 hn⟩
    have b1 := exc_two hr.1 hx2 hc'
    have b2 : exp (-(π + (4 + log p) / (3 * q)) / l) ^ x * (exp 4 * p) = E := by
      rw [← exp_nat_mul, hE]
      nth_rewrite 2 [← elog]
      rw [← exp_add, ← exp_add]
      congr 1
      rw [xr]
      field_simp
      ring
    have b3 : exc lam top (2*x) ≤ E * E := by
      refine b1.trans ((mul_le_mul_of_nonneg_left t1 (pow_nonneg (exp_pos _).le x)).trans (le_of_eq ?_))
      rw [← mul_assoc, b2]
    have b4 : 0 < E * E := mul_pos E0 E0
    linarith
end YMR110x
#print axioms YMR110x.exc_two
#print axioms YMR110x.mass_core
