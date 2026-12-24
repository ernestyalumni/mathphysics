import Mathlib
import AltDiff
import AltGrid

/-!
# YM-R110xa, part 4: the number

`Phi n₁ n₂ n₃ = exp(-2.999 π √(n₁²/9 + n₂² + n₃²))` is the model for one term of the free sum.
`G_bound`: its sum over the grid (with the indices folded to their distance from the period) is
at most `0.00089`, for every `l`.  The sum over the infinite lattice is `0.000841`.

The proof uses six explicit bounds for exponentials (`c_E0`, …, `c_R`), two linear lower bounds
for the square root (Cauchy–Schwarz with rational coefficients) and geometric series.
-/

set_option maxHeartbeats 1000000

open Finset Real

noncomputable section

namespace YMAlt

/-! ### Upper bounds for `exp (-x)` -/

theorem exp_neg_le (x v : ℝ) (hx : 0 ≤ x) (hv : 0 ≤ v)
    (h : 1 ≤ v * (∑ i ∈ range 10, (x / 16) ^ i / (i.factorial : ℝ)) ^ 16) :
    Real.exp (-x) ≤ v := by
  have h1 := Real.sum_le_exp_of_nonneg (x := x / 16) (by positivity) 10
  have hS : 0 ≤ ∑ i ∈ range 10, (x / 16) ^ i / (i.factorial : ℝ) :=
    Finset.sum_nonneg (fun i _ => by positivity)
  have h2 : (∑ i ∈ range 10, (x / 16) ^ i / (i.factorial : ℝ)) ^ 16 ≤ Real.exp x := by
    have e : Real.exp x = Real.exp (x / 16) ^ 16 := by
      rw [← Real.exp_nat_mul]; congr 1; push_cast; ring
    rw [e]
    exact pow_le_pow_left₀ hS h1 16
  have h3 : 1 ≤ v * Real.exp x := h.trans (mul_le_mul_of_nonneg_left h2 hv)
  have h4 : Real.exp (-x) * Real.exp x = 1 := by rw [← Real.exp_add]; simp
  calc Real.exp (-x) = Real.exp (-x) * 1 := (mul_one _).symm
    _ ≤ Real.exp (-x) * (v * Real.exp x) := mul_le_mul_of_nonneg_left h3 (Real.exp_pos _).le
    _ = v * (Real.exp (-x) * Real.exp x) := by ring
    _ = v := by rw [h4, mul_one]

theorem c_E0 : Real.exp (-(2.999 * π * 1)) ≤ 0.0000811 := by
  have h1 : Real.exp (-(2.999 * π * 1)) ≤ Real.exp (-(9.4216 : ℝ)) :=
    Real.exp_le_exp.mpr (by linarith [pi_gt_d6])
  refine h1.trans (exp_neg_le 9.4216 0.0000811 (by norm_num) (by norm_num) ?_)
  norm_num [Finset.sum_range_succ]

theorem c_E1 : Real.exp (-(2.999 * π * 1.054)) ≤ 0.0000488 := by
  have h1 : Real.exp (-(2.999 * π * 1.054)) ≤ Real.exp (-(9.9303 : ℝ)) :=
    Real.exp_le_exp.mpr (by linarith [pi_gt_d6])
  refine h1.trans (exp_neg_le 9.9303 0.0000488 (by norm_num) (by norm_num) ?_)
  norm_num [Finset.sum_range_succ]

theorem c_F : Real.exp (-(2.999 * π * 0.832)) ≤ 0.000395 := by
  have h1 : Real.exp (-(2.999 * π * 0.832)) ≤ Real.exp (-(7.8387 : ℝ)) :=
    Real.exp_le_exp.mpr (by linarith [pi_gt_d6])
  refine h1.trans (exp_neg_le 7.8387 0.000395 (by norm_num) (by norm_num) ?_)
  norm_num [Finset.sum_range_succ]

theorem c_rho : Real.exp (-(2.999 * π * 0.1849)) ≤ 0.1755 := by
  have h1 : Real.exp (-(2.999 * π * 0.1849)) ≤ Real.exp (-(1.742 : ℝ)) :=
    Real.exp_le_exp.mpr (by linarith [pi_gt_d6])
  refine h1.trans (exp_neg_le 1.742 0.1755 (by norm_num) (by norm_num) ?_)
  norm_num [Finset.sum_range_succ]

theorem c_Y : Real.exp (-(2.999 * π * 0.68)) ≤ 0.00166 := by
  have h1 : Real.exp (-(2.999 * π * 0.68)) ≤ Real.exp (-(6.4066 : ℝ)) :=
    Real.exp_le_exp.mpr (by linarith [pi_gt_d6])
  refine h1.trans (exp_neg_le 6.4066 0.00166 (by norm_num) (by norm_num) ?_)
  norm_num [Finset.sum_range_succ]

theorem c_R : Real.exp (-(2.999 * π * 0.091)) ≤ 0.425 := by
  have h1 : Real.exp (-(2.999 * π * 0.091)) ≤ Real.exp (-(0.8573 : ℝ)) :=
    Real.exp_le_exp.mpr (by linarith [pi_gt_d6])
  refine h1.trans (exp_neg_le 0.8573 0.425 (by norm_num) (by norm_num) ?_)
  norm_num [Finset.sum_range_succ]

/-! ### The model -/

/-- `|x| / π` for the lattice point with the coordinates `(π n₁/3, π n₂, π n₃)`. -/
def xi (n1 n2 n3 : ℕ) : ℝ := √((n1 : ℝ) ^ 2 / 9 + (n2 : ℝ) ^ 2 + (n3 : ℝ) ^ 2)

/-- The model for one term of the free sum. -/
def Phi (n1 n2 n3 : ℕ) : ℝ := Real.exp (-(2.999 * π * xi n1 n2 n3))

theorem xi_nonneg (n1 n2 n3 : ℕ) : 0 ≤ xi n1 n2 n3 := Real.sqrt_nonneg _

theorem xi_sq (n1 n2 n3 : ℕ) :
    xi n1 n2 n3 ^ 2 = (n1 : ℝ) ^ 2 / 9 + (n2 : ℝ) ^ 2 + (n3 : ℝ) ^ 2 :=
  Real.sq_sqrt (by positivity)

theorem le_xi {r : ℝ} (hr : 0 ≤ r) (n1 n2 n3 : ℕ)
    (h : r ^ 2 ≤ (n1 : ℝ) ^ 2 / 9 + (n2 : ℝ) ^ 2 + (n3 : ℝ) ^ 2) : r ≤ xi n1 n2 n3 := by
  have h2 := Real.sqrt_le_sqrt h
  rwa [Real.sqrt_sq hr] at h2

theorem Phi_le {r : ℝ} (n1 n2 n3 : ℕ) (h : r ≤ xi n1 n2 n3) :
    Phi n1 n2 n3 ≤ Real.exp (-(2.999 * π * r)) := by
  unfold Phi
  apply Real.exp_le_exp.mpr
  have h2 := mul_le_mul_of_nonneg_left h (by positivity : (0 : ℝ) ≤ 2.999 * π)
  linarith

/-- Kronecker's delta as a real sequence. -/
def dl (a j : ℕ) : ℝ := if j = a then 1 else 0

/-- The geometric sequence `r^j`, from the index `a` on. -/
def pw (r : ℝ) (a j : ℕ) : ℝ := if a ≤ j then r ^ j else 0

theorem dl_nonneg (a j : ℕ) : 0 ≤ dl a j := by unfold dl; split_ifs <;> norm_num

theorem pw_nonneg {r : ℝ} (hr : 0 ≤ r) (a j : ℕ) : 0 ≤ pw r a j := by
  unfold pw; split_ifs
  · exact pow_nonneg hr j
  · exact le_rfl

/-- The bound for the points with `(n₂, n₃) = (1, 0)` or `(0, 1)`. -/
def Aseq (j : ℕ) : ℝ := 0.0000811 * dl 0 j + 0.0000488 * dl 1 j + 0.000395 * pw 0.1755 2 j

theorem Aseq_nonneg (j : ℕ) : 0 ≤ Aseq j := by
  unfold Aseq
  have h1 := dl_nonneg 0 j
  have h2 := dl_nonneg 1 j
  have h3 := pw_nonneg (r := 0.1755) (by norm_num) 2 j
  linarith

theorem lin_form1 (n : ℕ) : (0.832 + 0.1849 * (n : ℝ)) ^ 2 ≤ (n : ℝ) ^ 2 / 9 + 1 := by
  nlinarith [sq_nonneg (0.832 * ((n : ℝ) / 3) - 0.5547), sq_nonneg (n : ℝ)]

theorem lin_form2 (n1 n2 n3 : ℕ) :
    (0.091 * (n1 : ℝ) + 0.68 * (n2 : ℝ) + 0.68 * (n3 : ℝ)) ^ 2
      ≤ (n1 : ℝ) ^ 2 / 9 + (n2 : ℝ) ^ 2 + (n3 : ℝ) ^ 2 := by
  nlinarith [sq_nonneg (0.273 * (n2 : ℝ) - 0.68 * ((n1 : ℝ) / 3)),
    sq_nonneg (0.273 * (n3 : ℝ) - 0.68 * ((n1 : ℝ) / 3)),
    sq_nonneg (0.68 * (n3 : ℝ) - 0.68 * (n2 : ℝ)), sq_nonneg (n1 : ℝ), sq_nonneg (n2 : ℝ),
    sq_nonneg (n3 : ℝ)]

theorem Phi_A (n1 n2 n3 : ℕ) (h : (n2 = 1 ∧ n3 = 0) ∨ (n2 = 0 ∧ n3 = 1)) :
    Phi n1 n2 n3 ≤ Aseq n1 := by
  have hs : (n1 : ℝ) ^ 2 / 9 + (n2 : ℝ) ^ 2 + (n3 : ℝ) ^ 2 = (n1 : ℝ) ^ 2 / 9 + 1 := by
    rcases h with ⟨h2, h3⟩ | ⟨h2, h3⟩ <;> (subst h2; subst h3; norm_num)
  rcases n1 with _ | _ | n
  · have h1 : (1 : ℝ) ≤ xi 0 n2 n3 := le_xi (by norm_num) _ _ _ (by rw [hs]; norm_num)
    have eA : Aseq 0 = 0.0000811 := by simp [Aseq, dl, pw]
    exact ((Phi_le 0 n2 n3 h1).trans c_E0).trans (le_of_eq eA.symm)
  · have h1 : (1.054 : ℝ) ≤ xi (0 + 1) n2 n3 := le_xi (by norm_num) _ _ _ (by rw [hs]; norm_num)
    have eA : Aseq (0 + 1) = 0.0000488 := by simp [Aseq, dl, pw]
    exact ((Phi_le (0 + 1) n2 n3 h1).trans c_E1).trans (le_of_eq eA.symm)
  · have hr : (0 : ℝ) ≤ 0.832 + 0.1849 * ((n + 1 + 1 : ℕ) : ℝ) := by positivity
    have h1 : 0.832 + 0.1849 * ((n + 1 + 1 : ℕ) : ℝ) ≤ xi (n + 1 + 1) n2 n3 :=
      le_xi hr _ _ _ (by rw [hs]; exact lin_form1 (n + 1 + 1))
    have eA : Aseq (n + 1 + 1) = 0.000395 * (0.1755 : ℝ) ^ (n + 1 + 1) := by simp [Aseq, dl, pw]
    refine ((Phi_le (n + 1 + 1) n2 n3 h1).trans ?_).trans (le_of_eq eA.symm)
    have e : -(2.999 * π * (0.832 + 0.1849 * ((n + 1 + 1 : ℕ) : ℝ)))
        = -(2.999 * π * 0.832) + ((n + 1 + 1 : ℕ) : ℝ) * (-(2.999 * π * 0.1849)) := by ring
    rw [e, Real.exp_add, Real.exp_nat_mul]
    exact mul_le_mul c_F (pow_le_pow_left₀ (Real.exp_pos _).le c_rho _)
      (pow_nonneg (Real.exp_pos _).le _) (by norm_num)

theorem Phi_rest (n1 n2 n3 : ℕ) :
    Phi n1 n2 n3 ≤ (0.425 : ℝ) ^ n1 * (0.00166 : ℝ) ^ n2 * (0.00166 : ℝ) ^ n3 := by
  have hr : (0 : ℝ) ≤ 0.091 * (n1 : ℝ) + 0.68 * (n2 : ℝ) + 0.68 * (n3 : ℝ) := by positivity
  refine (Phi_le n1 n2 n3 (le_xi hr n1 n2 n3 (lin_form2 n1 n2 n3))).trans ?_
  have e : -(2.999 * π * (0.091 * (n1 : ℝ) + 0.68 * (n2 : ℝ) + 0.68 * (n3 : ℝ)))
      = (n1 : ℝ) * (-(2.999 * π * 0.091)) + (n2 : ℝ) * (-(2.999 * π * 0.68))
        + (n3 : ℝ) * (-(2.999 * π * 0.68)) := by ring
  rw [e, Real.exp_add, Real.exp_add, Real.exp_nat_mul, Real.exp_nat_mul, Real.exp_nat_mul]
  have hR := pow_le_pow_left₀ (Real.exp_pos _).le c_R n1
  have hY2 := pow_le_pow_left₀ (Real.exp_pos _).le c_Y n2
  have hY3 := pow_le_pow_left₀ (Real.exp_pos _).le c_Y n3
  exact mul_le_mul (mul_le_mul hR hY2 (by positivity) (by positivity)) hY3 (by positivity)
    (by positivity)

/-- The bound for `Phi`, as a sum of five products of sequences. -/
def Psi (n1 n2 n3 : ℕ) : ℝ :=
  Aseq n1 * dl 1 n2 * dl 0 n3 + Aseq n1 * dl 0 n2 * dl 1 n3
  + pw 0.425 0 n1 * pw 0.00166 1 n2 * pw 0.00166 1 n3
  + pw 0.425 0 n1 * pw 0.00166 2 n2 * dl 0 n3
  + pw 0.425 0 n1 * dl 0 n2 * pw 0.00166 2 n3

theorem Phi_le_Psi (n1 n2 n3 : ℕ) (h : ¬(n2 = 0 ∧ n3 = 0)) : Phi n1 n2 n3 ≤ Psi n1 n2 n3 := by
  have hR := Phi_rest n1 n2 n3
  rcases n2 with _ | _ | n2 <;> rcases n3 with _ | _ | n3
  · exact absurd ⟨rfl, rfl⟩ h
  · have e : Psi n1 0 (0 + 1) = Aseq n1 := by simp [Psi, dl, pw]
    exact (Phi_A n1 0 (0 + 1) (Or.inr ⟨rfl, rfl⟩)).trans (le_of_eq e.symm)
  · have e : Psi n1 0 (n3 + 1 + 1)
        = (0.425 : ℝ) ^ n1 * (0.00166 : ℝ) ^ 0 * (0.00166 : ℝ) ^ (n3 + 1 + 1) := by
      simp [Psi, dl, pw]
    exact hR.trans (le_of_eq e.symm)
  · have e : Psi n1 (0 + 1) 0 = Aseq n1 := by simp [Psi, dl, pw]
    exact (Phi_A n1 (0 + 1) 0 (Or.inl ⟨rfl, rfl⟩)).trans (le_of_eq e.symm)
  · have e : Psi n1 (0 + 1) (0 + 1)
        = (0.425 : ℝ) ^ n1 * (0.00166 : ℝ) ^ (0 + 1) * (0.00166 : ℝ) ^ (0 + 1) := by
      simp [Psi, dl, pw]
    exact hR.trans (le_of_eq e.symm)
  · have e : Psi n1 (0 + 1) (n3 + 1 + 1)
        = (0.425 : ℝ) ^ n1 * (0.00166 : ℝ) ^ (0 + 1) * (0.00166 : ℝ) ^ (n3 + 1 + 1) := by
      simp [Psi, dl, pw]
    exact hR.trans (le_of_eq e.symm)
  · have e : Psi n1 (n2 + 1 + 1) 0
        = (0.425 : ℝ) ^ n1 * (0.00166 : ℝ) ^ (n2 + 1 + 1) * (0.00166 : ℝ) ^ 0 := by
      simp [Psi, dl, pw]
    exact hR.trans (le_of_eq e.symm)
  · have e : Psi n1 (n2 + 1 + 1) (0 + 1)
        = (0.425 : ℝ) ^ n1 * (0.00166 : ℝ) ^ (n2 + 1 + 1) * (0.00166 : ℝ) ^ (0 + 1) := by
      simp [Psi, dl, pw]
    exact hR.trans (le_of_eq e.symm)
  · have e : Psi n1 (n2 + 1 + 1) (n3 + 1 + 1)
        = (0.425 : ℝ) ^ n1 * (0.00166 : ℝ) ^ (n2 + 1 + 1) * (0.00166 : ℝ) ^ (n3 + 1 + 1) := by
      simp [Psi, dl, pw]
    exact hR.trans (le_of_eq e.symm)

/-! ### Folding an index to its distance from the period -/

/-- The distance of `k ≤ N` to the multiples of `N`. -/
def fold (N k : ℕ) : ℕ := if 2 * k ≤ N then k else N - k

theorem fold_eq_zero {N k : ℕ} (hk : k < N) (h : fold N k = 0) : k = 0 := by
  unfold fold at h
  split_ifs at h with h2
  · exact h
  · omega

theorem two_fold_le {N k : ℕ} (hk : k ≤ N) : 2 * fold N k ≤ N := by
  unfold fold
  split_ifs with h2
  · exact h2
  · omega

theorem fold_sum_le (g : ℕ → ℝ) (hg : ∀ j, 0 ≤ g j) (N : ℕ) :
    ∑ k ∈ range N, g (fold N k) ≤ g 0 + 2 * ∑ j ∈ range N, g (j + 1) := by
  rcases Nat.eq_zero_or_pos N with h | h
  · subst h
    simpa using hg 0
  · obtain ⟨n, rfl⟩ : ∃ n, N = n + 1 := ⟨N - 1, by omega⟩
    rw [Finset.sum_range_succ']
    have h0 : fold (n + 1) 0 = 0 := by simp [fold]
    rw [h0]
    have h1 : ∀ k ∈ range n, g (fold (n + 1) (k + 1)) ≤ g (k + 1) + g (n - 1 - k + 1) := by
      intro k hk
      have hk' := Finset.mem_range.mp hk
      unfold fold
      split_ifs with h2
      · linarith [hg (n - 1 - k + 1)]
      · have e : n + 1 - (k + 1) = n - 1 - k + 1 := by omega
        rw [e]; linarith [hg (k + 1)]
    have h2 := Finset.sum_le_sum h1
    have hr : ∑ j ∈ range n, g (n - 1 - j + 1) = ∑ j ∈ range n, g (j + 1) :=
      Finset.sum_range_reflect (fun j => g (j + 1)) n
    rw [Finset.sum_add_distrib, hr] at h2
    have h3 : ∑ j ∈ range n, g (j + 1) ≤ ∑ j ∈ range (n + 1), g (j + 1) := by
      rw [Finset.sum_range_succ]; linarith [hg (n + 1)]
    linarith

theorem pw_sum (r : ℝ) (a N : ℕ) :
    (∑ j ∈ range N, pw r a j) * (1 - r) = r ^ a - r ^ (max a N) := by
  induction N with
  | zero => simp
  | succ n ih =>
    rw [Finset.sum_range_succ, add_mul, ih]
    unfold pw
    by_cases h : a ≤ n
    · rw [if_pos h, max_eq_right h, max_eq_right (by omega : a ≤ n + 1)]; ring
    · rw [if_neg h, max_eq_left (by omega : n ≤ a), max_eq_left (by omega : n + 1 ≤ a)]; ring

theorem pw_tail {r : ℝ} (h0 : 0 ≤ r) (h1 : r < 1) (a N : ℕ) :
    ∑ j ∈ range N, pw r a j ≤ r ^ a / (1 - r) := by
  have h := pw_sum r a N
  have h1r : 0 < 1 - r := by linarith
  rw [le_div_iff₀ h1r, h]
  linarith [pow_nonneg h0 (max a N)]

theorem pw_tail_succ {r : ℝ} (h0 : 0 ≤ r) (h1 : r < 1) (a N : ℕ) :
    ∑ j ∈ range N, pw r a (j + 1) ≤ r ^ a / (1 - r) := by
  have h := pw_tail h0 h1 a (N + 1)
  rw [Finset.sum_range_succ'] at h
  linarith [pw_nonneg h0 a 0]

theorem sum_pw_fold {r : ℝ} (h0 : 0 ≤ r) (h1 : r < 1) (a : ℕ) (ha : 1 ≤ a) (N : ℕ) :
    ∑ k ∈ range N, pw r a (fold N k) ≤ 2 * (r ^ a / (1 - r)) := by
  have h := fold_sum_le (pw r a) (pw_nonneg h0 a) N
  have e0 : pw r a 0 = 0 := by unfold pw; rw [if_neg (by omega)]
  rw [e0] at h
  linarith [pw_tail_succ h0 h1 a N]

theorem sum_pw0_fold {r : ℝ} (h0 : 0 ≤ r) (h1 : r < 1) (N : ℕ) :
    ∑ k ∈ range N, pw r 0 (fold N k) ≤ 1 + 2 * (r / (1 - r)) := by
  have h := fold_sum_le (pw r 0) (pw_nonneg h0 0) N
  have e0 : pw r 0 0 = 1 := by simp [pw]
  have e1 : ∀ j ∈ range N, pw r 0 (j + 1) = pw r 1 (j + 1) := by
    intro j _; simp [pw]
  rw [e0, Finset.sum_congr rfl e1] at h
  have h2 := pw_tail_succ h0 h1 1 N
  rw [pow_one] at h2
  linarith

theorem sum_dl0 (N : ℕ) : ∑ k ∈ range N, dl 0 (fold N k) ≤ 1 := by
  have h := fold_sum_le (dl 0) (dl_nonneg 0) N
  have e : ∑ j ∈ range N, dl 0 (j + 1) = 0 := Finset.sum_eq_zero (fun j _ => by simp [dl])
  have e0 : dl 0 0 = 1 := by simp [dl]
  rw [e, e0] at h; linarith

theorem sum_dl1 (N : ℕ) : ∑ k ∈ range N, dl 1 (fold N k) ≤ 2 := by
  have h := fold_sum_le (dl 1) (dl_nonneg 1) N
  have e : ∀ j ∈ range N, dl 1 (j + 1) = if j = 0 then (1 : ℝ) else 0 := fun j _ => by simp [dl]
  have e0 : dl 1 0 = 0 := by simp [dl]
  have h2 : ∑ j ∈ range N, dl 1 (j + 1) ≤ 1 := by
    rw [Finset.sum_congr rfl e, Finset.sum_ite_eq']
    split_ifs <;> norm_num
  rw [e0] at h; linarith

theorem sum_Aseq (N : ℕ) : ∑ k ∈ range N, Aseq (fold N k) ≤ 0.0002083 := by
  have h0 := sum_dl0 N
  have h1 := sum_dl1 N
  have h2 := (sum_pw_fold (r := 0.1755) (by norm_num) (by norm_num) 2 (by norm_num) N).trans
    (by norm_num : (2 : ℝ) * (0.1755 ^ 2 / (1 - 0.1755)) ≤ 0.0748)
  have e : ∑ k ∈ range N, Aseq (fold N k)
      = 0.0000811 * ∑ k ∈ range N, dl 0 (fold N k) + 0.0000488 * ∑ k ∈ range N, dl 1 (fold N k)
        + 0.000395 * ∑ k ∈ range N, pw 0.1755 2 (fold N k) := by
    unfold Aseq
    rw [Finset.sum_add_distrib, Finset.sum_add_distrib, ← Finset.mul_sum, ← Finset.mul_sum,
      ← Finset.mul_sum]
  rw [e]
  linarith

theorem sum_R (N : ℕ) : ∑ k ∈ range N, pw 0.425 0 (fold N k) ≤ 2.4783 :=
  (sum_pw0_fold (r := 0.425) (by norm_num) (by norm_num) N).trans (by norm_num)

theorem sum_Y1 (N : ℕ) : ∑ k ∈ range N, pw 0.00166 1 (fold N k) ≤ 0.0033256 :=
  (sum_pw_fold (r := 0.00166) (by norm_num) (by norm_num) 1 le_rfl N).trans (by norm_num)

theorem sum_Y2 (N : ℕ) : ∑ k ∈ range N, pw 0.00166 2 (fold N k) ≤ 0.00000553 :=
  (sum_pw_fold (r := 0.00166) (by norm_num) (by norm_num) 2 (by norm_num) N).trans (by norm_num)

theorem gridSum_add (l : ℕ) (F G : ℕ → ℕ → ℕ → ℝ) :
    gridSum l (fun a b c => F a b c + G a b c) = gridSum l F + gridSum l G := by
  unfold gridSum
  simp only [← Finset.sum_add_distrib]
  apply Finset.sum_congr rfl; intro a _
  apply Finset.sum_congr rfl; intro b _
  apply Finset.sum_congr rfl; intro c _
  split_ifs <;> simp

theorem prod_fold_le {l : ℕ} (f1 f2 f3 : ℕ → ℝ) (h1 : ∀ k, 0 ≤ f1 k) (h2 : ∀ k, 0 ≤ f2 k)
    (h3 : ∀ k, 0 ≤ f3 k) {s1 s2 s3 : ℝ}
    (b1 : ∑ k ∈ range (6 * l), f1 (fold (6 * l) k) ≤ s1)
    (b2 : ∑ k ∈ range (2 * l), f2 (fold (2 * l) k) ≤ s2)
    (b3 : ∑ k ∈ range (2 * l), f3 (fold (2 * l) k) ≤ s3) :
    gridSum l (fun k2 m3 m4 => f1 (fold (6 * l) k2) * f2 (fold (2 * l) m3) * f3 (fold (2 * l) m4))
      ≤ s1 * s2 * s3 := by
  refine (gridSum_prod_le (fun k => f1 (fold (6 * l) k)) (fun k => f2 (fold (2 * l) k))
    (fun k => f3 (fold (2 * l) k)) (fun k => h1 _) (fun k => h2 _) (fun k => h3 _)).trans ?_
  have p1 : 0 ≤ ∑ k ∈ range (6 * l), f1 (fold (6 * l) k) := Finset.sum_nonneg (fun k _ => h1 _)
  have p2 : 0 ≤ ∑ k ∈ range (2 * l), f2 (fold (2 * l) k) := Finset.sum_nonneg (fun k _ => h2 _)
  have p3 : 0 ≤ ∑ k ∈ range (2 * l), f3 (fold (2 * l) k) := Finset.sum_nonneg (fun k _ => h3 _)
  exact mul_le_mul (mul_le_mul b1 b2 p2 (p1.trans b1)) b3 p3
    (mul_nonneg (p1.trans b1) (p2.trans b2))

/-- **The number.**  The sum of the model over the grid, for every `l`. -/
theorem G_bound (l : ℕ) :
    gridSum l (fun k2 m3 m4 => Phi (fold (6 * l) k2) (fold (2 * l) m3) (fold (2 * l) m4))
      ≤ 0.00089 := by
  have step1 : gridSum l (fun k2 m3 m4 => Phi (fold (6 * l) k2) (fold (2 * l) m3) (fold (2 * l) m4))
      ≤ gridSum l (fun k2 m3 m4 =>
          Psi (fold (6 * l) k2) (fold (2 * l) m3) (fold (2 * l) m4)) := by
    apply gridSum_le
    intro k2 m3 m4 hk2 hm3 hm4 he
    apply Phi_le_Psi
    intro h
    apply he
    have e3 := fold_eq_zero hm3 h.1
    have e4 := fold_eq_zero hm4 h.2
    subst e3; subst e4
    exact ⟨⟨0, rfl⟩, ⟨0, rfl⟩⟩
  refine step1.trans ?_
  have hY : (0 : ℝ) ≤ 0.00166 := by norm_num
  have hRr : (0 : ℝ) ≤ 0.425 := by norm_num
  have b1 := (prod_fold_le (l := l) Aseq (dl 1) (dl 0) Aseq_nonneg (dl_nonneg 1) (dl_nonneg 0)
    (sum_Aseq _) (sum_dl1 _) (sum_dl0 _)).trans
    (by norm_num : (0.0002083 : ℝ) * 2 * 1 ≤ 0.0004166)
  have b2 := (prod_fold_le (l := l) Aseq (dl 0) (dl 1) Aseq_nonneg (dl_nonneg 0) (dl_nonneg 1)
    (sum_Aseq _) (sum_dl0 _) (sum_dl1 _)).trans
    (by norm_num : (0.0002083 : ℝ) * 1 * 2 ≤ 0.0004166)
  have b3 := (prod_fold_le (l := l) (pw 0.425 0) (pw 0.00166 1) (pw 0.00166 1) (pw_nonneg hRr 0)
    (pw_nonneg hY 1) (pw_nonneg hY 1) (sum_R _) (sum_Y1 _) (sum_Y1 _)).trans
    (by norm_num : (2.4783 : ℝ) * 0.0033256 * 0.0033256 ≤ 0.0000274091)
  have b4 := (prod_fold_le (l := l) (pw 0.425 0) (pw 0.00166 2) (dl 0) (pw_nonneg hRr 0)
    (pw_nonneg hY 2) (dl_nonneg 0) (sum_R _) (sum_Y2 _) (sum_dl0 _)).trans
    (by norm_num : (2.4783 : ℝ) * 0.00000553 * 1 ≤ 0.000013705)
  have b5 := (prod_fold_le (l := l) (pw 0.425 0) (dl 0) (pw 0.00166 2) (pw_nonneg hRr 0)
    (dl_nonneg 0) (pw_nonneg hY 2) (sum_R _) (sum_dl0 _) (sum_Y2 _)).trans
    (by norm_num : (2.4783 : ℝ) * 1 * 0.00000553 ≤ 0.000013705)
  have hdec : gridSum l (fun k2 m3 m4 => Psi (fold (6 * l) k2) (fold (2 * l) m3) (fold (2 * l) m4))
      = gridSum l (fun k2 m3 m4 =>
          Aseq (fold (6 * l) k2) * dl 1 (fold (2 * l) m3) * dl 0 (fold (2 * l) m4))
        + gridSum l (fun k2 m3 m4 =>
          Aseq (fold (6 * l) k2) * dl 0 (fold (2 * l) m3) * dl 1 (fold (2 * l) m4))
        + gridSum l (fun k2 m3 m4 =>
          pw 0.425 0 (fold (6 * l) k2) * pw 0.00166 1 (fold (2 * l) m3)
            * pw 0.00166 1 (fold (2 * l) m4))
        + gridSum l (fun k2 m3 m4 =>
          pw 0.425 0 (fold (6 * l) k2) * pw 0.00166 2 (fold (2 * l) m3) * dl 0 (fold (2 * l) m4))
        + gridSum l (fun k2 m3 m4 =>
          pw 0.425 0 (fold (6 * l) k2) * dl 0 (fold (2 * l) m3)
            * pw 0.00166 2 (fold (2 * l) m4)) := by
    rw [← gridSum_add, ← gridSum_add, ← gridSum_add, ← gridSum_add]
    rfl
  rw [hdec]
  linarith

end YMAlt

end
