import Mathlib
import AltDiff

/-!
# YM-R110xa, part 2: the grid and the bound for the correction

`W3`, `wr`: the symbol `∑ (2 - 2 cos p_μ)` of the lattice Laplacian, in the last three variables
and in all four.  `gridSum l F`: the sum over `k₂ < 6l`, `m₃, m₄ < 2l`, not both even.
`corr_bound`: if `r a b c` is differentiable and bounded by `B √w` on the disc of radius
`c √w` around every real point, and `2π`-periodic, then the alternating sum of `Re r` over the
grid is at most `350000 B (100/c)^9 / l`.
-/

set_option maxHeartbeats 400000

open Finset Real

noncomputable section

namespace YMAlt

macro "fs_ring" : tactic => `(tactic| first | (field_simp; ring) | field_simp | ring)

/-- The symbol of the lattice Laplacian in the last three variables. -/
def W3 (a b c : ℝ) : ℝ := (2 - 2 * cos a) + (2 - 2 * cos b) + (2 - 2 * cos c)

/-- The symbol of the lattice Laplacian in four variables. -/
def wr (t a b c : ℝ) : ℝ := (2 - 2 * cos t) + W3 a b c

theorem W3_nonneg (a b c : ℝ) : 0 ≤ W3 a b c := by
  unfold W3
  linarith [cos_le_one a, cos_le_one b, cos_le_one c]

theorem W3_le_wr (t a b c : ℝ) : W3 a b c ≤ wr t a b c := by
  unfold wr
  linarith [cos_le_one t]

theorem two_sub_two_cos (x : ℝ) : 2 - 2 * cos x = (2 * sin (x / 2)) ^ 2 := by
  have h1 : cos x = 2 * cos (x / 2) ^ 2 - 1 := by
    rw [← cos_two_mul]; congr 1; ring
  rw [h1, cos_sq']; ring

theorem sqrt_add_lip (a b W : ℝ) (hW : 0 ≤ W) : |√(a ^ 2 + W) - √(b ^ 2 + W)| ≤ |a - b| := by
  have hA := Real.sqrt_nonneg (a ^ 2 + W)
  have hB := Real.sqrt_nonneg (b ^ 2 + W)
  have hA2 : √(a ^ 2 + W) ^ 2 = a ^ 2 + W := Real.sq_sqrt (by positivity)
  have hB2 : √(b ^ 2 + W) ^ 2 = b ^ 2 + W := Real.sq_sqrt (by positivity)
  have hAB : a * b + W ≤ √(a ^ 2 + W) * √(b ^ 2 + W) := by
    have h1 : (a * b + W) ^ 2 ≤ (√(a ^ 2 + W) * √(b ^ 2 + W)) ^ 2 := by
      rw [mul_pow, hA2, hB2]
      nlinarith [mul_nonneg hW (sq_nonneg (a - b))]
    exact (le_abs_self _).trans (abs_le_of_sq_le_sq h1 (mul_nonneg hA hB))
  refine sq_le_sq.mp ?_
  nlinarith [hA2, hB2, hAB]

/-- `√w` is 1-Lipschitz in the first variable. -/
theorem nu_lip (a b c t s : ℝ) : |√(wr t a b c) - √(wr s a b c)| ≤ |t - s| := by
  have hW : 0 ≤ W3 a b c := W3_nonneg a b c
  unfold wr
  rw [two_sub_two_cos t, two_sub_two_cos s]
  refine (sqrt_add_lip _ _ _ hW).trans ?_
  have h1 := Real.abs_sin_sub_sin_le (t / 2) (s / 2)
  have e : 2 * sin (t / 2) - 2 * sin (s / 2) = 2 * (sin (t / 2) - sin (s / 2)) := by ring
  have e2 : t / 2 - s / 2 = (t - s) / 2 := by ring
  rw [e, abs_mul, abs_of_pos (by norm_num : (0 : ℝ) < 2)]
  rw [e2, abs_div, abs_of_pos (by norm_num : (0 : ℝ) < 2)] at h1
  linarith

/-! ### Jordan's inequality on a grid of `N` points -/

theorem jordan1 {N k : ℕ} (hN : 0 < N) (hk : 2 * k ≤ N) :
    (k : ℝ) ≤ (N : ℝ) / 2 * sin (π * k / N) := by
  have hNr : (0 : ℝ) < N := by exact_mod_cast hN
  have hN0 : (N : ℝ) ≠ 0 := hNr.ne'
  have hπ0 : π ≠ 0 := pi_ne_zero
  have hkr : (2 : ℝ) * k ≤ N := by exact_mod_cast hk
  have hx0 : 0 ≤ π * k / N := by positivity
  have hx1 : π * k / N ≤ π / 2 := by
    rw [div_le_iff₀ hNr]
    nlinarith [mul_nonneg pi_pos.le (sub_nonneg.mpr hkr)]
  have h1 := mul_le_sin hx0 hx1
  have e : 2 / π * (π * k / N) = 2 * k / N := by fs_ring
  rw [e] at h1
  have e2 : (k : ℝ) = (N : ℝ) / 2 * (2 * k / N) := by fs_ring
  calc (k : ℝ) = (N : ℝ) / 2 * (2 * k / N) := e2
    _ ≤ (N : ℝ) / 2 * sin (π * k / N) := mul_le_mul_of_nonneg_left h1 (by positivity)

theorem jordan2 {N k : ℕ} (hN : 0 < N) (hk : N ≤ 2 * k) (hkN : k ≤ N) :
    (N : ℝ) - k ≤ (N : ℝ) / 2 * sin (π * k / N) := by
  have hNr : (0 : ℝ) < N := by exact_mod_cast hN
  have hN0 : (N : ℝ) ≠ 0 := hNr.ne'
  have h1 := jordan1 hN (k := N - k) (by omega)
  rw [Nat.cast_sub hkN] at h1
  have e : π * ((N : ℝ) - k) / N = π - π * k / N := by fs_ring
  rw [e, sin_pi_sub] at h1
  exact h1

theorem Y_nonneg {N k : ℕ} (hN : 0 < N) (hk : k ≤ N) : 0 ≤ (N : ℝ) / 2 * sin (π * k / N) := by
  rcases le_or_gt (2 * k) N with h | h
  · exact le_trans (Nat.cast_nonneg k) (jordan1 hN h)
  · have h1 := jordan2 hN (by omega) hk
    have h2 : (k : ℝ) ≤ N := by exact_mod_cast hk
    linarith

theorem Y_ge_one {N k : ℕ} (hk0 : 0 < k) (hk : k < N) : 1 ≤ (N : ℝ) / 2 * sin (π * k / N) := by
  have hN : 0 < N := by omega
  rcases le_or_gt (2 * k) N with h | h
  · have h1 := jordan1 hN h
    have h2 : (1 : ℝ) ≤ k := by exact_mod_cast hk0
    linarith
  · have h1 := jordan2 hN (by omega) hk.le
    have h2 : (k : ℝ) + 1 ≤ N := by exact_mod_cast hk
    linarith

/-! ### The weights `1/(1+j)^2` and their sums -/

/-- `1/(1+j)^2`. -/
def ff (j : ℕ) : ℝ := 1 / (1 + (j : ℝ)) ^ 2

/-- The weight of the point `k` of a periodic grid of `N` points. -/
def uu (N k : ℕ) : ℝ := ff k + ff (N - 1 - k)

theorem ff_nonneg (j : ℕ) : 0 ≤ ff j := by unfold ff; positivity

theorem uu_nonneg (N k : ℕ) : 0 ≤ uu N k := add_nonneg (ff_nonneg _) (ff_nonneg _)

theorem inv_sq_le (x : ℝ) (hx : 0 < x) : 1 / (1 + x) ^ 2 ≤ 1 / x - 1 / (x + 1) := by
  have hx0 : x ≠ 0 := hx.ne'
  have hx1 : x + 1 ≠ 0 := by positivity
  have h1 : 1 / x - 1 / (x + 1) = 1 / (x * (x + 1)) := by fs_ring
  rw [h1]
  apply one_div_le_one_div_of_le (by positivity)
  nlinarith

theorem ff_sum_le (n : ℕ) : ∑ k ∈ range (n + 1), ff k ≤ 2 - 1 / ((n : ℝ) + 1) := by
  induction n with
  | zero => norm_num [ff]
  | succ n ih =>
    rw [Finset.sum_range_succ]
    have hn : (0 : ℝ) < (n : ℝ) + 1 := by positivity
    have key := inv_sq_le ((n : ℝ) + 1) hn
    have hk : ff (n + 1) ≤ 1 / ((n : ℝ) + 1) - 1 / ((n : ℝ) + 1 + 1) := by
      unfold ff; push_cast; exact key
    push_cast
    linarith

theorem ff_sum_le_two (N : ℕ) : ∑ k ∈ range N, ff k ≤ 2 := by
  rcases Nat.eq_zero_or_pos N with h | h
  · subst h; simp
  · obtain ⟨n, rfl⟩ : ∃ n, N = n + 1 := ⟨N - 1, by omega⟩
    have h1 := ff_sum_le n
    have h2 : (0 : ℝ) ≤ 1 / ((n : ℝ) + 1) := by positivity
    linarith

theorem uu_sum_le (N : ℕ) : ∑ k ∈ range N, uu N k ≤ 4 := by
  unfold uu
  rw [Finset.sum_add_distrib, Finset.sum_range_reflect ff N]
  linarith [ff_sum_le_two N]

theorem one_div_le_uu {N k : ℕ} (hk : k < N) :
    1 / (1 + (N : ℝ) / 2 * sin (π * k / N)) ^ 2 ≤ uu N k := by
  have hN : 0 < N := by omega
  rcases le_or_gt (2 * k) N with h | h
  · have h1 := jordan1 hN h
    have h2 : 1 / (1 + (N : ℝ) / 2 * sin (π * k / N)) ^ 2 ≤ ff k := by
      unfold ff
      apply one_div_le_one_div_of_le (by positivity)
      apply pow_le_pow_left₀ (by positivity)
      linarith
    unfold uu; linarith [ff_nonneg (N - 1 - k)]
  · have h1 := jordan2 hN (by omega) hk.le
    have hc : ((N - 1 - k : ℕ) : ℝ) = (N : ℝ) - 1 - k := by
      have h3 : N - 1 - k + (1 + k) = N := by omega
      have h4 := congrArg (Nat.cast : ℕ → ℝ) h3
      push_cast at h4; linarith
    have h2 : 1 / (1 + (N : ℝ) / 2 * sin (π * k / N)) ^ 2 ≤ ff (N - 1 - k) := by
      unfold ff
      apply one_div_le_one_div_of_le (by positivity)
      apply pow_le_pow_left₀ (by positivity)
      rw [hc]; linarith
    unfold uu; linarith [ff_nonneg k]

theorem four_bound {Y1 Y2 Y3 Y4 : ℝ} (h1 : 0 ≤ Y1) (h2 : 0 ≤ Y2) (h3 : 0 ≤ Y3) (h4 : 0 ≤ Y4)
    (h34 : 1 ≤ Y3 ∨ 1 ≤ Y4) :
    1 / (Y1 ^ 2 + Y2 ^ 2 + 9 * Y3 ^ 2 + 9 * Y4 ^ 2) ^ 4
      ≤ 256 * (1 / (1 + Y1) ^ 2 * (1 / (1 + Y2) ^ 2) * (1 / (1 + Y3) ^ 2) * (1 / (1 + Y4) ^ 2)) := by
  obtain ⟨X, hX⟩ : ∃ X : ℝ, X = Y1 ^ 2 + Y2 ^ 2 + 9 * Y3 ^ 2 + 9 * Y4 ^ 2 := ⟨_, rfl⟩
  rw [← hX]
  have s1 := sq_nonneg Y1
  have s2 := sq_nonneg Y2
  have s3 := sq_nonneg Y3
  have s4 := sq_nonneg Y4
  have hX9 : 9 ≤ X := by
    rcases h34 with h | h
    · nlinarith [mul_self_nonneg (Y3 - 1)]
    · nlinarith [mul_self_nonneg (Y4 - 1)]
  have hX0 : 0 ≤ X := by linarith
  have a1 : (1 + Y1) ^ 2 / 4 ≤ X := by nlinarith [sq_nonneg (Y1 - 1)]
  have a2 : (1 + Y2) ^ 2 / 4 ≤ X := by nlinarith [sq_nonneg (Y2 - 1)]
  have a3 : (1 + Y3) ^ 2 / 4 ≤ X := by nlinarith [sq_nonneg (Y3 - 1)]
  have a4 : (1 + Y4) ^ 2 / 4 ≤ X := by nlinarith [sq_nonneg (Y4 - 1)]
  have hp : (1 + Y1) ^ 2 / 4 * ((1 + Y2) ^ 2 / 4) * ((1 + Y3) ^ 2 / 4) * ((1 + Y4) ^ 2 / 4)
      ≤ X ^ 4 := by
    have e : X ^ 4 = X * X * X * X := by ring
    rw [e]
    exact mul_le_mul (mul_le_mul (mul_le_mul a1 a2 (by positivity) hX0) a3 (by positivity)
      (mul_nonneg hX0 hX0)) a4 (by positivity) (mul_nonneg (mul_nonneg hX0 hX0) hX0)
  have n1 : 1 + Y1 ≠ 0 := by positivity
  have n2 : 1 + Y2 ≠ 0 := by positivity
  have n3 : 1 + Y3 ≠ 0 := by positivity
  have n4 : 1 + Y4 ≠ 0 := by positivity
  have hpos : 0 < (1 + Y1) ^ 2 / 4 * ((1 + Y2) ^ 2 / 4) * ((1 + Y3) ^ 2 / 4)
      * ((1 + Y4) ^ 2 / 4) := by positivity
  calc 1 / X ^ 4 ≤ 1 / ((1 + Y1) ^ 2 / 4 * ((1 + Y2) ^ 2 / 4) * ((1 + Y3) ^ 2 / 4)
        * ((1 + Y4) ^ 2 / 4)) := one_div_le_one_div_of_le hpos hp
    _ = 256 * (1 / (1 + Y1) ^ 2 * (1 / (1 + Y2) ^ 2) * (1 / (1 + Y3) ^ 2)
        * (1 / (1 + Y4) ^ 2)) := by fs_ring

/-! ### The grid -/

/-- `3 l sin (π k / 6l)`: at least the distance of `k` to the multiples of `6l`. -/
def Ya (l k : ℕ) : ℝ := 3 * (l : ℝ) * sin (π * k / (6 * l))

/-- `l sin (π m / 2l)`: at least the distance of `m` to the multiples of `2l`. -/
def Yb (l m : ℕ) : ℝ := (l : ℝ) * sin (π * m / (2 * l))

theorem Ya_eq (l k : ℕ) : Ya l k = ((6 * l : ℕ) : ℝ) / 2 * sin (π * k / ((6 * l : ℕ) : ℝ)) := by
  unfold Ya; push_cast; ring

theorem Yb_eq (l m : ℕ) : Yb l m = ((2 * l : ℕ) : ℝ) / 2 * sin (π * m / ((2 * l : ℕ) : ℝ)) := by
  unfold Yb; push_cast; ring

theorem Ya_nonneg {l k : ℕ} (hl : 0 < l) (hk : k ≤ 6 * l) : 0 ≤ Ya l k := by
  rw [Ya_eq]; exact Y_nonneg (by omega) hk

theorem Yb_nonneg {l m : ℕ} (hl : 0 < l) (hm : m ≤ 2 * l) : 0 ≤ Yb l m := by
  rw [Yb_eq]; exact Y_nonneg (by omega) hm

theorem Yb_ge_one {l m : ℕ} (hm0 : 0 < m) (hm : m < 2 * l) : 1 ≤ Yb l m := by
  rw [Yb_eq]; exact Y_ge_one hm0 hm

theorem cos_Ya1 {l : ℕ} (hl : 0 < l) (k : ℕ) :
    2 - 2 * cos ((k : ℝ) * (π / (3 * l))) = (2 / (3 * (l : ℝ))) ^ 2 * (Ya l k) ^ 2 := by
  have hlr : (l : ℝ) ≠ 0 := by positivity
  rw [two_sub_two_cos]
  have e : (k : ℝ) * (π / (3 * l)) / 2 = π * k / (6 * l) := by fs_ring
  rw [e]; unfold Ya; fs_ring

theorem cos_Ya2 {l : ℕ} (hl : 0 < l) (k : ℕ) :
    2 - 2 * cos (π * k / (3 * l)) = (2 / (3 * (l : ℝ))) ^ 2 * (Ya l k) ^ 2 := by
  have h := cos_Ya1 hl k
  have e : (k : ℝ) * (π / (3 * l)) = π * k / (3 * l) := by ring
  rw [e] at h; exact h

theorem cos_Yb {l : ℕ} (hl : 0 < l) (m : ℕ) :
    2 - 2 * cos (π * m / l) = (2 / (3 * (l : ℝ))) ^ 2 * (9 * (Yb l m) ^ 2) := by
  have hlr : (l : ℝ) ≠ 0 := by positivity
  rw [two_sub_two_cos]
  have e : π * (m : ℝ) / l / 2 = π * m / (2 * l) := by fs_ring
  rw [e]; unfold Yb; fs_ring

/-- The symbol at a grid point is at least the square of the step. -/
theorem W3_grid_low {l k2 m3 m4 : ℕ} (hl : 0 < l) (hm3 : m3 < 2 * l) (hm4 : m4 < 2 * l)
    (hm : 0 < m3 ∨ 0 < m4) :
    (π / (3 * (l : ℝ))) ^ 2 ≤ W3 (π * k2 / (3 * l)) (π * m3 / l) (π * m4 / l) := by
  have hlr : (0 : ℝ) < l := by exact_mod_cast hl
  have key : ∀ m : ℕ, 0 < m → m < 2 * l → (π / (3 * (l : ℝ))) ^ 2 ≤ 2 - 2 * cos (π * m / l) := by
    intro m hm0 hml
    rw [cos_Yb hl m]
    have h1 : 1 ≤ Yb l m := Yb_ge_one hm0 hml
    have h2 : (1 : ℝ) ≤ (Yb l m) ^ 2 := by nlinarith
    have hπ2 : π ^ 2 ≤ 16 := by nlinarith [pi_le_four, pi_pos]
    have h3 : (π / (3 * (l : ℝ))) ^ 2 = (1 / (3 * (l : ℝ))) ^ 2 * π ^ 2 := by ring
    have h4 : (2 / (3 * (l : ℝ))) ^ 2 * (9 * (Yb l m) ^ 2)
        = (1 / (3 * (l : ℝ))) ^ 2 * (36 * (Yb l m) ^ 2) := by ring
    rw [h3, h4]
    refine mul_le_mul_of_nonneg_left ?_ (by positivity)
    linarith
  unfold W3
  rcases hm with h | h
  · have h5 := key m3 h hm3
    linarith [cos_le_one (π * k2 / (3 * l)), cos_le_one (π * m4 / l)]
  · have h5 := key m4 h hm4
    linarith [cos_le_one (π * k2 / (3 * l)), cos_le_one (π * m3 / l)]

/-- The summand of the correction at a grid point. -/
theorem grid_point_bound {l k k2 m3 m4 : ℕ} (hl : 0 < l) (hk : k < 6 * l) (hk2 : k2 < 6 * l)
    (hm3 : m3 < 2 * l) (hm4 : m4 < 2 * l) (hm : 0 < m3 ∨ 0 < m4) :
    ((π / (3 * l)) ^ 2 / wr ((k : ℝ) * (π / (3 * l))) (π * k2 / (3 * l)) (π * m3 / l) (π * m4 / l)) ^ 4
      ≤ 65536 * (uu (6 * l) k * uu (6 * l) k2 * uu (2 * l) m3 * uu (2 * l) m4) := by
  have hlr : (0 : ℝ) < l := by exact_mod_cast hl
  have hl0 : (l : ℝ) ≠ 0 := hlr.ne'
  have hY1 := Ya_nonneg hl hk.le
  have hY2 := Ya_nonneg hl hk2.le
  have hY3 := Yb_nonneg hl hm3.le
  have hY4 := Yb_nonneg hl hm4.le
  have h34 : 1 ≤ Yb l m3 ∨ 1 ≤ Yb l m4 := by
    rcases hm with h | h
    · exact Or.inl (Yb_ge_one h hm3)
    · exact Or.inr (Yb_ge_one h hm4)
  have hfour := four_bound hY1 hY2 hY3 hY4 h34
  obtain ⟨X, hX⟩ : ∃ X : ℝ, X = (Ya l k) ^ 2 + (Ya l k2) ^ 2 + 9 * (Yb l m3) ^ 2
      + 9 * (Yb l m4) ^ 2 := ⟨_, rfl⟩
  rw [← hX] at hfour
  have hw : wr ((k : ℝ) * (π / (3 * l))) (π * k2 / (3 * l)) (π * m3 / l) (π * m4 / l)
      = (2 / (3 * (l : ℝ))) ^ 2 * X := by
    unfold wr W3
    rw [cos_Ya1 hl k, cos_Ya2 hl k2, cos_Yb hl m3, cos_Yb hl m4, hX]
    ring
  have hX9 : 9 ≤ X := by
    rcases h34 with h | h
    · nlinarith [mul_self_nonneg (Yb l m3 - 1), sq_nonneg (Ya l k), sq_nonneg (Ya l k2),
        sq_nonneg (Yb l m4)]
    · nlinarith [mul_self_nonneg (Yb l m4 - 1), sq_nonneg (Ya l k), sq_nonneg (Ya l k2),
        sq_nonneg (Yb l m3)]
  have hX0 : X ≠ 0 := by linarith
  have e : (π / (3 * (l : ℝ))) ^ 2 / ((2 / (3 * (l : ℝ))) ^ 2 * X) = π ^ 2 / 4 * (1 / X) := by
    fs_ring
  rw [hw, e, mul_pow, one_div_pow]
  have hπ : (π ^ 2 / 4) ^ 4 ≤ 256 := by
    have h5 : π ^ 2 / 4 ≤ 4 := by nlinarith [pi_le_four, pi_pos]
    calc (π ^ 2 / 4) ^ 4 ≤ 4 ^ 4 := pow_le_pow_left₀ (by positivity) h5 4
      _ = 256 := by norm_num
  have u1 : 1 / (1 + Ya l k) ^ 2 ≤ uu (6 * l) k := by
    have h6 := one_div_le_uu (N := 6 * l) hk
    rwa [← Ya_eq] at h6
  have u2 : 1 / (1 + Ya l k2) ^ 2 ≤ uu (6 * l) k2 := by
    have h6 := one_div_le_uu (N := 6 * l) hk2
    rwa [← Ya_eq] at h6
  have u3 : 1 / (1 + Yb l m3) ^ 2 ≤ uu (2 * l) m3 := by
    have h6 := one_div_le_uu (N := 2 * l) hm3
    rwa [← Yb_eq] at h6
  have u4 : 1 / (1 + Yb l m4) ^ 2 ≤ uu (2 * l) m4 := by
    have h6 := one_div_le_uu (N := 2 * l) hm4
    rwa [← Yb_eq] at h6
  have hprod : 1 / (1 + Ya l k) ^ 2 * (1 / (1 + Ya l k2) ^ 2) * (1 / (1 + Yb l m3) ^ 2)
      * (1 / (1 + Yb l m4) ^ 2) ≤ uu (6 * l) k * uu (6 * l) k2 * uu (2 * l) m3 * uu (2 * l) m4 :=
    mul_le_mul (mul_le_mul (mul_le_mul u1 u2 (by positivity) (uu_nonneg _ _)) u3 (by positivity)
      (mul_nonneg (uu_nonneg _ _) (uu_nonneg _ _))) u4 (by positivity)
      (mul_nonneg (mul_nonneg (uu_nonneg _ _) (uu_nonneg _ _)) (uu_nonneg _ _))
  calc (π ^ 2 / 4) ^ 4 * (1 / X ^ 4)
      ≤ 256 * (256 * (1 / (1 + Ya l k) ^ 2 * (1 / (1 + Ya l k2) ^ 2) * (1 / (1 + Yb l m3) ^ 2)
        * (1 / (1 + Yb l m4) ^ 2))) := mul_le_mul hπ hfour (by positivity) (by norm_num)
    _ ≤ 256 * (256 * (uu (6 * l) k * uu (6 * l) k2 * uu (2 * l) m3 * uu (2 * l) m4)) :=
      mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left hprod (by norm_num)) (by norm_num)
    _ = 65536 * (uu (6 * l) k * uu (6 * l) k2 * uu (2 * l) m3 * uu (2 * l) m4) := by ring

/-- The sum over the grid in the last three variables: `k₂ < 6l`, `m₃, m₄ < 2l`, not both even. -/
def gridSum (l : ℕ) (F : ℕ → ℕ → ℕ → ℝ) : ℝ :=
  ∑ k2 ∈ range (6 * l), ∑ m3 ∈ range (2 * l), ∑ m4 ∈ range (2 * l),
    if (Even m3 ∧ Even m4) then 0 else F k2 m3 m4

theorem gridSum_le {l : ℕ} {F G : ℕ → ℕ → ℕ → ℝ}
    (h : ∀ k2 m3 m4, k2 < 6 * l → m3 < 2 * l → m4 < 2 * l → ¬(Even m3 ∧ Even m4) →
      F k2 m3 m4 ≤ G k2 m3 m4) :
    gridSum l F ≤ gridSum l G := by
  unfold gridSum
  apply Finset.sum_le_sum; intro k2 hk2
  apply Finset.sum_le_sum; intro m3 hm3
  apply Finset.sum_le_sum; intro m4 hm4
  split_ifs with he
  · exact le_rfl
  · exact h k2 m3 m4 (Finset.mem_range.mp hk2) (Finset.mem_range.mp hm3)
      (Finset.mem_range.mp hm4) he

theorem abs_gridSum_le {l : ℕ} {F G : ℕ → ℕ → ℕ → ℝ}
    (h : ∀ k2 m3 m4, k2 < 6 * l → m3 < 2 * l → m4 < 2 * l → ¬(Even m3 ∧ Even m4) →
      |F k2 m3 m4| ≤ G k2 m3 m4) :
    |gridSum l F| ≤ gridSum l G := by
  unfold gridSum
  refine (Finset.abs_sum_le_sum_abs _ _).trans ?_
  apply Finset.sum_le_sum; intro k2 hk2
  refine (Finset.abs_sum_le_sum_abs _ _).trans ?_
  apply Finset.sum_le_sum; intro m3 hm3
  refine (Finset.abs_sum_le_sum_abs _ _).trans ?_
  apply Finset.sum_le_sum; intro m4 hm4
  split_ifs with he
  · simp
  · exact h k2 m3 m4 (Finset.mem_range.mp hk2) (Finset.mem_range.mp hm3)
      (Finset.mem_range.mp hm4) he

theorem triple_sum_eq (s1 s2 s3 : Finset ℕ) (f1 f2 f3 : ℕ → ℝ) :
    ∑ a ∈ s1, ∑ b ∈ s2, ∑ c ∈ s3, f1 a * f2 b * f3 c
      = (∑ a ∈ s1, f1 a) * (∑ b ∈ s2, f2 b) * (∑ c ∈ s3, f3 c) := by
  simp only [← Finset.mul_sum, ← Finset.sum_mul]

theorem gridSum_prod_le {l : ℕ} (f1 f2 f3 : ℕ → ℝ) (h1 : ∀ k, 0 ≤ f1 k) (h2 : ∀ k, 0 ≤ f2 k)
    (h3 : ∀ k, 0 ≤ f3 k) :
    gridSum l (fun k2 m3 m4 => f1 k2 * f2 m3 * f3 m4)
      ≤ (∑ k ∈ range (6 * l), f1 k) * (∑ m ∈ range (2 * l), f2 m)
        * (∑ m ∈ range (2 * l), f3 m) := by
  rw [← triple_sum_eq]
  unfold gridSum
  apply Finset.sum_le_sum; intro k2 _
  apply Finset.sum_le_sum; intro m3 _
  apply Finset.sum_le_sum; intro m4 _
  split_ifs
  · exact mul_nonneg (mul_nonneg (h1 _) (h2 _)) (h3 _)
  · exact le_rfl

/-! ### The correction -/

theorem term_eq (B c h v : ℝ) (hc : c ≠ 0) (hv : v ≠ 0) :
    10 * B * v * (100 * h / (c * v)) ^ 9 = 10 * B * (100 / c) ^ 9 * h * (h ^ 2 / v ^ 2) ^ 4 := by
  fs_ring

/-- One line of the grid: the alternating sum in the first variable. -/
theorem corr_point {c B h : ℝ} (hc : 0 < c) (hB : 0 ≤ B) (hh : 0 < h) (g : ℂ → ℂ) {N : ℕ}
    (hN : Even N) (hNh : (N : ℝ) * h = 2 * π) (a b c' U : ℝ) (hU : 0 ≤ U)
    (hWlow : h ^ 2 ≤ W3 a b c')
    (hgp : ∀ k, k < N → (h ^ 2 / wr ((k : ℝ) * h) a b c') ^ 4 ≤ 65536 * (uu N k * U))
    (hper : ∀ z, g (z + ((2 * π : ℝ) : ℂ)) = g z)
    (hg : ∀ (t : ℝ) (z : ℂ), ‖z - t‖ < c * √(wr t a b c') →
        DifferentiableAt ℂ g z ∧ ‖g z‖ ≤ B * √(wr t a b c')) :
    |∑ k ∈ range N, (-1 : ℝ) ^ k * (g (((k : ℝ) * h : ℝ) : ℂ)).re|
      ≤ 1280 * B * (100 / c) ^ 9 * h * (4 * U) := by
  have hlow : ∀ t, h ≤ √(wr t a b c') := by
    intro t
    have h1 : h ^ 2 ≤ wr t a b c' := hWlow.trans (W3_le_wr t a b c')
    have h2 := Real.sqrt_le_sqrt h1
    rwa [Real.sqrt_sq hh.le] at h2
  have hper' : ∀ z, g (z + (((N : ℝ) * h : ℝ) : ℂ)) = g z := by
    intro z
    rw [hNh]; exact hper z
  have hmain := alt_sum_bound hh hc hB hN hper' (fun t s => nu_lip a b c' t s) hlow hg
  have hre : ∑ k ∈ range N, (-1 : ℝ) ^ k * (g (((k : ℝ) * h : ℝ) : ℂ)).re
      = (altSum h N g).re := by
    unfold altSum
    rw [Complex.re_sum]
    apply Finset.sum_congr rfl
    intro k _
    have e : (-1 : ℂ) ^ k = (((-1 : ℝ) ^ k : ℝ) : ℂ) := by simp
    rw [e, Complex.re_ofReal_mul]
  rw [hre]
  refine (Complex.abs_re_le_norm _).trans (hmain.trans ?_)
  have hterm : ∀ k ∈ range N,
      10 * B * √(wr ((k : ℝ) * h) a b c') * (100 * h / (c * √(wr ((k : ℝ) * h) a b c'))) ^ 9
      ≤ 10 * B * (100 / c) ^ 9 * h * (65536 * (uu N k * U)) := by
    intro k hk
    have hk' := Finset.mem_range.mp hk
    have hv : h ≤ √(wr ((k : ℝ) * h) a b c') := hlow _
    have hvpos : 0 < √(wr ((k : ℝ) * h) a b c') := lt_of_lt_of_le hh hv
    have hwpos : 0 ≤ wr ((k : ℝ) * h) a b c' := (W3_nonneg a b c').trans (W3_le_wr _ a b c')
    rw [term_eq B c h _ hc.ne' hvpos.ne', Real.sq_sqrt hwpos]
    exact mul_le_mul_of_nonneg_left (hgp k hk') (by positivity)
  calc (1 / 2) ^ 9 * ∑ k ∈ range N,
        10 * B * √(wr ((k : ℝ) * h) a b c') * (100 * h / (c * √(wr ((k : ℝ) * h) a b c'))) ^ 9
      ≤ (1 / 2) ^ 9 * ∑ k ∈ range N, 10 * B * (100 / c) ^ 9 * h * (65536 * (uu N k * U)) :=
        mul_le_mul_of_nonneg_left (Finset.sum_le_sum hterm) (by positivity)
    _ = (1 / 2) ^ 9 * (10 * B * (100 / c) ^ 9 * h * 65536 * U) * ∑ k ∈ range N, uu N k := by
        rw [Finset.mul_sum, Finset.mul_sum]
        apply Finset.sum_congr rfl
        intro k _
        ring
    _ ≤ (1 / 2) ^ 9 * (10 * B * (100 / c) ^ 9 * h * 65536 * U) * 4 :=
        mul_le_mul_of_nonneg_left (uu_sum_le N) (by positivity)
    _ = 1280 * B * (100 / c) ^ 9 * h * (4 * U) := by ring

/-- **The correction.**  `r a b c` is `2π`-periodic, and differentiable and bounded by `B √w` on
the disc of radius `c √w` around every real point with `W3 a b c > 0`. -/
theorem corr_bound {c B : ℝ} (hc : 0 < c) (hB : 0 ≤ B) (r : ℝ → ℝ → ℝ → ℂ → ℂ)
    (hper : ∀ a b c' z, r a b c' (z + ((2 * π : ℝ) : ℂ)) = r a b c' z)
    (hr : ∀ a b c' (t : ℝ) (z : ℂ), 0 < W3 a b c' → ‖z - t‖ < c * √(wr t a b c') →
        DifferentiableAt ℂ (r a b c') z ∧ ‖r a b c' z‖ ≤ B * √(wr t a b c'))
    {l : ℕ} (hl : 0 < l) :
    |gridSum l (fun k2 m3 m4 => ∑ k ∈ range (6 * l),
        (-1 : ℝ) ^ k * (r (π * k2 / (3 * l)) (π * m3 / l) (π * m4 / l)
          (((k : ℝ) * (π / (3 * l)) : ℝ) : ℂ)).re)|
      ≤ 350000 * B * (100 / c) ^ 9 / l := by
  have hlr : (0 : ℝ) < l := by exact_mod_cast hl
  have hl0 : (l : ℝ) ≠ 0 := hlr.ne'
  have hh : 0 < π / (3 * (l : ℝ)) := by positivity
  have hN : Even (6 * l) := ⟨3 * l, by ring⟩
  have hNh : ((6 * l : ℕ) : ℝ) * (π / (3 * l)) = 2 * π := by push_cast; fs_ring
  have hC : 0 ≤ 1280 * B * (100 / c) ^ 9 * (π / (3 * (l : ℝ))) * 4 := by positivity
  have step1 : |gridSum l (fun k2 m3 m4 => ∑ k ∈ range (6 * l),
        (-1 : ℝ) ^ k * (r (π * k2 / (3 * l)) (π * m3 / l) (π * m4 / l)
          (((k : ℝ) * (π / (3 * l)) : ℝ) : ℂ)).re)|
      ≤ gridSum l (fun k2 m3 m4 =>
          (1280 * B * (100 / c) ^ 9 * (π / (3 * (l : ℝ))) * 4 * uu (6 * l) k2)
            * uu (2 * l) m3 * uu (2 * l) m4) := by
    apply abs_gridSum_le
    intro k2 m3 m4 hk2 hm3 hm4 he
    have hm : 0 < m3 ∨ 0 < m4 := by
      rcases Nat.eq_zero_or_pos m3 with h3 | h3
      · rcases Nat.eq_zero_or_pos m4 with h4 | h4
        · subst h3; subst h4; exact absurd ⟨⟨0, rfl⟩, ⟨0, rfl⟩⟩ he
        · exact Or.inr h4
      · exact Or.inl h3
    have hWlow : (π / (3 * (l : ℝ))) ^ 2 ≤ W3 (π * k2 / (3 * l)) (π * m3 / l) (π * m4 / l) :=
      W3_grid_low hl hm3 hm4 hm
    have hW0 : 0 < W3 (π * k2 / (3 * l)) (π * m3 / l) (π * m4 / l) :=
      lt_of_lt_of_le (by positivity) hWlow
    have hU : 0 ≤ uu (6 * l) k2 * uu (2 * l) m3 * uu (2 * l) m4 :=
      mul_nonneg (mul_nonneg (uu_nonneg _ _) (uu_nonneg _ _)) (uu_nonneg _ _)
    have h7 := corr_point hc hB hh (r (π * k2 / (3 * l)) (π * m3 / l) (π * m4 / l)) hN hNh
      (π * k2 / (3 * l)) (π * m3 / l) (π * m4 / l)
      (uu (6 * l) k2 * uu (2 * l) m3 * uu (2 * l) m4) hU hWlow
      (fun k hk => (grid_point_bound hl hk hk2 hm3 hm4 hm).trans (le_of_eq (by ring)))
      (hper _ _ _) (fun t z hz => hr _ _ _ t z hW0 hz)
    exact h7.trans (le_of_eq (by ring))
  refine step1.trans ?_
  refine (gridSum_prod_le (fun k => 1280 * B * (100 / c) ^ 9 * (π / (3 * (l : ℝ))) * 4 * uu (6 * l) k)
    (uu (2 * l)) (uu (2 * l)) (fun k => mul_nonneg hC (uu_nonneg _ _)) (uu_nonneg _) (uu_nonneg _)).trans ?_
  rw [← Finset.mul_sum]
  have s1 := uu_sum_le (6 * l)
  have s2 := uu_sum_le (2 * l)
  have s1' : 0 ≤ ∑ k ∈ range (6 * l), uu (6 * l) k := Finset.sum_nonneg (fun k _ => uu_nonneg _ _)
  have s2' : 0 ≤ ∑ k ∈ range (2 * l), uu (2 * l) k := Finset.sum_nonneg (fun k _ => uu_nonneg _ _)
  have h8 : 1280 * B * (100 / c) ^ 9 * (π / (3 * (l : ℝ))) * 4 * (∑ k ∈ range (6 * l), uu (6 * l) k)
      * (∑ m ∈ range (2 * l), uu (2 * l) m) * (∑ m ∈ range (2 * l), uu (2 * l) m)
      ≤ 1280 * B * (100 / c) ^ 9 * (π / (3 * (l : ℝ))) * 4 * 4 * 4 * 4 :=
    mul_le_mul (mul_le_mul (mul_le_mul_of_nonneg_left s1 hC) s2 s2' (by positivity)) s2 s2'
      (by positivity)
  refine h8.trans ?_
  have hD : 0 ≤ B * (100 / c) ^ 9 / l := by positivity
  have e1 : 1280 * B * (100 / c) ^ 9 * (π / (3 * (l : ℝ))) * 4 * 4 * 4 * 4
      = 327680 * π / 3 * (B * (100 / c) ^ 9 / l) := by fs_ring
  have e2 : 350000 * B * (100 / c) ^ 9 / l = 350000 * (B * (100 / c) ^ 9 / l) := by ring
  rw [e1, e2]
  refine mul_le_mul_of_nonneg_right ?_ hD
  linarith [pi_lt_d6]

end YMAlt

end
