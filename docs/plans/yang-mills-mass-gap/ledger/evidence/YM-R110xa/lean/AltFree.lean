import Mathlib
import AltDiff
import AltGrid
import AltProduct
import AltNum

/-!
# YM-R110xa, part 5: the free sum

For a grid point `q`, `X = Uof (W3 q) ^ (3l)` satisfies
`- ∑_{k<6l} (-1)^k log w(k h, q) = 2 log (X+1) - 2 log (X-1) ≤ 4/(X-1)`,
and either `X ≥ exp(2.999 |x|)` (`|x|` the distance of the scaled point to the origin) or
`X ≥ (1 + 1/20000)^(6l)`.  `free_sum`: the sum over the grid is at most
`4.001 * 0.00089 + 24 l^3 * 8 / (1 + 1/20000)^(6l)`.
-/

set_option maxHeartbeats 1000000

open Finset Real

noncomputable section

namespace YMAlt

/-! ### The functions `Ya`, `Yb` and the folded indices -/

theorem sin_fold {N k : ℕ} (hN : 0 < N) (hk : k ≤ N) :
    sin (π * ((fold N k : ℕ) : ℝ) / N) = sin (π * k / N) := by
  have hN0 : (N : ℝ) ≠ 0 := by positivity
  unfold fold
  split_ifs with h
  · rfl
  · rw [Nat.cast_sub hk]
    have e : π * ((N : ℝ) - k) / N = π - π * k / N := by fs_ring
    rw [e, sin_pi_sub]

theorem Y_fold_ge {N k : ℕ} (hN : 0 < N) (hk : k ≤ N) :
    ((fold N k : ℕ) : ℝ) ≤ (N : ℝ) / 2 * sin (π * k / N) := by
  unfold fold
  split_ifs with h
  · exact jordan1 hN h
  · rw [Nat.cast_sub hk]
    exact jordan2 hN (by omega) hk

theorem Y_fold_cubic {N k : ℕ} (hN : 0 < N) (hk : k ≤ N) {δ : ℝ}
    (hδ : π * ((fold N k : ℕ) : ℝ) / N ≤ δ) :
    π * ((fold N k : ℕ) : ℝ) / 2 * (1 - δ ^ 2 / 6) ≤ (N : ℝ) / 2 * sin (π * k / N) := by
  have hNr : (0 : ℝ) < N := by exact_mod_cast hN
  have hN0 : (N : ℝ) ≠ 0 := hNr.ne'
  rw [← sin_fold hN hk]
  obtain ⟨j, hj⟩ : ∃ j : ℝ, j = ((fold N k : ℕ) : ℝ) := ⟨_, rfl⟩
  rw [← hj] at hδ ⊢
  have hj0 : 0 ≤ j := by rw [hj]; exact Nat.cast_nonneg _
  have hθ0 : 0 ≤ π * j / N := by positivity
  have hsin : π * j / N - (π * j / N) ^ 3 / 6 ≤ sin (π * j / N) := by
    rcases hθ0.eq_or_lt with h0 | h0
    · rw [← h0]; simp
    · exact (Real.sin_gt_sub_cube h0).le
  have hθδ : (π * j / N) ^ 2 ≤ δ ^ 2 := pow_le_pow_left₀ hθ0 hδ 2
  have h1 : π * j / N * (1 - δ ^ 2 / 6) ≤ sin (π * j / N) := by
    nlinarith [mul_nonneg hθ0 (sub_nonneg.mpr hθδ), hsin]
  have e : π * j / 2 * (1 - δ ^ 2 / 6) = (N : ℝ) / 2 * (π * j / N * (1 - δ ^ 2 / 6)) := by
    fs_ring
  rw [e]
  exact mul_le_mul_of_nonneg_left h1 (by positivity)

theorem Ya_ge_fold {l k : ℕ} (hl : 0 < l) (hk : k ≤ 6 * l) :
    ((fold (6 * l) k : ℕ) : ℝ) ≤ Ya l k := by
  rw [Ya_eq]; exact Y_fold_ge (by omega) hk

theorem Yb_ge_fold {l m : ℕ} (hl : 0 < l) (hm : m ≤ 2 * l) :
    ((fold (2 * l) m : ℕ) : ℝ) ≤ Yb l m := by
  rw [Yb_eq]; exact Y_fold_ge (by omega) hm

theorem Ya_cubic {l k : ℕ} (hl : 0 < l) (hk : k ≤ 6 * l) {δ : ℝ}
    (hδ : π * ((fold (6 * l) k : ℕ) : ℝ) / (6 * l) ≤ δ) :
    π * ((fold (6 * l) k : ℕ) : ℝ) / 2 * (1 - δ ^ 2 / 6) ≤ Ya l k := by
  rw [Ya_eq]
  apply Y_fold_cubic (by omega) hk
  push_cast; exact hδ

theorem Yb_cubic {l m : ℕ} (hl : 0 < l) (hm : m ≤ 2 * l) {δ : ℝ}
    (hδ : π * ((fold (2 * l) m : ℕ) : ℝ) / (2 * l) ≤ δ) :
    π * ((fold (2 * l) m : ℕ) : ℝ) / 2 * (1 - δ ^ 2 / 6) ≤ Yb l m := by
  rw [Yb_eq]
  apply Y_fold_cubic (by omega) hm
  push_cast; exact hδ

/-! ### Near and far points -/

theorem S2_cases_aux {L Y1 Y2 Y3 : ℝ} {n1 n2 n3 : ℕ} (hL : 0 < L)
    (g1 : (n1 : ℝ) ≤ Y1) (g2 : (n2 : ℝ) ≤ Y2) (g3 : (n3 : ℝ) ≤ Y3)
    (c1 : π * (n1 : ℝ) / (6 * L) ≤ 1 / 10000 →
      π * (n1 : ℝ) / 2 * (1 - (1 / 10000 : ℝ) ^ 2 / 6) ≤ Y1)
    (c2 : π * (n2 : ℝ) / (2 * L) ≤ 1 / 10000 →
      π * (n2 : ℝ) / 2 * (1 - (1 / 10000 : ℝ) ^ 2 / 6) ≤ Y2)
    (c3 : π * (n3 : ℝ) / (2 * L) ≤ 1 / 10000 →
      π * (n3 : ℝ) / 2 * (1 - (1 / 10000 : ℝ) ^ 2 / 6) ≤ Y3) :
    ((3 * π / 2 * (1 - (1 / 10000 : ℝ) ^ 2 / 6) * xi n1 n2 n3) ^ 2
          ≤ Y1 ^ 2 + 9 * Y2 ^ 2 + 9 * Y3 ^ 2
        ∧ π / (2 * L) * xi n1 n2 n3 ≤ 2 * (1 / 10000))
      ∨ (3 * L * (1 / 20000)) ^ 2 ≤ Y1 ^ 2 + 9 * Y2 ^ 2 + 9 * Y3 ^ 2 := by
  have hπ := pi_pos
  have hπ4 := pi_le_four
  have hπ0 : π ≠ 0 := hπ.ne'
  have hL0 : L ≠ 0 := hL.ne'
  have hn1 : (0 : ℝ) ≤ n1 := Nat.cast_nonneg _
  have hn2 : (0 : ℝ) ≤ n2 := Nat.cast_nonneg _
  have hn3 : (0 : ℝ) ≤ n3 := Nat.cast_nonneg _
  have s1 := sq_nonneg Y1
  have s2 := sq_nonneg Y2
  have s3 := sq_nonneg Y3
  by_cases h1 : π * (n1 : ℝ) / (6 * L) ≤ 1 / 10000
  · by_cases h2 : π * (n2 : ℝ) / (2 * L) ≤ 1 / 10000
    · by_cases h3 : π * (n3 : ℝ) / (2 * L) ≤ 1 / 10000
      · left
        have q0 : (0 : ℝ) ≤ 1 - (1 / 10000 : ℝ) ^ 2 / 6 := by norm_num
        constructor
        · have b1 : (π * (n1 : ℝ) / 2 * (1 - (1 / 10000 : ℝ) ^ 2 / 6)) ^ 2 ≤ Y1 ^ 2 :=
            pow_le_pow_left₀ (mul_nonneg (by positivity) q0) (c1 h1) 2
          have b2 : (π * (n2 : ℝ) / 2 * (1 - (1 / 10000 : ℝ) ^ 2 / 6)) ^ 2 ≤ Y2 ^ 2 :=
            pow_le_pow_left₀ (mul_nonneg (by positivity) q0) (c2 h2) 2
          have b3 : (π * (n3 : ℝ) / 2 * (1 - (1 / 10000 : ℝ) ^ 2 / 6)) ^ 2 ≤ Y3 ^ 2 :=
            pow_le_pow_left₀ (mul_nonneg (by positivity) q0) (c3 h3) 2
          have e : (3 * π / 2 * (1 - (1 / 10000 : ℝ) ^ 2 / 6) * xi n1 n2 n3) ^ 2
              = (π * (n1 : ℝ) / 2 * (1 - (1 / 10000 : ℝ) ^ 2 / 6)) ^ 2
                + 9 * (π * (n2 : ℝ) / 2 * (1 - (1 / 10000 : ℝ) ^ 2 / 6)) ^ 2
                + 9 * (π * (n3 : ℝ) / 2 * (1 - (1 / 10000 : ℝ) ^ 2 / 6)) ^ 2 := by
            rw [mul_pow, xi_sq]; ring
          rw [e]; linarith
        · have u1 : (n1 : ℝ) / 3 ≤ 2 * L / π * (1 / 10000) := by
            have e : (n1 : ℝ) / 3 = 2 * L / π * (π * (n1 : ℝ) / (6 * L)) := by fs_ring
            calc (n1 : ℝ) / 3 = 2 * L / π * (π * (n1 : ℝ) / (6 * L)) := e
              _ ≤ 2 * L / π * (1 / 10000) := mul_le_mul_of_nonneg_left h1 (by positivity)
          have u2 : (n2 : ℝ) ≤ 2 * L / π * (1 / 10000) := by
            have e : (n2 : ℝ) = 2 * L / π * (π * (n2 : ℝ) / (2 * L)) := by fs_ring
            calc (n2 : ℝ) = 2 * L / π * (π * (n2 : ℝ) / (2 * L)) := e
              _ ≤ 2 * L / π * (1 / 10000) := mul_le_mul_of_nonneg_left h2 (by positivity)
          have u3 : (n3 : ℝ) ≤ 2 * L / π * (1 / 10000) := by
            have e : (n3 : ℝ) = 2 * L / π * (π * (n3 : ℝ) / (2 * L)) := by fs_ring
            calc (n3 : ℝ) = 2 * L / π * (π * (n3 : ℝ) / (2 * L)) := e
              _ ≤ 2 * L / π * (1 / 10000) := mul_le_mul_of_nonneg_left h3 (by positivity)
          have hB : 0 ≤ 2 * (2 * L / π * (1 / 10000)) := by positivity
          have t1 : ((n1 : ℝ) / 3) ^ 2 ≤ (2 * L / π * (1 / 10000)) ^ 2 :=
            pow_le_pow_left₀ (by positivity) u1 2
          have t2 : (n2 : ℝ) ^ 2 ≤ (2 * L / π * (1 / 10000)) ^ 2 := pow_le_pow_left₀ hn2 u2 2
          have t3 : (n3 : ℝ) ^ 2 ≤ (2 * L / π * (1 / 10000)) ^ 2 := pow_le_pow_left₀ hn3 u3 2
          have hsq : (n1 : ℝ) ^ 2 / 9 + (n2 : ℝ) ^ 2 + (n3 : ℝ) ^ 2
              ≤ (2 * (2 * L / π * (1 / 10000))) ^ 2 := by
            nlinarith [t1, t2, t3, sq_nonneg (2 * L / π * (1 / 10000))]
          have hx : xi n1 n2 n3 ≤ 2 * (2 * L / π * (1 / 10000)) := by
            have h4 := Real.sqrt_le_sqrt hsq
            rw [Real.sqrt_sq hB] at h4
            exact h4
          calc π / (2 * L) * xi n1 n2 n3
              ≤ π / (2 * L) * (2 * (2 * L / π * (1 / 10000))) :=
                mul_le_mul_of_nonneg_left hx (by positivity)
            _ = 2 * (1 / 10000) := by fs_ring
      · right
        rw [not_le] at h3
        have h4 := (lt_div_iff₀ (by positivity : (0 : ℝ) < 2 * L)).mp h3
        have h5 : π * (n3 : ℝ) ≤ 4 * (n3 : ℝ) := mul_le_mul_of_nonneg_right hπ4 hn3
        have h6 : L * (1 / 20000) ≤ Y3 := by linarith
        have h7 : (L * (1 / 20000)) ^ 2 ≤ Y3 ^ 2 := pow_le_pow_left₀ (by positivity) h6 2
        nlinarith [h7]
    · right
      rw [not_le] at h2
      have h4 := (lt_div_iff₀ (by positivity : (0 : ℝ) < 2 * L)).mp h2
      have h5 : π * (n2 : ℝ) ≤ 4 * (n2 : ℝ) := mul_le_mul_of_nonneg_right hπ4 hn2
      have h6 : L * (1 / 20000) ≤ Y2 := by linarith
      have h7 : (L * (1 / 20000)) ^ 2 ≤ Y2 ^ 2 := pow_le_pow_left₀ (by positivity) h6 2
      nlinarith [h7]
  · right
    rw [not_le] at h1
    have h4 := (lt_div_iff₀ (by positivity : (0 : ℝ) < 6 * L)).mp h1
    have h5 : π * (n1 : ℝ) ≤ 4 * (n1 : ℝ) := mul_le_mul_of_nonneg_right hπ4 hn1
    have h6 : 3 * L * (1 / 20000) ≤ Y1 := by linarith
    have h7 : (3 * L * (1 / 20000)) ^ 2 ≤ Y1 ^ 2 := pow_le_pow_left₀ (by positivity) h6 2
    nlinarith [h7]

theorem X_lower {l : ℕ} (hl : 0 < l) {S2 W : ℝ} (hS : 0 ≤ S2)
    (hW : W = (2 / (3 * (l : ℝ))) ^ 2 * S2) :
    (1 + √S2 / (3 * l)) ^ (6 * l) ≤ Uof W ^ (3 * l) := by
  have hlr : (0 : ℝ) < l := by exact_mod_cast hl
  have hl0 : (l : ℝ) ≠ 0 := hlr.ne'
  have hW0 : 0 ≤ W := by rw [hW]; positivity
  have h1 := Uof_ge hW0
  have e : √W / 2 = √S2 / (3 * l) := by
    rw [hW, Real.sqrt_mul (by positivity), Real.sqrt_sq (by positivity)]
    fs_ring
  rw [e] at h1
  calc (1 + √S2 / (3 * l)) ^ (6 * l) = ((1 + √S2 / (3 * l)) ^ 2) ^ (3 * l) := by
        rw [← pow_mul]; congr 1; ring
    _ ≤ Uof W ^ (3 * l) := pow_le_pow_left₀ (by positivity) h1 _

theorem pow_ge_exp {s : ℝ} (hs : 0 ≤ s) (n : ℕ) :
    Real.exp ((n : ℝ) * (s / (1 + s))) ≤ (1 + s) ^ n := by
  have h1s : 0 < 1 + s := by linarith
  have h1s0 : 1 + s ≠ 0 := h1s.ne'
  have h1 := Real.one_sub_inv_le_log_of_pos h1s
  have e : 1 - (1 + s)⁻¹ = s / (1 + s) := by fs_ring
  rw [e] at h1
  calc Real.exp ((n : ℝ) * (s / (1 + s))) ≤ Real.exp ((n : ℝ) * Real.log (1 + s)) :=
        Real.exp_le_exp.mpr (mul_le_mul_of_nonneg_left h1 (Nat.cast_nonneg n))
    _ = (1 + s) ^ n := by rw [Real.exp_nat_mul, Real.exp_log h1s]

theorem near_bound {l : ℕ} (hl : 0 < l) {S2 x : ℝ} (hx : 0 ≤ x)
    (h1 : (3 * π / 2 * (1 - (1 / 10000 : ℝ) ^ 2 / 6) * x) ^ 2 ≤ S2)
    (h2 : π / (2 * l) * x ≤ 2 * (1 / 10000)) :
    Real.exp (2.999 * π * x) ≤ (1 + √S2 / (3 * l)) ^ (6 * l) := by
  have hlr : (0 : ℝ) < l := by exact_mod_cast hl
  have hl0 : (l : ℝ) ≠ 0 := hlr.ne'
  have hπ := pi_pos
  have q0 : (0 : ℝ) ≤ 1 - (1 / 10000 : ℝ) ^ 2 / 6 := by norm_num
  have q1 : (1 : ℝ) - (1 / 10000 : ℝ) ^ 2 / 6 ≤ 1 := by norm_num
  obtain ⟨σ, hσ⟩ : ∃ σ : ℝ, σ = π / (2 * l) * (1 - (1 / 10000 : ℝ) ^ 2 / 6) * x := ⟨_, rfl⟩
  have hp0 : 0 ≤ π / (2 * (l : ℝ)) * x := by positivity
  have hσ0 : 0 ≤ σ := by
    rw [hσ]; exact mul_nonneg (mul_nonneg (by positivity) q0) hx
  have hσ2 : σ ≤ 2 * (1 / 10000) := by
    have h3 : σ ≤ π / (2 * l) * x := by rw [hσ]; nlinarith
    linarith
  have hs : σ ≤ √S2 / (3 * l) := by
    have h3 : 3 * π / 2 * (1 - (1 / 10000 : ℝ) ^ 2 / 6) * x ≤ √S2 := by
      have h4 := Real.sqrt_le_sqrt h1
      rwa [Real.sqrt_sq (mul_nonneg (mul_nonneg (by positivity) q0) hx)] at h4
    rw [le_div_iff₀ (by positivity)]
    have e : σ * (3 * l) = 3 * π / 2 * (1 - (1 / 10000 : ℝ) ^ 2 / 6) * x := by
      rw [hσ]; fs_ring
    rw [e]; exact h3
  have hpow : (1 + σ) ^ (6 * l) ≤ (1 + √S2 / (3 * l)) ^ (6 * l) :=
    pow_le_pow_left₀ (by positivity) (by linarith) _
  refine le_trans ?_ ((pow_ge_exp hσ0 (6 * l)).trans hpow)
  apply Real.exp_le_exp.mpr
  have h5 : σ / (1 + 2 * (1 / 10000)) ≤ σ / (1 + σ) := by
    rw [div_le_div_iff₀ (by norm_num) (by linarith)]
    nlinarith
  have h6 : 2.999 * π * x ≤ ((6 * l : ℕ) : ℝ) * (σ / (1 + 2 * (1 / 10000))) := by
    have e : ((6 * l : ℕ) : ℝ) * (σ / (1 + 2 * (1 / 10000)))
        = 3 * (1 - (1 / 10000 : ℝ) ^ 2 / 6) / (1 + 2 * (1 / 10000)) * (π * x) := by
      rw [hσ]; push_cast; fs_ring
    rw [e]
    have h7 : (2.999 : ℝ) ≤ 3 * (1 - (1 / 10000 : ℝ) ^ 2 / 6) / (1 + 2 * (1 / 10000)) := by
      norm_num
    have h8 : 0 ≤ π * x := by positivity
    nlinarith
  exact h6.trans (mul_le_mul_of_nonneg_left h5 (by positivity))

/-- Near or far: the two lower bounds for `X = Uof (W3 q) ^ (3l)`. -/
theorem point_bound {l k2 m3 m4 : ℕ} (hl : 0 < l) (hk2 : k2 < 6 * l) (hm3 : m3 < 2 * l)
    (hm4 : m4 < 2 * l) :
    Real.exp (2.999 * π * xi (fold (6 * l) k2) (fold (2 * l) m3) (fold (2 * l) m4))
        ≤ Uof (W3 (π * k2 / (3 * l)) (π * m3 / l) (π * m4 / l)) ^ (3 * l)
      ∨ (1 + 1 / 20000 : ℝ) ^ (6 * l)
        ≤ Uof (W3 (π * k2 / (3 * l)) (π * m3 / l) (π * m4 / l)) ^ (3 * l) := by
  have hlr : (0 : ℝ) < l := by exact_mod_cast hl
  have hW : W3 (π * k2 / (3 * l)) (π * m3 / l) (π * m4 / l)
      = (2 / (3 * (l : ℝ))) ^ 2 * ((Ya l k2) ^ 2 + 9 * (Yb l m3) ^ 2 + 9 * (Yb l m4) ^ 2) := by
    unfold W3
    rw [cos_Ya2 hl k2, cos_Yb hl m3, cos_Yb hl m4]
    ring
  have hS : 0 ≤ (Ya l k2) ^ 2 + 9 * (Yb l m3) ^ 2 + 9 * (Yb l m4) ^ 2 := by positivity
  have hX := X_lower hl hS hW
  rcases S2_cases_aux hlr (Ya_ge_fold hl hk2.le) (Yb_ge_fold hl hm3.le) (Yb_ge_fold hl hm4.le)
    (fun h => Ya_cubic hl hk2.le h) (fun h => Yb_cubic hl hm3.le h)
    (fun h => Yb_cubic hl hm4.le h) with ⟨h1, h2⟩ | h3
  · left
    exact (near_bound hl (xi_nonneg _ _ _) h1 h2).trans hX
  · right
    refine le_trans ?_ hX
    apply pow_le_pow_left₀ (by norm_num)
    have h4 := Real.sqrt_le_sqrt h3
    rw [Real.sqrt_sq (by positivity)] at h4
    have h5 : (1 / 20000 : ℝ) ≤ √((Ya l k2) ^ 2 + 9 * (Yb l m3) ^ 2 + 9 * (Yb l m4) ^ 2)
        / (3 * l) := by
      rw [le_div_iff₀ (by positivity)]
      linarith
    linarith

/-! ### One line of the grid -/

theorem free_line {l : ℕ} (hl : 0 < l) (a b c : ℝ) (hW : 0 < W3 a b c) :
    ∑ k ∈ range (6 * l), (-1 : ℝ) ^ k * Real.log (wr ((k : ℝ) * (π / (3 * l))) a b c)
      = 2 * Real.log (Uof (W3 a b c) ^ (3 * l) - 1)
        - 2 * Real.log (Uof (W3 a b c) ^ (3 * l) + 1) := by
  have h := alt_log_sum (Uof_gt_one hW) (m := 3 * l) (by omega)
  rw [Uof_eq hW] at h
  have e6 : 6 * l = 2 * (3 * l) := by ring
  rw [e6, ← h]
  apply Finset.sum_congr rfl
  intro k _
  unfold wr
  have e : (k : ℝ) * (π / (3 * l)) = π * k / ((3 * l : ℕ) : ℝ) := by push_cast; ring
  rw [e]

theorem log_ratio_le {X : ℝ} (hX : 1 < X) :
    2 * Real.log (X + 1) - 2 * Real.log (X - 1) ≤ 4 / (X - 1) := by
  have h1 : 0 < X - 1 := by linarith
  have h10 : X - 1 ≠ 0 := h1.ne'
  have h2 : 0 < X + 1 := by linarith
  have h3 := Real.log_le_sub_one_of_pos (div_pos h2 h1)
  rw [Real.log_div h2.ne' h1.ne'] at h3
  have e : (X + 1) / (X - 1) - 1 = 2 / (X - 1) := by fs_ring
  rw [e] at h3
  have e2 : 4 / (X - 1) = 2 * (2 / (X - 1)) := by ring
  rw [e2]; linarith

theorem term_near {X E : ℝ} (hE : 4001 ≤ E) (hX : E ≤ X) : 4 / (X - 1) ≤ 4.001 * E⁻¹ := by
  have h1 : 0 < X - 1 := by linarith
  have hE0 : 0 < E := by linarith
  rw [div_le_iff₀ h1]
  have h2 : E⁻¹ * E = 1 := inv_mul_cancel₀ hE0.ne'
  have h3 : 0 < E⁻¹ := inv_pos.mpr hE0
  have a := mul_le_mul_of_nonneg_left hX h3.le
  have b := mul_le_mul_of_nonneg_left hE h3.le
  nlinarith [a, b, h2]

theorem term_far {X Q : ℝ} (hQ : 2 ≤ Q) (hX : Q ≤ X) : 4 / (X - 1) ≤ 8 / Q := by
  have h1 : 0 < X - 1 := by linarith
  have hQ0 : 0 < Q := by linarith
  rw [div_le_div_iff₀ h1 hQ0]
  nlinarith

theorem exp_ge_4001 : (4001 : ℝ) ≤ Real.exp (2.999 * π * 1) := by
  have h := c_E0
  have hm : Real.exp (2.999 * π * 1) * Real.exp (-(2.999 * π * 1)) = 1 := by
    rw [← Real.exp_add]; simp
  have hp := Real.exp_pos (2.999 * π * 1)
  nlinarith [mul_le_mul_of_nonneg_left h hp.le]

theorem xi_ge_one {n1 n2 n3 : ℕ} (h : 0 < n2 ∨ 0 < n3) : 1 ≤ xi n1 n2 n3 := by
  apply le_xi (by norm_num)
  have h1 : (0 : ℝ) ≤ (n1 : ℝ) ^ 2 / 9 := by positivity
  rcases h with h | h
  · have h2 : (1 : ℝ) ≤ n2 := by exact_mod_cast h
    nlinarith [sq_nonneg (n3 : ℝ)]
  · have h2 : (1 : ℝ) ≤ n3 := by exact_mod_cast h
    nlinarith [sq_nonneg (n2 : ℝ)]

theorem free_point {l k2 m3 m4 : ℕ} (hl : 0 < l) (hk2 : k2 < 6 * l) (hm3 : m3 < 2 * l)
    (hm4 : m4 < 2 * l) (hm : 0 < m3 ∨ 0 < m4) (hQ : 2 ≤ (1 + 1 / 20000 : ℝ) ^ (6 * l)) :
    -(∑ k ∈ range (6 * l), (-1 : ℝ) ^ k
        * Real.log (wr ((k : ℝ) * (π / (3 * l))) (π * k2 / (3 * l)) (π * m3 / l) (π * m4 / l)))
      ≤ 4.001 * Phi (fold (6 * l) k2) (fold (2 * l) m3) (fold (2 * l) m4)
        + 8 / (1 + 1 / 20000 : ℝ) ^ (6 * l) := by
  have hW0 : 0 < W3 (π * k2 / (3 * l)) (π * m3 / l) (π * m4 / l) :=
    lt_of_lt_of_le (by positivity) (W3_grid_low hl hm3 hm4 hm)
  rw [free_line hl _ _ _ hW0]
  obtain ⟨X, hXdef⟩ : ∃ X : ℝ, X = Uof (W3 (π * k2 / (3 * l)) (π * m3 / l) (π * m4 / l)) ^ (3 * l) :=
    ⟨_, rfl⟩
  have hpb := point_bound hl hk2 hm3 hm4
  rw [← hXdef] at hpb ⊢
  have hX1 : 1 < X := by
    rw [hXdef]; exact one_lt_pow₀ (Uof_gt_one hW0) (by omega)
  have hlog := log_ratio_le hX1
  have hPhi : 0 ≤ Phi (fold (6 * l) k2) (fold (2 * l) m3) (fold (2 * l) m4) :=
    (Real.exp_pos _).le
  have hQ0 : (0 : ℝ) ≤ 8 / (1 + 1 / 20000 : ℝ) ^ (6 * l) := by positivity
  have hfold : 0 < fold (2 * l) m3 ∨ 0 < fold (2 * l) m4 := by
    rcases hm with h | h
    · left
      exact Nat.pos_of_ne_zero (fun h0 => by have := fold_eq_zero hm3 h0; omega)
    · right
      exact Nat.pos_of_ne_zero (fun h0 => by have := fold_eq_zero hm4 h0; omega)
  rcases hpb with h | h
  · have hxi := xi_ge_one (n1 := fold (6 * l) k2) hfold
    have hE : (4001 : ℝ) ≤ Real.exp (2.999 * π * xi (fold (6 * l) k2) (fold (2 * l) m3)
        (fold (2 * l) m4)) := by
      refine exp_ge_4001.trans (Real.exp_le_exp.mpr ?_)
      have := mul_le_mul_of_nonneg_left hxi (by positivity : (0 : ℝ) ≤ 2.999 * π)
      linarith
    have h3 := term_near hE h
    have e : (Real.exp (2.999 * π * xi (fold (6 * l) k2) (fold (2 * l) m3) (fold (2 * l) m4)))⁻¹
        = Phi (fold (6 * l) k2) (fold (2 * l) m3) (fold (2 * l) m4) := by
      unfold Phi; rw [Real.exp_neg]
    rw [e] at h3
    linarith
  · have h3 := term_far hQ h
    linarith

/-! ### The sum over the grid -/

theorem gridSum_const_mul (l : ℕ) (C : ℝ) (F : ℕ → ℕ → ℕ → ℝ) :
    gridSum l (fun a b c => C * F a b c) = C * gridSum l F := by
  unfold gridSum
  simp only [Finset.mul_sum]
  apply Finset.sum_congr rfl; intro a _
  apply Finset.sum_congr rfl; intro b _
  apply Finset.sum_congr rfl; intro c _
  split_ifs <;> simp

theorem gridSum_const_le (l : ℕ) {C : ℝ} (hC : 0 ≤ C) :
    gridSum l (fun _ _ _ => C) ≤ 24 * (l : ℝ) ^ 3 * C := by
  have h := gridSum_prod_le (l := l) (fun _ => C) (fun _ => 1) (fun _ => 1) (fun _ => hC)
    (fun _ => zero_le_one) (fun _ => zero_le_one)
  simp only [mul_one, Finset.sum_const, Finset.card_range, nsmul_eq_mul] at h
  refine h.trans (le_of_eq ?_)
  push_cast; ring

/-- **The free sum.** -/
theorem free_sum {l : ℕ} (hl : 0 < l) (hQ : 2 ≤ (1 + 1 / 20000 : ℝ) ^ (6 * l)) :
    -gridSum l (fun k2 m3 m4 => ∑ k ∈ range (6 * l), (-1 : ℝ) ^ k
        * Real.log (wr ((k : ℝ) * (π / (3 * l))) (π * k2 / (3 * l)) (π * m3 / l) (π * m4 / l)))
      ≤ 4.001 * 0.00089 + 24 * (l : ℝ) ^ 3 * (8 / (1 + 1 / 20000 : ℝ) ^ (6 * l)) := by
  have hQ0 : (0 : ℝ) ≤ 8 / (1 + 1 / 20000 : ℝ) ^ (6 * l) := by positivity
  rw [← neg_one_mul, ← gridSum_const_mul]
  have step : gridSum l (fun k2 m3 m4 => -1 * ∑ k ∈ range (6 * l), (-1 : ℝ) ^ k
        * Real.log (wr ((k : ℝ) * (π / (3 * l))) (π * k2 / (3 * l)) (π * m3 / l) (π * m4 / l)))
      ≤ gridSum l (fun k2 m3 m4 =>
          4.001 * Phi (fold (6 * l) k2) (fold (2 * l) m3) (fold (2 * l) m4)
            + 8 / (1 + 1 / 20000 : ℝ) ^ (6 * l)) := by
    apply gridSum_le
    intro k2 m3 m4 hk2 hm3 hm4 he
    have hm : 0 < m3 ∨ 0 < m4 := by
      rcases Nat.eq_zero_or_pos m3 with h3 | h3
      · rcases Nat.eq_zero_or_pos m4 with h4 | h4
        · subst h3; subst h4; exact absurd ⟨⟨0, rfl⟩, ⟨0, rfl⟩⟩ he
        · exact Or.inr h4
      · exact Or.inl h3
    rw [neg_one_mul]
    exact free_point hl hk2 hm3 hm4 hm hQ
  refine step.trans ?_
  rw [gridSum_add, gridSum_const_mul]
  have h1 := G_bound l
  have h2 := gridSum_const_le l hQ0
  nlinarith [h1, h2]

end YMAlt

end
