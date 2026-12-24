import Mathlib
import AltDiff
import AltGrid
import AltProduct
import AltNum
import AltFree

/-!
# YM-R110xa, part 6: Lemma 11 of the small-torus text, core statement

`alternating_core`: let `r a b c` be a family of functions of one complex variable, `2π`-periodic,
and differentiable and bounded by `B √w` on the disc of radius `c √w` around every real point
(`w` the lattice symbol at that point).  Then for all `l ≥ l0(c, B)`

  `-1/2 ∑_{q} ∑_{k<6l} (-1)^k (2 log w(k h, q) + Re r_q(k h)) ≤ 0.004`,

`h = π/(3l)`, `q` over the grid `k₂ < 6l`, `m₃, m₄ < 2l` not both even.  With
`r = log det (K / w)` this is the statement of Lemma 11 with the constant `.004`.
-/

set_option maxHeartbeats 1000000

open Finset Real

noncomputable section

namespace YMAlt

/-- The far points do not matter for large `l`. -/
theorem far_small : ∃ l1 : ℕ, ∀ l : ℕ, l1 ≤ l → 0 < l →
    2 ≤ (1 + 1 / 20000 : ℝ) ^ (6 * l)
      ∧ 24 * (l : ℝ) ^ 3 * (8 / (1 + 1 / 20000 : ℝ) ^ (6 * l)) ≤ 0.0002 := by
  have hρ : |(1 / (1 + 1 / 20000 : ℝ) ^ 6)| < 1 := by
    rw [abs_of_pos (by positivity), div_lt_one (by positivity)]
    exact one_lt_pow₀ (by norm_num) (by norm_num)
  have ht := tendsto_pow_const_mul_const_pow_of_abs_lt_one 3 hρ
  have hev := ht.eventually (gt_mem_nhds (by norm_num : (0 : ℝ) < 1 / 1000000))
  obtain ⟨l1, hl1⟩ := Filter.eventually_atTop.mp hev
  refine ⟨l1, fun l hl hl0 => ?_⟩
  have h := hl1 l hl
  have e : (1 / (1 + 1 / 20000 : ℝ) ^ 6) ^ l = 1 / (1 + 1 / 20000 : ℝ) ^ (6 * l) := by
    rw [one_div_pow, ← pow_mul]
  rw [e] at h
  have hl1r : (1 : ℝ) ≤ l := by exact_mod_cast hl0
  have hl3 : (1 : ℝ) ≤ (l : ℝ) ^ 3 := one_le_pow₀ hl1r
  have hQpos : (0 : ℝ) < (1 + 1 / 20000 : ℝ) ^ (6 * l) := by positivity
  have hp : 0 ≤ 1 / (1 + 1 / 20000 : ℝ) ^ (6 * l) := by positivity
  have hinv : 1 / (1 + 1 / 20000 : ℝ) ^ (6 * l) < 1 / 1000000 := by
    nlinarith [mul_nonneg (sub_nonneg.mpr hl3) hp]
  constructor
  · rw [div_lt_iff₀ hQpos] at hinv
    linarith
  · have e2 : 24 * (l : ℝ) ^ 3 * (8 / (1 + 1 / 20000 : ℝ) ^ (6 * l))
        = 192 * ((l : ℝ) ^ 3 * (1 / (1 + 1 / 20000 : ℝ) ^ (6 * l))) := by ring
    rw [e2]; linarith

/-- **Lemma 11, core.** -/
theorem alternating_core {c B : ℝ} (hc : 0 < c) (hB : 0 ≤ B) :
    ∃ l0 : ℕ, ∀ (r : ℝ → ℝ → ℝ → ℂ → ℂ),
      (∀ a b c' z, r a b c' (z + ((2 * π : ℝ) : ℂ)) = r a b c' z) →
      (∀ a b c' (t : ℝ) (z : ℂ), 0 < W3 a b c' → ‖z - t‖ < c * √(wr t a b c') →
          DifferentiableAt ℂ (r a b c') z ∧ ‖r a b c' z‖ ≤ B * √(wr t a b c')) →
      ∀ l : ℕ, l0 ≤ l →
        -(1 / 2) * gridSum l (fun k2 m3 m4 => ∑ k ∈ range (6 * l),
            (-1 : ℝ) ^ k * (2 * Real.log (wr ((k : ℝ) * (π / (3 * l))) (π * k2 / (3 * l))
                (π * m3 / l) (π * m4 / l))
              + (r (π * k2 / (3 * l)) (π * m3 / l) (π * m4 / l)
                  (((k : ℝ) * (π / (3 * l)) : ℝ) : ℂ)).re))
          ≤ 0.004 := by
  obtain ⟨l1, hl1⟩ := far_small
  obtain ⟨K, hK⟩ : ∃ K : ℝ, K = 350000 * B * (100 / c) ^ 9 := ⟨_, rfl⟩
  have hK0 : 0 ≤ K := by rw [hK]; positivity
  refine ⟨max (max l1 1) (Nat.ceil (K / 0.0004) + 1), fun r hper hr l hl => ?_⟩
  have hl1' : l1 ≤ l := le_trans (le_trans (le_max_left _ _) (le_max_left _ _)) hl
  have hl0 : 0 < l :=
    lt_of_lt_of_le (by norm_num) (le_trans (le_trans (le_max_right l1 1) (le_max_left _ _)) hl)
  have hl2 : Nat.ceil (K / 0.0004) + 1 ≤ l := le_trans (le_max_right _ _) hl
  have hlr : (0 : ℝ) < l := by exact_mod_cast hl0
  obtain ⟨hQ, hfar⟩ := hl1 l hl1' hl0
  have hfree := free_sum hl0 hQ
  have hcorr := corr_bound hc hB r hper hr hl0
  rw [← hK] at hcorr
  have hKl : K / l ≤ 0.0004 := by
    have h1 : K / 0.0004 ≤ (Nat.ceil (K / 0.0004) : ℝ) := Nat.le_ceil _
    have h2 : ((Nat.ceil (K / 0.0004) + 1 : ℕ) : ℝ) ≤ l := by exact_mod_cast hl2
    push_cast at h2
    rw [div_le_iff₀ hlr]
    have h3 := (div_le_iff₀ (by norm_num : (0 : ℝ) < 0.0004)).mp h1
    linarith
  have hdec : gridSum l (fun k2 m3 m4 => ∑ k ∈ range (6 * l),
            (-1 : ℝ) ^ k * (2 * Real.log (wr ((k : ℝ) * (π / (3 * l))) (π * k2 / (3 * l))
                (π * m3 / l) (π * m4 / l))
              + (r (π * k2 / (3 * l)) (π * m3 / l) (π * m4 / l)
                  (((k : ℝ) * (π / (3 * l)) : ℝ) : ℂ)).re))
      = 2 * gridSum l (fun k2 m3 m4 => ∑ k ∈ range (6 * l), (-1 : ℝ) ^ k
            * Real.log (wr ((k : ℝ) * (π / (3 * l))) (π * k2 / (3 * l)) (π * m3 / l) (π * m4 / l)))
        + gridSum l (fun k2 m3 m4 => ∑ k ∈ range (6 * l),
            (-1 : ℝ) ^ k * (r (π * k2 / (3 * l)) (π * m3 / l) (π * m4 / l)
              (((k : ℝ) * (π / (3 * l)) : ℝ) : ℂ)).re) := by
    rw [← gridSum_const_mul, ← gridSum_add]
    congr 1
    funext k2 m3 m4
    rw [Finset.mul_sum, ← Finset.sum_add_distrib]
    apply Finset.sum_congr rfl
    intro k _
    ring
  rw [hdec]
  have hc2 := abs_le.mp hcorr
  linarith [hc2.1, hc2.2]

end YMAlt

end
