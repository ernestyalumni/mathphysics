import TensionAll
/-!
# YM-R110ye: how small the string tension can be

The lower bound of `string_tension` (YM-R110yb) is `x / (6 * 2^i)` with `x = c₀ / κ`, `c₀ = exp (-C' b / κ)`, `b` the inverse coupling of
the level `m` and `i` an index for which nothing but the existence was used.  Here the index is bounded, and the number becomes explicit in
terms of the coupling `β 0 = bar / κ` of the coarsest lattice:

* `index_le`: `index_ex` with `2^i ≤ 8 / x`;
* `size_num`: `exp (-(4 C' + 1) β 0) ≤ x / (6 * 2^i)`;
* `hat_two`: `b ≤ 2 bar` for the levels whose lattice has at most the side `bar^(1/4)`.
-/
set_option autoImplicit false
noncomputable section
namespace YM.Bridge
open Lattice Wilson RG Cells MeasureTheory Set Filter Function Sectors Topology
open YMR110x (flDelta)

theorem two_pow_near (n : ℕ) (hn : 1 ≤ n) : ∃ j, n ≤ 2^j ∧ 2^j ≤ 2*n := by
  induction n, hn using Nat.le_induction with
  | base => exact ⟨0, by norm_num, by norm_num⟩
  | succ n hn ih =>
    obtain ⟨j, h1, h2⟩ := ih
    rcases Nat.lt_or_ge (2^j) (n+1) with h | h
    · exact ⟨j+1, by rw [pow_succ]; omega, by rw [pow_succ]; omega⟩
    · exact ⟨j, h, by omega⟩

/-- `index_ex` with a bound for the index. -/
theorem index_le {x : ℝ} (hx : 0 < x) (hx1 : x ≤ 1) :
    ∃ i, 1 ≤ i ∧ flDelta i ≤ x ∧ 11/8 * Real.exp (-(3 * 2^i)) ≤ x ∧ (2:ℝ)^i ≤ 8 / x := by
  obtain ⟨n, hn⟩ : ∃ n : ℕ, n = ⌈1/x⌉₊ := ⟨_, rfl⟩
  have x1 : 1 ≤ 1/x := by rw [le_div_iff₀ hx]; linarith
  have n1 : 1/x ≤ n := by rw [hn]; exact Nat.le_ceil _
  have n2 : (n:ℝ) < 1/x + 1 := by rw [hn]; exact Nat.ceil_lt_add_one (by linarith)
  have n0 : 1 ≤ n := by exact_mod_cast x1.trans n1
  obtain ⟨j, j1, j2⟩ := two_pow_near n n0
  have j1r : (n:ℝ) ≤ 2^j := by exact_mod_cast j1
  have j2r : (2:ℝ)^j ≤ 2 * n := by exact_mod_cast j2
  have hp : (2:ℝ)^(j+1) = 2 * 2^j := by rw [pow_succ]; ring
  have hX : (0:ℝ) < 2^(j+1) := by positivity
  have hx2 : 1 / (2:ℝ)^(j+1) ≤ x := by
    rw [div_le_iff₀ hX]
    have h1 : 1 ≤ n * x := by rwa [div_le_iff₀ hx] at n1
    have h2 : (n:ℝ) * x ≤ 2^j * x := mul_le_mul_of_nonneg_right j1r hx.le
    rw [hp]
    have h3 : 0 ≤ 2^j * x := by positivity
    linarith
  refine ⟨j+1, by omega, ?_, ?_, ?_⟩
  · unfold flDelta
    have h1 : (2016/100000 : ℝ)^(2^(j+1)) ≤ (1/2)^(2^(j+1)) := pow_le_pow_left₀ (by norm_num) (by norm_num) _
    have h2 : ((1:ℝ)/2)^(2^(j+1)) ≤ 1 / 2^(j+1) := by
      rw [one_div, inv_pow, one_div]
      refine inv_anti₀ hX ?_
      have h3 : 2^(j+1) ≤ 2^(2^(j+1)) := Nat.pow_le_pow_right (by norm_num) Nat.lt_two_pow_self.le
      exact_mod_cast h3
    have h4 : (0:ℝ) ≤ (2016/100000 : ℝ)^(2^(j+1)) := by positivity
    linarith
  · have h1 : Real.exp (-(3 * 2^(j+1))) ≤ 1 / (3 * 2^(j+1)) := by
      rw [Real.exp_neg, one_div]
      exact inv_anti₀ (by positivity) (by linarith [Real.add_one_le_exp (3 * (2:ℝ)^(j+1))])
    have h2 : 1 / (3 * (2:ℝ)^(j+1)) = 1/3 * (1 / 2^(j+1)) := by ring
    rw [h2] at h1
    have h3 : (0:ℝ) < 1 / 2^(j+1) := by positivity
    linarith
  · have h : 8 / x = 8 * (1/x) := by ring
    rw [hp, h]
    linarith

theorem num_48 {κ : ℝ} (h : 36 ≤ κ) : 48 * κ^2 ≤ Real.exp κ := by
  have h1 : κ/8 ≤ Real.exp (κ/8) := by linarith [Real.add_one_le_exp (κ/8)]
  have h2 : (κ/8)^8 ≤ Real.exp κ := by
    calc (κ/8)^8 ≤ Real.exp (κ/8)^8 := pow_le_pow_left₀ (by linarith) h1 8
      _ = Real.exp κ := by rw [← Real.exp_nat_mul]; congr 1; push_cast; ring
  have h3 : (36:ℝ)^6 ≤ κ^6 := pow_le_pow_left₀ (by norm_num) h 6
  have h5 : (48:ℝ) ≤ κ^6 / 2^24 := by
    rw [le_div_iff₀ (by norm_num)]
    exact le_trans (by norm_num) h3
  have h4 : 48 * κ^2 ≤ (κ/8)^8 := by
    calc 48 * κ^2 ≤ κ^6 / 2^24 * κ^2 := mul_le_mul_of_nonneg_right h5 (sq_nonneg κ)
      _ = (κ/8)^8 := by ring
  exact h4.trans h2

/-- **The lower bound in terms of the coupling of the coarsest lattice.** -/
theorem size_num {C' κ hb bar b0 : ℝ} {i : ℕ} (hκ : 36 ≤ κ) (hC0 : 0 ≤ C') (h1 : hb ≤ 2 * bar) (e : bar = κ * b0) (hb0 : κ ≤ b0)
    (hi : (2:ℝ)^i ≤ 8 / (Real.exp (-(C' * hb / κ)) / κ)) :
    Real.exp (-((4 * C' + 1) * b0)) ≤ Real.exp (-(C' * hb / κ)) / κ / (6 * 2^i) := by
  have κ0 : 0 < κ := by linarith
  obtain ⟨x, hx⟩ : ∃ x, x = Real.exp (-(C' * hb / κ)) / κ := ⟨_, rfl⟩
  have x0 : 0 < x := by rw [hx]; exact div_pos (Real.exp_pos _) κ0
  rw [← hx] at hi ⊢
  have p0 : (0:ℝ) < 2^i := by positivity
  -- `x² / 48` is a lower bound
  have a1 : x^2 / 48 ≤ x / (6 * 2^i) := by
    rw [div_le_div_iff₀ (by norm_num) (by positivity)]
    have a2 : 2^i * x ≤ 8 := by rwa [le_div_iff₀ x0] at hi
    have a3 : x * (2^i * x) ≤ x * 8 := mul_le_mul_of_nonneg_left a2 x0.le
    calc x^2 * (6 * 2^i) = 6 * (x * (2^i * x)) := by ring
      _ ≤ 6 * (x * 8) := by linarith
      _ = x * 48 := by ring
  refine le_trans ?_ a1
  -- the exponent
  have a4 : C' * hb / κ ≤ 2 * C' * b0 := by
    rw [div_le_iff₀ κ0]
    calc C' * hb ≤ C' * (2 * bar) := mul_le_mul_of_nonneg_left h1 hC0
      _ = 2 * C' * b0 * κ := by rw [e]; ring
  have a5 : Real.exp (-(2 * C' * b0)) ≤ Real.exp (-(C' * hb / κ)) := Real.exp_le_exp.2 (by linarith)
  have a6 : 48 * κ^2 ≤ Real.exp b0 := (num_48 hκ).trans (Real.exp_le_exp.2 hb0)
  have a7 : Real.exp (-(2 * C' * b0)) ^ 2 = Real.exp (-(4 * C' * b0)) := by rw [← Real.exp_nat_mul]; congr 1; push_cast; ring
  have a8 : Real.exp (-(4 * C' * b0)) ≤ Real.exp (-(C' * hb / κ)) ^ 2 := by
    rw [← a7]; exact pow_le_pow_left₀ (Real.exp_pos _).le a5 2
  have a9 : x^2 / 48 = Real.exp (-(C' * hb / κ)) ^ 2 / (48 * κ^2) := by
    rw [hx, div_pow, div_div, mul_comm (κ^2) 48]
  rw [a9, le_div_iff₀ (by positivity)]
  calc Real.exp (-((4 * C' + 1) * b0)) * (48 * κ^2) ≤ Real.exp (-((4 * C' + 1) * b0)) * Real.exp b0 :=
        mul_le_mul_of_nonneg_left a6 (Real.exp_pos _).le
    _ = Real.exp (-(4 * C' * b0)) := by rw [← Real.exp_add]; congr 1; ring
    _ ≤ _ := a8

/-- The inverse coupling of a level whose lattice has at most the side `bar^(1/4)` is at most `2 bar`. -/
theorem hat_two {G : Gauge} (A : History G) {m p : ℕ} (hG : 0 ≤ G.slopeConstant)
    (h4 : ((A.S.side m p).val : ℝ) ≤ A.levels.clock.bar ^ (1/4 : ℝ))
    (hl : G.slopeConstant * Real.log A.levels.clock.bar ≤ A.levels.clock.bar) : A.levels.clock.hatBeta m ≤ 2 * A.levels.clock.bar := by
  have e : A.levels.clock.hatBeta m = A.levels.clock.bar + G.slopeConstant * A.S.scale m := rfl
  have hbar1 : 1 < A.levels.clock.bar := by rw [← A.hatBeta_zero]; exact A.levels.fits.delayed 0
  have hsc : A.S.scale m = Real.log ((A.S.denominator m).val : ℝ) := by simp [Schedule.scale, Schedule.a]
  have hden : (1:ℝ) ≤ ((A.S.denominator m).val : ℝ) := by exact_mod_cast (A.S.denominator m).pos
  have hsc1 : A.S.scale m ≤ Real.log A.levels.clock.bar := by
    have h5 : ((A.S.denominator m).val : ℝ) ≤ A.levels.clock.bar := by
      have h6 : (A.S.denominator m).val ≤ (A.S.side m p).val := by
        have h7 : (A.S.side m p).val = (A.S.period p).val * (A.S.denominator m).val := rfl
        rw [h7]; exact Nat.le_mul_of_pos_left _ (A.S.period p).pos
      calc ((A.S.denominator m).val : ℝ) ≤ ((A.S.side m p).val : ℝ) := by exact_mod_cast h6
        _ ≤ A.levels.clock.bar ^ (1/4 : ℝ) := h4
        _ ≤ A.levels.clock.bar ^ (1 : ℝ) := Real.rpow_le_rpow_of_exponent_le hbar1.le (by norm_num)
        _ = A.levels.clock.bar := Real.rpow_one _
    rw [hsc]; exact Real.log_le_log (by linarith) h5
  have h := mul_le_mul_of_nonneg_left hsc1 hG
  linarith

end YM.Bridge
#print axioms YM.Bridge.index_le
#print axioms YM.Bridge.size_num
#print axioms YM.Bridge.hat_two
