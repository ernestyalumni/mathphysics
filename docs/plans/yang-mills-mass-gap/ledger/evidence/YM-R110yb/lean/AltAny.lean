import Mathlib
import AltDiff
import AltGrid
import AltProduct
import AltNum
import AltFree
import Alternating
import AltTwo

/-!
# YM-R110yb, part 4: `j` short circles against one circle of `j` times the length

`cir m G` is the sum of a function `G` over `m` equidistant points of the circle, `alt m G` the alternating sum over `2 m` points, and
`alt m G = 2 cir m G - cir (2 m) G`.  In YM-R110xa and YM-R110xu the alternating sums are bounded for the lengths `6 q l`, with good
constants.  Here the length is arbitrary, `m = a l`, and the constants are bad, but they do not depend on `a` and `l`:

* `cir_compare`: if `|alt m G| ≤ ε` for all multiples `m` of `l`, then `|j cir l G - cir (j l) G| ≤ 2 j ε`;
* `line_any`: on one line of the grid the alternating sum is at most a constant times a weight of the transverse momentum;
* **`any_core`**: the sum over the grid of the transverse momenta `k₂ < c l`, `m₃, m₄ < 2l`, not both even, of the differences
  `j cir l - cir (j l)` is at most `K j`, for all `l, j ≥ 1`.
-/

set_option maxHeartbeats 1000000

open Finset Real

noncomputable section

namespace YMAlt

/-! ### Sums over the points of a circle -/

/-- The sum over `m` equidistant points. -/
def cir (m : ℕ) (G : ℝ → ℝ) : ℝ := ∑ k ∈ range m, G (2 * π * k / m)

/-- The alternating sum over `2 m` equidistant points. -/
def alt (m : ℕ) (G : ℝ → ℝ) : ℝ := ∑ k ∈ range (2 * m), (-1 : ℝ) ^ k * G (π * k / m)

theorem alt_eq (m : ℕ) (G : ℝ → ℝ) : alt m G = 2 * cir m G - cir (2 * m) G := by
  have h2 : cir (2 * m) G = ∑ k ∈ range (2 * m), G (π * k / m) := by
    unfold cir
    refine Finset.sum_congr rfl fun k _ => congrArg G ?_
    rw [Nat.cast_mul, Nat.cast_ofNat, mul_assoc, mul_div_mul_left _ _ (two_ne_zero : (2 : ℝ) ≠ 0)]
  rw [h2]
  unfold alt cir
  rw [sum_range_two_mul, sum_range_two_mul, Finset.mul_sum, ← Finset.sum_sub_distrib]
  refine Finset.sum_congr rfl fun j _ => ?_
  have e1 : (-1 : ℝ) ^ (2 * j) = 1 := by rw [pow_mul]; norm_num
  have e2 : (-1 : ℝ) ^ (2 * j + 1) = -1 := by rw [pow_succ, e1]; norm_num
  have e3 : π * ((2 * j : ℕ) : ℝ) / m = 2 * π * j / m := by push_cast; ring
  rw [e1, e2, e3]; ring

theorem alt_add (m : ℕ) (F G : ℝ → ℝ) : alt m (fun t => 2 * F t + G t) = 2 * alt m F + alt m G := by
  unfold alt
  rw [Finset.mul_sum, ← Finset.sum_add_distrib]
  exact Finset.sum_congr rfl fun k _ => by ring

theorem cir_congr {m : ℕ} {F G : ℝ → ℝ} (h : ∀ t, F t = G t) : cir m F = cir m G :=
  Finset.sum_congr rfl fun _ _ => h _

/-- Doubling the number of points `i` times. -/
theorem cir_double {G : ℝ → ℝ} {ε : ℝ} {m : ℕ} (hA : ∀ i, |alt (2 ^ i * m) G| ≤ ε) (i : ℕ) :
    |cir m G - cir (2 ^ i * m) G / 2 ^ i| ≤ ε := by
  have hε : 0 ≤ ε := (abs_nonneg _).trans (hA 0)
  have h : |cir m G - cir (2 ^ i * m) G / 2 ^ i| ≤ ε * (1 - (1 / 2) ^ i) := by
    induction i with
    | zero => simp
    | succ i ih =>
      have e2 : 2 ^ (i + 1) * m = 2 * (2 ^ i * m) := by ring
      have hp : (0 : ℝ) < 2 ^ i := by positivity
      have h1 : cir (2 ^ i * m) G / 2 ^ i - cir (2 * (2 ^ i * m)) G / 2 ^ (i + 1)
          = alt (2 ^ i * m) G / 2 ^ (i + 1) := by
        rw [alt_eq (2 ^ i * m) G, pow_succ]
        have hp0 := hp.ne'
        fs_ring
      have h2 : |alt (2 ^ i * m) G / 2 ^ (i + 1)| ≤ ε / 2 ^ (i + 1) := by
        rw [abs_div, abs_of_pos (by positivity : (0 : ℝ) < 2 ^ (i + 1))]
        exact div_le_div_of_nonneg_right (hA i) (by positivity)
      rw [e2]
      refine (abs_sub_le _ (cir (2 ^ i * m) G / 2 ^ i) _).trans ?_
      rw [h1]
      refine (add_le_add ih h2).trans (le_of_eq ?_)
      have e3 : ε / 2 ^ (i + 1) = ε * ((1 / 2) ^ i * (1 / 2)) := by
        rw [← pow_succ, one_div_pow]; ring
      rw [e3, pow_succ]; ring
  refine h.trans ?_
  have h3 : (0 : ℝ) ≤ (1 / 2) ^ i := by positivity
  nlinarith

/-- Two Riemann sums of a continuous function, with `N` and with `j N` points, `N = 2^i l`. -/
theorem cir_riemann {G : ℝ → ℝ} (hG : Continuous G) {j : ℕ} (hj : 0 < j) {l : ℕ} (hl : 0 < l) {η : ℝ} (hη : 0 < η) :
    ∃ i : ℕ, |j * (cir (2 ^ i * l) G / 2 ^ i) - cir (2 ^ i * (j * l)) G / 2 ^ i| ≤ j * l * η := by
  have hu := (isCompact_Icc (a := (0 : ℝ)) (b := 2 * π)).uniformContinuousOn_of_continuous hG.continuousOn
  obtain ⟨δ, hδ, h⟩ := Metric.uniformContinuousOn_iff.1 hu η hη
  obtain ⟨i, hi⟩ := exists_nat_gt (2 * π / δ)
  refine ⟨i, ?_⟩
  obtain ⟨N, hN⟩ : ∃ N, N = 2 ^ i * l := ⟨_, rfl⟩
  have hN1 : i < N := lt_of_lt_of_le Nat.lt_two_pow_self (by rw [hN]; exact Nat.le_mul_of_pos_right _ hl)
  have hN0 : 0 < N := by omega
  have hNr : (0 : ℝ) < N := by exact_mod_cast hN0
  have hjr : (0 : ℝ) < j := by exact_mod_cast hj
  have hj0 : (j : ℝ) ≠ 0 := hjr.ne'
  have hN0' : (N : ℝ) ≠ 0 := hNr.ne'
  have hstep : 2 * π / N < δ := by
    rw [div_lt_iff₀ hNr]
    rw [div_lt_iff₀ hδ] at hi
    have h1 : (i : ℝ) < N := by exact_mod_cast hN1
    have h2 := mul_lt_mul_of_pos_right h1 hδ
    linarith
  have hρ : 0 < 2 * π / N := by positivity
  have e : 2 ^ i * (j * l) = N * j := by rw [hN]; ring
  have h1 : (j : ℝ) * cir N G = ∑ k ∈ range (N * j), G (2 * π * ((k / j : ℕ) : ℝ) / N) := by
    unfold cir; exact (sum_div j N hj fun v => G (2 * π * v / N)).symm
  have h2 : |(j : ℝ) * cir N G - cir (N * j) G| ≤ (N * j : ℕ) * η := by
    rw [h1]; unfold cir; rw [← Finset.sum_sub_distrib]
    have h3 : ∀ k ∈ range (N * j), |G (2 * π * ((k / j : ℕ) : ℝ) / N) - G (2 * π * k / ((N * j : ℕ) : ℝ))| ≤ η := by
      intro k hk
      have hk' := Finset.mem_range.1 hk
      obtain ⟨s, hs⟩ : ∃ s : ℝ, s = ((k / j : ℕ) : ℝ) := ⟨_, rfl⟩
      obtain ⟨t, ht⟩ : ∃ t : ℝ, t = (k : ℝ) / j := ⟨_, rfl⟩
      have q1 : (j : ℝ) * ((k / j : ℕ) : ℝ) ≤ k := by exact_mod_cast Nat.mul_div_le k j
      have q2 : (k : ℝ) < j * (((k / j : ℕ) : ℝ) + 1) := by exact_mod_cast Nat.lt_mul_div_succ k hj
      have hkr : (k : ℝ) < N * j := by exact_mod_cast hk'
      have s0 : 0 ≤ s := by rw [hs]; positivity
      have st : s ≤ t := by rw [hs, ht, le_div_iff₀ hjr]; linarith
      have ts : t < s + 1 := by rw [hs, ht, div_lt_iff₀ hjr]; linarith
      have tN : t < N := by rw [ht, div_lt_iff₀ hjr]; exact hkr
      have ex : 2 * π * ((k / j : ℕ) : ℝ) / N = 2 * π / N * s := by rw [hs]; ring
      have ey : 2 * π * (k : ℝ) / ((N * j : ℕ) : ℝ) = 2 * π / N * t := by rw [ht]; push_cast; fs_ring
      have eN : 2 * π / N * N = 2 * π := div_mul_cancel₀ _ hN0'
      have hx : 2 * π / N * s ∈ Set.Icc (0 : ℝ) (2 * π) :=
        ⟨mul_nonneg hρ.le s0, (mul_le_mul_of_nonneg_left (st.trans tN.le) hρ.le).trans (le_of_eq eN)⟩
      have hy : 2 * π / N * t ∈ Set.Icc (0 : ℝ) (2 * π) :=
        ⟨mul_nonneg hρ.le (s0.trans st), (mul_le_mul_of_nonneg_left tN.le hρ.le).trans (le_of_eq eN)⟩
      have hd : dist (2 * π / N * s) (2 * π / N * t) < δ := by
        rw [Real.dist_eq, ← mul_sub, abs_mul, abs_of_pos hρ, abs_sub_comm, abs_of_nonneg (by linarith)]
        have h5 : 2 * π / N * (t - s) ≤ 2 * π / N * 1 := mul_le_mul_of_nonneg_left (by linarith) hρ.le
        linarith
      have h4 := h _ hx _ hy hd
      rw [Real.dist_eq] at h4
      rw [ex, ey]
      exact h4.le
    refine (Finset.abs_sum_le_sum_abs _ _).trans ((Finset.sum_le_sum h3).trans (le_of_eq ?_))
    rw [Finset.sum_const, Finset.card_range, nsmul_eq_mul]
  rw [e, ← hN]
  have hp : (0 : ℝ) < 2 ^ i := by positivity
  have e1 : (j : ℝ) * (cir N G / 2 ^ i) - cir (N * j) G / 2 ^ i = (j * cir N G - cir (N * j) G) / 2 ^ i := by ring
  rw [e1, abs_div, abs_of_pos hp, div_le_iff₀ hp]
  refine h2.trans (le_of_eq ?_)
  rw [hN]; push_cast; ring

/-- **`j` circles of `l` points against one circle of `j l` points.** -/
theorem cir_compare {G : ℝ → ℝ} (hG : Continuous G) {ε : ℝ} {l j : ℕ} (hl : 0 < l) (hj : 0 < j)
    (hA : ∀ a, 0 < a → |alt (a * l) G| ≤ ε) : |j * cir l G - cir (j * l) G| ≤ 2 * j * ε := by
  have hε : 0 ≤ ε := (abs_nonneg _).trans (hA 1 one_pos)
  have hj1 : (1 : ℝ) ≤ j := by exact_mod_cast hj
  have hj0 : (0 : ℝ) ≤ j := by linarith
  have hl1 : (1 : ℝ) ≤ l := by exact_mod_cast hl
  refine le_of_forall_pos_le_add fun η hη => ?_
  obtain ⟨i, hi⟩ := cir_riemann hG hj hl (η := η / (j * l)) (by positivity)
  have h1 := cir_double (m := l) (fun i => hA (2 ^ i) (by positivity)) i
  have h2 := cir_double (m := j * l) (fun i => by rw [← mul_assoc]; exact hA (2 ^ i * j) (by positivity)) i
  have e : (j : ℝ) * l * (η / (j * l)) = η := mul_div_cancel₀ _ (by positivity)
  rw [e] at hi
  have a1 := abs_le.1 h1
  have a2 := abs_le.1 h2
  have a3 := abs_le.1 hi
  have b1 := mul_le_mul_of_nonneg_left a1.1 hj0
  have b2 := mul_le_mul_of_nonneg_left a1.2 hj0
  have b3 : ε ≤ j * ε := le_mul_of_one_le_left hε hj1
  rw [mul_sub] at b1 b2
  rw [abs_le]
  constructor
  · linarith [a2.1, a2.2, a3.1, a3.2]
  · linarith [a2.1, a2.2, a3.1, a3.2]

/-! ### Alternating sums with a weaker condition on the step -/

/-- `alt_sum_bound` (YM-R110xa) for a step `h ≤ 3 ν`. -/
theorem alt_sum_bound3 {h c B : ℝ} (hh : 0 < h) (hc : 0 < c) (hB : 0 ≤ B) {N : ℕ} (hN : Even N)
    {g : ℂ → ℂ} {ν : ℝ → ℝ}
    (hper : ∀ z, g (z + (((N : ℝ) * h : ℝ) : ℂ)) = g z)
    (hlip : ∀ t s, |ν t - ν s| ≤ |t - s|) (hlow : ∀ t, h ≤ 3 * ν t)
    (hg : ∀ (t : ℝ) (z : ℂ), ‖z - t‖ < c * ν t → DifferentiableAt ℂ g z ∧ ‖g z‖ ≤ B * ν t) :
    ‖altSum h N g‖ ≤ (1 / 2) ^ 9 * ∑ k ∈ range N,
      30 * B * ν ((k : ℝ) * h) * (300 * h / (c * ν ((k : ℝ) * h))) ^ 9 := by
  refine (norm_altSum_le hN 9 hper).trans ?_
  refine mul_le_mul_of_nonneg_left ?_ (by positivity)
  apply Finset.sum_le_sum
  intro k _
  have hνa : h ≤ 3 * ν ((k : ℝ) * h) := hlow _
  have hνpos : 0 < ν ((k : ℝ) * h) := by linarith
  have hgood : Good ((k : ℝ) * h) ((k : ℝ) * h + ((9 : ℕ) : ℝ) * h) (c * ν ((k : ℝ) * h) / 30)
      (30 * B * ν ((k : ℝ) * h)) g := by
    intro t hat htb z hz
    have h1 : |ν t - ν ((k : ℝ) * h)| ≤ |t - (k : ℝ) * h| := hlip t _
    have h2 : |t - (k : ℝ) * h| ≤ 9 * h := by
      push_cast at htb
      rw [abs_le]; constructor <;> linarith
    have h3 := abs_le.mp (h1.trans h2)
    have hνt1 : ν ((k : ℝ) * h) / 30 ≤ ν t := by
      have h5 := hlow t
      rcases le_or_gt (10 * h) (ν ((k : ℝ) * h)) with h4 | h4
      · linarith [h3.1]
      · linarith
    have hνt2 : ν t ≤ 30 * ν ((k : ℝ) * h) := by linarith [h3.2]
    have hz' : ‖z - t‖ < c * ν t := by
      refine lt_of_lt_of_le hz ?_
      have := mul_le_mul_of_nonneg_left hνt1 hc.le
      linarith
    obtain ⟨hd, hb⟩ := hg t z hz'
    refine ⟨hd, hb.trans ?_⟩
    have := mul_le_mul_of_nonneg_left hνt2 hB
    linarith
  have h6 := fd_iter_bound 9 hh.le (by positivity) hgood
  have e : (((9 : ℕ) : ℝ) + 1) * h / (c * ν ((k : ℝ) * h) / 30)
      = 300 * h / (c * ν ((k : ℝ) * h)) := by
    rw [div_eq_div_iff (by positivity) (by positivity)]
    push_cast; ring
  rw [e] at h6
  exact h6

theorem term_eq3 (B c h v : ℝ) (hc : c ≠ 0) (hv : v ≠ 0) :
    30 * B * v * (300 * h / (c * v)) ^ 9 = 30 * B * (300 / c) ^ 9 * h * (h ^ 2 / v ^ 2) ^ 4 := by
  fs_ring

/-- `corr_point` (YM-R110xa) for a step `h ≤ 3 √W`. -/
theorem corr_point3 {c B h : ℝ} (hc : 0 < c) (hB : 0 ≤ B) (hh : 0 < h) (g : ℂ → ℂ) {N : ℕ}
    (hN : Even N) (hNh : (N : ℝ) * h = 2 * π) (a b c' U : ℝ) (hU : 0 ≤ U)
    (hWlow : h ^ 2 ≤ 9 * W3 a b c')
    (hgp : ∀ k, k < N → (h ^ 2 / wr ((k : ℝ) * h) a b c') ^ 4 ≤ 65536 * (uu N k * U))
    (hper : ∀ z, g (z + ((2 * π : ℝ) : ℂ)) = g z)
    (hg : ∀ (t : ℝ) (z : ℂ), ‖z - t‖ < c * √(wr t a b c') →
        DifferentiableAt ℂ g z ∧ ‖g z‖ ≤ B * √(wr t a b c')) :
    |∑ k ∈ range N, (-1 : ℝ) ^ k * (g (((k : ℝ) * h : ℝ) : ℂ)).re|
      ≤ 3840 * B * (300 / c) ^ 9 * h * (4 * U) := by
  have hlow : ∀ t, h ≤ 3 * √(wr t a b c') := by
    intro t
    have h1 : h ^ 2 ≤ 3 ^ 2 * wr t a b c' := by linarith [W3_le_wr t a b c']
    have h2 := Real.sqrt_le_sqrt h1
    rwa [Real.sqrt_sq hh.le, Real.sqrt_mul (by norm_num), Real.sqrt_sq (by norm_num)] at h2
  have hper' : ∀ z, g (z + (((N : ℝ) * h : ℝ) : ℂ)) = g z := by
    intro z
    rw [hNh]; exact hper z
  have hmain := alt_sum_bound3 hh hc hB hN hper' (fun t s => nu_lip a b c' t s) hlow hg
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
      30 * B * √(wr ((k : ℝ) * h) a b c') * (300 * h / (c * √(wr ((k : ℝ) * h) a b c'))) ^ 9
      ≤ 30 * B * (300 / c) ^ 9 * h * (65536 * (uu N k * U)) := by
    intro k hk
    have hk' := Finset.mem_range.mp hk
    have hv : h ≤ 3 * √(wr ((k : ℝ) * h) a b c') := hlow _
    have hvpos : 0 < √(wr ((k : ℝ) * h) a b c') := by linarith
    have hwpos : 0 ≤ wr ((k : ℝ) * h) a b c' := (W3_nonneg a b c').trans (W3_le_wr _ a b c')
    rw [term_eq3 B c h _ hc.ne' hvpos.ne', Real.sq_sqrt hwpos]
    exact mul_le_mul_of_nonneg_left (hgp k hk') (by positivity)
  calc (1 / 2) ^ 9 * ∑ k ∈ range N,
        30 * B * √(wr ((k : ℝ) * h) a b c') * (300 * h / (c * √(wr ((k : ℝ) * h) a b c'))) ^ 9
      ≤ (1 / 2) ^ 9 * ∑ k ∈ range N, 30 * B * (300 / c) ^ 9 * h * (65536 * (uu N k * U)) :=
        mul_le_mul_of_nonneg_left (Finset.sum_le_sum hterm) (by positivity)
    _ = (1 / 2) ^ 9 * (30 * B * (300 / c) ^ 9 * h * 65536 * U) * ∑ k ∈ range N, uu N k := by
        rw [Finset.mul_sum, Finset.mul_sum]
        apply Finset.sum_congr rfl
        intro k _
        ring
    _ ≤ (1 / 2) ^ 9 * (30 * B * (300 / c) ^ 9 * h * 65536 * U) * 4 :=
        mul_le_mul_of_nonneg_left (uu_sum_le N) (by positivity)
    _ = 3840 * B * (300 / c) ^ 9 * h * (4 * U) := by ring

/-! ### One line of the grid -/

/-- The weight of a transverse momentum. -/
def wt (c l k2 m3 m4 : ℕ) : ℝ := (3 * (c : ℝ)) ^ 8 * (uu (c * l) k2 * uu (2 * l) m3 * uu (2 * l) m4)

theorem wt_nonneg (c l k2 m3 m4 : ℕ) : 0 ≤ wt c l k2 m3 m4 :=
  mul_nonneg (by positivity) (mul_nonneg (mul_nonneg (uu_nonneg _ _) (uu_nonneg _ _)) (uu_nonneg _ _))

/-- The transverse momentum of the point `(k₂, m₃, m₄)`. -/
def w3 (c l k2 m3 m4 : ℕ) : ℝ := W3 (2 * π * k2 / ((c * l : ℕ) : ℝ)) (π * m3 / l) (π * m4 / l)

/-- The bound for one point, from the grid of the length `a c l`. -/
theorem point_any {l a c : ℕ} (hl : 0 < l) (ha : 0 < a) (hc : 0 < c) {k k2 m3 m4 : ℕ} (hk : k < 2 * (a * l))
    (hk2 : k2 < c * l) (hm3 : m3 < 2 * l) (hm4 : m4 < 2 * l) (hm : 0 < m3 ∨ 0 < m4) :
    ((π / ((a * l : ℕ) : ℝ)) ^ 2 / wr ((k : ℝ) * (π / ((a * l : ℕ) : ℝ))) (2 * π * k2 / ((c * l : ℕ) : ℝ)) (π * m3 / l) (π * m4 / l)) ^ 4
      ≤ 65536 * (uu (2 * (a * l)) k * wt c l k2 m3 m4) := by
  have hl0 : (l : ℝ) ≠ 0 := by exact_mod_cast hl.ne'
  have ha0 : (a : ℝ) ≠ 0 := by exact_mod_cast ha.ne'
  have hc0 : (c : ℝ) ≠ 0 := by exact_mod_cast hc.ne'
  have hac : 0 < a * c := Nat.mul_pos ha hc
  have h3c : 0 < 3 * c := by omega
  have h6a : 0 < 6 * a := by omega
  have a1 : 3 * c * k < 6 * (a * c * l) := lt_of_lt_of_eq (mul_lt_mul_of_pos_left hk h3c) (by ring)
  have a2 : 6 * a * k2 < 6 * (a * c * l) := lt_of_lt_of_eq (mul_lt_mul_of_pos_left hk2 h6a) (by ring)
  have a3 : a * c * m3 < 2 * (a * c * l) := lt_of_lt_of_eq (mul_lt_mul_of_pos_left hm3 hac) (by ring)
  have a4 : a * c * m4 < 2 * (a * c * l) := lt_of_lt_of_eq (mul_lt_mul_of_pos_left hm4 hac) (by ring)
  have a5 : 0 < a * c * m3 ∨ 0 < a * c * m4 := hm.imp (Nat.mul_pos hac) (Nat.mul_pos hac)
  have h := grid_point_bound (Nat.mul_pos hac hl) a1 a2 a3 a4 a5
  have e1 : ((3 * c * k : ℕ) : ℝ) * (π / (3 * ((a * c * l : ℕ) : ℝ))) = (k : ℝ) * (π / ((a * l : ℕ) : ℝ)) := by
    push_cast; fs_ring
  have e2 : π * ((6 * a * k2 : ℕ) : ℝ) / (3 * ((a * c * l : ℕ) : ℝ)) = 2 * π * k2 / ((c * l : ℕ) : ℝ) := by
    push_cast; fs_ring
  have e3 : π * ((a * c * m3 : ℕ) : ℝ) / ((a * c * l : ℕ) : ℝ) = π * m3 / l := by push_cast; fs_ring
  have e4 : π * ((a * c * m4 : ℕ) : ℝ) / ((a * c * l : ℕ) : ℝ) = π * m4 / l := by push_cast; fs_ring
  have e5 : (π / ((a * l : ℕ) : ℝ)) ^ 2 = (3 * (c : ℝ)) ^ 2 * (π / (3 * ((a * c * l : ℕ) : ℝ))) ^ 2 := by
    push_cast; fs_ring
  rw [e1, e2, e3, e4] at h
  have s1 : uu (6 * (a * c * l)) (3 * c * k) ≤ uu (2 * (a * l)) k := by
    have h := uu_scale h3c hk
    rwa [show 3 * c * (2 * (a * l)) = 6 * (a * c * l) by ring] at h
  have s2 : uu (6 * (a * c * l)) (6 * a * k2) ≤ uu (c * l) k2 := by
    have h := uu_scale h6a hk2
    rwa [show 6 * a * (c * l) = 6 * (a * c * l) by ring] at h
  have s3 : uu (2 * (a * c * l)) (a * c * m3) ≤ uu (2 * l) m3 := by
    have h := uu_scale hac hm3
    rwa [show a * c * (2 * l) = 2 * (a * c * l) by ring] at h
  have s4 : uu (2 * (a * c * l)) (a * c * m4) ≤ uu (2 * l) m4 := by
    have h := uu_scale hac hm4
    rwa [show a * c * (2 * l) = 2 * (a * c * l) by ring] at h
  have hprod : uu (6 * (a * c * l)) (3 * c * k) * uu (6 * (a * c * l)) (6 * a * k2) * uu (2 * (a * c * l)) (a * c * m3)
      * uu (2 * (a * c * l)) (a * c * m4) ≤ uu (2 * (a * l)) k * uu (c * l) k2 * uu (2 * l) m3 * uu (2 * l) m4 :=
    mul_le_mul (mul_le_mul (mul_le_mul s1 s2 (uu_nonneg _ _) (uu_nonneg _ _)) s3 (uu_nonneg _ _)
      (mul_nonneg (uu_nonneg _ _) (uu_nonneg _ _))) s4 (uu_nonneg _ _)
      (mul_nonneg (mul_nonneg (uu_nonneg _ _) (uu_nonneg _ _)) (uu_nonneg _ _))
  have h9 := mul_le_mul_of_nonneg_left (h.trans (mul_le_mul_of_nonneg_left hprod (by norm_num)))
    (by positivity : (0 : ℝ) ≤ ((3 * (c : ℝ)) ^ 2) ^ 4)
  rw [e5, mul_div_assoc, mul_pow]
  refine h9.trans (le_of_eq ?_)
  unfold wt
  ring

theorem w3_pos {l m3 m4 : ℕ} (hl : 0 < l) (hm3 : m3 < 2 * l) (hm4 : m4 < 2 * l) (hm : 0 < m3 ∨ 0 < m4) (c k2 : ℕ) :
    0 < w3 c l k2 m3 m4 := W3_pos hl hm3 hm4 hm _

theorem uu_zero_le (N : ℕ) : uu N 0 ≤ 2 := by
  have h : ∀ j, ff j ≤ 1 := fun j => by
    unfold ff
    rw [div_le_one (by positivity)]
    exact one_le_pow₀ (by linarith [(Nat.cast_nonneg j : (0 : ℝ) ≤ j)])
  unfold uu
  linarith [h 0, h (N - 1 - 0)]

/-- `y⁸/8! ≤ e^y - 1`. -/
theorem eighth_le {y : ℝ} (hy : 0 ≤ y) : y ^ 8 / 40320 ≤ Real.exp y - 1 := by
  have h := Real.sum_le_exp_of_nonneg hy 9
  have h1 : 1 + y ^ 8 / 40320 ≤ ∑ i ∈ range 9, y ^ i / (i.factorial : ℝ) := by
    rw [Finset.sum_range_succ, Finset.sum_range_succ']
    have h2 : 0 ≤ ∑ i ∈ range 7, y ^ (i + 1) / ((i + 1).factorial : ℝ) := Finset.sum_nonneg fun i _ => by positivity
    have e8 : ((8 : ℕ).factorial : ℝ) = 40320 := by norm_num [Nat.factorial]
    rw [e8]
    simp only [pow_zero, Nat.factorial_zero, Nat.cast_one, div_one]
    linarith
  linarith

/-- The free part of one line. -/
theorem free_any {l a c : ℕ} (hl : 0 < l) (ha : 0 < a) (hc : 0 < c) {k2 m3 m4 : ℕ}
    (hk2 : k2 < c * l) (hm3 : m3 < 2 * l) (hm4 : m4 < 2 * l) (hm : 0 < m3 ∨ 0 < m4) :
    |alt (a * l) (fun t => Real.log (wr t (2 * π * k2 / ((c * l : ℕ) : ℝ)) (π * m3 / l) (π * m4 / l)))|
      ≤ 161280 * 131072 * wt c l k2 m3 m4 := by
  obtain ⟨W, hWd⟩ : ∃ W, W = W3 (2 * π * k2 / ((c * l : ℕ) : ℝ)) (π * m3 / l) (π * m4 / l) := ⟨_, rfl⟩
  have hW : 0 < W := by rw [hWd]; exact W3_pos hl hm3 hm4 hm _
  have hW12 : W ≤ 12 := by
    rw [hWd]; unfold W3
    linarith [neg_one_le_cos (2 * π * k2 / ((c * l : ℕ) : ℝ)), neg_one_le_cos (π * m3 / l), neg_one_le_cos (π * m4 / l)]
  have hal : 0 < a * l := Nat.mul_pos ha hl
  have hlr : (0 : ℝ) < l := by exact_mod_cast hl
  have hl0 : (l : ℝ) ≠ 0 := hlr.ne'
  obtain ⟨X, hX⟩ : ∃ X, X = Uof W ^ (a * l) := ⟨_, rfl⟩
  have hU1 := Uof_gt_one hW
  have hX1 : 1 < X := by rw [hX]; exact one_lt_pow₀ hU1 hal.ne'
  have h := alt_log_sum hU1 hal
  rw [Uof_eq hW, ← hX] at h
  have hsum : alt (a * l) (fun t => Real.log (wr t (2 * π * k2 / ((c * l : ℕ) : ℝ)) (π * m3 / l) (π * m4 / l)))
      = 2 * Real.log (X - 1) - 2 * Real.log (X + 1) := by
    rw [← h]
    unfold alt wr
    rw [← hWd]
  -- `X` is at least an exponential
  obtain ⟨s, hs⟩ : ∃ s, s = √W := ⟨_, rfl⟩
  have hs0 : 0 < s := by rw [hs]; exact Real.sqrt_pos.2 hW
  have hs2 : s ^ 2 = W := by rw [hs]; exact Real.sq_sqrt hW.le
  have hs4 : s ≤ 4 := by nlinarith
  obtain ⟨y, hy⟩ : ∃ y, y = (l : ℝ) * s / 3 := ⟨_, rfl⟩
  have hy0 : 0 < y := by rw [hy]; positivity
  have hXy : Real.exp y ≤ X := by
    have h1 : Uof W ^ l ≤ X := by
      rw [hX]; exact pow_le_pow_right₀ hU1.le (Nat.le_mul_of_pos_left l ha)
    have h2 : ((1 + s / 2) ^ 2) ^ l ≤ Uof W ^ l := by
      rw [hs]; exact pow_le_pow_left₀ (by positivity) (Uof_ge hW.le) l
    have h3 := pow_ge_exp (s := s / 2) (by positivity) (2 * l)
    rw [pow_mul] at h3
    refine le_trans (Real.exp_le_exp.2 ?_) (h3.trans (h2.trans h1))
    have h4 : s / 6 ≤ s / 2 / (1 + s / 2) := by
      rw [le_div_iff₀ (by positivity)]; nlinarith
    have h5 := mul_le_mul_of_nonneg_left h4 (by positivity : (0 : ℝ) ≤ ((2 * l : ℕ) : ℝ))
    refine le_trans (le_of_eq ?_) h5
    rw [hy]; push_cast; ring
  have hX2 : y ^ 8 / 40320 ≤ X - 1 := (eighth_le hy0.le).trans (by linarith)
  -- the point of the grid
  have hp := point_any (a := 1) (k := 0) hl one_pos hc (by omega) hk2 hm3 hm4 hm
  rw [one_mul, Nat.cast_zero, zero_mul] at hp
  have hw0 : wr 0 (2 * π * k2 / ((c * l : ℕ) : ℝ)) (π * m3 / l) (π * m4 / l) = W := by
    unfold wr; rw [cos_zero, ← hWd]; ring
  rw [hw0] at hp
  have hwt := wt_nonneg c l k2 m3 m4
  have hq : ((π / (l : ℝ)) ^ 2 / W) ^ 4 ≤ 131072 * wt c l k2 m3 m4 := by
    refine hp.trans ?_
    have h1 := mul_le_mul_of_nonneg_right (uu_zero_le (2 * l)) hwt
    linarith
  have hy8 : 0 < y ^ 8 := by positivity
  have hinv : 1 / y ^ 8 ≤ 131072 * wt c l k2 m3 m4 := by
    refine le_trans ?_ hq
    rw [div_le_iff₀ hy8]
    have e : ((π / (l : ℝ)) ^ 2 / W) ^ 4 * y ^ 8 = (π ^ 2 / 9) ^ 4 := by
      rw [← hs2, hy]
      have hs0' := hs0.ne'
      fs_ring
    rw [e]
    have h9 : 1 ≤ π ^ 2 / 9 := by
      rw [le_div_iff₀ (by norm_num)]; nlinarith [pi_gt_three]
    exact one_le_pow₀ h9
  rw [hsum, abs_sub_comm, abs_of_nonneg]
  · refine (log_ratio_le hX1).trans ?_
    have h1 : 4 / (X - 1) ≤ 4 / (y ^ 8 / 40320) := div_le_div_of_nonneg_left (by norm_num) (by positivity) hX2
    have e : 4 / (y ^ 8 / 40320) = 161280 * (1 / y ^ 8) := by rw [div_div_eq_mul_div]; ring
    rw [e] at h1
    linarith
  · have h1 := log_ratio_ge hX1
    have h2 : 0 < 4 / (X + 1) := by positivity
    linarith

variable {c₁ B : ℝ}

/-- **One line of the grid**, for every length `a l`. -/
theorem line_any (hc₁ : 0 < c₁) (hB : 0 ≤ B) (r : ℝ → ℝ → ℝ → ℂ → ℂ)
    (hper : ∀ a b c' z, r a b c' (z + ((2 * π : ℝ) : ℂ)) = r a b c' z)
    (hr : ∀ a b c' (t : ℝ) (z : ℂ), 0 < W3 a b c' → ‖z - t‖ < c₁ * √(wr t a b c') →
        DifferentiableAt ℂ (r a b c') z ∧ ‖r a b c' z‖ ≤ B * √(wr t a b c'))
    {l a c : ℕ} (hl : 0 < l) (ha : 0 < a) (hc : 0 < c) {k2 m3 m4 : ℕ}
    (hk2 : k2 < c * l) (hm3 : m3 < 2 * l) (hm4 : m4 < 2 * l) (hm : 0 < m3 ∨ 0 < m4) :
    |alt (a * l) (fun t => 2 * Real.log (wr t (2 * π * k2 / ((c * l : ℕ) : ℝ)) (π * m3 / l) (π * m4 / l))
        + (r (2 * π * k2 / ((c * l : ℕ) : ℝ)) (π * m3 / l) (π * m4 / l) (t : ℂ)).re)|
      ≤ (2 * (161280 * 131072) + 3840 * B * (300 / c₁) ^ 9 * π * 4) * wt c l k2 m3 m4 := by
  have hal : 0 < a * l := Nat.mul_pos ha hl
  have halr : (0 : ℝ) < ((a * l : ℕ) : ℝ) := by exact_mod_cast hal
  have hal1 : (1 : ℝ) ≤ ((a * l : ℕ) : ℝ) := by exact_mod_cast hal
  have hal0 : ((a * l : ℕ) : ℝ) ≠ 0 := halr.ne'
  have hlr : (0 : ℝ) < l := by exact_mod_cast hl
  have hh : 0 < π / ((a * l : ℕ) : ℝ) := by positivity
  have hhπ : π / ((a * l : ℕ) : ℝ) ≤ π := div_le_self pi_pos.le hal1
  have hwt := wt_nonneg c l k2 m3 m4
  have hfree := free_any hl ha hc hk2 hm3 hm4 hm
  have hW0 : 0 < W3 (2 * π * k2 / ((c * l : ℕ) : ℝ)) (π * m3 / l) (π * m4 / l) := W3_pos hl hm3 hm4 hm _
  have hWlow : (π / ((a * l : ℕ) : ℝ)) ^ 2 ≤ 9 * W3 (2 * π * k2 / ((c * l : ℕ) : ℝ)) (π * m3 / l) (π * m4 / l) := by
    have h1 := W3_low hl hm3 hm4 hm (2 * π * k2 / ((c * l : ℕ) : ℝ))
    have h2 : (π / ((a * l : ℕ) : ℝ)) ^ 2 ≤ (π / (l : ℝ)) ^ 2 := by
      refine pow_le_pow_left₀ hh.le (div_le_div_of_nonneg_left pi_pos.le hlr ?_) 2
      exact_mod_cast Nat.le_mul_of_pos_left l ha
    have e : (π / (l : ℝ)) ^ 2 = 9 * (π / (3 * (l : ℝ))) ^ 2 := by
      have hl0 := hlr.ne'
      fs_ring
    rw [e] at h2
    linarith
  have hcorr := corr_point3 hc₁ hB hh (r (2 * π * k2 / ((c * l : ℕ) : ℝ)) (π * m3 / l) (π * m4 / l))
    (N := 2 * (a * l)) ⟨a * l, by ring⟩ (by push_cast; push_cast at hal0; fs_ring)
    (2 * π * k2 / ((c * l : ℕ) : ℝ)) (π * m3 / l) (π * m4 / l) (wt c l k2 m3 m4) hwt hWlow
    (fun k hk => point_any hl ha hc hk hk2 hm3 hm4 hm) (hper _ _ _) (fun t z hz => hr _ _ _ t z hW0 hz)
  have ecorr : alt (a * l) (fun t => (r (2 * π * k2 / ((c * l : ℕ) : ℝ)) (π * m3 / l) (π * m4 / l) (t : ℂ)).re)
      = ∑ k ∈ range (2 * (a * l)), (-1 : ℝ) ^ k * (r (2 * π * k2 / ((c * l : ℕ) : ℝ)) (π * m3 / l) (π * m4 / l)
          (((k : ℝ) * (π / ((a * l : ℕ) : ℝ)) : ℝ) : ℂ)).re := by
    unfold alt
    refine Finset.sum_congr rfl fun k _ => ?_
    rw [show π * (k : ℝ) / ((a * l : ℕ) : ℝ) = (k : ℝ) * (π / ((a * l : ℕ) : ℝ)) by ring]
  have hD : 0 ≤ 3840 * B * (300 / c₁) ^ 9 := by positivity
  have hcorr' : 3840 * B * (300 / c₁) ^ 9 * (π / ((a * l : ℕ) : ℝ)) * (4 * wt c l k2 m3 m4)
      ≤ 3840 * B * (300 / c₁) ^ 9 * π * (4 * wt c l k2 m3 m4) :=
    mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left hhπ hD) (by positivity)
  rw [alt_add (a * l) (fun t => Real.log (wr t (2 * π * k2 / ((c * l : ℕ) : ℝ)) (π * m3 / l) (π * m4 / l))), ecorr]
  refine (abs_add_le _ _).trans ?_
  rw [abs_mul, abs_of_pos (by norm_num : (0 : ℝ) < 2)]
  linarith

/-! ### The sum over the grid -/

/-- The sum over `k₂ < n`, `m₃, m₄ < 2l`, not both even. -/
def gridN (n l : ℕ) (F : ℕ → ℕ → ℕ → ℝ) : ℝ :=
  ∑ k2 ∈ range n, ∑ m3 ∈ range (2 * l), ∑ m4 ∈ range (2 * l), if (Even m3 ∧ Even m4) then 0 else F k2 m3 m4

theorem gridN_congr {n l : ℕ} {F G : ℕ → ℕ → ℕ → ℝ}
    (h : ∀ k2 m3 m4, k2 < n → m3 < 2 * l → m4 < 2 * l → ¬(Even m3 ∧ Even m4) → F k2 m3 m4 = G k2 m3 m4) :
    gridN n l F = gridN n l G := by
  unfold gridN
  refine Finset.sum_congr rfl fun k2 hk2 => Finset.sum_congr rfl fun m3 hm3 => Finset.sum_congr rfl fun m4 hm4 => ?_
  split_ifs with he
  · rfl
  · exact h k2 m3 m4 (Finset.mem_range.1 hk2) (Finset.mem_range.1 hm3) (Finset.mem_range.1 hm4) he

theorem abs_gridN_le {n l : ℕ} {F G : ℕ → ℕ → ℕ → ℝ}
    (h : ∀ k2 m3 m4, k2 < n → m3 < 2 * l → m4 < 2 * l → ¬(Even m3 ∧ Even m4) → |F k2 m3 m4| ≤ G k2 m3 m4) :
    |gridN n l F| ≤ gridN n l G := by
  unfold gridN
  refine (Finset.abs_sum_le_sum_abs _ _).trans (Finset.sum_le_sum fun k2 hk2 => ?_)
  refine (Finset.abs_sum_le_sum_abs _ _).trans (Finset.sum_le_sum fun m3 hm3 => ?_)
  refine (Finset.abs_sum_le_sum_abs _ _).trans (Finset.sum_le_sum fun m4 hm4 => ?_)
  split_ifs with he
  · simp
  · exact h k2 m3 m4 (Finset.mem_range.1 hk2) (Finset.mem_range.1 hm3) (Finset.mem_range.1 hm4) he

theorem gridN_sub (n l : ℕ) (x : ℝ) (F G : ℕ → ℕ → ℕ → ℝ) :
    x * gridN n l F - gridN n l G = gridN n l fun k2 m3 m4 => x * F k2 m3 m4 - G k2 m3 m4 := by
  unfold gridN
  rw [Finset.mul_sum, ← Finset.sum_sub_distrib]
  refine Finset.sum_congr rfl fun k2 _ => ?_
  rw [Finset.mul_sum, ← Finset.sum_sub_distrib]
  refine Finset.sum_congr rfl fun m3 _ => ?_
  rw [Finset.mul_sum, ← Finset.sum_sub_distrib]
  refine Finset.sum_congr rfl fun m4 _ => ?_
  split_ifs <;> ring

/-- The sum of the weights is bounded. -/
theorem wt_sum (c l : ℕ) {x : ℝ} (hx : 0 ≤ x) :
    gridN (c * l) l (fun k2 m3 m4 => x * wt c l k2 m3 m4) ≤ x * (3 * (c : ℝ)) ^ 8 * 64 := by
  have h1 : gridN (c * l) l (fun k2 m3 m4 => x * wt c l k2 m3 m4) ≤
      ∑ k2 ∈ range (c * l), ∑ m3 ∈ range (2 * l), ∑ m4 ∈ range (2 * l),
        (x * (3 * (c : ℝ)) ^ 8 * uu (c * l) k2) * uu (2 * l) m3 * uu (2 * l) m4 := by
    unfold gridN
    refine Finset.sum_le_sum fun k2 _ => Finset.sum_le_sum fun m3 _ => Finset.sum_le_sum fun m4 _ => ?_
    have h2 : 0 ≤ (x * (3 * (c : ℝ)) ^ 8 * uu (c * l) k2) * uu (2 * l) m3 * uu (2 * l) m4 :=
      mul_nonneg (mul_nonneg (mul_nonneg (by positivity) (uu_nonneg _ _)) (uu_nonneg _ _)) (uu_nonneg _ _)
    split_ifs
    · exact h2
    · refine le_of_eq ?_
      unfold wt; ring
  refine h1.trans ?_
  rw [triple_sum_eq (range (c * l)) (range (2 * l)) (range (2 * l)) (fun k2 => x * (3 * (c : ℝ)) ^ 8 * uu (c * l) k2)
    (uu (2 * l)) (uu (2 * l)), ← Finset.mul_sum]
  have s1 := uu_sum_le (c * l)
  have s2 := uu_sum_le (2 * l)
  have s2' : 0 ≤ ∑ k ∈ range (2 * l), uu (2 * l) k := Finset.sum_nonneg fun k _ => uu_nonneg _ _
  have hC : 0 ≤ x * (3 * (c : ℝ)) ^ 8 := by positivity
  refine (mul_le_mul (mul_le_mul (mul_le_mul_of_nonneg_left s1 hC) s2 s2' (by positivity)) s2 s2' (by positivity)).trans
    (le_of_eq (by ring))

theorem line_continuous (hc₁ : 0 < c₁) (r : ℝ → ℝ → ℝ → ℂ → ℂ)
    (hr : ∀ a b c' (t : ℝ) (z : ℂ), 0 < W3 a b c' → ‖z - t‖ < c₁ * √(wr t a b c') →
        DifferentiableAt ℂ (r a b c') z ∧ ‖r a b c' z‖ ≤ B * √(wr t a b c'))
    {x y z : ℝ} (hW : 0 < W3 x y z) : Continuous fun t : ℝ => 2 * Real.log (wr t x y z) + (r x y z (t : ℂ)).re := by
  have hw : ∀ t, 0 < wr t x y z := fun t => lt_of_lt_of_le hW (W3_le_wr t x y z)
  have h1 : Continuous fun t : ℝ => wr t x y z := by unfold wr; fun_prop
  have h2 : Continuous fun t : ℝ => (r x y z (t : ℂ)).re := by
    refine Complex.continuous_re.comp (continuous_iff_continuousAt.2 fun t => ?_)
    have hd := (hr x y z t (t : ℂ) hW (by
      rw [sub_self, norm_zero]; exact mul_pos hc₁ (Real.sqrt_pos.2 (hw t)))).1
    exact ContinuousAt.comp (g := r x y z) (f := fun t : ℝ => (t : ℂ)) hd.continuousAt Complex.continuous_ofReal.continuousAt
  exact (continuous_const.mul (h1.log fun t => (hw t).ne')).add h2

/-- **`j` short circles against one long circle, summed over the grid of the transverse momenta.** -/
theorem any_core (hc₁ : 0 < c₁) (hB : 0 ≤ B) {c : ℕ} (hc : 0 < c) :
    ∃ K : ℝ, 0 ≤ K ∧ ∀ (r : ℝ → ℝ → ℝ → ℂ → ℂ),
      (∀ a b c' z, r a b c' (z + ((2 * π : ℝ) : ℂ)) = r a b c' z) →
      (∀ a b c' (t : ℝ) (z : ℂ), 0 < W3 a b c' → ‖z - t‖ < c₁ * √(wr t a b c') →
          DifferentiableAt ℂ (r a b c') z ∧ ‖r a b c' z‖ ≤ B * √(wr t a b c')) →
      ∀ (G : ℝ → ℝ → ℝ → ℝ → ℝ),
        (∀ t x y z, 0 < W3 x y z → G t x y z = 2 * Real.log (wr t x y z) + (r x y z (t : ℂ)).re) →
        ∀ l j : ℕ, 0 < l → 0 < j →
          |(j : ℝ) * gridN (c * l) l (fun k2 m3 m4 => cir l fun t => G t (2 * π * k2 / ((c * l : ℕ) : ℝ)) (π * m3 / l) (π * m4 / l))
            - gridN (c * l) l (fun k2 m3 m4 => cir (j * l) fun t => G t (2 * π * k2 / ((c * l : ℕ) : ℝ)) (π * m3 / l) (π * m4 / l))|
            ≤ K * j := by
  obtain ⟨K₀, hK₀⟩ : ∃ K₀ : ℝ, K₀ = 2 * (161280 * 131072) + 3840 * B * (300 / c₁) ^ 9 * π * 4 := ⟨_, rfl⟩
  have hK0 : 0 ≤ K₀ := by rw [hK₀]; positivity
  refine ⟨2 * K₀ * (3 * (c : ℝ)) ^ 8 * 64, by positivity, fun r hper hr G hG l j hl hj => ?_⟩
  have hj0 : (0 : ℝ) ≤ j := Nat.cast_nonneg j
  rw [gridN_sub]
  have h1 : ∀ k2 m3 m4, k2 < c * l → m3 < 2 * l → m4 < 2 * l → ¬(Even m3 ∧ Even m4) →
      |(j : ℝ) * cir l (fun t => G t (2 * π * k2 / ((c * l : ℕ) : ℝ)) (π * m3 / l) (π * m4 / l))
        - cir (j * l) (fun t => G t (2 * π * k2 / ((c * l : ℕ) : ℝ)) (π * m3 / l) (π * m4 / l))|
        ≤ 2 * j * K₀ * wt c l k2 m3 m4 := by
    intro k2 m3 m4 hk2 hm3 hm4 he
    have hm := pos_of_odd he
    have hW : 0 < W3 (2 * π * k2 / ((c * l : ℕ) : ℝ)) (π * m3 / l) (π * m4 / l) := W3_pos hl hm3 hm4 hm _
    have h2 := cir_compare (line_continuous hc₁ r hr hW) hl hj
      (ε := K₀ * wt c l k2 m3 m4) (fun a ha => by rw [hK₀]; exact line_any hc₁ hB r hper hr hl ha hc hk2 hm3 hm4 hm)
    rw [cir_congr (m := l) fun t => hG t _ _ _ hW, cir_congr (m := j * l) fun t => hG t _ _ _ hW]
    exact h2.trans (le_of_eq (by ring))
  refine (abs_gridN_le h1).trans ((wt_sum c l (by positivity)).trans (le_of_eq (by ring)))

end YMAlt

end
#print axioms YMAlt.any_core
