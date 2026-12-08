import Mathlib.Basic.Real.Basic
import Mathlib.Tactic

/-!
# YM-R107 and YM-R107b: two-direction doubling recurrence (abstract real analysis)

This file is `TwoDirection.lean` with two theorems added at the end of the namespace:
`YMR107.area_law_at` and `YMR107.area_law_seed`. Nothing else is changed.

Everything in this file is a statement about arbitrary functions `F : ℕ → ℕ → ℝ`. No lattice
object and no physical quantity is formalized; the intended reading is `F x y = log Z(x, y)` for
a partition function on a box with side lengths `x` and `y`.

What the definitions and hypotheses abstract:

* `p1 F x y = 2 F x y - F (2x) y` and `p2 F x y = 2 F x y - F x (2y)` are the costs of doubling
  the first / second side of the box (the defect of additivity of `F` under one doubling).
* `TwoDir F` packages the analytic input, required only for positive side lengths:
  `symm` (exchanging the two sides does not change `F`), `nonneg1` / `nonneg2` (doubling costs
  are nonnegative) and `doubling1` / `doubling2` (a doubling cost that is at most `1/9` contracts
  quadratically, with constant `29/50`, when the same side is doubled once more).
* `kappa F n = p1 F n (2n)` is the cost of doubling the short side of the box `(n, 2n)`.

Main results (purely algebraic consequences of `TwoDir`):

* `YMR107.recurrence`: `kappa F (2n) ≤ (12/5) (kappa F n)^2` as soon as `kappa F n ≤ 1/19`.
* `YMR107.iterate`: `kappa F (2^k n) ≤ (5/12) ((12/5) kappa F n)^(2^k)`.
* `YMR107.area_law`: for two such functions `F0`, `F1` whose difference `F0 - F1` is bounded below
  by `v` on all positive boxes, the difference on the box `(2^m n, 2^(m+1) n)` is at least
  `4^(m-k) (v - (17/60) q^(2^k))` for every `k ≤ m`.
-/

set_option autoImplicit false

namespace YMR107

/-- Cost of doubling the first / second side. -/
def p1 (F : ℕ → ℕ → ℝ) (x y : ℕ) : ℝ := 2 * F x y - F (2 * x) y
def p2 (F : ℕ → ℕ → ℝ) (x y : ℕ) : ℝ := 2 * F x y - F x (2 * y)

/-- Hypotheses, required only on positive side lengths. -/
structure TwoDir (F : ℕ → ℕ → ℝ) : Prop where
  symm : ∀ x y, 0 < x → 0 < y → F x y = F y x
  nonneg1 : ∀ x y, 0 < x → 0 < y → 0 ≤ p1 F x y
  nonneg2 : ∀ x y, 0 < x → 0 < y → 0 ≤ p2 F x y
  doubling1 : ∀ x y, 0 < x → 0 < y → p1 F x y ≤ 1/9 → p1 F (2 * x) y ≤ (29/50) * (p1 F x y)^2
  doubling2 : ∀ x y, 0 < x → 0 < y → p2 F x y ≤ 1/9 → p2 F x (2 * y) ≤ (29/50) * (p2 F x y)^2

def kappa (F : ℕ → ℕ → ℝ) (n : ℕ) : ℝ := p1 F n (2 * n)

/-! ### Scalar inequalities -/

/-- For `0 ≤ t ≤ 1/19` one has `2 t + (29/50) t^2 ≤ 1/9`. -/
theorem scalar_le_ninth {t : ℝ} (h0 : 0 ≤ t) (h1 : t ≤ 1/19) :
    2 * t + (29/50) * t^2 ≤ 1/9 := by
  nlinarith [mul_nonneg h0 (sub_nonneg.2 h1)]

/-- For `0 ≤ t ≤ 1/19` one has `(29/50) (2 t + (29/50) t^2)^2 ≤ (12/5) t^2`, because
`(2 + 29 t / 50)^2 ≤ (2 + 29/950)^2 ≤ 120/29`. -/
theorem scalar_sq_le {t : ℝ} (h0 : 0 ≤ t) (h1 : t ≤ 1/19) :
    (29/50) * (2 * t + (29/50) * t^2)^2 ≤ (12/5) * t^2 := by
  have hB0 : 0 ≤ 2 + (29/50) * t := by linarith
  have hB1 : 2 + (29/50) * t ≤ 1929/950 := by linarith
  have hB2 : (2 + (29/50) * t)^2 ≤ (1929/950)^2 := pow_le_pow_left₀ hB0 hB1 2
  have hnum : ((1929:ℝ)/950)^2 ≤ 120/29 := by norm_num
  have hB3 : (29/50) * (2 + (29/50) * t)^2 ≤ 12/5 := by linarith
  have hkey : (29/50) * (2 * t + (29/50) * t^2)^2
      = t^2 * ((29/50) * (2 + (29/50) * t)^2) := by ring
  have hmul : t^2 * ((29/50) * (2 + (29/50) * t)^2) ≤ t^2 * (12/5) :=
    mul_le_mul_of_nonneg_left hB3 (sq_nonneg t)
  linarith

/-! ### Basic consequences of `TwoDir` -/

theorem kappa_nonneg {F : ℕ → ℕ → ℝ} (h : TwoDir F) (n : ℕ) (hn : 0 < n) : 0 ≤ kappa F n :=
  h.nonneg1 n (2 * n) hn (by omega)

/-- Step (1): by symmetry, the direction-2 cost of the box `(2m, m)` equals `kappa F m`. -/
theorem p2_symm {F : ℕ → ℕ → ℝ} (h : TwoDir F) (m : ℕ) (hm : 0 < m) :
    p2 F (2 * m) m = kappa F m := by
  have hs : F (2 * m) m = F m (2 * m) := h.symm (2 * m) m (by omega) hm
  unfold p2 kappa p1
  rw [hs]

/-- Step (2): the direction-2 cost of the square `(2m, 2m)` is at most `(29/50) (kappa F m)^2`. -/
theorem square_cost_le {F : ℕ → ℕ → ℝ} (h : TwoDir F) (m : ℕ) (hm : 0 < m)
    (hk : kappa F m ≤ 1/9) :
    p2 F (2 * m) (2 * m) ≤ (29/50) * (kappa F m)^2 := by
  have hsym : p2 F (2 * m) m = kappa F m := p2_symm h m hm
  have hd := h.doubling2 (2 * m) m (by omega) hm (by rw [hsym]; exact hk)
  rw [hsym] at hd
  exact hd

/-! ### Theorem A -/

theorem recurrence {F : ℕ → ℕ → ℝ} (h : TwoDir F) (n : ℕ) (hn : 0 < n) (hk : kappa F n ≤ 1/19) :
    kappa F (2 * n) ≤ (12/5) * (kappa F n)^2 := by
  have h2n : 0 < 2 * n := by omega
  have h4n : 0 < 2 * (2 * n) := by omega
  have hκ0 : 0 ≤ kappa F n := kappa_nonneg h n hn
  -- (1)-(2): the square `(2n, 2n)` costs at most `(29/50) κ^2` in direction 2.
  have hs : p2 F (2 * n) (2 * n) ≤ (29/50) * (kappa F n)^2 :=
    square_cost_le h n hn (by linarith)
  -- (3): algebraic identity for the direction-1 cost of the box `(n, 4n)`.
  have hid : p1 F n (2 * (2 * n))
      = 2 * kappa F n - 2 * p2 F n (2 * n) + p2 F (2 * n) (2 * n) := by
    unfold kappa p1 p2
    ring
  have hp2 : 0 ≤ p2 F n (2 * n) := h.nonneg2 n (2 * n) hn h2n
  have hlo : 0 ≤ p1 F n (2 * (2 * n)) := h.nonneg1 n (2 * (2 * n)) hn h4n
  have hub : p1 F n (2 * (2 * n)) ≤ 2 * kappa F n + (29/50) * (kappa F n)^2 := by linarith
  -- (4): that bound is below `1/9`, so `doubling1` applies at `(n, 4n)`.
  have hA : 2 * kappa F n + (29/50) * (kappa F n)^2 ≤ 1/9 := scalar_le_ninth hκ0 hk
  have hd : p1 F (2 * n) (2 * (2 * n)) ≤ (29/50) * (p1 F n (2 * (2 * n)))^2 :=
    h.doubling1 n (2 * (2 * n)) hn h4n (le_trans hub hA)
  have hsq : (p1 F n (2 * (2 * n)))^2 ≤ (2 * kappa F n + (29/50) * (kappa F n)^2)^2 :=
    pow_le_pow_left₀ hlo hub 2
  have hfin : (29/50) * (2 * kappa F n + (29/50) * (kappa F n)^2)^2 ≤ (12/5) * (kappa F n)^2 :=
    scalar_sq_le hκ0 hk
  -- (5): `kappa F (2n)` is by definition the direction-1 cost of the box `(2n, 4n)`.
  have hdef : kappa F (2 * n) = p1 F (2 * n) (2 * (2 * n)) := rfl
  linarith

/-! ### Theorem B -/

theorem iterate {F : ℕ → ℕ → ℝ} (h : TwoDir F) (n : ℕ) (hn : 0 < n) (hk : kappa F n ≤ 1/19)
    (k : ℕ) :
    kappa F (2^k * n) ≤ (5/12) * ((12/5) * kappa F n)^(2^k) := by
  have hκ0 : 0 ≤ kappa F n := kappa_nonneg h n hn
  have hq0 : 0 ≤ (12/5) * kappa F n := by linarith
  have hq1 : (12/5) * kappa F n ≤ 1 := by linarith
  induction k with
  | zero =>
    have e0 : 2^0 * n = n := by simp
    have e1 : ((12/5) * kappa F n)^(2^0) = (12/5) * kappa F n := by simp
    rw [e0, e1]
    linarith
  | succ k ih =>
    have hpos : 0 < 2^k * n := Nat.mul_pos (Nat.two_pow_pos k) hn
    have hkk0 : 0 ≤ kappa F (2^k * n) := kappa_nonneg h (2^k * n) hpos
    have hQ1 : ((12/5) * kappa F n)^(2^k) ≤ (12/5) * kappa F n :=
      pow_le_of_le_one hq0 hq1 (Nat.two_pow_pos k).ne'
    have hkk : kappa F (2^k * n) ≤ 1/19 := by linarith
    have hstep : kappa F (2 * (2^k * n)) ≤ (12/5) * (kappa F (2^k * n))^2 :=
      recurrence h (2^k * n) hpos hkk
    have hsq : (kappa F (2^k * n))^2 ≤ ((5/12) * ((12/5) * kappa F n)^(2^k))^2 :=
      pow_le_pow_left₀ hkk0 ih 2
    have e1 : 2^(k+1) * n = 2 * (2^k * n) := by ring
    have e2 : ((12/5) * kappa F n)^(2^(k+1)) = (((12/5) * kappa F n)^(2^k))^2 := by
      rw [← pow_mul, pow_succ]
    rw [e1, e2]
    linarith

/-! ### Theorem C -/

/-- Exact bookkeeping for doubling both sides of the box `(m, 2m)`. -/
theorem box_step (F : ℕ → ℕ → ℝ) (m : ℕ) :
    F (2 * m) (2 * (2 * m)) = 4 * F m (2 * m) - 2 * kappa F m - p2 F (2 * m) (2 * m) := by
  unfold kappa p1 p2
  ring

/-- One scale step for `U = F0 - F1`: `U (2m, 4m) ≥ 4 U (m, 2m) - (17/20) Q` as soon as
`kappa F0 m ≤ (5/12) Q` with `0 ≤ Q ≤ 12/95`. Only nonnegativity is used for `F1`. -/
theorem step {F0 F1 : ℕ → ℕ → ℝ} (h0 : TwoDir F0) (h1 : TwoDir F1) (m : ℕ) (hm : 0 < m)
    (Q : ℝ) (hQ0 : 0 ≤ Q) (hQ1 : Q ≤ 12/95) (hk0 : kappa F0 m ≤ (5/12) * Q) :
    4 * (F0 m (2 * m) - F1 m (2 * m)) - (17/20) * Q
      ≤ F0 (2 * m) (2 * (2 * m)) - F1 (2 * m) (2 * (2 * m)) := by
  have h2m : 0 < 2 * m := by omega
  have hκ0 : 0 ≤ kappa F0 m := kappa_nonneg h0 m hm
  have hκ1 : 0 ≤ kappa F1 m := kappa_nonneg h1 m hm
  have hs1 : 0 ≤ p2 F1 (2 * m) (2 * m) := h1.nonneg2 (2 * m) (2 * m) h2m h2m
  have hs0 : p2 F0 (2 * m) (2 * m) ≤ (29/50) * (kappa F0 m)^2 :=
    square_cost_le h0 m hm (by linarith)
  have hsq : (kappa F0 m)^2 ≤ ((5/12) * Q)^2 := pow_le_pow_left₀ hκ0 hk0 2
  have hQQ : Q^2 ≤ (12/95) * Q := by nlinarith [mul_nonneg hQ0 (sub_nonneg.2 hQ1)]
  have hb0 := box_step F0 m
  have hb1 := box_step F1 m
  linarith

/-- `kappa` at scale `2^j n` is at most `(5/12) q^(2^j)` whenever `(12/5) kappa F n ≤ q`. -/
theorem kappa_le_of_iter {F : ℕ → ℕ → ℝ} (h : TwoDir F) (n : ℕ) (hn : 0 < n)
    (hk : kappa F n ≤ 1/19) (q : ℝ) (hq : (12/5) * kappa F n ≤ q) (j : ℕ) :
    kappa F (2^j * n) ≤ (5/12) * q^(2^j) := by
  have hκ0 : 0 ≤ kappa F n := kappa_nonneg h n hn
  have hb0 : 0 ≤ (12/5) * kappa F n := by linarith
  have hit : kappa F (2^j * n) ≤ (5/12) * ((12/5) * kappa F n)^(2^j) := iterate h n hn hk j
  have hpow : ((12/5) * kappa F n)^(2^j) ≤ q^(2^j) := pow_le_pow_left₀ hb0 hq (2^j)
  linarith

/-- The scale step in dyadic indexing, for the boxes `B_j = (2^j n, 2^(j+1) n)`:
`U_(j+1) ≥ 4 U_j - (17/20) q^(2^j)`. -/
theorem step_pow {F0 F1 : ℕ → ℕ → ℝ} (h0 : TwoDir F0) (h1 : TwoDir F1) (n : ℕ) (hn : 0 < n)
    (q : ℝ) (hk0 : kappa F0 n ≤ 1/19) (hq0 : (12/5) * kappa F0 n ≤ q) (hq : q ≤ 12/95) (j : ℕ) :
    4 * (F0 (2^j * n) (2^(j+1) * n) - F1 (2^j * n) (2^(j+1) * n)) - (17/20) * q^(2^j)
      ≤ F0 (2^(j+1) * n) (2^(j+1+1) * n) - F1 (2^(j+1) * n) (2^(j+1+1) * n) := by
  have hκ0 : 0 ≤ kappa F0 n := kappa_nonneg h0 n hn
  have hqnn : 0 ≤ q := by linarith
  have hq1 : q ≤ 1 := by linarith
  have hpos : 0 < 2^j * n := Nat.mul_pos (Nat.two_pow_pos j) hn
  have hQ0 : 0 ≤ q^(2^j) := pow_nonneg hqnn (2^j)
  have hQq : q^(2^j) ≤ q := pow_le_of_le_one hqnn hq1 (Nat.two_pow_pos j).ne'
  have hQ1 : q^(2^j) ≤ 12/95 := le_trans hQq hq
  have hκ : kappa F0 (2^j * n) ≤ (5/12) * q^(2^j) := kappa_le_of_iter h0 n hn hk0 q hq0 j
  have hs := step h0 h1 (2^j * n) hpos (q^(2^j)) hQ0 hQ1 hκ
  have e1 : 2^(j+1) * n = 2 * (2^j * n) := by ring
  have e2 : 2^(j+1+1) * n = 2 * (2 * (2^j * n)) := by ring
  rw [e2, e1]
  exact hs

/-- Discrete comparison lemma: if `U (j+1) ≥ 4 U j - 3 c` for all `j ≥ k`, then
`U (k+d) ≥ 4^d U k - c (4^d - 1)`. -/
theorem seq_lower (U : ℕ → ℝ) (c : ℝ) (k : ℕ)
    (hstep : ∀ j, k ≤ j → 4 * U j - 3 * c ≤ U (j + 1)) (d : ℕ) :
    4^d * U k - c * (4^d - 1) ≤ U (k + d) := by
  induction d with
  | zero => simp
  | succ d ih =>
    have hs : 4 * U (k + d) - 3 * c ≤ U (k + d + 1) := hstep (k + d) (Nat.le_add_right k d)
    have e4 : (4:ℝ)^(d+1) = 4^d * 4 := pow_succ 4 d
    have ek : k + (d + 1) = k + d + 1 := by omega
    rw [e4, ek]
    linarith

/-- Area-law lower bound for `U = F0 - F1`. The hypotheses `hk1` and `hq1` belong to the
statement being formalized; this proof does not need them (it clears them in its first line),
because the lower bound only uses smallness of `kappa F0` together with nonnegativity of the
doubling costs of `F1`. -/
theorem area_law (F0 F1 : ℕ → ℕ → ℝ) (h0 : TwoDir F0) (h1 : TwoDir F1) (n : ℕ) (hn : 0 < n) (q v : ℝ)
    (hk0 : kappa F0 n ≤ 1/19) (hk1 : kappa F1 n ≤ 1/19)
    (hq0 : (12/5) * kappa F0 n ≤ q) (hq1 : (12/5) * kappa F1 n ≤ q) (hq : q ≤ 12/95)
    (hv : ∀ x y, 0 < x → 0 < y → v ≤ F0 x y - F1 x y)
    (k m : ℕ) (hkm : k ≤ m) :
    4^(m-k) * (v - (17/60) * q^(2^k)) ≤ F0 (2^m * n) (2^(m+1) * n) - F1 (2^m * n) (2^(m+1) * n) := by
  -- Discard `hk1` and `hq1` first, so that nothing below can depend on them.
  clear hk1 hq1
  have hκ0 : 0 ≤ kappa F0 n := kappa_nonneg h0 n hn
  have hqnn : 0 ≤ q := by linarith
  have hq1' : q ≤ 1 := by linarith
  have hQ0 : 0 ≤ q^(2^k) := pow_nonneg hqnn (2^k)
  obtain ⟨d, rfl⟩ : ∃ d, m = k + d := ⟨m - k, by omega⟩
  have ed : k + d - k = d := by omega
  rw [ed]
  -- The scale step, with the error term frozen at scale `k`.
  have hstep : ∀ j, k ≤ j →
      4 * (F0 (2^j * n) (2^(j+1) * n) - F1 (2^j * n) (2^(j+1) * n)) - 3 * ((17/60) * q^(2^k))
        ≤ F0 (2^(j+1) * n) (2^(j+1+1) * n) - F1 (2^(j+1) * n) (2^(j+1+1) * n) := by
    intro j hkj
    have hs := step_pow h0 h1 n hn q hk0 hq0 hq j
    have hmono : q^(2^j) ≤ q^(2^k) :=
      pow_le_pow_of_le_one hqnn hq1' (Nat.pow_le_pow_right (by norm_num) hkj)
    linarith
  have hseq : 4^d * (F0 (2^k * n) (2^(k+1) * n) - F1 (2^k * n) (2^(k+1) * n))
        - ((17/60) * q^(2^k)) * (4^d - 1)
      ≤ F0 (2^(k+d) * n) (2^(k+d+1) * n) - F1 (2^(k+d) * n) (2^(k+d+1) * n) :=
    seq_lower (fun j => F0 (2^j * n) (2^(j+1) * n) - F1 (2^j * n) (2^(j+1) * n))
      ((17/60) * q^(2^k)) k hstep d
  have hvk : v ≤ F0 (2^k * n) (2^(k+1) * n) - F1 (2^k * n) (2^(k+1) * n) :=
    hv (2^k * n) (2^(k+1) * n) (Nat.mul_pos (Nat.two_pow_pos k) hn)
      (Nat.mul_pos (Nat.two_pow_pos (k+1)) hn)
  have h4 : (0:ℝ) ≤ 4^d := by positivity
  have hmul : 4^d * v ≤ 4^d * (F0 (2^k * n) (2^(k+1) * n) - F1 (2^k * n) (2^(k+1) * n)) :=
    mul_le_mul_of_nonneg_left hvk h4
  linarith

/-! ### The floor at one box, and the form used with the seed of the periodic theory -/

/-- Area-law lower bound with the floor `v` assumed at the single box `(2^k n, 2^(k+1) n)`, and with
no smallness assumption on `F1`. -/
theorem area_law_at (F0 F1 : ℕ → ℕ → ℝ) (h0 : TwoDir F0) (h1 : TwoDir F1) (n : ℕ) (hn : 0 < n) (q v : ℝ)
    (hk0 : kappa F0 n ≤ 1/19)
    (hq0 : (12/5) * kappa F0 n ≤ q) (hq : q ≤ 12/95)
    (k m : ℕ) (hkm : k ≤ m)
    (hv : v ≤ F0 (2^k * n) (2^(k+1) * n) - F1 (2^k * n) (2^(k+1) * n)) :
    4^(m-k) * (v - (17/60) * q^(2^k)) ≤ F0 (2^m * n) (2^(m+1) * n) - F1 (2^m * n) (2^(m+1) * n) := by
  have hκ0 : 0 ≤ kappa F0 n := kappa_nonneg h0 n hn
  have hqnn : 0 ≤ q := by linarith
  have hq1' : q ≤ 1 := by linarith
  have hQ0 : 0 ≤ q^(2^k) := pow_nonneg hqnn (2^k)
  obtain ⟨d, rfl⟩ : ∃ d, m = k + d := ⟨m - k, by omega⟩
  have ed : k + d - k = d := by omega
  rw [ed]
  -- The scale step, with the error term frozen at scale `k`.
  have hstep : ∀ j, k ≤ j →
      4 * (F0 (2^j * n) (2^(j+1) * n) - F1 (2^j * n) (2^(j+1) * n)) - 3 * ((17/60) * q^(2^k))
        ≤ F0 (2^(j+1) * n) (2^(j+1+1) * n) - F1 (2^(j+1) * n) (2^(j+1+1) * n) := by
    intro j hkj
    have hs := step_pow h0 h1 n hn q hk0 hq0 hq j
    have hmono : q^(2^j) ≤ q^(2^k) :=
      pow_le_pow_of_le_one hqnn hq1' (Nat.pow_le_pow_right (by norm_num) hkj)
    linarith
  have hseq : 4^d * (F0 (2^k * n) (2^(k+1) * n) - F1 (2^k * n) (2^(k+1) * n))
        - ((17/60) * q^(2^k)) * (4^d - 1)
      ≤ F0 (2^(k+d) * n) (2^(k+d+1) * n) - F1 (2^(k+d) * n) (2^(k+d+1) * n) :=
    seq_lower (fun j => F0 (2^j * n) (2^(j+1) * n) - F1 (2^j * n) (2^(j+1) * n))
      ((17/60) * q^(2^k)) k hstep d
  have h4 : (0:ℝ) ≤ 4^d := by positivity
  have hmul : 4^d * v ≤ 4^d * (F0 (2^k * n) (2^(k+1) * n) - F1 (2^k * n) (2^(k+1) * n)) :=
    mul_le_mul_of_nonneg_left hv h4
  linarith

/-- The form used for the periodic theory: `kappa F0 n ≤ 2 κ` with `κ ≤ 1/38`, and a floor `v` at
the box `(n, 2n)`. -/
theorem area_law_seed (F0 F1 : ℕ → ℕ → ℝ) (h0 : TwoDir F0) (h1 : TwoDir F1) (n : ℕ) (hn : 0 < n) (κ v : ℝ)
    (hκ : κ ≤ 1/38) (hk0 : kappa F0 n ≤ 2 * κ)
    (hv : v ≤ F0 n (2 * n) - F1 n (2 * n)) (m : ℕ) :
    4^m * (v - (34/25) * κ) ≤ F0 (2^m * n) (2^(m+1) * n) - F1 (2^m * n) (2^(m+1) * n) := by
  have hk19 : kappa F0 n ≤ 1/19 := by linarith
  have hq0 : (12/5) * kappa F0 n ≤ (24/5) * κ := by linarith
  have hq : (24/5) * κ ≤ 12/95 := by linarith
  have hv' : v ≤ F0 (2^0 * n) (2^(0+1) * n) - F1 (2^0 * n) (2^(0+1) * n) := by
    simpa using hv
  have h := area_law_at F0 F1 h0 h1 n hn ((24/5) * κ) v hk19 hq0 hq 0 m (Nat.zero_le m) hv'
  simp only [pow_zero, pow_one, Nat.sub_zero] at h
  have e : (4:ℝ)^m * (v - (34/25) * κ) = 4^m * (v - (17/60) * ((24/5) * κ)) := by ring
  rw [e]
  exact h

end YMR107

#print axioms YMR107.recurrence
#print axioms YMR107.iterate
#print axioms YMR107.area_law
#print axioms YMR107.area_law_at
#print axioms YMR107.area_law_seed
