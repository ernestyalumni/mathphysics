import Mathlib.Basic.Real.Basic
import Mathlib.Tactic

/-!
# YM-R118: on wide tori the vortex free energy grows at most linearly in a transverse side

Abstract real analysis. No lattice object and no physical quantity is formalized.

## One direction

`f g : ℕ → ℝ` are two functions of one side length; the intended reading is `f = log Z` and
`g = log Z^v` (the partition function with a center vortex) as functions of one transverse side,
all other sides fixed. `cost f l = 2 f(l) - f(2l)` is the cost of doubling the side. `Tr g` says
that the cost of `g` is nonnegative and obeys the sharp one-doubling estimate; for
`g = log Tr S^l` with `S` nonnegative, nonzero and trace class these are
`YMFormal.doubling_cost_nonneg` and `YMFormal.doubling_cost_sharp`.

* `diff_double`: the identity `(f - g)(2l) = 2 (f - g)(l) + cost g l - cost f l`.
* `transverse_growth`: if `g ≤ f`, the cost of `f` is nonnegative and
  `cost f l + (f - g)(2l) ≤ Q ≤ 1/9`, then for every `i`
  `(f - g)(2^(i+1) l) ≤ 2^i ((f - g)(2l) + (3/10) Q^2)`.

## Four sides

`F Fv rho : ℕ → ℕ → ℕ → ℕ → ℝ`; the intended reading is `F = log Z`, `Fv = log Z^v` with the
vortex through the plane of the first two sides, and `rho = (Z - Z^v) / (Z + Z^v)`. The
hypotheses `Hyp` are: `Fv ≤ F`; nonnegative costs of `F` and the structure `Tr` of `Fv` in the
third and the fourth side; `0 ≤ rho ≤ (F - Fv)/2` and `F - Fv ≤ (201/100) rho` when
`rho ≤ 1/100` (both hold for `rho = tanh((F - Fv)/2)`); and two consequences of the tube theorem
of YM-R107b for a box `(n, 2n, c, d)` whose cost is at most `1/200`: `rho ≤ 1/300` there, and
`rho(2n, 4n, c, d) ≤ (102/100) rho(n, 2n, c, d)^4`. None of these is proved here for a lattice
gauge theory.

* `two_step`: from bounds at the transverse sides `w, 2w` to bounds at `4w, 8w`, at a fixed plane.
* `wide_induction`: along scales with `n (k+1) = 2 n k` and `w (k+1) = 4 w k`, if the costs named
  in the hypotheses are small, then `rho (n k) (2 n k) c d ≤ R k = (1/3) (1/100)^(4^k)` for the
  transverse sides `c, d` in `{w k, 2 w k}`.

* `grid_step`, `all_widths` (added after the review YM-R118r, which observed that a width that has
  been reached stays fixed while the plane is doubled): with the widths `2^i * t`, if at every
  scale `k` the cost of the plane is at most `1/200` for all pairs of widths with
  `1 ≤ i ≤ 2k + 6`, and the two transverse costs named in the hypotheses are at most `R k ^ 2`,
  then `rho (n k) (2 n k) (2^i t) (2^j t) ≤ R k` for all `1 ≤ i, j ≤ 2k + 6`. The transverse
  doublings are made at the width `2^(2k+5) t` only.

The hypotheses are stated for all natural numbers, zero included. This is no restriction: extend
`F`, `Fv` and `rho` by zero to boxes with a side of length zero.
-/

namespace YMR118

/-! ### One direction -/

/-- Cost of doubling the side. -/
def cost (f : ℕ → ℝ) (l : ℕ) : ℝ := 2 * f l - f (2 * l)

/-- The doubling identity for the difference of two functions. -/
theorem diff_double (f g : ℕ → ℝ) (l : ℕ) :
    f (2 * l) - g (2 * l) = 2 * (f l - g l) + cost g l - cost f l := by
  unfold cost; ring

/-- What is used of a trace structure in one direction: a nonnegative cost and the sharp
one-doubling estimate. -/
structure Tr (g : ℕ → ℝ) : Prop where
  nonneg : ∀ l, 0 ≤ cost g l
  sharp : ∀ l, cost g l ≤ 1 / 9 → cost g (2 * l) ≤ 29 / 50 * cost g l ^ 2

theorem sq_le_sq_of_le {a b : ℝ} (h0 : 0 ≤ a) (h : a ≤ b) : a ^ 2 ≤ b ^ 2 := by
  nlinarith [mul_nonneg h0 (sub_nonneg.mpr h), mul_nonneg (le_trans h0 h) (sub_nonneg.mpr h)]

/-- One doubling, with the potential `(f - g) + (15/29) cost g`. -/
theorem step {f g : ℕ → ℝ} (hg : Tr g) (hf : ∀ l, 0 ≤ cost f l) (m : ℕ) {X : ℝ}
    (h1 : f m - g m + 15 / 29 * cost g m ≤ X) (h2 : cost g m ≤ 29 / 4050) :
    f (2 * m) - g (2 * m) + 15 / 29 * cost g (2 * m) ≤ 2 * X
      ∧ cost g (2 * m) ≤ cost g m := by
  have ha0 : 0 ≤ cost g m := hg.nonneg m
  have hs : cost g (2 * m) ≤ 29 / 50 * cost g m ^ 2 := hg.sharp m (by linarith)
  have hprod : 0 ≤ cost g m * (29 / 4050 - cost g m) := mul_nonneg ha0 (by linarith)
  have hs2 : 29 / 50 * cost g m ^ 2 ≤ cost g m / 15 := by nlinarith [hprod]
  have hid := diff_double f g m
  have hf0 := hf m
  constructor
  · linarith
  · linarith

/-- Linear growth of the difference beyond the first doubling. -/
theorem transverse_growth {f g : ℕ → ℝ} (hg : Tr g) (hf : ∀ l, 0 ≤ cost f l)
    (hfg : ∀ l, g l ≤ f l) (l : ℕ) {Q : ℝ}
    (hQ : cost f l + (f (2 * l) - g (2 * l)) ≤ Q) (hQ9 : Q ≤ 1 / 9) (i : ℕ) :
    f (2 ^ (i + 1) * l) - g (2 ^ (i + 1) * l)
      ≤ 2 ^ i * (f (2 * l) - g (2 * l) + 3 / 10 * Q ^ 2) := by
  have hid := diff_double f g l
  have hd0 : 0 ≤ f l - g l := by linarith [hfg l]
  have hc0 : 0 ≤ cost g l := hg.nonneg l
  have hc : cost g l ≤ Q := by linarith
  have hQ0 : 0 ≤ Q := le_trans hc0 hc
  have hs := hg.sharp l (le_trans hc hQ9)
  have hsq : cost g l ^ 2 ≤ Q ^ 2 := sq_le_sq_of_le hc0 hc
  have hQ2 : Q ^ 2 ≤ 1 / 81 := by
    have := sq_le_sq_of_le hQ0 hQ9
    have e : ((1:ℝ) / 9) ^ 2 = 1 / 81 := by norm_num
    rw [e] at this
    exact this
  have key : ∀ j : ℕ,
      f (2 ^ (j + 1) * l) - g (2 ^ (j + 1) * l) + 15 / 29 * cost g (2 ^ (j + 1) * l)
          ≤ 2 ^ j * (f (2 * l) - g (2 * l) + 3 / 10 * Q ^ 2)
        ∧ cost g (2 ^ (j + 1) * l) ≤ 29 / 50 * Q ^ 2 := by
    intro j
    induction j with
    | zero =>
      have e : 2 ^ (0 + 1) * l = 2 * l := by norm_num
      have e1 : (2:ℝ) ^ 0 = 1 := pow_zero 2
      rw [e, e1]
      constructor
      · linarith
      · linarith
    | succ j ih =>
      obtain ⟨ih1, ih2⟩ := ih
      have e : 2 ^ (j + 1 + 1) * l = 2 * (2 ^ (j + 1) * l) := by ring
      rw [e]
      obtain ⟨st1, st2⟩ := step hg hf (2 ^ (j + 1) * l) ih1 (by linarith)
      constructor
      · have hp : (2:ℝ) ^ (j + 1) * (f (2 * l) - g (2 * l) + 3 / 10 * Q ^ 2)
            = 2 * (2 ^ j * (f (2 * l) - g (2 * l) + 3 / 10 * Q ^ 2)) := by ring
        rw [hp]
        exact st1
      · linarith
  have hk := (key i).1
  have ha := hg.nonneg (2 ^ (i + 1) * l)
  linarith

/-! ### Four sides -/

/-- Cost of doubling the first side. -/
def p1 (F : ℕ → ℕ → ℕ → ℕ → ℝ) (a b c d : ℕ) : ℝ := 2 * F a b c d - F (2 * a) b c d

/-- Cost of doubling the third side. -/
def p3 (F : ℕ → ℕ → ℕ → ℕ → ℝ) (a b c d : ℕ) : ℝ := 2 * F a b c d - F a b (2 * c) d

/-- Cost of doubling the fourth side. -/
def p4 (F : ℕ → ℕ → ℕ → ℕ → ℝ) (a b c d : ℕ) : ℝ := 2 * F a b c d - F a b c (2 * d)

/-- The hypotheses on `F = log Z`, `Fv = log Z^v` and `rho`. -/
structure Hyp (F Fv rho : ℕ → ℕ → ℕ → ℕ → ℝ) : Prop where
  le : ∀ a b c d, Fv a b c d ≤ F a b c d
  f3 : ∀ a b c d, 0 ≤ p3 F a b c d
  f4 : ∀ a b c d, 0 ≤ p4 F a b c d
  v3 : ∀ a b d, Tr (fun l => Fv a b l d)
  v4 : ∀ a b c, Tr (fun l => Fv a b c l)
  rho_nonneg : ∀ a b c d, 0 ≤ rho a b c d
  rho_le : ∀ a b c d, rho a b c d ≤ (F a b c d - Fv a b c d) / 2
  le_rho : ∀ a b c d, rho a b c d ≤ 1 / 100 →
    F a b c d - Fv a b c d ≤ 201 / 100 * rho a b c d
  base : ∀ n c d, p1 F n (2 * n) c d ≤ 1 / 200 → rho n (2 * n) c d ≤ 1 / 300
  plane : ∀ n c d, p1 F n (2 * n) c d ≤ 1 / 200 →
    rho (2 * n) (2 * (2 * n)) c d ≤ 102 / 100 * rho n (2 * n) c d ^ 4

variable {F Fv rho : ℕ → ℕ → ℕ → ℕ → ℝ}

/-- Linear growth in the third side. -/
theorem grow3 (h : Hyp F Fv rho) (N M w b : ℕ) {Q : ℝ}
    (hQ : p3 F N M w b + (F N M (2 * w) b - Fv N M (2 * w) b) ≤ Q) (hQ9 : Q ≤ 1 / 9) (i : ℕ) :
    F N M (2 ^ (i + 1) * w) b - Fv N M (2 ^ (i + 1) * w) b
      ≤ 2 ^ i * (F N M (2 * w) b - Fv N M (2 * w) b + 3 / 10 * Q ^ 2) :=
  transverse_growth (f := fun l => F N M l b) (g := fun l => Fv N M l b)
    (h.v3 N M b) (fun l => h.f3 N M l b) (fun l => h.le N M l b) w hQ hQ9 i

/-- Linear growth in the fourth side. -/
theorem grow4 (h : Hyp F Fv rho) (N M a w : ℕ) {Q : ℝ}
    (hQ : p4 F N M a w + (F N M a (2 * w) - Fv N M a (2 * w)) ≤ Q) (hQ9 : Q ≤ 1 / 9) (i : ℕ) :
    F N M a (2 ^ (i + 1) * w) - Fv N M a (2 ^ (i + 1) * w)
      ≤ 2 ^ i * (F N M a (2 * w) - Fv N M a (2 * w) + 3 / 10 * Q ^ 2) :=
  transverse_growth (f := fun l => F N M a l) (g := fun l => Fv N M a l)
    (h.v4 N M a) (fun l => h.f4 N M a l) (fun l => h.le N M a l) w hQ hQ9 i

/-- From the transverse sides `w, 2w` to the transverse sides `4w, 8w`, at a fixed plane `(N, M)`.
`D` bounds the difference at the third side `2w`, `π` and `π'` bound two costs of `F`. -/
theorem two_step (h : Hyp F Fv rho) (N M w : ℕ) {D π π' : ℝ}
    (hD : ∀ j, j ≤ 1 → F N M (2 * w) (2 ^ j * w) - Fv N M (2 * w) (2 ^ j * w) ≤ D)
    (hπ : ∀ j, j ≤ 1 → p3 F N M w (2 ^ j * w) ≤ π)
    (hπ' : ∀ i, 1 ≤ i → i ≤ 2 → p4 F N M (2 ^ (i + 1) * w) w ≤ π')
    (hQ : π + D ≤ 1 / 9) (hQ' : π' + 4 * (D + 3 / 10 * (π + D) ^ 2) ≤ 1 / 9)
    (i j : ℕ) (hi1 : 1 ≤ i) (hi2 : i ≤ 2) (hj2 : j ≤ 2) :
    F N M (2 ^ (i + 1) * w) (2 ^ (j + 1) * w) - Fv N M (2 ^ (i + 1) * w) (2 ^ (j + 1) * w)
      ≤ 16 * D + 24 / 5 * (π + D) ^ 2
        + 6 / 5 * (π' + 4 * (D + 3 / 10 * (π + D) ^ 2)) ^ 2 := by
  have hD0 : 0 ≤ D := by
    have a1 := hD 0 (by norm_num)
    have a2 := h.le N M (2 * w) (2 ^ 0 * w)
    linarith
  have e1 : 2 ^ 1 * w = 2 * w := by ring
  have hsq0 : 0 ≤ (π + D) ^ 2 := sq_nonneg _
  have hQ'sq : 0 ≤ (π' + 4 * (D + 3 / 10 * (π + D) ^ 2)) ^ 2 := sq_nonneg _
  have h2i : (0:ℝ) ≤ 2 ^ i := by positivity
  have h2j : (0:ℝ) ≤ 2 ^ j := by positivity
  have hi4 : (2:ℝ) ^ i ≤ 4 := by
    interval_cases i <;> norm_num
  have hj4 : (2:ℝ) ^ j ≤ 4 := by
    interval_cases j <;> norm_num
  -- the third side, at the fourth side 2w
  have hA : F N M (2 ^ (i + 1) * w) (2 * w) - Fv N M (2 ^ (i + 1) * w) (2 * w)
      ≤ 4 * (D + 3 / 10 * (π + D) ^ 2) := by
    have hd := hD 1 (le_refl 1)
    have hp := hπ 1 (le_refl 1)
    rw [e1] at hd hp
    have g3 := grow3 h N M w (2 * w) (Q := π + D) (by linarith) hQ i
    have m1 : (2:ℝ) ^ i * (F N M (2 * w) (2 * w) - Fv N M (2 * w) (2 * w) + 3 / 10 * (π + D) ^ 2)
        ≤ 2 ^ i * (D + 3 / 10 * (π + D) ^ 2) :=
      mul_le_mul_of_nonneg_left (by linarith) h2i
    have m2 : (2:ℝ) ^ i * (D + 3 / 10 * (π + D) ^ 2) ≤ 4 * (D + 3 / 10 * (π + D) ^ 2) :=
      mul_le_mul_of_nonneg_right hi4 (by linarith)
    linarith
  -- the fourth side
  have hp' := hπ' i hi1 hi2
  have g4 := grow4 h N M (2 ^ (i + 1) * w) w
    (Q := π' + 4 * (D + 3 / 10 * (π + D) ^ 2)) (by linarith) hQ' j
  have hB0 : 0 ≤ 4 * (D + 3 / 10 * (π + D) ^ 2)
      + 3 / 10 * (π' + 4 * (D + 3 / 10 * (π + D) ^ 2)) ^ 2 := by linarith
  have m3 : (2:ℝ) ^ j * (F N M (2 ^ (i + 1) * w) (2 * w) - Fv N M (2 ^ (i + 1) * w) (2 * w)
        + 3 / 10 * (π' + 4 * (D + 3 / 10 * (π + D) ^ 2)) ^ 2)
      ≤ 2 ^ j * (4 * (D + 3 / 10 * (π + D) ^ 2)
        + 3 / 10 * (π' + 4 * (D + 3 / 10 * (π + D) ^ 2)) ^ 2) :=
    mul_le_mul_of_nonneg_left (by linarith) h2j
  have m4 : (2:ℝ) ^ j * (4 * (D + 3 / 10 * (π + D) ^ 2)
        + 3 / 10 * (π' + 4 * (D + 3 / 10 * (π + D) ^ 2)) ^ 2)
      ≤ 4 * (4 * (D + 3 / 10 * (π + D) ^ 2)
        + 3 / 10 * (π' + 4 * (D + 3 / 10 * (π + D) ^ 2)) ^ 2) :=
    mul_le_mul_of_nonneg_right hj4 hB0
  linarith

/-! ### The induction over the scales -/

/-- The bound for `rho` at the scale `k`. -/
noncomputable def R (k : ℕ) : ℝ := 1 / 3 * (1 / 100) ^ (4 ^ k)

theorem R_zero : R 0 = 1 / 300 := by
  unfold R; norm_num

theorem R_succ (k : ℕ) : R (k + 1) = 27 * R k ^ 4 := by
  unfold R
  have e : 4 ^ (k + 1) = 4 ^ k * 4 := by ring
  rw [e, pow_mul]
  ring

theorem R_pos (k : ℕ) : 0 < R k := by
  unfold R; positivity

theorem R_le (k : ℕ) : R k ≤ 1 / 300 := by
  induction k with
  | zero => exact le_of_eq R_zero
  | succ k ih =>
    rw [R_succ]
    have h0 := R_pos k
    have h2 : R k ^ 2 ≤ (1 / 300) ^ 2 := sq_le_sq_of_le h0.le ih
    have h4 : (R k ^ 2) ^ 2 ≤ ((1 / 300) ^ 2) ^ 2 := sq_le_sq_of_le (sq_nonneg (R k)) h2
    have e : (((1:ℝ) / 300) ^ 2) ^ 2 = 1 / 8100000000 := by norm_num
    have e4 : (R k ^ 2) ^ 2 = R k ^ 4 := by ring
    rw [e, e4] at h4
    linarith

/-- The arithmetic of one scale: `x` stands for `R k ^ 2`. -/
theorem closing {x D Q Q' : ℝ} (hx0 : 0 ≤ x) (hx : x ≤ 1 / 90000)
    (hD : D = 20502 / 10000 * x ^ 2) (hQ : Q = x + D)
    (hQ' : Q' = x + 4 * (D + 3 / 10 * Q ^ 2)) :
    Q ≤ 1 / 9 ∧ Q' ≤ 1 / 9 ∧ (16 * D + 24 / 5 * Q ^ 2 + 6 / 5 * Q' ^ 2) / 2 ≤ 27 * x ^ 2 := by
  have hx2 : x ^ 2 ≤ x / 90000 := by nlinarith [mul_nonneg hx0 (sub_nonneg.mpr hx)]
  have hx2' : 0 ≤ x ^ 2 := sq_nonneg x
  have hD0 : 0 ≤ D := by rw [hD]; linarith
  have hDx : D ≤ x / 40000 := by rw [hD]; linarith
  have hQ0 : 0 ≤ Q := by rw [hQ]; linarith
  have hQx : Q ≤ 40001 / 40000 * x := by rw [hQ]; linarith
  have hQs := sq_le_sq_of_le hQ0 hQx
  have hQs' : Q ^ 2 ≤ 10001 / 10000 * x ^ 2 := by
    have e : (40001 / 40000 * x) ^ 2 = (40001 / 40000) ^ 2 * x ^ 2 := by ring
    rw [e] at hQs
    have c : ((40001:ℝ) / 40000) ^ 2 ≤ 10001 / 10000 := by norm_num
    have := mul_le_mul_of_nonneg_right c hx2'
    linarith
  have hQ'0 : 0 ≤ Q' := by rw [hQ']; linarith [sq_nonneg Q]
  have hQ'x : Q' ≤ 1001 / 1000 * x := by rw [hQ']; linarith
  have hQ's := sq_le_sq_of_le hQ'0 hQ'x
  have hQ's' : Q' ^ 2 ≤ 1003 / 1000 * x ^ 2 := by
    have e : (1001 / 1000 * x) ^ 2 = (1001 / 1000) ^ 2 * x ^ 2 := by ring
    rw [e] at hQ's
    have c : ((1001:ℝ) / 1000) ^ 2 ≤ 1003 / 1000 := by norm_num
    have := mul_le_mul_of_nonneg_right c hx2'
    linarith
  refine ⟨by linarith, by linarith, ?_⟩
  rw [hD]
  linarith

/-- The induction over the scales. `n (k+1) = 2 n k`, `w (k+1) = 4 w k`. If the cost of the plane is
at most `1/200` at the transverse sides `w k, 2 w k`, and the two transverse costs named are at
most `R k ^ 2`, then `rho ≤ R k` at the scale `k` for the transverse sides `w k, 2 w k`. -/
theorem wide_induction (h : Hyp F Fv rho) (n w : ℕ → ℕ)
    (hn : ∀ k, n (k + 1) = 2 * n k) (hw : ∀ k, w (k + 1) = 2 ^ 2 * w k)
    (hκ : ∀ k i j, i ≤ 1 → j ≤ 1 →
      p1 F (n k) (2 * n k) (2 ^ i * w k) (2 ^ j * w k) ≤ 1 / 200)
    (hπ : ∀ k j, j ≤ 1 →
      p3 F (n (k + 1)) (2 * n (k + 1)) (w k) (2 ^ j * w k) ≤ R k ^ 2)
    (hπ' : ∀ k i, 1 ≤ i → i ≤ 2 →
      p4 F (n (k + 1)) (2 * n (k + 1)) (2 ^ (i + 1) * w k) (w k) ≤ R k ^ 2) :
    ∀ k i j, i ≤ 1 → j ≤ 1 →
      rho (n k) (2 * n k) (2 ^ i * w k) (2 ^ j * w k) ≤ R k := by
  intro k
  induction k with
  | zero =>
    intro i j hi hj
    rw [R_zero]
    exact h.base (n 0) _ _ (hκ 0 i j hi hj)
  | succ k ih =>
    intro i j hi hj
    have hr0 := R_pos k
    have hr1 := R_le k
    have hx0 : 0 ≤ R k ^ 2 := sq_nonneg _
    have hx : R k ^ 2 ≤ 1 / 90000 := by
      have a1 := sq_le_sq_of_le hr0.le hr1
      have e : ((1:ℝ) / 300) ^ 2 = 1 / 90000 := by norm_num
      rw [e] at a1
      exact a1
    have hx2 : (R k ^ 2) ^ 2 ≤ R k ^ 2 / 90000 := by
      nlinarith [mul_nonneg hx0 (sub_nonneg.mpr hx)]
    -- the plane is doubled twice at the old transverse sides
    have plane : ∀ i' j', i' ≤ 1 → j' ≤ 1 →
        rho (n (k + 1)) (2 * n (k + 1)) (2 ^ i' * w k) (2 ^ j' * w k)
          ≤ 102 / 100 * (R k ^ 2) ^ 2 := by
      intro i' j' hi' hj'
      rw [hn k]
      have h1 := h.plane (n k) (2 ^ i' * w k) (2 ^ j' * w k) (hκ k i' j' hi' hj')
      have h2 := ih i' j' hi' hj'
      have h3 := h.rho_nonneg (n k) (2 * n k) (2 ^ i' * w k) (2 ^ j' * w k)
      have h4 := sq_le_sq_of_le h3 h2
      have h5 := sq_le_sq_of_le (sq_nonneg _) h4
      have e : rho (n k) (2 * n k) (2 ^ i' * w k) (2 ^ j' * w k) ^ 4
          = (rho (n k) (2 * n k) (2 ^ i' * w k) (2 ^ j' * w k) ^ 2) ^ 2 := by ring
      rw [e] at h1
      linarith
    have dbound : ∀ i' j', i' ≤ 1 → j' ≤ 1 →
        F (n (k + 1)) (2 * n (k + 1)) (2 ^ i' * w k) (2 ^ j' * w k)
          - Fv (n (k + 1)) (2 * n (k + 1)) (2 ^ i' * w k) (2 ^ j' * w k)
          ≤ 20502 / 10000 * (R k ^ 2) ^ 2 := by
      intro i' j' hi' hj'
      have h1 := plane i' j' hi' hj'
      have h2 := h.le_rho (n (k + 1)) (2 * n (k + 1)) (2 ^ i' * w k) (2 ^ j' * w k)
        (by linarith)
      linarith
    have e1 : 2 ^ 1 * w k = 2 * w k := by ring
    have hD : ∀ j', j' ≤ 1 →
        F (n (k + 1)) (2 * n (k + 1)) (2 * w k) (2 ^ j' * w k)
          - Fv (n (k + 1)) (2 * n (k + 1)) (2 * w k) (2 ^ j' * w k)
          ≤ 20502 / 10000 * (R k ^ 2) ^ 2 := by
      intro j' hj'
      have a1 := dbound 1 j' (le_refl 1) hj'
      rw [e1] at a1
      exact a1
    obtain ⟨hQ, hQ', hfin⟩ := closing (x := R k ^ 2) (D := 20502 / 10000 * (R k ^ 2) ^ 2)
      (Q := R k ^ 2 + 20502 / 10000 * (R k ^ 2) ^ 2)
      (Q' := R k ^ 2 + 4 * (20502 / 10000 * (R k ^ 2) ^ 2
        + 3 / 10 * (R k ^ 2 + 20502 / 10000 * (R k ^ 2) ^ 2) ^ 2))
      hx0 hx rfl rfl rfl
    have ts := two_step h (n (k + 1)) (2 * n (k + 1)) (w k) hD (hπ k) (hπ' k) hQ hQ'
      (i + 1) (j + 1) (by omega) (by omega) (by omega)
    rw [hw k]
    have ei : 2 ^ i * (2 ^ 2 * w k) = 2 ^ (i + 1 + 1) * w k := by ring
    have ej : 2 ^ j * (2 ^ 2 * w k) = 2 ^ (j + 1 + 1) * w k := by ring
    rw [ei, ej, R_succ]
    have hr := h.rho_le (n (k + 1)) (2 * n (k + 1)) (2 ^ (i + 1 + 1) * w k)
      (2 ^ (j + 1 + 1) * w k)
    have e4 : (R k ^ 2) ^ 2 = R k ^ 4 := by ring
    linarith

/-! ### All widths between `2t` and `2 w_k` (after the review YM-R118r)

The widths are `2^i * t`. At one scale the old widths are those with `1 ≤ i ≤ m + 1`, the
transverse doublings are made at `2^m * t`, and the new widths are `2^(m+2) * t` and
`2^(m+3) * t`. A width that has been reached stays fixed while the plane is doubled. -/

/-- One scale on the grid of widths, at a fixed plane `(N, M)`. -/
theorem grid_step (h : Hyp F Fv rho) (N M t m : ℕ) {D π π' : ℝ}
    (hD : ∀ i j, 1 ≤ i → i ≤ m + 1 → 1 ≤ j → j ≤ m + 1 →
      F N M (2 ^ i * t) (2 ^ j * t) - Fv N M (2 ^ i * t) (2 ^ j * t) ≤ D)
    (hπ : ∀ j, 1 ≤ j → j ≤ m + 1 → p3 F N M (2 ^ m * t) (2 ^ j * t) ≤ π)
    (hπ' : ∀ i, 1 ≤ i → i ≤ m + 3 → p4 F N M (2 ^ i * t) (2 ^ m * t) ≤ π')
    (hQ : π + D ≤ 1 / 9) (hQ' : π' + 4 * (D + 3 / 10 * (π + D) ^ 2) ≤ 1 / 9)
    (i j : ℕ) (hi1 : 1 ≤ i) (hi2 : i ≤ m + 3) (hj1 : 1 ≤ j) (hj2 : j ≤ m + 3) :
    F N M (2 ^ i * t) (2 ^ j * t) - Fv N M (2 ^ i * t) (2 ^ j * t)
      ≤ 16 * D + 24 / 5 * (π + D) ^ 2
        + 6 / 5 * (π' + 4 * (D + 3 / 10 * (π + D) ^ 2)) ^ 2 := by
  have hD0 : 0 ≤ D := by
    have a1 := hD 1 1 (le_refl 1) (by omega) (le_refl 1) (by omega)
    have a2 := h.le N M (2 ^ 1 * t) (2 ^ 1 * t)
    linarith
  have hX0 : 0 ≤ (π + D) ^ 2 := sq_nonneg _
  have hY0 : 0 ≤ (π' + 4 * (D + 3 / 10 * (π + D) ^ 2)) ^ 2 := sq_nonneg _
  have e₂ : 2 * (2 ^ m * t) = 2 ^ (m + 1) * t := by ring
  have e1 : 2 ^ (1 + 1) * (2 ^ m * t) = 2 ^ (m + 2) * t := by ring
  have e2 : 2 ^ (2 + 1) * (2 ^ m * t) = 2 ^ (m + 3) * t := by ring
  -- the third side, from the old width `2^m * t`, at an old fourth side
  have step3 : ∀ j', 1 ≤ j' → j' ≤ m + 1 → ∀ g, 1 ≤ g → g ≤ 2 →
      F N M (2 ^ (g + 1) * (2 ^ m * t)) (2 ^ j' * t)
          - Fv N M (2 ^ (g + 1) * (2 ^ m * t)) (2 ^ j' * t)
        ≤ 4 * (D + 3 / 10 * (π + D) ^ 2) := by
    intro j' hj1' hj2' g hg1 hg2
    have h2g : (0:ℝ) ≤ 2 ^ g := by positivity
    have hg4 : (2:ℝ) ^ g ≤ 4 := by
      interval_cases g <;> norm_num
    have hd := hD (m + 1) j' (by omega) (le_refl _) hj1' hj2'
    rw [← e₂] at hd
    have hp := hπ j' hj1' hj2'
    have g3 := grow3 h N M (2 ^ m * t) (2 ^ j' * t) (Q := π + D) (by linarith) hQ g
    have m1 : (2:ℝ) ^ g * (F N M (2 * (2 ^ m * t)) (2 ^ j' * t)
          - Fv N M (2 * (2 ^ m * t)) (2 ^ j' * t) + 3 / 10 * (π + D) ^ 2)
        ≤ 2 ^ g * (D + 3 / 10 * (π + D) ^ 2) :=
      mul_le_mul_of_nonneg_left (by linarith) h2g
    have m2 : (2:ℝ) ^ g * (D + 3 / 10 * (π + D) ^ 2) ≤ 4 * (D + 3 / 10 * (π + D) ^ 2) :=
      mul_le_mul_of_nonneg_right hg4 (by linarith)
    linarith
  -- the difference at the fourth side `2 * (2^m * t)`, for every third side of the new grid
  have base4 : ∀ i', 1 ≤ i' → i' ≤ m + 3 →
      F N M (2 ^ i' * t) (2 * (2 ^ m * t)) - Fv N M (2 ^ i' * t) (2 * (2 ^ m * t))
        ≤ 4 * (D + 3 / 10 * (π + D) ^ 2) := by
    intro i' hi1' hi2'
    rcases (show i' ≤ m + 1 ∨ i' = m + 2 ∨ i' = m + 3 by omega) with hold | hnew | hnew
    · have hd := hD i' (m + 1) hi1' hold (by omega) (le_refl _)
      rw [← e₂] at hd
      linarith
    · subst hnew
      have s := step3 (m + 1) (by omega) (le_refl _) 1 (le_refl 1) (by norm_num)
      rw [e1, ← e₂] at s
      exact s
    · subst hnew
      have s := step3 (m + 1) (by omega) (le_refl _) 2 (by norm_num) (le_refl 2)
      rw [e2, ← e₂] at s
      exact s
  -- the fourth side, from the old width `2^m * t`, at every third side of the new grid
  have step4 : ∀ i', 1 ≤ i' → i' ≤ m + 3 → ∀ g, 1 ≤ g → g ≤ 2 →
      F N M (2 ^ i' * t) (2 ^ (g + 1) * (2 ^ m * t))
          - Fv N M (2 ^ i' * t) (2 ^ (g + 1) * (2 ^ m * t))
        ≤ 4 * (4 * (D + 3 / 10 * (π + D) ^ 2)
          + 3 / 10 * (π' + 4 * (D + 3 / 10 * (π + D) ^ 2)) ^ 2) := by
    intro i' hi1' hi2' g hg1 hg2
    have h2g : (0:ℝ) ≤ 2 ^ g := by positivity
    have hg4 : (2:ℝ) ^ g ≤ 4 := by
      interval_cases g <;> norm_num
    have hb := base4 i' hi1' hi2'
    have hp := hπ' i' hi1' hi2'
    have g4 := grow4 h N M (2 ^ i' * t) (2 ^ m * t)
      (Q := π' + 4 * (D + 3 / 10 * (π + D) ^ 2)) (by linarith) hQ' g
    have m1 : (2:ℝ) ^ g * (F N M (2 ^ i' * t) (2 * (2 ^ m * t))
          - Fv N M (2 ^ i' * t) (2 * (2 ^ m * t))
          + 3 / 10 * (π' + 4 * (D + 3 / 10 * (π + D) ^ 2)) ^ 2)
        ≤ 2 ^ g * (4 * (D + 3 / 10 * (π + D) ^ 2)
          + 3 / 10 * (π' + 4 * (D + 3 / 10 * (π + D) ^ 2)) ^ 2) :=
      mul_le_mul_of_nonneg_left (by linarith) h2g
    have m2 : (2:ℝ) ^ g * (4 * (D + 3 / 10 * (π + D) ^ 2)
          + 3 / 10 * (π' + 4 * (D + 3 / 10 * (π + D) ^ 2)) ^ 2)
        ≤ 4 * (4 * (D + 3 / 10 * (π + D) ^ 2)
          + 3 / 10 * (π' + 4 * (D + 3 / 10 * (π + D) ^ 2)) ^ 2) :=
      mul_le_mul_of_nonneg_right hg4 (by linarith)
    linarith
  -- all pairs of the new grid
  rcases (show j ≤ m + 1 ∨ j = m + 2 ∨ j = m + 3 by omega) with hjold | hjnew | hjnew
  · rcases (show i ≤ m + 1 ∨ i = m + 2 ∨ i = m + 3 by omega) with hiold | hinew | hinew
    · have a := hD i j hi1 hiold hj1 hjold
      linarith
    · subst hinew
      have s := step3 j hj1 hjold 1 (le_refl 1) (by norm_num)
      rw [e1] at s
      linarith
    · subst hinew
      have s := step3 j hj1 hjold 2 (by norm_num) (le_refl 2)
      rw [e2] at s
      linarith
  · subst hjnew
    have s := step4 i hi1 hi2 1 (le_refl 1) (by norm_num)
    rw [e1] at s
    linarith
  · subst hjnew
    have s := step4 i hi1 hi2 2 (by norm_num) (le_refl 2)
    rw [e2] at s
    linarith

/-- The induction over the scales on the whole grid of widths: `n (k+1) = 2 n k`, and at the scale
`k` the widths are `2^i * t` with `1 ≤ i ≤ 2k + 6`. If the cost of the plane is at most `1/200` at
all these widths, and the two transverse costs named are at most `R k ^ 2`, then `rho ≤ R k` at
the scale `k` for all pairs of these widths. -/
theorem all_widths (h : Hyp F Fv rho) (n : ℕ → ℕ) (t : ℕ)
    (hn : ∀ k, n (k + 1) = 2 * n k)
    (hκ : ∀ k i j, 1 ≤ i → i ≤ 2 * k + 6 → 1 ≤ j → j ≤ 2 * k + 6 →
      p1 F (n k) (2 * n k) (2 ^ i * t) (2 ^ j * t) ≤ 1 / 200)
    (hπ : ∀ k j, 1 ≤ j → j ≤ 2 * k + 6 →
      p3 F (n (k + 1)) (2 * n (k + 1)) (2 ^ (2 * k + 5) * t) (2 ^ j * t) ≤ R k ^ 2)
    (hπ' : ∀ k i, 1 ≤ i → i ≤ 2 * k + 8 →
      p4 F (n (k + 1)) (2 * n (k + 1)) (2 ^ i * t) (2 ^ (2 * k + 5) * t) ≤ R k ^ 2) :
    ∀ k i j, 1 ≤ i → i ≤ 2 * k + 6 → 1 ≤ j → j ≤ 2 * k + 6 →
      rho (n k) (2 * n k) (2 ^ i * t) (2 ^ j * t) ≤ R k := by
  intro k
  induction k with
  | zero =>
    intro i j hi1 hi2 hj1 hj2
    rw [R_zero]
    exact h.base (n 0) _ _ (hκ 0 i j hi1 hi2 hj1 hj2)
  | succ k ih =>
    intro i j hi1 hi2 hj1 hj2
    have hr0 := R_pos k
    have hr1 := R_le k
    have hx0 : 0 ≤ R k ^ 2 := sq_nonneg _
    have hx : R k ^ 2 ≤ 1 / 90000 := by
      have a1 := sq_le_sq_of_le hr0.le hr1
      have e : ((1:ℝ) / 300) ^ 2 = 1 / 90000 := by norm_num
      rw [e] at a1
      exact a1
    have hx2 : (R k ^ 2) ^ 2 ≤ R k ^ 2 / 90000 := by
      nlinarith [mul_nonneg hx0 (sub_nonneg.mpr hx)]
    have plane : ∀ i' j', 1 ≤ i' → i' ≤ 2 * k + 6 → 1 ≤ j' → j' ≤ 2 * k + 6 →
        rho (n (k + 1)) (2 * n (k + 1)) (2 ^ i' * t) (2 ^ j' * t)
          ≤ 102 / 100 * (R k ^ 2) ^ 2 := by
      intro i' j' hi1' hi2' hj1' hj2'
      rw [hn k]
      have h1 := h.plane (n k) (2 ^ i' * t) (2 ^ j' * t) (hκ k i' j' hi1' hi2' hj1' hj2')
      have h2 := ih i' j' hi1' hi2' hj1' hj2'
      have h3 := h.rho_nonneg (n k) (2 * n k) (2 ^ i' * t) (2 ^ j' * t)
      have h4 := sq_le_sq_of_le h3 h2
      have h5 := sq_le_sq_of_le (sq_nonneg _) h4
      have e : rho (n k) (2 * n k) (2 ^ i' * t) (2 ^ j' * t) ^ 4
          = (rho (n k) (2 * n k) (2 ^ i' * t) (2 ^ j' * t) ^ 2) ^ 2 := by ring
      rw [e] at h1
      linarith
    have dbound : ∀ i' j', 1 ≤ i' → i' ≤ 2 * k + 5 + 1 → 1 ≤ j' → j' ≤ 2 * k + 5 + 1 →
        F (n (k + 1)) (2 * n (k + 1)) (2 ^ i' * t) (2 ^ j' * t)
          - Fv (n (k + 1)) (2 * n (k + 1)) (2 ^ i' * t) (2 ^ j' * t)
          ≤ 20502 / 10000 * (R k ^ 2) ^ 2 := by
      intro i' j' hi1' hi2' hj1' hj2'
      have h1 := plane i' j' hi1' (by omega) hj1' (by omega)
      have h2 := h.le_rho (n (k + 1)) (2 * n (k + 1)) (2 ^ i' * t) (2 ^ j' * t)
        (by linarith)
      linarith
    obtain ⟨hQ, hQ', hfin⟩ := closing (x := R k ^ 2) (D := 20502 / 10000 * (R k ^ 2) ^ 2)
      (Q := R k ^ 2 + 20502 / 10000 * (R k ^ 2) ^ 2)
      (Q' := R k ^ 2 + 4 * (20502 / 10000 * (R k ^ 2) ^ 2
        + 3 / 10 * (R k ^ 2 + 20502 / 10000 * (R k ^ 2) ^ 2) ^ 2))
      hx0 hx rfl rfl rfl
    have gs := grid_step h (n (k + 1)) (2 * n (k + 1)) t (2 * k + 5)
      (D := 20502 / 10000 * (R k ^ 2) ^ 2) (π := R k ^ 2) (π' := R k ^ 2)
      dbound
      (fun j' a1 a2 => hπ k j' a1 (by omega))
      (fun i' a1 a2 => hπ' k i' a1 (by omega))
      hQ hQ' i j hi1 (by omega) hj1 (by omega)
    have hr := h.rho_le (n (k + 1)) (2 * n (k + 1)) (2 ^ i * t) (2 ^ j * t)
    rw [R_succ]
    have e4 : (R k ^ 2) ^ 2 = R k ^ 4 := by ring
    linarith

end YMR118

#print axioms YMR118.transverse_growth
#print axioms YMR118.two_step
#print axioms YMR118.closing
#print axioms YMR118.wide_induction
#print axioms YMR118.grid_step
#print axioms YMR118.all_widths
