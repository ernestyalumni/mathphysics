import Mathlib.Basic.Real.Basic
import Mathlib.Tactic

/-!
# YM-R112: growth of the doubling cost with the transverse sides (abstract real analysis)

Everything in this file is a statement about an arbitrary function `F : ℕ → ℕ → ℕ → ℕ → ℝ` of four
side lengths. No lattice object and no physical quantity is formalized; the intended reading is
`F x1 x2 x3 x4 = log Z(x1, x2, x3, x4)` for the partition function of a periodic box.

`p1`, `p3`, `p4` are the costs of doubling the first, third and fourth side. The hypotheses
(`Hyp`) are: invariance of `F` under the exchange of the first side with the third and with the
fourth; nonnegative costs for the third and fourth sides; and monotonicity of those two costs in
their own side. For the Wilson partition function they follow from the trace structure in every
direction and from the hypercubic symmetry; those facts are paper lemmas and are NOT formalized
here.

Main statement (`cost_growth`): the cost of doubling the first side on the box
`(n, 2n, 2^(a+1) n, 2^(b+1) n)` is at most `(2^(a+1) - 1) (2^(b+1) - 1)` times the cost on the box
`(n, 2n, 2n, 2n)`.
-/

namespace YMR112

/-- Cost of doubling the first side. -/
def p1 (F : ℕ → ℕ → ℕ → ℕ → ℝ) (a b c d : ℕ) : ℝ := 2 * F a b c d - F (2 * a) b c d

/-- Cost of doubling the third side. -/
def p3 (F : ℕ → ℕ → ℕ → ℕ → ℝ) (a b c d : ℕ) : ℝ := 2 * F a b c d - F a b (2 * c) d

/-- Cost of doubling the fourth side. -/
def p4 (F : ℕ → ℕ → ℕ → ℕ → ℝ) (a b c d : ℕ) : ℝ := 2 * F a b c d - F a b c (2 * d)

/-- The hypotheses used by the growth lemma. -/
structure Hyp (F : ℕ → ℕ → ℕ → ℕ → ℝ) : Prop where
  symm13 : ∀ a b c d, F a b c d = F c b a d
  symm14 : ∀ a b c d, F a b c d = F d b c a
  nonneg3 : ∀ a b c d, 0 ≤ p3 F a b c d
  nonneg4 : ∀ a b c d, 0 ≤ p4 F a b c d
  mono3 : ∀ a b c d, p3 F a b (2 * c) d ≤ p3 F a b c d
  mono4 : ∀ a b c d, p4 F a b c (2 * d) ≤ p4 F a b c d

/-- The exchange identity for the first and the third side. -/
theorem exchange13 (F : ℕ → ℕ → ℕ → ℕ → ℝ) (a b c d : ℕ) :
    p1 F a b (2 * c) d = 2 * p1 F a b c d - 2 * p3 F a b c d + p3 F (2 * a) b c d := by
  unfold p1 p3; ring

/-- The exchange identity for the first and the fourth side. -/
theorem exchange14 (F : ℕ → ℕ → ℕ → ℕ → ℝ) (a b c d : ℕ) :
    p1 F a b c (2 * d) = 2 * p1 F a b c d - 2 * p4 F a b c d + p4 F (2 * a) b c d := by
  unfold p1 p4; ring

/-- Monotonicity of the third cost in its own side, iterated. -/
theorem mono3_iter {F : ℕ → ℕ → ℕ → ℕ → ℝ} (h : Hyp F) (a b c d k : ℕ) :
    p3 F a b (2 ^ k * c) d ≤ p3 F a b c d := by
  induction k with
  | zero => simp
  | succ k ih =>
    have e : 2 ^ (k + 1) * c = 2 * (2 ^ k * c) := by ring
    rw [e]
    exact (h.mono3 a b (2 ^ k * c) d).trans ih

/-- Monotonicity of the fourth cost in its own side, iterated. -/
theorem mono4_iter {F : ℕ → ℕ → ℕ → ℕ → ℝ} (h : Hyp F) (a b c d k : ℕ) :
    p4 F a b c (2 ^ k * d) ≤ p4 F a b c d := by
  induction k with
  | zero => simp
  | succ k ih =>
    have e : 2 ^ (k + 1) * d = 2 * (2 ^ k * d) := by ring
    rw [e]
    exact (h.mono4 a b c (2 ^ k * d)).trans ih

/-- Growth in the third side, at an arbitrary fourth side `d`. -/
theorem grow3 {F : ℕ → ℕ → ℕ → ℕ → ℝ} (h : Hyp F) (n d a : ℕ) :
    p1 F n (2 * n) (2 ^ (a + 1) * n) d ≤ (2 ^ (a + 1) - 1) * p1 F n (2 * n) (2 * n) d := by
  induction a with
  | zero => norm_num
  | succ a ih =>
    have e : 2 ^ (a + 1 + 1) * n = 2 * (2 ^ (a + 1) * n) := by ring
    rw [e, exchange13]
    have hn := h.nonneg3 n (2 * n) (2 ^ (a + 1) * n) d
    have hm := mono3_iter h (2 * n) (2 * n) n d (a + 1)
    have hp : p3 F (2 * n) (2 * n) n d = p1 F n (2 * n) (2 * n) d := by
      unfold p3 p1
      rw [h.symm13 (2 * n) (2 * n) n d]
    rw [hp] at hm
    have hpow : (2 : ℝ) ^ (a + 1 + 1) = 2 * 2 ^ (a + 1) := by ring
    rw [hpow]
    nlinarith [ih, hn, hm]

/-- Growth in the fourth side, the third side being `2n`. -/
theorem grow4 {F : ℕ → ℕ → ℕ → ℕ → ℝ} (h : Hyp F) (n b : ℕ) :
    p1 F n (2 * n) (2 * n) (2 ^ (b + 1) * n)
      ≤ (2 ^ (b + 1) - 1) * p1 F n (2 * n) (2 * n) (2 * n) := by
  induction b with
  | zero => norm_num
  | succ b ih =>
    have e : 2 ^ (b + 1 + 1) * n = 2 * (2 ^ (b + 1) * n) := by ring
    rw [e, exchange14]
    have hn := h.nonneg4 n (2 * n) (2 * n) (2 ^ (b + 1) * n)
    have hm := mono4_iter h (2 * n) (2 * n) (2 * n) n (b + 1)
    have hp : p4 F (2 * n) (2 * n) (2 * n) n = p1 F n (2 * n) (2 * n) (2 * n) := by
      unfold p4 p1
      rw [h.symm14 (2 * n) (2 * n) (2 * n) n]
    rw [hp] at hm
    have hpow : (2 : ℝ) ^ (b + 1 + 1) = 2 * 2 ^ (b + 1) := by ring
    rw [hpow]
    nlinarith [ih, hn, hm]

/-- **The growth lemma of YM-R112.** -/
theorem cost_growth {F : ℕ → ℕ → ℕ → ℕ → ℝ} (h : Hyp F) (n a b : ℕ) :
    p1 F n (2 * n) (2 ^ (a + 1) * n) (2 ^ (b + 1) * n)
      ≤ (2 ^ (a + 1) - 1) * (2 ^ (b + 1) - 1) * p1 F n (2 * n) (2 * n) (2 * n) := by
  have h3 := grow3 h n (2 ^ (b + 1) * n) a
  have h4 := grow4 h n b
  have hone : (1 : ℝ) ≤ 2 ^ (a + 1) := by exact_mod_cast Nat.one_le_two_pow
  have hpos : (0 : ℝ) ≤ 2 ^ (a + 1) - 1 := by linarith
  calc p1 F n (2 * n) (2 ^ (a + 1) * n) (2 ^ (b + 1) * n)
      ≤ (2 ^ (a + 1) - 1) * p1 F n (2 * n) (2 * n) (2 ^ (b + 1) * n) := h3
    _ ≤ (2 ^ (a + 1) - 1) * ((2 ^ (b + 1) - 1) * p1 F n (2 * n) (2 * n) (2 * n)) :=
        mul_le_mul_of_nonneg_left h4 hpos
    _ = (2 ^ (a + 1) - 1) * (2 ^ (b + 1) - 1) * p1 F n (2 * n) (2 * n) (2 * n) := by ring

/-- The form used in the note: if the cost on the cube is at most `κ` and
`(2^(a+1) - 1) (2^(b+1) - 1) κ ≤ 1/19`, the cost on the wide box is at most `1/19`. -/
theorem tube_seed {F : ℕ → ℕ → ℕ → ℕ → ℝ} (h : Hyp F) (n a b : ℕ) (κ : ℝ)
    (hκ : p1 F n (2 * n) (2 * n) (2 * n) ≤ κ)
    (hsmall : (2 ^ (a + 1) - 1) * (2 ^ (b + 1) - 1) * κ ≤ 1 / 19) :
    p1 F n (2 * n) (2 ^ (a + 1) * n) (2 ^ (b + 1) * n) ≤ 1 / 19 := by
  have hg := cost_growth h n a b
  have ha : (1 : ℝ) ≤ 2 ^ (a + 1) := by exact_mod_cast Nat.one_le_two_pow
  have hb : (1 : ℝ) ≤ 2 ^ (b + 1) := by exact_mod_cast Nat.one_le_two_pow
  have hcoef : (0 : ℝ) ≤ (2 ^ (a + 1) - 1) * (2 ^ (b + 1) - 1) :=
    mul_nonneg (by linarith) (by linarith)
  have := mul_le_mul_of_nonneg_left hκ hcoef
  linarith

end YMR112

#print axioms YMR112.cost_growth
#print axioms YMR112.tube_seed
