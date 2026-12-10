import Mathlib.Basic.Real.Basic
import Mathlib.Tactic

/-!
# YM-R112: under the seed, the cost of the short side is small at all transverse widths

Abstract real analysis about an arbitrary function `F : ℕ → ℕ → ℕ → ℕ → ℝ` of four side lengths.
No lattice object and no physical quantity is formalized. The intended reading is
`F x1 x2 x3 x4 = log Z(x1, x2, x3, x4)` for the partition function of a periodic box.

`p1 F a b c d = 2 F(a,b,c,d) - F(2a,b,c,d)` is the cost of doubling the first side. The hypotheses
(`Hyp`) are stated for the first side only, together with the invariance of `F` under the exchange
of the first side with each of the others:

* `nonneg`: the cost is nonnegative;
* `mono`: the cost does not increase when its own side is doubled;
* `sharp`: if the cost is at most `1/9`, the cost after doubling its own side is at most `29/50`
  times its square.

For `F = log Tr T^a` with `T` nonnegative, nonzero and trace class these are, respectively,
`YMFormal.doubling_cost_nonneg`, the convexity of `a ↦ log Tr T^a`, and
`YMFormal.doubling_cost_sharp`. That the Wilson partition function has this form in every direction
and is invariant under permutations of the sides is a paper lemma and is NOT formalized here.

The hypotheses are stated for all natural numbers, zero included. This is no restriction: a
function given for positive sides, extended by zero to boxes with a side of length zero, has cost
zero on those boxes and satisfies every hypothesis there.

Main statements, for a seed `p1 F t (2t) (2t) (2t) ≤ κ ≤ 1/80`, a scale `n = 2^k t` and transverse
sides `2^c3 t`, `2^c4 t` with `c3, c4 ≥ 1`:

* `frozen_recurrence`: with each transverse side equal to `2n` or to its final length, whichever
  is smaller, the cost is at most `(40 κ)^(2^k) / 40`;
* `seed_all_widths`: at the final transverse sides the cost is at most
  `wfac k c3 * wfac k c4 * ((40 κ)^(2^k) / 40)`, where `wfac k c` is `1` if the side is at most
  `2n` and `side / n - 1` otherwise.
-/

namespace YMR112W

/-- Cost of doubling the first side. -/
def p1 (F : ℕ → ℕ → ℕ → ℕ → ℝ) (a b c d : ℕ) : ℝ := 2 * F a b c d - F (2 * a) b c d

/-- Cost of doubling the second side. -/
def p2 (F : ℕ → ℕ → ℕ → ℕ → ℝ) (a b c d : ℕ) : ℝ := 2 * F a b c d - F a (2 * b) c d

/-- Cost of doubling the third side. -/
def p3 (F : ℕ → ℕ → ℕ → ℕ → ℝ) (a b c d : ℕ) : ℝ := 2 * F a b c d - F a b (2 * c) d

/-- Cost of doubling the fourth side. -/
def p4 (F : ℕ → ℕ → ℕ → ℕ → ℝ) (a b c d : ℕ) : ℝ := 2 * F a b c d - F a b c (2 * d)

/-- The exchange identity for the first and the second side. -/
theorem exchange12 (F : ℕ → ℕ → ℕ → ℕ → ℝ) (a b c d : ℕ) :
    p1 F a (2 * b) c d = 2 * p1 F a b c d - 2 * p2 F a b c d + p2 F (2 * a) b c d := by
  unfold p1 p2; ring

/-- The exchange identity for the first and the third side. -/
theorem exchange13 (F : ℕ → ℕ → ℕ → ℕ → ℝ) (a b c d : ℕ) :
    p1 F a b (2 * c) d = 2 * p1 F a b c d - 2 * p3 F a b c d + p3 F (2 * a) b c d := by
  unfold p1 p3; ring

/-- The exchange identity for the first and the fourth side. -/
theorem exchange14 (F : ℕ → ℕ → ℕ → ℕ → ℝ) (a b c d : ℕ) :
    p1 F a b c (2 * d) = 2 * p1 F a b c d - 2 * p4 F a b c d + p4 F (2 * a) b c d := by
  unfold p1 p4; ring

/-- The hypotheses: symmetry, and three properties of the cost of the first side. -/
structure Hyp (F : ℕ → ℕ → ℕ → ℕ → ℝ) : Prop where
  symm12 : ∀ a b c d, F a b c d = F b a c d
  symm13 : ∀ a b c d, F a b c d = F c b a d
  symm14 : ∀ a b c d, F a b c d = F d b c a
  nonneg : ∀ a b c d, 0 ≤ p1 F a b c d
  mono : ∀ a b c d, p1 F (2 * a) b c d ≤ p1 F a b c d
  sharp : ∀ a b c d, p1 F a b c d ≤ 1 / 9 →
    p1 F (2 * a) b c d ≤ 29 / 50 * p1 F a b c d ^ 2

variable {F : ℕ → ℕ → ℕ → ℕ → ℝ}

/-- The cost of the second side is the cost of the first side of the mirrored box. -/
theorem p2_eq (h : Hyp F) (a b c d : ℕ) : p2 F a b c d = p1 F b a c d := by
  unfold p2 p1
  rw [h.symm12 a b c d, h.symm12 a (2 * b) c d]

/-- The cost of the third side is the cost of the first side of the mirrored box. -/
theorem p3_eq (h : Hyp F) (a b c d : ℕ) : p3 F a b c d = p1 F c b a d := by
  unfold p3 p1
  rw [h.symm13 a b c d, h.symm13 a b (2 * c) d]

/-- The cost of the fourth side is the cost of the first side of the mirrored box. -/
theorem p4_eq (h : Hyp F) (a b c d : ℕ) : p4 F a b c d = p1 F d b c a := by
  unfold p4 p1
  rw [h.symm14 a b c d, h.symm14 a b c (2 * d)]

/-- Monotonicity of the cost in its own side, iterated. -/
theorem mono_iter (h : Hyp F) (a b c d k : ℕ) : p1 F (2 ^ k * a) b c d ≤ p1 F a b c d := by
  induction k with
  | zero => simp
  | succ k ih =>
    have e : 2 ^ (k + 1) * a = 2 * (2 ^ k * a) := by ring
    rw [e]
    exact (h.mono (2 ^ k * a) b c d).trans ih

/-! ### Growth of the cost with a transverse side (Lemma 1 of the note, one side at a time) -/

/-- Growth in the third side, at arbitrary second and fourth sides. -/
theorem grow3 (h : Hyp F) (n b d a : ℕ) :
    p1 F n b (2 ^ (a + 1) * n) d ≤ (2 ^ (a + 1) - 1) * p1 F n b (2 * n) d := by
  induction a with
  | zero => norm_num
  | succ a ih =>
    have e : 2 ^ (a + 1 + 1) * n = 2 * (2 ^ (a + 1) * n) := by ring
    rw [e, exchange13 F n b (2 ^ (a + 1) * n) d]
    have hn : 0 ≤ p3 F n b (2 ^ (a + 1) * n) d := by
      rw [p3_eq h]; exact h.nonneg _ _ _ _
    have hm : p3 F (2 * n) b (2 ^ (a + 1) * n) d ≤ p1 F n b (2 * n) d := by
      rw [p3_eq h]
      exact mono_iter h n b (2 * n) d (a + 1)
    have hpow : (2 : ℝ) ^ (a + 1 + 1) = 2 * 2 ^ (a + 1) := by ring
    rw [hpow]
    nlinarith [ih, hn, hm]

/-- Growth in the fourth side, at arbitrary second and third sides. -/
theorem grow4 (h : Hyp F) (n b c a : ℕ) :
    p1 F n b c (2 ^ (a + 1) * n) ≤ (2 ^ (a + 1) - 1) * p1 F n b c (2 * n) := by
  induction a with
  | zero => norm_num
  | succ a ih =>
    have e : 2 ^ (a + 1 + 1) * n = 2 * (2 ^ (a + 1) * n) := by ring
    rw [e, exchange14 F n b c (2 ^ (a + 1) * n)]
    have hn : 0 ≤ p4 F n b c (2 ^ (a + 1) * n) := by
      rw [p4_eq h]; exact h.nonneg _ _ _ _
    have hm : p4 F (2 * n) b c (2 ^ (a + 1) * n) ≤ p1 F n b c (2 * n) := by
      rw [p4_eq h]
      exact mono_iter h n b c (2 * n) (a + 1)
    have hpow : (2 : ℝ) ^ (a + 1 + 1) = 2 * 2 ^ (a + 1) := by ring
    rw [hpow]
    nlinarith [ih, hn, hm]

/-! ### Enlarging one side from `2n` to `4n` while the first side has length `n`

The box with the first side `2n` and the enlarged side still `2n` is invariant under the exchange
of the two sides, so the cost that the exchange identity leaves over is the cost of the first side
after one doubling of its own side, and `sharp` bounds it by the square of the cost before. -/

/-- Enlarging the second side. -/
theorem enlarge2 (h : Hyp F) (n c d : ℕ) (hs : p1 F n (2 * n) c d ≤ 1 / 9) :
    p1 F n (2 * (2 * n)) c d ≤ 2 * p1 F n (2 * n) c d + 29 / 50 * p1 F n (2 * n) c d ^ 2 := by
  rw [exchange12 F n (2 * n) c d]
  have h1 : 0 ≤ p2 F n (2 * n) c d := by
    rw [p2_eq h]; exact h.nonneg _ _ _ _
  have h2 : p2 F (2 * n) (2 * n) c d = p1 F (2 * n) (2 * n) c d := p2_eq h _ _ _ _
  have h3 := h.sharp n (2 * n) c d hs
  rw [h2]
  linarith

/-- Enlarging the third side. -/
theorem enlarge3 (h : Hyp F) (n b d : ℕ) (hs : p1 F n b (2 * n) d ≤ 1 / 9) :
    p1 F n b (2 * (2 * n)) d ≤ 2 * p1 F n b (2 * n) d + 29 / 50 * p1 F n b (2 * n) d ^ 2 := by
  rw [exchange13 F n b (2 * n) d]
  have h1 : 0 ≤ p3 F n b (2 * n) d := by
    rw [p3_eq h]; exact h.nonneg _ _ _ _
  have h2 : p3 F (2 * n) b (2 * n) d = p1 F (2 * n) b (2 * n) d := p3_eq h _ _ _ _
  have h3 := h.sharp n b (2 * n) d hs
  rw [h2]
  linarith

/-- Enlarging the fourth side. -/
theorem enlarge4 (h : Hyp F) (n b c : ℕ) (hs : p1 F n b c (2 * n) ≤ 1 / 9) :
    p1 F n b c (2 * (2 * n)) ≤ 2 * p1 F n b c (2 * n) + 29 / 50 * p1 F n b c (2 * n) ^ 2 := by
  rw [exchange14 F n b c (2 * n)]
  have h1 : 0 ≤ p4 F n b c (2 * n) := by
    rw [p4_eq h]; exact h.nonneg _ _ _ _
  have h2 : p4 F (2 * n) b c (2 * n) = p1 F (2 * n) b c (2 * n) := p4_eq h _ _ _ _
  have h3 := h.sharp n b c (2 * n) hs
  rw [h2]
  linarith

/-- The arithmetic of one enlargement: from `P ≤ B E` to `2 P + (29/50) P² ≤ B' E`. -/
theorem phi_le {P E B B' : ℝ} (hP0 : 0 ≤ P) (hP : P ≤ B * E) (hE0 : 0 ≤ E) (hE : E ≤ 1 / 80)
    (hBB : 2 * B + 29 / 4000 * B ^ 2 ≤ B') :
    2 * P + 29 / 50 * P ^ 2 ≤ B' * E := by
  have h1 : P * P ≤ B * E * (B * E) := mul_le_mul hP hP hP0 (hP0.trans hP)
  have h2 : E * E ≤ 1 / 80 * E := mul_le_mul_of_nonneg_right hE hE0
  have h3 : B ^ 2 * (E * E) ≤ B ^ 2 * (1 / 80 * E) := mul_le_mul_of_nonneg_left h2 (sq_nonneg B)
  have h4 : (2 * B + 29 / 4000 * B ^ 2) * E ≤ B' * E := mul_le_mul_of_nonneg_right hBB hE0
  nlinarith [h1, h3, h4, hP]

/-- **One step of the recurrence, with transverse sides enlarged or held fixed.** The box at scale
`n` is `(n, 2n, e3, e4)`. Each transverse side either keeps its length or has length `2n` and is
doubled. If the cost of the first side is at most `E ≤ 1/80`, then on the box
`(2n, 4n, e3', e4')` it is at most `40 E²`. -/
theorem recurrence_step (h : Hyp F) {E : ℝ} (hE : E ≤ 1 / 80) (n e3 e4 e3' e4' : ℕ)
    (h3 : e3' = e3 ∨ (e3 = 2 * n ∧ e3' = 2 * (2 * n)))
    (h4 : e4' = e4 ∨ (e4 = 2 * n ∧ e4' = 2 * (2 * n)))
    (hP : p1 F n (2 * n) e3 e4 ≤ E) :
    p1 F (2 * n) (2 * (2 * n)) e3' e4' ≤ 40 * E ^ 2 := by
  have hA0 : 0 ≤ p1 F n (2 * n) e3 e4 := h.nonneg _ _ _ _
  have hE0 : 0 ≤ E := hA0.trans hP
  have sA : p1 F n (2 * (2 * n)) e3 e4 ≤ 201 / 100 * E :=
    (enlarge2 h n e3 e4 (by linarith)).trans
      (phi_le (B := 1) hA0 (by linarith) hE0 hE (by norm_num))
  have sB : p1 F n (2 * (2 * n)) e3' e4 ≤ 405 / 100 * E := by
    rcases h3 with h3 | ⟨h3a, h3b⟩
    · rw [h3]; linarith
    · subst h3a
      rw [h3b]
      exact (enlarge3 h n (2 * (2 * n)) e4 (by linarith)).trans
        (phi_le (B := 201 / 100) (h.nonneg _ _ _ _) sA hE0 hE (by norm_num))
  have sC : p1 F n (2 * (2 * n)) e3' e4' ≤ 822 / 100 * E := by
    rcases h4 with h4 | ⟨h4a, h4b⟩
    · rw [h4]; linarith
    · subst h4a
      rw [h4b]
      exact (enlarge4 h n (2 * (2 * n)) e3' (by linarith)).trans
        (phi_le (B := 405 / 100) (h.nonneg _ _ _ _) sB hE0 hE (by norm_num))
  have hC0 : 0 ≤ p1 F n (2 * (2 * n)) e3' e4' := h.nonneg _ _ _ _
  have hfin := h.sharp n (2 * (2 * n)) e3' e4' (by linarith)
  have hsq : p1 F n (2 * (2 * n)) e3' e4' * p1 F n (2 * (2 * n)) e3' e4'
      ≤ 822 / 100 * E * (822 / 100 * E) := mul_le_mul sC sC hC0 (by linarith)
  nlinarith [hfin, hsq, sq_nonneg E]

/-! ### The recurrence along the scales, with transverse sides that stop growing -/

/-- The transverse side at scale `n = 2^k t` for a final side `2^c t`: the final side if it is at
most `2n`, and `2n` otherwise. -/
def width (t k c : ℕ) : ℕ := if c ≤ k + 1 then 2 ^ c * t else 2 * (2 ^ k * t)

theorem width_zero (t c : ℕ) (hc : 1 ≤ c) : width t 0 c = 2 * t := by
  unfold width
  by_cases h1 : c ≤ 0 + 1
  · have hc1 : c = 1 := by omega
    rw [ite_eq_left h1, hc1]; ring
  · rw [ite_eq_right h1]; ring

theorem width_step (t k c : ℕ) :
    width t (k + 1) c = width t k c ∨
      (width t k c = 2 * (2 ^ k * t) ∧ width t (k + 1) c = 2 * (2 * (2 ^ k * t))) := by
  unfold width
  by_cases h1 : c ≤ k + 1
  · left
    rw [ite_eq_left h1, ite_eq_left (by omega : c ≤ k + 1 + 1)]
  · right
    refine ⟨by rw [ite_eq_right h1], ?_⟩
    by_cases h2 : c ≤ k + 1 + 1
    · have hc : c = k + 2 := by omega
      rw [ite_eq_left h2, hc]; ring
    · rw [ite_eq_right h2]; ring

theorem eps_succ (θ : ℝ) (k : ℕ) : θ ^ (2 ^ (k + 1)) / 40 = 40 * (θ ^ (2 ^ k) / 40) ^ 2 := by
  have e : (2 : ℕ) ^ (k + 1) = 2 ^ k * 2 := pow_succ 2 k
  rw [e, pow_mul]
  ring

theorem eps_small {E : ℝ} (h0 : 0 ≤ E) (h1 : E ≤ 1 / 80) : 40 * E ^ 2 ≤ 1 / 80 := by
  have hsq : E * E ≤ 1 / 80 * (1 / 80) := mul_le_mul h1 h1 h0 (by norm_num)
  nlinarith [hsq]

/-- **The recurrence with transverse sides held fixed once they reach their final length.** -/
theorem frozen_recurrence (h : Hyp F) (t c3 c4 : ℕ) (h3 : 1 ≤ c3) (h4 : 1 ≤ c4) {κ : ℝ}
    (hκ : κ ≤ 1 / 80) (seed : p1 F t (2 * t) (2 * t) (2 * t) ≤ κ) (k : ℕ) :
    p1 F (2 ^ k * t) (2 * (2 ^ k * t)) (width t k c3) (width t k c4) ≤ (40 * κ) ^ (2 ^ k) / 40 ∧
      (40 * κ) ^ (2 ^ k) / 40 ≤ 1 / 80 := by
  induction k with
  | zero =>
    have e0 : 2 ^ 0 * t = t := by ring
    have er : (40 * κ) ^ (2 ^ 0) / 40 = κ := by
      rw [pow_zero, pow_one]; ring
    rw [e0, width_zero t c3 h3, width_zero t c4 h4, er]
    exact ⟨seed, hκ⟩
  | succ k ih =>
    obtain ⟨ih1, ih2⟩ := ih
    have hE0 : 0 ≤ (40 * κ) ^ (2 ^ k) / 40 := (h.nonneg _ _ _ _).trans ih1
    have en : 2 ^ (k + 1) * t = 2 * (2 ^ k * t) := by ring
    rw [en, eps_succ]
    exact ⟨recurrence_step h ih2 (2 ^ k * t) (width t k c3) (width t k c4)
      (width t (k + 1) c3) (width t (k + 1) c4) (width_step t k c3) (width_step t k c4) ih1,
      eps_small hE0 ih2⟩

/-! ### All transverse widths -/

/-- The factor by which the bound grows when a transverse side `2^c t` exceeds `2n`, `n = 2^k t`:
`side / n - 1`; and `1` when the side is at most `2n`. -/
def wfac (k c : ℕ) : ℝ := if c ≤ k + 1 then 1 else 2 ^ (c - k) - 1

theorem wfac_nonneg (k c : ℕ) : 0 ≤ wfac k c := by
  unfold wfac
  by_cases h1 : c ≤ k + 1
  · rw [ite_eq_left h1]; norm_num
  · rw [ite_eq_right h1]
    have hone : (1 : ℝ) ≤ 2 ^ (c - k) := by exact_mod_cast Nat.one_le_two_pow
    linarith

/-- From the transverse side of the recurrence to the final third side. -/
theorem widen3 (h : Hyp F) (t k c b d : ℕ) :
    p1 F (2 ^ k * t) b (2 ^ c * t) d ≤ wfac k c * p1 F (2 ^ k * t) b (width t k c) d := by
  by_cases h1 : c ≤ k + 1
  · have e : wfac k c * p1 F (2 ^ k * t) b (width t k c) d = p1 F (2 ^ k * t) b (2 ^ c * t) d := by
      unfold wfac width
      rw [ite_eq_left h1, ite_eq_left h1, one_mul]
    exact le_of_eq e.symm
  · obtain ⟨a, ha⟩ : ∃ a, c = k + (a + 1) := ⟨c - k - 1, by omega⟩
    subst ha
    have ew : width t k (k + (a + 1)) = 2 * (2 ^ k * t) := by
      unfold width
      rw [ite_eq_right h1]
    have ef : wfac k (k + (a + 1)) = 2 ^ (a + 1) - 1 := by
      unfold wfac
      rw [ite_eq_right h1]
      have e2 : k + (a + 1) - k = a + 1 := by omega
      rw [e2]
    have e1 : 2 ^ (k + (a + 1)) * t = 2 ^ (a + 1) * (2 ^ k * t) := by ring
    rw [ew, ef, e1]
    exact grow3 h (2 ^ k * t) b d a

/-- From the transverse side of the recurrence to the final fourth side. -/
theorem widen4 (h : Hyp F) (t k c b c' : ℕ) :
    p1 F (2 ^ k * t) b c' (2 ^ c * t) ≤ wfac k c * p1 F (2 ^ k * t) b c' (width t k c) := by
  by_cases h1 : c ≤ k + 1
  · have e : wfac k c * p1 F (2 ^ k * t) b c' (width t k c)
        = p1 F (2 ^ k * t) b c' (2 ^ c * t) := by
      unfold wfac width
      rw [ite_eq_left h1, ite_eq_left h1, one_mul]
    exact le_of_eq e.symm
  · obtain ⟨a, ha⟩ : ∃ a, c = k + (a + 1) := ⟨c - k - 1, by omega⟩
    subst ha
    have ew : width t k (k + (a + 1)) = 2 * (2 ^ k * t) := by
      unfold width
      rw [ite_eq_right h1]
    have ef : wfac k (k + (a + 1)) = 2 ^ (a + 1) - 1 := by
      unfold wfac
      rw [ite_eq_right h1]
      have e2 : k + (a + 1) - k = a + 1 := by omega
      rw [e2]
    have e1 : 2 ^ (k + (a + 1)) * t = 2 ^ (a + 1) * (2 ^ k * t) := by ring
    rw [ew, ef, e1]
    exact grow4 h (2 ^ k * t) b c' a

/-- **Under the seed, the cost of the short side at every scale and at all transverse widths.**
With `n = 2^k t` and transverse sides `2^c3 t`, `2^c4 t` (`c3, c4 ≥ 1`), the cost of doubling the
first side of the box `(n, 2n, 2^c3 t, 2^c4 t)` is at most the product of the two width factors
and `(40 κ)^(2^k) / 40`. -/
theorem seed_all_widths (h : Hyp F) (t c3 c4 : ℕ) (h3 : 1 ≤ c3) (h4 : 1 ≤ c4) {κ : ℝ}
    (hκ : κ ≤ 1 / 80) (seed : p1 F t (2 * t) (2 * t) (2 * t) ≤ κ) (k : ℕ) :
    p1 F (2 ^ k * t) (2 * (2 ^ k * t)) (2 ^ c3 * t) (2 ^ c4 * t)
      ≤ wfac k c3 * wfac k c4 * ((40 * κ) ^ (2 ^ k) / 40) := by
  obtain ⟨hrec, _⟩ := frozen_recurrence h t c3 c4 h3 h4 hκ seed k
  have w3 := widen3 h t k c3 (2 * (2 ^ k * t)) (2 ^ c4 * t)
  have w4 := widen4 h t k c4 (2 * (2 ^ k * t)) (width t k c3)
  have f3 : 0 ≤ wfac k c3 := wfac_nonneg k c3
  have f4 : 0 ≤ wfac k c4 := wfac_nonneg k c4
  calc p1 F (2 ^ k * t) (2 * (2 ^ k * t)) (2 ^ c3 * t) (2 ^ c4 * t)
      ≤ wfac k c3 * p1 F (2 ^ k * t) (2 * (2 ^ k * t)) (width t k c3) (2 ^ c4 * t) := w3
    _ ≤ wfac k c3 *
          (wfac k c4 * p1 F (2 ^ k * t) (2 * (2 ^ k * t)) (width t k c3) (width t k c4)) :=
        mul_le_mul_of_nonneg_left w4 f3
    _ ≤ wfac k c3 * (wfac k c4 * ((40 * κ) ^ (2 ^ k) / 40)) :=
        mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left hrec f4) f3
    _ = wfac k c3 * wfac k c4 * ((40 * κ) ^ (2 ^ k) / 40) := by ring

/-- The form used with the tube theorem of YM-R107b: if the bound is at most `1/19`, so is the
cost of the box `(n, 2n, 2^c3 t, 2^c4 t)`. -/
theorem tube_seed_all (h : Hyp F) (t c3 c4 : ℕ) (h3 : 1 ≤ c3) (h4 : 1 ≤ c4) {κ : ℝ}
    (hκ : κ ≤ 1 / 80) (seed : p1 F t (2 * t) (2 * t) (2 * t) ≤ κ) (k : ℕ)
    (hsmall : wfac k c3 * wfac k c4 * ((40 * κ) ^ (2 ^ k) / 40) ≤ 1 / 19) :
    p1 F (2 ^ k * t) (2 * (2 ^ k * t)) (2 ^ c3 * t) (2 ^ c4 * t) ≤ 1 / 19 :=
  (seed_all_widths h t c3 c4 h3 h4 hκ seed k).trans hsmall

end YMR112W

#print axioms YMR112W.recurrence_step
#print axioms YMR112W.frozen_recurrence
#print axioms YMR112W.seed_all_widths
#print axioms YMR112W.tube_seed_all
