import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Analysis.SpecialFunctions.Exponential
import Mathlib.Analysis.Complex.Exponential
/-!
# YM-R110x: the volume bill in units of the spacing is a power of the logarithm of the bar

`bill` is the expression of `YM.RG.Supply.Bar.bill` (`YM/Price/Length.lean`): the number of sites that a
block step asks for at logarithmic scale s, when the coupling at the last scale is Y and grows with slope b.
A lattice with period P has P e^s sites per side at this scale.  So P only has to exceed bill/e^s.
-/
set_option autoImplicit false
noncomputable section
namespace YMR110x
open Real

/-- The expression of `Bar.bill`: S = shells, g = growth, N = a fixed number of sites, r = log of the block. -/
def bill (Y b r : ℝ) (S g N : ℕ) (s : ℝ) : ℕ :=
  S * (1 + ⌈Real.log (Y + b * s) ^ 2⌉₊ + ⌈Real.log (Y + b * (s + r)) ^ 2⌉₊) ^ g
    + 100 * (⌈Real.log (Y + b * s) ^ 2⌉₊ + 1) + N

/-- The constant: it does not depend on Y. -/
def billConst (b r : ℝ) (S g N : ℕ) : ℝ :=
  S * (5 * (1 + b + b * r) ^ 2) ^ g * ((2 * g).factorial * exp 1)
    + 300 * (1 + b + b * r) ^ 2 * (2 * exp 1) + N

lemma one_add_pow_le (m : ℕ) {s : ℝ} (hs : 0 ≤ s) : (1 + s) ^ m ≤ m.factorial * exp 1 * exp s := by
  have h := Real.pow_div_factorial_le_exp (1 + s) (by linarith) m
  rw [div_le_iff₀ (by positivity)] at h
  rw [mul_assoc, ← Real.exp_add]
  linarith

lemma ceil_log_le {Y b r s : ℝ} (hY : exp 1 ≤ Y) (hb : 0 ≤ b) (hr : 0 ≤ r) (hs : 0 ≤ s) :
    (⌈Real.log (Y + b * (s + r)) ^ 2⌉₊ : ℝ) ≤ 2 * (Real.log Y * ((1 + b + b * r) * (1 + s))) ^ 2 := by
  have hY0 : 0 < Y := (exp_pos 1).trans_le hY
  have hY1 : 1 ≤ Y := (Real.one_le_exp zero_le_one).trans hY
  have hL : 1 ≤ Real.log Y := by
    have := Real.log_le_log (exp_pos 1) hY; rwa [Real.log_exp] at this
  have hz : 0 ≤ b * (s + r) := by positivity
  have h1 : 0 ≤ Real.log (Y + b * (s + r)) := Real.log_nonneg (by linarith)
  have h2 : Real.log (Y + b * (s + r)) ≤ Real.log Y * ((1 + b + b * r) * (1 + s)) := by
    calc Real.log (Y + b * (s + r))
        ≤ Real.log (Y * (1 + b * (s + r))) := by
          apply Real.log_le_log (by linarith)
          nlinarith
      _ = Real.log Y + Real.log (1 + b * (s + r)) := Real.log_mul hY0.ne' (by positivity)
      _ ≤ Real.log Y + b * (s + r) := by
          have := Real.log_le_sub_one_of_pos (show 0 < 1 + b * (s + r) by positivity)
          linarith
      _ ≤ Real.log Y * (1 + b * (s + r)) := by nlinarith
      _ ≤ Real.log Y * ((1 + b + b * r) * (1 + s)) := by
          apply mul_le_mul_of_nonneg_left _ (by linarith)
          nlinarith [mul_nonneg hb hs, mul_nonneg hb hr, mul_nonneg (mul_nonneg hb hr) hs]
  have h3 : 1 ≤ Real.log Y * ((1 + b + b * r) * (1 + s)) := by
    have e1 : 1 ≤ (1 + b + b * r) * (1 + s) := by
      nlinarith [mul_nonneg hb hs, mul_nonneg hb hr, mul_nonneg (mul_nonneg hb hr) hs]
    nlinarith
  have h4 : Real.log (Y + b * (s + r)) ^ 2 ≤ (Real.log Y * ((1 + b + b * r) * (1 + s))) ^ 2 :=
    pow_le_pow_left₀ h1 h2 2
  have h5 : 1 ≤ (Real.log Y * ((1 + b + b * r) * (1 + s))) ^ 2 := one_le_pow₀ h3
  have h6 := (Nat.ceil_lt_add_one (sq_nonneg (Real.log (Y + b * (s + r))))).le
  linarith

/-- In units of the spacing the bill is at most a constant times a power of log Y, at every scale. -/
theorem bill_le {Y b r : ℝ} (S g N : ℕ) {s : ℝ} (hY : exp 1 ≤ Y) (hb : 0 ≤ b) (hr : 0 ≤ r) (hs : 0 ≤ s) :
    (bill Y b r S g N s : ℝ) ≤ billConst b r S g N * Real.log Y ^ (2 * g + 2) * exp s := by
  set K := 1 + b + b * r with hK
  set L := Real.log Y with hLdef
  have hL : 1 ≤ L := by
    have := Real.log_le_log (exp_pos 1) hY; rwa [Real.log_exp] at this
  have hK1 : 1 ≤ K := by rw [hK]; nlinarith [mul_nonneg hb hr]
  have hX : 1 ≤ L * (K * (1 + s)) := by
    have : 1 ≤ K * (1 + s) := by nlinarith
    nlinarith
  set X := L * (K * (1 + s)) with hXdef
  have c2 : (⌈Real.log (Y + b * (s + r)) ^ 2⌉₊ : ℝ) ≤ 2 * X ^ 2 := ceil_log_le hY hb hr hs
  have c1 : (⌈Real.log (Y + b * s) ^ 2⌉₊ : ℝ) ≤ 2 * X ^ 2 := by
    have h := ceil_log_le (r := 0) hY hb le_rfl hs
    rw [add_zero, mul_zero, add_zero] at h
    refine h.trans ?_
    have : L * ((1 + b) * (1 + s)) ≤ X := by
      rw [hXdef]
      apply mul_le_mul_of_nonneg_left _ (by linarith)
      apply mul_le_mul_of_nonneg_right _ (by linarith)
      rw [hK]; nlinarith [mul_nonneg hb hr]
    have h0 : 0 ≤ L * ((1 + b) * (1 + s)) := by positivity
    nlinarith [pow_le_pow_left₀ h0 this 2]
  have hX2 : 1 ≤ X ^ 2 := one_le_pow₀ hX
  have e0 : (1 : ℝ) ≤ exp s := Real.one_le_exp hs
  have hLp : 1 ≤ L ^ (2 * g + 2) := one_le_pow₀ hL
  -- first part
  have p1 : ((1 : ℝ) + ⌈Real.log (Y + b * s) ^ 2⌉₊ + ⌈Real.log (Y + b * (s + r)) ^ 2⌉₊) ^ g
      ≤ (5 * K ^ 2) ^ g * ((2 * g).factorial * exp 1) * L ^ (2 * g + 2) * exp s := by
    calc _ ≤ (5 * X ^ 2) ^ g := pow_le_pow_left₀ (by positivity) (by linarith) g
      _ = (5 * K ^ 2) ^ g * L ^ (2 * g) * (1 + s) ^ (2 * g) := by
          rw [hXdef, pow_mul, pow_mul, ← mul_pow, ← mul_pow]; ring
      _ ≤ (5 * K ^ 2) ^ g * L ^ (2 * g + 2) * ((2 * g).factorial * exp 1 * exp s) := by
          apply mul_le_mul
          · apply mul_le_mul_of_nonneg_left _ (by positivity)
            exact pow_le_pow_right₀ hL (by omega)
          · exact one_add_pow_le _ hs
          · positivity
          · positivity
      _ = _ := by ring
  -- second part
  have p2 : 100 * ((⌈Real.log (Y + b * s) ^ 2⌉₊ : ℝ) + 1)
      ≤ 300 * K ^ 2 * (2 * exp 1) * L ^ (2 * g + 2) * exp s := by
    calc _ ≤ 300 * X ^ 2 := by linarith
      _ = 300 * K ^ 2 * L ^ 2 * (1 + s) ^ 2 := by rw [hXdef]; ring
      _ ≤ 300 * K ^ 2 * L ^ (2 * g + 2) * ((2 : ℕ).factorial * exp 1 * exp s) := by
          apply mul_le_mul
          · apply mul_le_mul_of_nonneg_left _ (by positivity)
            exact pow_le_pow_right₀ hL (by omega)
          · exact one_add_pow_le 2 hs
          · positivity
          · positivity
      _ = _ := by rw [Nat.factorial_two]; push_cast; ring
  have p3 : (N : ℝ) ≤ N * L ^ (2 * g + 2) * exp s := by
    have : (1 : ℝ) ≤ L ^ (2 * g + 2) * exp s := one_le_mul_of_one_le_of_one_le hLp e0
    calc (N : ℝ) = N * 1 := (mul_one _).symm
      _ ≤ N * (L ^ (2 * g + 2) * exp s) := mul_le_mul_of_nonneg_left this (Nat.cast_nonneg _)
      _ = _ := by ring
  unfold bill billConst
  push_cast
  rw [← hK]
  have p1' := mul_le_mul_of_nonneg_left p1 (Nat.cast_nonneg (α := ℝ) S)
  calc _ ≤ S * ((5 * K ^ 2) ^ g * ((2 * g).factorial * exp 1) * L ^ (2 * g + 2) * exp s)
        + 300 * K ^ 2 * (2 * exp 1) * L ^ (2 * g + 2) * exp s + N * L ^ (2 * g + 2) * exp s := by
        linarith
    _ = _ := by ring

lemma billConst_nonneg {b r : ℝ} (S g N : ℕ) (hb : 0 ≤ b) (hr : 0 ≤ r) : 0 ≤ billConst b r S g N := by
  unfold billConst; positivity

end YMR110x
#print axioms YMR110x.bill_le
