import Limits

set_option autoImplicit false
set_option maxHeartbeats 1400000

noncomputable section
namespace YMR165
open YMR134 Real Finset Filter
open scoped Topology

/-! Discrete convexity on positive times. All comparisons use the same
transverse geometry and the same coupling within one transfer sequence. -/

variable {f : ℕ → ℝ} {k m n p : ℕ}

def inc (f : ℕ → ℝ) (k : ℕ) := f (k+1) - f k

theorem cs_moment {ι : Type*} [Fintype ι] {w : ι → ℝ} (nn : ∀ i, 0 ≤ w i) (k : ℕ) :
    moment w (k+1) ^ 2 ≤ moment w k * moment w (k+2) := by
  let a := fun i => √(w i ^ k)
  let b := fun i => a i * w i
  have h : ∀ i, a i ^ 2 = w i ^ k := fun i => Real.sq_sqrt (pow_nonneg (nn i) _)
  have h1 : ∀ i, a i * b i = w i ^ (k+1) := by
    intro i
    unfold b
    rw [← mul_assoc, ← sq, h, pow_succ]
  have h2 : ∀ i, b i ^ 2 = w i ^ (k+2) := by
    intro i
    unfold b
    rw [mul_pow, h, pow_add]
  simpa only [h1, h2, h, moment] using Finset.sum_mul_sq_le_sq_mul_sq univ a b

theorem next_inc (M : MomentLimit f) (hk : 0 < k) :
    inc f k ≤ inc f (k+1) := by
  obtain ⟨d,w,nn,lim⟩ := M
  have h : exp (f (k+1)) ^ 2 ≤ exp (f k) * exp (f (k+2)) :=
    le_of_tendsto_of_tendsto ((lim (k+1) (by omega)).pow 2)
      ((lim k hk).mul (lim (k+2) (by omega)))
      (Eventually.of_forall fun j => cs_moment (nn j) k)
  rw [sq, ← Real.exp_add, ← Real.exp_add, Real.exp_le_exp] at h
  unfold inc
  linarith only [h]

theorem inc_mono (M : MomentLimit f) (hm : 0 < m) (hmn : m ≤ n) :
    inc f m ≤ inc f n := by
  induction n, hmn using Nat.le_induction with
  | base => exact le_rfl
  | succ n hn ih => exact ih.trans (next_inc M (hm.trans_le hn))

theorem cost_time (M : MomentLimit f) (hm : 0 < m) (hmn : m ≤ n) :
    cost f n ≤ cost f m := by
  induction n, hmn using Nat.le_induction with
  | base => exact le_rfl
  | succ n hn ih =>
    refine le_trans ?_ ih
    have h := inc_mono M (hm.trans_le hn) (show n ≤ 2*n by omega)
    have j := inc_mono M (hm.trans_le hn) (show n ≤ 2*n+1 by omega)
    unfold cost
    rw [show 2*(n+1) = 2*n+1+1 by omega]
    unfold inc at h j
    linarith only [h, j]

theorem even_ratio (M : MomentLimit f) (hm : 0 < m) (hmn : m ≤ n) :
    (m:ℝ) * f (2*n) ≤ (n:ℝ) * f (2*m) := by
  have hp : 0 < (m:ℝ) := by positivity
  rw [mul_comm, mul_comm (n:ℝ), ← div_le_div_iff₀ (by exact_mod_cast (hm.trans_le hmn) : (0:ℝ) < n) hp]
  induction n, hmn using Nat.le_induction with
  | base => exact le_rfl
  | succ n hn ih =>
    refine le_trans ?_ ih
    have np := hm.trans_le hn
    have nr : 0 < (n:ℝ) := by positivity
    have h := (M.rules classic).grow n np
    unfold dilation at h
    rw [div_le_div_iff₀ (by positivity) nr, Nat.cast_succ]
    field_simp at h
    linarith only [h]

lemma below (M : MomentLimit f) (hm : 0 < m) (hmn : m ≤ n) :
    ((n:ℝ)-m) * inc f m ≤ f n - f m := by
  induction n, hmn using Nat.le_induction with
  | base => simp
  | succ n hn ih =>
    have h := inc_mono M hm hn
    change inc f m ≤ f (n+1) - f n at h
    rw [Nat.cast_succ]
    linarith only [h, ih]

lemma above (M : MomentLimit f) (hm : 0 < m) (hmn : m ≤ n) (hnp : n ≤ p) :
    f n - f m ≤ ((n:ℝ)-m) * inc f p := by
  induction n, hmn using Nat.le_induction with
  | base => simp
  | succ n hn ih =>
    have h := inc_mono M (hm.trans_le hn) (show n ≤ p by omega)
    change f (n+1) - f n ≤ inc f p at h
    rw [Nat.cast_succ]
    linarith only [h, ih (by omega)]

theorem secant (M : MomentLimit f) (hm : 0 < m) (hmn : m ≤ n) :
    2 * ((n:ℝ)-m) * (f (2*m) - f m) ≤ (m:ℝ) * (f (2*n) - f (2*m)) := by
  have nn : (m:ℝ) ≤ n := by exact_mod_cast hmn
  have lo := below M (show 0 < 2*m by omega) (show 2*m ≤ 2*n by omega)
  have hi := above M hm (show m ≤ 2*m by omega) le_rfl
  push_cast at lo hi
  linarith only [mul_le_mul_of_nonneg_left lo (Nat.cast_nonneg (α := ℝ) m),
    mul_le_mul_of_nonneg_left hi (sub_nonneg.mpr nn)]

#print axioms cs_moment
#print axioms next_inc
#print axioms inc_mono
#print axioms cost_time
#print axioms even_ratio
#print axioms secant

end YMR165
end
