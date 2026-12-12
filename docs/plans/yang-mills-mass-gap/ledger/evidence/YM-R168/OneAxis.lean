import ConvexAxis

set_option autoImplicit false
set_option maxHeartbeats 1200000

noncomputable section
namespace YMR168
open YMR134 YMR165 Filter Real
open scoped Topology

variable {f : ℕ → ℝ} {m n : ℕ}

/-- Pressure decreases along any integer side, including odd periods. -/
theorem ratio_anti (M : MomentLimit f) (hm : 0 < m) (hmn : m ≤ n) :
    f n / (n:ℝ) ≤ f m / (m:ℝ) := by
  induction n, hmn using Nat.le_induction with
  | base => exact le_rfl
  | succ n hn ih =>
    have np := hm.trans_le hn
    have h := YMR165.below M np (show n ≤ 2*n by omega)
    have k := (M.rules classic).nn n np
    unfold inc at h
    unfold cost at k
    push_cast at h
    refine le_trans ?_ ih
    rw [div_le_div_iff₀ (by positivity) (by positivity), Nat.cast_succ]
    linarith only [h, k]

/-- Extrapolate from m and 2m with no restriction on the final length. -/
theorem ratio_tail (M : MomentLimit f) (hm : 0 < m) (hmn : 2*m ≤ n) :
    2 * (f (2*m) / ((2*m:ℕ):ℝ)) - f m / (m:ℝ) ≤ f n / (n:ℝ) := by
  have hn : 0 < n := by omega
  have lo := YMR165.below M (show 0 < 2*m by omega) hmn
  have hi := YMR165.above M hm (show m ≤ 2*m by omega) le_rfl
  have nn := (M.rules classic).nn m hm
  unfold cost at nn
  push_cast at lo hi ⊢
  have h : 0 ≤ (n:ℝ) - 2*m := by
    exact sub_nonneg.mpr (by exact_mod_cast hmn)
  field_simp
  linarith only [mul_le_mul_of_nonneg_left lo (Nat.cast_nonneg (α := ℝ) m),
    mul_le_mul_of_nonneg_left hi h,
    mul_nonneg (Nat.cast_nonneg (α := ℝ) m) nn]

def sites (a b c d : ℕ) : ℝ := (a:ℝ) * b * c * d

def pressure (g : BoxLog) : BoxLog := fun a b c d => g a b c d / sites a b c d

def cube (g : BoxLog) (m : ℕ) : ℝ := pressure g m m m m

def strip (g : BoxLog) (m : ℕ) : ℝ := pressure g m (2*m) (2*m) (2*m)

variable {g : BoxLog} {b c d : ℕ}

theorem norm_symm (S : Symmetry g) : Symmetry (pressure g) := by
  constructor
  · intro a b c d ha hb hc hd
    unfold pressure sites
    rw [S.swap a b c d ha hb hc hd, mul_comm (a:ℝ)]
  · intro a b c d ha hb hc hd
    unfold pressure sites
    rw [S.cycle a b c d ha hb hc hd]
    congr 1
    ring

lemma axis_formula (g : BoxLog) (a b c d : ℕ) :
    pressure g a b c d = (axis g b c d a / (a:ℝ)) / ((b:ℝ)*c*d) := by
  unfold pressure sites axis
  simp only [div_eq_mul_inv, mul_inv_rev]
  ring

theorem axis_le (M : AxisMoments g) (hm : 0 < m) (hmn : m ≤ n)
    (hb : 0 < b) (hc : 0 < c) (hd : 0 < d) :
    pressure g n b c d ≤ pressure g m b c d := by
  rw [axis_formula, axis_formula]
  exact div_le_div_of_nonneg_right (ratio_anti (M b c d hb hc hd) hm hmn) (by positivity)

theorem axis_tail (M : AxisMoments g) (hm : 0 < m) (hmn : 2*m ≤ n)
    (hb : 0 < b) (hc : 0 < c) (hd : 0 < d) :
    2 * pressure g (2*m) b c d - pressure g m b c d ≤ pressure g n b c d := by
  rw [axis_formula, axis_formula, axis_formula, ← mul_div_assoc, ← sub_div]
  exact div_le_div_of_nonneg_right (ratio_tail (M b c d hb hc hd) hm hmn) (by positivity)

#print axioms ratio_anti
#print axioms ratio_tail
#print axioms norm_symm
#print axioms axis_le
#print axioms axis_tail

end YMR168
end
