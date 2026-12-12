import Pressure

set_option autoImplicit false
set_option maxHeartbeats 1800000

noncomputable section
namespace YMR385
open YMR134 YMR165 YMR168 Real Filter
open scoped Topology

/-! Subtract a single volume term. The comparison length is independent
of the lengths in the target, even if every target side exceeds it. -/

variable {f : ℕ → ℝ} {g : BoxLog} {a b c d m n l j : ℕ} {q : ℝ}

def remBox (g : BoxLog) (q : ℝ) : BoxLog :=
  fun a b c d => g a b c d - q * sites a b c d

def refPrice (g : BoxLog) (m l : ℕ) : ℝ := pressure g l m (2*m) (2*m)

def retained (g : BoxLog) (m l : ℕ) : ℝ :=
  g (2*m) m (2*m) (2*m) - ((2*m:ℕ):ℝ) / l * g l m (2*m) (2*m)

theorem rem_symm (S : Symmetry g) (q : ℝ) : Symmetry (remBox g q) := by
  constructor
  · intro a b c d ha hb hc hd
    unfold remBox sites
    rw [S.swap a b c d ha hb hc hd]
    ring
  · intro a b c d ha hb hc hd
    unfold remBox sites
    rw [S.cycle a b c d ha hb hc hd]
    ring

theorem rem_cost (g : BoxLog) (q : ℝ) (m b c d : ℕ) :
    cost (axis (remBox g q) b c d) m = cost (axis g b c d) m := by
  unfold cost axis remBox sites
  push_cast
  ring

theorem rem_at_base (g : BoxLog) (hm : 0 < m) (hl : 0 < l) :
    remBox g (refPrice g m l) (2*m) m (2*m) (2*m) = retained g m l := by
  unfold remBox refPrice pressure sites retained
  field_simp

lemma inc_own (M : MomentLimit f) (hj : 0 < j) :
    inc f j ≤ f j / (j:ℝ) := by
  have h := ratio_anti M hj (Nat.le_succ j)
  rw [div_le_div_iff₀ (by positivity) (by positivity), Nat.cast_succ] at h
  rw [le_div_iff₀ (by positivity)]
  unfold inc
  linarith only [h]

theorem inc_ref (M : MomentLimit f) (hj : 0 < j) (hl : 0 < l) :
    inc f j ≤ f l / (l:ℝ) := by
  exact (inc_mono M hj (le_max_left j l)).trans
    ((inc_own M (hj.trans_le (le_max_left j l))).trans
      (ratio_anti M hl (le_max_right j l)))

theorem chord_ref (M : MomentLimit f) (hm : 0 < m) (hmn : m ≤ n) (hl : 0 < l) :
    f n - f m ≤ ((n:ℝ)-m) * (f l / (l:ℝ)) := by
  refine (YMR165.above M hm hmn le_rfl).trans ?_
  exact mul_le_mul_of_nonneg_left (inc_ref M (hm.trans_le hmn) hl)
    (sub_nonneg.mpr (by exact_mod_cast hmn))

theorem rem_chord (M : AxisMoments g) (ha : 0 < a) (hb : 0 < b)
    (hc : 0 < c) (hd : 0 < d) (han : a ≤ n) (hl : 0 < l)
    (hp : pressure g l b c d ≤ q) :
    remBox g q n b c d ≤ remBox g q a b c d := by
  rw [axis_formula, div_le_iff₀ (by positivity)] at hp
  have hs := (chord_ref (M b c d hb hc hd) ha han hl).trans
    (mul_le_mul_of_nonneg_left hp
      (sub_nonneg.mpr (show (a:ℝ) ≤ n by exact_mod_cast han)))
  unfold remBox sites
  unfold axis at hs
  linarith only [hs]

theorem retained_nn (M : AxisMoments g) (hm : 0 < m) (hml : 2*m ≤ l) :
    0 ≤ retained g m l := by
  have hp : 0 < 2*m := by omega
  have hl : 0 < l := hp.trans_le hml
  have h := ratio_anti (M m (2*m) (2*m) hm hp hp) hp hml
  rw [div_le_div_iff₀ (by positivity) (by positivity)] at h
  unfold retained
  unfold axis at h
  rw [sub_nonneg, div_mul_eq_mul_div, div_le_iff₀ (by positivity)]
  linarith only [h]

theorem retained_le (S : Symmetry g) (M : AxisMoments g)
    (hm : 0 < m) (hl : 0 < l) :
    retained g m l ≤ boxCost g m := by
  have hp : 0 < 2*m := by omega
  let q := refPrice g m l
  have h : pressure g l (2*m) (2*m) (2*m) ≤ q :=
    rect_anti S M hl hm hp hp le_rfl (by omega) le_rfl le_rfl
  have u := rem_chord M hm hp hp hp (show m ≤ 2*m by omega) hl h
  have e := rem_cost g q m (2*m) (2*m) (2*m)
  rw [← rem_at_base g hm hl, (rem_symm S q).swap (2*m) m (2*m) (2*m) hp hm hp hp]
  unfold boxCost
  rw [← e]
  unfold cost axis
  linarith only [u]

#print axioms rem_symm
#print axioms rem_cost
#print axioms rem_at_base
#print axioms inc_own
#print axioms inc_ref
#print axioms chord_ref
#print axioms rem_chord
#print axioms retained_nn
#print axioms retained_le

end YMR385
end
