import Propagate

set_option autoImplicit false
set_option maxHeartbeats 1800000

noncomputable section
namespace YMR385
open YMR134 YMR165 YMR168 Real Filter
open scoped Topology

variable {g : BoxLog} {m n l x y z h : ℕ} {c : ℝ}

/-- A price read from a single family of finite directional lengths. -/
def common (g : BoxLog) (m : ℕ) : ℝ :=
  ⨆ i : ℕ, retained g m (2*m+i)

theorem common_bounds (S : Symmetry g) (M : AxisMoments g) (hm : 0 < m) :
    0 ≤ common g m ∧ common g m ≤ boxCost g m := by
  have h : ∀ i : ℕ, retained g m (2*m+i) ≤ boxCost g m :=
    fun i => retained_le S M hm (by omega)
  have u : BddAbove (Set.range (fun i : ℕ => retained g m (2*m+i))) :=
    ⟨boxCost g m, by rintro _ ⟨i,rfl⟩; exact h i⟩
  constructor
  · exact (retained_nn M hm (show 2*m ≤ 2*m+0 by omega)).trans (le_ciSup u 0)
  · exact ciSup_le h

theorem common_mono (M : AxisMoments g) (hm : 0 < m) (hl : 0 < l)
    (hln : l ≤ n) : retained g m l ≤ retained g m n := by
  have hp : 0 < 2*m := by omega
  have a := ratio_anti (M m (2*m) (2*m) hm hp hp) hl hln
  unfold retained
  apply sub_le_sub_left
  rw [div_mul_eq_mul_div, div_mul_eq_mul_div, mul_div_assoc, mul_div_assoc]
  exact mul_le_mul_of_nonneg_left a (by positivity)

lemma use_all_prices {a p k v : ℝ} {u : ℕ → ℝ}
    (hp : 1 ≤ p) (hv : v ≤ ⨆ i, u i)
    (hb : ∀ i, a ≤ u i + p * (k-u i)) :
    a ≤ v + p * (k-v) := by
  rcases hp.eq_or_lt with h | h
  · rw [← h] at hb ⊢
    linarith only [hb 0]
  · have pos := sub_pos.mpr h
    have ubd : v ≤ (p*k - a)/(p-1) := by
      apply hv.trans
      apply ciSup_le
      intro i
      rw [le_div_iff₀ pos]
      linarith only [hb i]
    rw [le_div_iff₀ pos] at ubd
    linarith only [ubd]

/-- This bound uses the supremum only as a real number.
It does not require an attained maximizing length. -/
theorem rectangle_common (S : Symmetry g) (M : AxisMoments g)
    (hm : 0 < m) (hh : m ≤ h)
    (hx : 2*m ≤ x) (hy : 2*m ≤ y) (hz : 2*m ≤ z)
    (hc : c ≤ common g m) :
    0 ≤ cost (axis g x y z) h ∧ cost (axis g x y z) h ≤
      c + product m x y z * (boxCost g m - c) := by
  have p := rectangle_finite S M hm hm hh hx hy hz
  refine ⟨p.1, ?_⟩
  unfold common at hc
  exact use_all_prices (prod_ge hm hx hy hz) hc
    (fun i => (rectangle_finite S M hm (show 0 < 2*m+i by omega) hh hx hy hz).2)

/-- Normalize the excess term by the short spatial cell volume. -/
theorem density_common (S : Symmetry g) (M : AxisMoments g)
    (hm : 0 < m) (hh : m ≤ h) (hn : m ≤ n)
    (hc : c ≤ common g m) :
    0 ≤ cost (axis g (2*n) (2*n) (2*n)) h / (2*(n:ℝ))^3 ∧
    cost (axis g (2*n) (2*n) (2*n)) h / (2*(n:ℝ))^3 ≤
      c / (2*(n:ℝ))^3 + (boxCost g m - c) / (m:ℝ)^3 := by
  have np := hm.trans_le hn
  have w : 2*m ≤ 2*n := by omega
  have nn := sub_nonneg.mpr (hc.trans (common_bounds S M hm).2)
  have fac := zero_le_one.trans (factor_ge hm w)
  have le : factor m (2*n) ≤ (2*(n:ℝ))/m := by
    unfold factor
    push_cast
    exact sub_le_self _ zero_le_one
  have pr : product m (2*n) (2*n) (2*n) ≤ ((2*(n:ℝ))/m)^3 := by
    unfold product
    rw [← sq, ← pow_succ]
    exact pow_le_pow_left₀ fac le 3
  obtain ⟨low,up⟩ := rectangle_common S M hm hh w w w hc
  refine ⟨div_nonneg low (by positivity), ?_⟩
  have a := up.trans (add_le_add_right (mul_le_mul_of_nonneg_right pr nn) _)
  refine (div_le_div_of_nonneg_right a (by positivity : 0 ≤ (2*(n:ℝ))^3)).trans_eq ?_
  field_simp

#print axioms common_bounds
#print axioms common_mono
#print axioms use_all_prices
#print axioms rectangle_common
#print axioms density_common

end YMR385
end
