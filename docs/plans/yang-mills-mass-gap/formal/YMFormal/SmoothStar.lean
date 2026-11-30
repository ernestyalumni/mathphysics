import YMFormal.InfluenceFloor

namespace YMFormal

noncomputable def quinticDetector (x : ℝ) := (15*x-10*x^3+3*x^5)/8

/-- A sum of squares proves global monotonicity without restricting to the Haar interval. -/
theorem quintic_monotone : Monotone quinticDetector := by
  intro x y hxy
  change (15*x-10*x^3+3*x^5)/8 ≤ (15*y-10*y^3+3*y^5)/8
  rw [← sub_nonneg]
  have identity : (15*y-10*y^3+3*y^5)/8 - (15*x-10*x^3+3*x^5)/8 =
      (y-x)*(20*(3-x^2-x*y-y^2)^2+(y-x)^4+15*(y^2-x^2)^2)/96 := by ring
  rw [identity]
  have hyx : 0 ≤ y-x := sub_nonneg.mpr hxy
  positivity

theorem quintic_observer_range {x : ℝ} (lo : -1≤x) (hi : x≤1) :
    0 ≤ (1+quinticDetector x)/2 ∧ (1+quinticDetector x)/2 ≤ 1 := by
  have l := quintic_monotone lo
  have u := quintic_monotone hi
  norm_num [quinticDetector] at l u ⊢
  constructor <;> linarith

/-- Moment interface. The exact Haar integral proof supplies the two scalar
bounds. Either threshold then excludes the corresponding conditional row test. -/
theorem smooth_star_row {β A Z : ℝ} (bp : 0<β) (small : β^2<2) (zp : 0<Z)
    (num : β*(175/512) ≤ A) (den : Z ≤ 1+β^2/(4*(2-β^2))) :
    β*(175/512)/(1+β^2/(4*(2-β^2))) ≤ A/Z := by
  have h : 0 < 1+β^2/(4*(2-β^2)) := by positivity
  apply (div_le_div_iff₀ h zp).mpr
  calc
    β*(175/512)*Z ≤ β*(175/512)*(1+β^2/(4*(2-β^2))) := mul_le_mul_of_nonneg_left den (by positivity)
    _ ≤ A*(1+β^2/(4*(2-β^2))) := mul_le_mul_of_nonneg_right num h.le

theorem smooth_star_thresholds {A B Z W : ℝ} (z : 0<Z) (w : 0<W)
    (a : (1/6:ℝ)*(175/512)≤A) (b : (1/4:ℝ)*(175/512)≤B)
    (u : Z≤1+(1/6:ℝ)^2/(4*(2-(1/6:ℝ)^2))) (v : W≤1+(1/4:ℝ)^2/(4*(2-(1/4:ℝ)^2))) :
    1<18*(A/Z) ∧ 1<12*(B/W) := by
  have h := smooth_star_row (β := (1/6:ℝ)) (by norm_num) (by norm_num) z a u
  have k := smooth_star_row (β := (1/4:ℝ)) (by norm_num) (by norm_num) w b v
  norm_num at h k
  constructor <;> linarith

end YMFormal
