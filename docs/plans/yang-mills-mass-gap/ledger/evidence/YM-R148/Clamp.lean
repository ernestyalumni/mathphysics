import FiniteProbe
import SpatialInsertions

/-! Radial truncation loses at most the clipped square tail in an
autocorrelation, because the two scalar radii get no farther apart. -/
set_option autoImplicit false
set_option maxHeartbeats 2700000
noncomputable section
namespace YMR148
open YM YMR147
open scoped Classical

variable {A : ℝ} {n : ℕ} {H : Gauge}

def scale (A : ℝ) (z : ℂ) := A / max A ‖z‖

def clip (A : ℝ) (z : ℂ) : ℂ := (scale A z : ℂ) * z

theorem scale_range (ha : 0 < A) (z : ℂ) :
    0 ≤ scale A z ∧ scale A z ≤ 1 := by
  have p := ha.trans_le (le_max_left A ‖z‖)
  exact ⟨div_nonneg ha.le p.le, (div_le_one p).mpr (le_max_left _ _)⟩

theorem radius (ha : 0 < A) (z : ℂ) :
    scale A z * ‖z‖ = min A ‖z‖ := by
  unfold scale
  rcases le_total A ‖z‖ with h|h
  · rw [max_eq_right h, min_eq_left h, div_mul_cancel₀ _ (ha.trans_le h).ne']
  · rw [max_eq_left h, min_eq_right h, div_self ha.ne', one_mul]

theorem clip_norm (ha : 0 < A) (z : ℂ) : ‖clip A z‖ = min A ‖z‖ := by
  rw [clip,norm_mul,Complex.norm_real,Real.norm_eq_abs,abs_of_nonneg (scale_range ha z).1]
  exact radius ha z

def cap (ha : 0 < A) (f : Test H n) : Test H n where
  f x := clip A (f.f x)
  cont := by
    have nonzero (x) : max A ‖f.f x‖ ≠ 0 := (ha.trans_le (le_max_left _ _)).ne'
    exact (Complex.continuous_ofReal.comp
      (continuous_const.div (continuous_const.max f.cont.norm) nonzero)).mul f.cont

theorem cap_bound (ha : 0 < A) (f : Test H n) (x) : ‖(cap ha f).f x‖ ≤ A := by
  change ‖clip A (f.f x)‖ ≤ A
  rw [clip_norm ha]
  exact min_le_left _ _

def loss (A : ℝ) (x : ℂ) := ‖x‖^2 - ‖clip A x‖^2

theorem loss_eq (ha : 0 < A) (x : ℂ) :
    loss A x = max (‖x‖^2 - A^2) 0 := by
  rw [loss,clip_norm ha]
  rcases le_total A ‖x‖ with h|h
  · rw [min_eq_left h,max_eq_left (by nlinarith)]
  · rw [min_eq_right h,sub_self,max_eq_right (by nlinarith [norm_nonneg x])]

theorem radii_contract (A u v : ℝ) : (min A u - min A v)^2 ≤ (u-v)^2 := by
  rcases le_total u A with e|e <;> rcases le_total v A with f|f
  · rw [min_eq_right e,min_eq_right f]
  · rw [min_eq_right e,min_eq_left f]
    nlinarith [mul_nonneg (sub_nonneg.mpr e) (sub_nonneg.mpr f)]
  · rw [min_eq_left e,min_eq_right f]
    nlinarith [mul_nonneg (sub_nonneg.mpr f) (sub_nonneg.mpr e)]
  · rw [min_eq_left e,min_eq_left f,sub_self]
    nlinarith [sq_nonneg (u-v)]

theorem product_loss (ha : 0 < A) (x y : ℂ) :
    2 * ‖star x * y - star (clip A x) * clip A y‖ ≤ loss A x + loss A y := by
  have lo : 0 ≤ 1 - scale A x * scale A y := by
    have a := scale_range ha x
    have b := scale_range ha y
    nlinarith [mul_nonneg (sub_nonneg.mpr a.2) b.1]
  have e : star x * y - star (clip A x) * clip A y =
      ((1 - scale A x * scale A y : ℝ) : ℂ) * (star x * y) := by
    simp only [clip,star_mul, Complex.ofReal_sub,Complex.ofReal_one,Complex.ofReal_mul,
      Complex.star_def, Complex.conj_ofReal]
    ring
  rw [e,norm_mul,Complex.norm_real, Real.norm_eq_abs, abs_of_nonneg lo,
    norm_mul, norm_star, loss, loss, clip_norm ha, clip_norm ha]
  have h := radii_contract A ‖x‖ ‖y‖
  rw [← radius ha x,← radius ha y] at h ⊢
  linarith only [h]

#print axioms scale_range
#print axioms clip_norm
#print axioms cap_bound
#print axioms loss_eq
#print axioms radii_contract
#print axioms product_loss
end YMR148
end
