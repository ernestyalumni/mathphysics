import Mathlib

namespace YMFormal
open scoped RealInnerProductSpace

/-- Conjugating the four signs around a frustrated square leaves one minus.
The spin dimension is unrestricted; the application uses real quaternions. -/
theorem frustrated_square {V : Type*} [NormedAddCommGroup V] [InnerProductSpace ℝ V]
    (a b c d : V) (ha : ‖a‖=1) (hb : ‖b‖=1) (hc : ‖c‖=1) (hd : ‖d‖=1) :
    inner ℝ a b + inner ℝ c b + inner ℝ c d - inner ℝ a d ≤ 2*Real.sqrt 2 := by
  have p := real_inner_le_norm a (b-d)
  have q := real_inner_le_norm c (b+d)
  rw [ha,one_mul,inner_sub_right] at p
  rw [hc,one_mul,inner_add_right] at q
  have par := parallelogram_law_with_norm ℝ b d
  rw [hb,hd] at par
  have root := Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 2)
  have uu : ‖b-d‖+‖b+d‖ ≤ 2*Real.sqrt 2 := by
    nlinarith [sq_nonneg (‖b-d‖ - ‖b+d‖), norm_nonneg (b-d),norm_nonneg (b+d),
      Real.sqrt_nonneg (2:ℝ), sq_nonneg (‖b-d‖+‖b+d‖-2*Real.sqrt 2)]
  linarith

/-- Summing the disjoint square deficits yields the rational extensive lower
bound used after restricting every ferromagnetic spin to the same Haar cap. -/
theorem cap_frustration_margin (v : ℝ) (hv : 0 ≤ v) :
    (5/32:ℝ)*v ≤ 3*v*(1-2*(1/8:ℝ)^2) -
      (3*v-(v/4)*(4-2*Real.sqrt 2)) := by
  have hs : Real.sqrt 2 ≤ (3/2:ℝ) := by
    nlinarith [Real.sq_sqrt (by norm_num : (0:ℝ)≤2),Real.sqrt_nonneg 2]
  nlinarith [mul_nonneg hv (sub_nonneg.mpr hs)]

theorem diameter_iteration_bound (x : ℝ) (hx : 0≤x) (hu : x≤1) (m : ℕ) :
    1-x^m ≤ m*(1-x) := by
  induction m with
  | zero => simp
  | succ m ih =>
    rw [pow_succ,Nat.cast_succ]
    have pos := mul_nonneg (sub_nonneg.mpr (pow_le_one₀ hx hu : x^m≤1)) (sub_nonneg.mpr hu)
    nlinarith

theorem one_step_diameter_bound (r : ℝ) (hr : 1≤r) (m : ℕ) :
    1-((r-1)/(r+1))^m ≤ 2*m/(r+1) := by
  have hp : 0<r+1 := by linarith
  have h0 : 0≤(r-1)/(r+1) := div_nonneg (by linarith) hp.le
  have h1 : (r-1)/(r+1)≤1 := (div_le_one hp).mpr (by linarith)
  have h := diameter_iteration_bound _ h0 h1 m
  calc
    _ ≤ (m:ℝ)*(1-(r-1)/(r+1)) := h
    _ = _ := by field_simp; ring

end YMFormal
