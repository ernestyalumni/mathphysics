import Mathlib

/-!
The scalar comparison of the three-color winding test. Neither input
from the matrix calculation is proved from Wilson measures in this file.
-/

set_option autoImplicit false
set_option maxHeartbeats 1000000

noncomputable section
namespace YMR143T

def full (t : ℝ) : ℝ := (7 + 9*t)/2
def projected (t : ℝ) : ℝ := (7 + 9*t - (max (1 - 3*Real.sqrt t) 0)^2)/2
def bracket (R u C : ℝ) : ℝ := u*Real.sqrt (R-1) + (1-u)*Real.sqrt C

variable {R S A u v w x C : ℝ}

private theorem root_quarter (hcut : R ≤ 53/50) :
    Real.sqrt (R-1) ≤ 1/4 := by
  exact Real.sqrt_le_iff.mpr ⟨by norm_num, by linarith only [hcut]⟩

private theorem root_floor (ht : 0 ≤ x) : 7/4 ≤ Real.sqrt (full x) := by
  have hh : (7:ℝ)/2 ≤ full x := by unfold full; linarith only [ht]
  have hs := Real.sq_sqrt (show 0 ≤ full x by linarith only [hh])
  nlinarith only [Real.sqrt_nonneg (full x), hs, hh]

private theorem comparison (hR : 1 ≤ R) (hu : 0 ≤ u)
    (hS : S ≤ u*Real.sqrt ((R-1)/6))
    (hw : w ≤ S + Real.sqrt (R/6)*(1-u)*Real.sqrt C) :
    w ≤ Real.sqrt (R/6)*bracket R u C := by
  have hr : 0 < R := by linarith only [hR]
  have ht : Real.sqrt ((R-1)/6) ≤ Real.sqrt (R/6)*Real.sqrt (R-1) := by
    rw [← Real.sqrt_mul (by positivity : 0 ≤ R/6)]
    apply Real.sqrt_le_sqrt
    linarith only [sq_nonneg (R-1)]
  unfold bracket
  linarith only [hw, hS, mul_le_mul_of_nonneg_left ht hu]

private theorem bracket_mono {b c : ℝ} (R : ℝ) (hu : u ≤ 1) (hc : b ≤ c) :
    bracket R u b ≤ bracket R u c := by
  unfold bracket
  have := mul_le_mul_of_nonneg_left (Real.sqrt_le_sqrt hc) (sub_nonneg.mpr hu)
  linarith only [this]

/-- A difference bound replaces differentiation on the whole interval. -/
theorem decreasing (hR : 1 ≤ R) (hcut : R ≤ 53/50)
    (hv : 0 ≤ v) (hvu : v ≤ u) (hu : u ≤ 1) :
    bracket R u (full (R*u)) ≤ bracket R v (full (R*v)) := by
  have hr : 0 < R := by linarith only [hR]
  have hd : 0 ≤ u-v := sub_nonneg.mpr hvu
  have hf := root_floor (mul_nonneg hr.le hv)
  have hg : Real.sqrt (full (R*u)) ≤ Real.sqrt (full (R*v)) + (3/2)*(u-v) := by
    apply Real.sqrt_le_iff.mpr
    constructor
    · positivity
    · have hs : Real.sqrt (full (R*v))^2 = full (R*v) :=
        Real.sq_sqrt (by unfold full; positivity)
      have ht := mul_le_mul_of_nonneg_right hf hd
      have he := mul_le_mul_of_nonneg_right hcut hd
      have hdiff : full (R*u) = full (R*v) + 9*R*(u-v)/2 := by
        unfold full
        ring
      linarith only [hs, ht, he, hdiff, sq_nonneg (u-v), hd]
  unfold bracket
  linarith only [mul_le_mul_of_nonneg_left hg (sub_nonneg.mpr hu),
    mul_le_mul_of_nonneg_right hf hd,
    mul_le_mul_of_nonneg_right (root_quarter hcut) hd,
    mul_nonneg hd (hv.trans hvu)]

/-- The unprojected comparison, independent of the codimension correction. -/
theorem unprojected (hR : 1 ≤ R) (hcut : R ≤ 53/50)
    (hu : 0 ≤ u) (hu' : u ≤ 1) (_ha : 0 ≤ A) (hA : A ≤ R*u)
    (hS : S ≤ u*Real.sqrt ((R-1)/6))
    (hw : w ≤ S + Real.sqrt (R/6)*(1-u)*Real.sqrt (full A)) :
    w ≤ Real.sqrt (7*R/12) := by
  have hr : 0 < R := by linarith only [hR]
  have hm : full A ≤ full (R*u) := by unfold full; linarith only [hA]
  have hf := (bracket_mono R hu' hm).trans (decreasing hR hcut le_rfl hu hu')
  calc
    _ ≤ Real.sqrt (R/6)*bracket R u (full A) := comparison hR hu hS hw
    _ ≤ Real.sqrt (R/6)*bracket R 0 (full (R*0)) :=
       mul_le_mul_of_nonneg_left hf (by positivity)
    _ = _ := by
      simp only [bracket, full, mul_zero, zero_mul, zero_add, add_zero, sub_zero, one_mul]
      rw [← Real.sqrt_mul (by positivity : 0 ≤ R/6)]
      congr 1
      ring

theorem projected_mono {a b : ℝ} (hab : a ≤ b) : projected a ≤ projected b := by
  have h : max (1 - 3*Real.sqrt b) 0 ≤ max (1 - 3*Real.sqrt a) 0 :=
    max_le_max (by linarith only [Real.sqrt_le_sqrt hab]) le_rfl
  have hh := pow_le_pow_left₀ (le_max_right _ _) h 2
  unfold projected
  linarith only [hab, hh]

theorem small_projected (ht : 0 ≤ x) (hx : x ≤ 1/9) :
    projected x = 3 + 3*Real.sqrt x := by
  have hs : Real.sqrt x ≤ 1/3 :=
    Real.sqrt_le_iff.mpr ⟨by norm_num, by linarith only [hx]⟩
  unfold projected
  rw [max_eq_left (by linarith only [hs] : 0 ≤ 1 - 3*Real.sqrt x)]
  linarith only [Real.sq_sqrt ht]

/-- A tangent to sqrt (3+3x) at x=1/5 with the exact square remainder. -/
theorem tangent (hx : 0 ≤ x) :
    Real.sqrt (3 + 3*x) ≤ 11*Real.sqrt 10/20 + Real.sqrt 10/4*x := by
  apply Real.sqrt_le_iff.mpr
  constructor
  · positivity
  · have hh : (11*Real.sqrt 10/20 + Real.sqrt 10/4*x)^2 =
        3 + 3*x + 5/8*(x-1/5)^2 := by
      have h10 := Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 10)
      calc
        _ = (Real.sqrt 10)^2 * (11/20+x/4)^2 := by ring
        _ = _ := by rw [h10]; ring
    rw [hh]
    exact le_add_of_nonneg_right (by positivity)

/-- The coefficient loss is at least 37u/25. Complete the remaining square in x. -/
theorem near_bound (hcut : R ≤ 53/50) (hu : 0 ≤ u) (hu' : u ≤ 1)
    (hx : 0 ≤ x) (hxu : x^2 = R*u) :
    bracket R u (3 + 3*x) < 1852/1000 := by
  let K := 11*Real.sqrt 10/20
  let L := Real.sqrt 10/4
  have hs := Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 10)
  have hK : K ≤ 174/100 := by
    unfold K
    nlinarith only [hs]
  have hKl : 173/100 ≤ K := by
    unfold K
    nlinarith only [hs, Real.sqrt_nonneg 10]
  have hL : L^2 = 5/8 := by
    unfold L
    linarith only [hs]
  have hcoef : Real.sqrt (R-1) ≤ K - 37/25 := by
    linarith only [hKl, root_quarter hcut]
  have ha : bracket R u (3+3*x) ≤ K + L*x - (37/25)*u := by
    have hr : Real.sqrt (3+3*x) ≤ K + L*x := tangent hx
    have hl : 0 ≤ u*L*x := by unfold L; positivity
    unfold bracket
    linarith only [mul_le_mul_of_nonneg_left hr (sub_nonneg.mpr hu'),
      mul_le_mul_of_nonneg_left hcoef hu, hl]
  have hb : (74/53)*x^2 ≤ (37/25)*u := by
    linarith only [hxu, mul_le_mul_of_nonneg_right hcut hu]
  have hc : L*x ≤ (74/53)*x^2 + (53/296)*L^2 := by
    linarith only [sq_nonneg (148*x - 53*L)]
  linarith only [ha, hb, hc, hK, hL]

/-- The high branch is controlled at the join by the decreasing full bracket. -/
theorem joined (hR : 1 ≤ R) (hcut : R ≤ 53/50)
    (hu : 0 ≤ u) (hu' : u ≤ 1) :
    bracket R u (projected (R*u)) < 1852/1000 := by
  have hr : 0 < R := by linarith only [hR]
  have hx := mul_nonneg hr.le hu
  by_cases hlo : R*u ≤ 1/9
  · rw [small_projected hx hlo]
    exact near_bound hcut hu hu' (Real.sqrt_nonneg _) (Real.sq_sqrt hx)
  · let v := (1/9:ℝ)/R
    have hv : 0 ≤ v := by unfold v; positivity
    have hjoin : R*v = 1/9 := by unfold v; field_simp
    have hvu : v ≤ u := by
      unfold v
      apply (div_le_iff₀ hr).mpr
      linarith only [hlo]
    have hf : projected (R*u) ≤ full (R*u) := by
      unfold projected full
      linarith only [sq_nonneg (max (1 - 3*Real.sqrt (R*u)) 0)]
    have hl := (bracket_mono R hu' hf).trans (decreasing hR hcut hv hvu hu')
    apply lt_of_le_of_lt hl
    have he : full (R*v) = 3 + 3*(1/3) := by unfold full; rw [hjoin]; norm_num
    rw [he]
    exact near_bound hcut hv (hvu.trans hu') (by norm_num : (0:ℝ) ≤ 1/3)
      (by linarith only [hjoin])

/-- The real implication with the projected second-moment bound as input. -/
theorem three_color (hR : 1 ≤ R) (hcut : R ≤ 53/50)
    (hu : 0 ≤ u) (hu' : u ≤ 1) (_ha : 0 ≤ A) (hA : A ≤ R*u)
    (hS : S ≤ u*Real.sqrt ((R-1)/6))
    (hw : w ≤ S + Real.sqrt (R/6)*(1-u)*Real.sqrt (projected A)) :
    w < 39/50 := by
  have hr : 0 < R := by linarith only [hR]
  have hb := lt_of_le_of_lt (bracket_mono R hu' (projected_mono hA))
    (joined hR hcut hu hu')
  have hs : Real.sqrt (R/6) * (1852/1000) < 39/50 := by
    have hf : (Real.sqrt (R/6))^2 ≤ 53/300 := by
      rw [Real.sq_sqrt (by positivity : 0 ≤ R/6)]
      linarith only [hcut]
    nlinarith only [hf]
  exact lt_of_le_of_lt ((comparison hR hu hS hw).trans
    (mul_le_mul_of_nonneg_left hb.le (Real.sqrt_nonneg _))) hs

#check @unprojected
#check @three_color
#check @joined
#check @near_bound

#print axioms decreasing
#print axioms unprojected
#print axioms projected_mono
#print axioms small_projected
#print axioms tangent
#print axioms near_bound
#print axioms joined
#print axioms three_color

end YMR143T
