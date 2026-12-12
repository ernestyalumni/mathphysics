import Mathlib

/-!
Real algebra for the six-percent winding test. All inequalities coming
from the probability laws or the arc geometry appear as hypotheses.
There are no gauge fields, measures or charged transfers in this module.
-/

set_option autoImplicit false
set_option maxHeartbeats 800000

noncomputable section
namespace YMR143Q

def F (R : ℝ) : ℝ := 1 + (R - 1)^2 * (R + 1/R)
def cap (R : ℝ) : ℝ := (R - 1)/3 + Real.sqrt (F R / 3)

variable {R S P A u K D w : ℝ}

/-- Eliminate the short second moment u and long fourth moment K. -/
theorem moment (hR : 1 ≤ R) (hu : 0 ≤ u)
    (hlower : 1 - A ≤ R * (1 - u)) (hpair : K ≤ R * u^2)
    (hD : D = 1 - 2*A + K) :
    D ≤ 1 - 2*A + (A + (R - 1))^2 / R := by
  have hr : 0 < R := by linarith only [hR]
  have hRu : R * u ≤ A + (R - 1) := by linarith only [hlower]
  have hsq := pow_le_pow_left₀ (mul_nonneg hr.le hu) hRu 2
  have hK : K ≤ (A + (R - 1))^2 / R := by
    apply (le_div_iff₀ hr).2
    linarith only [hsq, mul_le_mul_of_nonneg_right hpair hr.le]
  linarith only [hK, hD]

/-- The exact remainder is a square plus a nonnegative cubic term. -/
theorem complete_square (hR : 1 ≤ R) (ha : 0 ≤ A) (hA : A ≤ 1)
    (hd : D ≤ 1 - 2*A + (A + (R - 1))^2 / R) :
    (1 + 2*A) * (D + 2*P) ≤ F R + (2 + 4*R*(R - 1 + P))*P := by
  have hr : 0 < R := by linarith only [hR]
  calc
    _ ≤ (1 + 2*A) * (1 - 2*A + (A + (R - 1))^2 / R + 2*P) :=
      mul_le_mul_of_nonneg_left (add_le_add_left hd _)
        (by linarith only [ha])
    _ = F R + (2 + 4*R*(R - 1 + P))*P -
        ((A - R*(R - 1 + 2*P))^2 + 2*(1-A)*A^2) / R := by
      unfold F
      field_simp
      ring
    _ ≤ _ := by
      have h : 0 ≤ 1-A := sub_nonneg.mpr hA
      exact sub_le_self _ (by positivity)

private theorem one_le_F (hR : 1 ≤ R) : 1 ≤ F R := by
  have hr : 0 < R := by linarith only [hR]
  unfold F
  exact le_add_of_nonneg_right (by positivity)

private theorem root_sq (hR : 1 ≤ R) :
    Real.sqrt (F R / 3) ^ 2 = F R / 3 := by
  apply Real.sq_sqrt
  linarith only [one_le_F hR]

/-- The tangent estimate uses the lower bound 1/2 on the baseline root. -/
theorem tangent (hR : 1 ≤ R) (hcut : R ≤ 53/50)
    (hS : 0 ≤ S) (hP : 0 ≤ P) (hgram : 3*S + 5*P/2 ≤ R-1)
    (hx : (1 + 2*A) * (D + 2*P) ≤ F R + (2 + 4*R*(R - 1 + P))*P) :
    S + Real.sqrt ((1 + 2*A) * (D + 2*P) / 3) ≤ cap R := by
  have hsum : R - 1 + P ≤ 1/10 := by linarith only [hgram, hS, hcut]
  have hr : 0 < R := by linarith only [hR]
  have hcoeff : 2 + 4*R*(R - 1 + P) ≤ 5/2 := by
    linarith only [mul_le_mul_of_nonneg_left hsum hr.le, hcut]
  have hroot : 1/2 ≤ Real.sqrt (F R / 3) := by
    nlinarith only [root_sq hR, one_le_F hR, Real.sqrt_nonneg (F R / 3)]
  have hshift : Real.sqrt ((1 + 2*A) * (D + 2*P) / 3) ≤
      Real.sqrt (F R / 3) + (5/6)*P := by
    apply Real.sqrt_le_iff.mpr
    constructor
    · positivity
    · linarith only [hx, root_sq hR, mul_le_mul_of_nonneg_right hcoeff hP,
        mul_le_mul_of_nonneg_right hroot hP, sq_nonneg P]
  unfold cap
  linarith only [hgram, hshift]

/-- Keep a strict comparison despite the small margin at six percent. -/
theorem cap_lt (hR : 1 ≤ R) (hcut : R ≤ 53/50) : cap R < 3/5 := by
  have hr : 0 < R := by linarith only [hR]
  have hinv : 1/R ≤ 1 := (div_le_iff₀ hr).2 (by linarith only [hR])
  have hsum : R + 1/R ≤ 103/50 := by linarith only [hinv, hcut]
  have hsq : (R - 1)^2 ≤ (3/50:ℝ)^2 :=
    pow_le_pow_left₀ (sub_nonneg.mpr hR) (by linarith only [hcut]) 2
  have hF : F R ≤ 1 + (3/50:ℝ)^2 * (103/50) := by
    unfold F
    linarith only [mul_le_mul hsq hsum (by positivity) (sq_nonneg _)]
  have hroot : Real.sqrt (F R / 3) < 29/50 := by
    nlinarith only [root_sq hR, hF]
  unfold cap
  linarith only [hcut, hroot]

/-- Full real implication from the Gram, arc and two moment tests. -/
theorem two_arc (hR : 1 ≤ R) (hcut : R ≤ 53/50)
    (hS : 0 ≤ S) (hP : 0 ≤ P) (ha : 0 ≤ A) (hA : A ≤ 1) (hu : 0 ≤ u)
    (hgram : 3*S + 5*P/2 ≤ R-1)
    (hlower : 1-A ≤ R*(1-u)) (hpair : K ≤ R*u^2) (hD : D = 1 - 2*A + K)
    (harc : w ≤ S + Real.sqrt ((1 + 2*A)*(D + 2*P)/3)) :
    w ≤ cap R ∧ cap R < 3/5 := by
  have hd := moment hR hu hlower hpair hD
  have hx := complete_square (P := P) hR ha hA hd
  exact ⟨harc.trans (tangent hR hcut hS hP hgram hx), cap_lt hR hcut⟩

theorem strict_trace (hR : 1 ≤ R) (hcut : R ≤ 53/50)
    (hS : 0 ≤ S) (hP : 0 ≤ P) (ha : 0 ≤ A) (hA : A ≤ 1) (hu : 0 ≤ u)
    (hgram : 3*S + 5*P/2 ≤ R-1)
    (hlower : 1-A ≤ R*(1-u)) (hpair : K ≤ R*u^2) (hD : D = 1 - 2*A + K)
    (harc : w ≤ S + Real.sqrt ((1 + 2*A)*(D + 2*P)/3)) :
    w < 3/5 := by
  obtain ⟨hw, hc⟩ := two_arc hR hcut hS hP ha hA hu hgram hlower hpair hD harc
  exact hw.trans_lt hc

private theorem below_cap {x : ℝ} (hR : 1 ≤ R)
    (h : (x - (R-1)/3)^2 < F R / 3) : x < cap R := by
  have hh : x - (R-1)/3 < Real.sqrt (F R / 3) := by
    nlinarith only [h, root_sq hR, Real.sqrt_nonneg (F R / 3)]
  unfold cap
  linarith only [hh]

/-- Controls on the formula, with no claim that a Wilson law attains it. -/
theorem fragile_six : 599/1000 < cap (53/50) ∧ cap (53/50) < 3/5 := by
  exact ⟨below_cap (by norm_num) (by norm_num [F]), cap_lt (by norm_num) le_rfl⟩

theorem fragile_seven : 3/5 < cap (107/100) := by
  apply below_cap (by norm_num)
  norm_num [F]

#check @two_arc
#check @strict_trace
#check fragile_six
#check fragile_seven

#print axioms moment
#print axioms complete_square
#print axioms tangent
#print axioms cap_lt
#print axioms two_arc
#print axioms strict_trace
#print axioms fragile_six
#print axioms fragile_seven

end YMR143Q
