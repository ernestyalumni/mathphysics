import GrowthBase

set_option autoImplicit false
set_option maxHeartbeats 1200000

noncomputable section
namespace YMR134
open Real Finset Set Filter
open scoped Topology

/-! The inverse of the two-level cost is unnecessary. Work directly with
s, the sum of nonleading powers, and t, the sum of their squares. -/

def loss (s t : ℝ) := 2 * log (1+s) - log (1+t)

variable {s t x : ℝ}

lemma loss_log (hs : 0 ≤ s) (ht : 0 ≤ t) :
    loss s t = log ((1+s)^2/(1+t)) := by
  rw [Real.log_div (by positivity) (by positivity), Real.log_pow]
  norm_num [loss]

lemma loss_floor (ht : 0 ≤ t) (hts : t ≤ s) :
    log (1+s) ≤ loss s t := by
  have := Real.log_le_log (by positivity : 0 < 1+t) (by linarith : 1+t ≤ 1+s)
  unfold loss
  linarith

lemma loss_nonneg (ht : 0 ≤ t) (hts : t ≤ s) : 0 ≤ loss s t :=
  (Real.log_nonneg (by linarith)).trans (loss_floor ht hts)

lemma loss_pos (hs : 0 < s) (ht : 0 ≤ t) (hts : t ≤ s) : 0 < loss s t :=
  (Real.log_pos (by linarith)).trans_le (loss_floor ht hts)

lemma two_level (hs : 0 ≤ s) :
    2*s / (1+s+s^2) ≤ loss s (s^2) ∧ loss s (s^2) ≤ 2*s/(1+s) := by
  let z := (1+s)^2/(1+s^2)
  have hz : 1 ≤ z := (one_le_div (by positivity)).2 (by nlinarith)
  have zp : 0 < z := by linarith
  rw [loss_log hs (sq_nonneg _)]
  constructor
  · refine le_trans ?_ (log_bounds hz).1
    rw [div_le_div_iff₀ (by positivity) (by positivity)]
    dsimp [z]
    field_simp
    linarith
  · refine le_trans (log_bounds hz).2 ?_
    rw [div_le_div_iff₀ (by positivity) (by positivity)]
    dsimp [z]
    field_simp
    apply sub_nonneg.mp
    ring_nf
    positivity

lemma loss_lower (hs : 0 ≤ s) (ht : 0 ≤ t) (ht2 : t ≤ s^2) :
    2*s / (1+s+s^2) ≤ loss s t := by
  refine (two_level hs).1.trans ?_
  unfold loss
  exact sub_le_sub_left (Real.log_le_log (by positivity) (by linarith)) _

lemma loss_upper (hs : 0 ≤ s) (ht : 0 ≤ t) :
    loss s t ≤ 2*s / (1+s) + (s^2-t)/(1+t) := by
  have u := Real.log_le_sub_one_of_pos (by positivity : 0 < (1+s^2)/(1+t))
  rw [Real.log_div (by positivity) (by positivity),
    show (1+s^2)/(1+t)-1 = (s^2-t)/(1+t) by field_simp; ring] at u
  have h := (two_level hs).2
  unfold loss at *
  linarith

variable {B : Budget}

lemma calibration (hs : 0 ≤ s) (ht : 0 ≤ t) (hts : t ≤ s) (ht2 : t ≤ s^2)
    (small : loss s t < B.cut) : s < B.radius := by
  have rp := B.radius_pos
  have svo : s < 1 := by
    by_contra! hl
    have ll := Real.log_le_log (by norm_num : (0:ℝ) < 2) (by linarith : 2 ≤ 1+s)
    linarith [Real.log_two_gt_d9, loss_floor ht hts,B.cut_small]
  have low := (loss_lower hs ht ht2).trans_lt small
  unfold Budget.cut at low
  rw [div_lt_div_iff₀ (by positivity) (by positivity)] at low
  have prod : s*B.radius ≤ 1 := by
    nlinarith [mul_le_mul_of_nonneg_right svo.le rp.le,B.radius_small]
  by_contra! bad
  nlinarith only [low,mul_nonneg (sub_nonneg.mpr bad) (sub_nonneg.mpr prod)]

/-- The short-direction derivative can be controlled by s alone. Move
from t to s² in the cost and in its derivative with the same correction. -/
lemma bracket (hs : 0 ≤ s) (small : s ≤ B.radius) (ht : 0 ≤ t) (ht2 : t ≤ s^2) :
    loss s t * ((1-s)/(1+s^2)) ≤ 2 * (1/(1+t)-1/(1+s)) := by
  have nn : 0 ≤ (1-s)/(1+s^2) := div_nonneg (by linarith [B.radius_small]) (by positivity)
  have rest : 0 ≤ (s^2-t)*(1+s)/((1+t)*(1+s^2)) :=
    div_nonneg (mul_nonneg (by linarith) (by positivity)) (by positivity)
  refine (mul_le_mul_of_nonneg_right (loss_upper hs ht) nn).trans ?_
  apply sub_nonneg.mp
  convert rest using 1
  field_simp
  ring

lemma log_small (hs : 0 < s) (small : s ≤ B.radius) : 1 ≤ -log s :=
  B.radius_log.trans (neg_le_neg (Real.log_le_log hs small))

lemma xlog_increasing (hx : 0 ≤ x) (hxs : x ≤ s) (small : s ≤ B.radius) :
    x * (-log x) ≤ s * (-log s) := by
  rcases hx.eq_or_lt with rfl | hp
  · rw [zero_mul]
    exact mul_nonneg hxs (neg_nonneg.mpr (Real.log_nonpos hxs (by linarith [B.radius_small])))
  have sp := hp.trans_le hxs
  have tangent := Real.log_le_sub_one_of_pos (div_pos sp hp)
  rw [Real.log_div sp.ne' hp.ne', le_sub_iff_add_le, le_div_iff₀ hp] at tangent
  nlinarith only [tangent, mul_nonneg (sub_nonneg.mpr hxs) (sub_nonneg.mpr (log_small sp small))]

lemma xlog_cap (hs : 0 ≤ s) (small : s ≤ B.radius) :
    s * (-log s) ≤ B.radius * (-log B.radius) :=
  xlog_increasing (B:=B) hs small le_rfl

lemma polynomial_cap (hs : 0 ≤ s) (small : s ≤ B.radius) :
    s + s^2 ≤ B.radius + B.radius^2 :=
  add_le_add small (pow_le_pow_left₀ hs small 2)

/-- The calibrated entropy cost per unit relative time. -/
lemma entropy_cap (hs : 0 ≤ s) (small : s ≤ B.radius)
    (ht : 0 ≤ t) (hts : t ≤ s) (ht2 : t ≤ s^2) :
    t + 2*s*(s * (-log s)) ≤ B.eta * loss s t := by
  have l := (div_le_iff₀ (by positivity)).1 (loss_lower hs ht ht2)
  have l0 := loss_nonneg ht hts
  have den : 1+s+s^2 ≤ 1+B.radius+B.radius^2 := by
    linarith only [polynomial_cap hs small]
  have hsum := l.trans (mul_le_mul_of_nonneg_left den l0)
  have hmul := mul_le_mul_of_nonneg_left (xlog_cap hs small) hs
  have hs2 := mul_le_mul_of_nonneg_left small hs
  have rp := B.radius_pos
  have rl : 0 ≤ -log B.radius := by linarith [B.radius_log]
  have comb := mul_le_mul_of_nonneg_right hsum (by positivity :
    0 ≤ B.radius + 2*B.radius*(-log B.radius))
  have last := mul_le_mul_of_nonneg_left B.entropy l0
  linarith only [hmul,hs2,ht2,comb,last]

lemma log_cost_bound (hs : 0 < s) (ht : 0 ≤ t) (ht2 : t ≤ s^2) :
    log 2 - log (loss s t) ≤ -log s + (s+s^2) := by
  have l := Real.log_le_log (by positivity) (loss_lower hs.le ht ht2)
  rw [Real.log_div (by positivity) (by positivity),
      Real.log_mul (by norm_num) hs.ne'] at l
  linarith only [l, Real.log_le_sub_one_of_pos (by positivity : 0 < 1+s+s^2)]

/-- The scalar logarithmic loss from the derivative estimate, uniform
all the way to vanishing excitation mass. -/
lemma slope_cap (hs : 0 < s) (small : s ≤ B.radius)
    (ht : 0 ≤ t) (ht2 : t ≤ s^2) :
    log 2 - log (loss s t) - B.eps ≤ (1-s)/(1+s^2) * (-log s) := by
  have ln : 0 ≤ -log s := by linarith [log_small hs small]
  have rp := B.radius_pos
  have prod : (1+s)*(s*(-log s)) ≤ (1+B.radius)*(B.radius*(-log B.radius)) :=
    mul_le_mul (by linarith) (xlog_cap hs.le small) (by positivity) (by positivity)
  have extra : (s+s^2)/(1+s^2)*(-log s) ≤ (1+s)*(s*(-log s)) := by
    rw [show (1+s)*(s*(-log s)) = (s+s^2)*(-log s) by ring]
    apply mul_le_mul_of_nonneg_right _ ln
    exact div_le_self (by positivity) (by nlinarith)
  have eq : (1-s)/(1+s^2) * (-log s) + (s+s^2)/(1+s^2)*(-log s) = -log s := by
    field_simp
    ring
  linarith only [prod,extra,eq,polynomial_cap hs.le small,log_cost_bound hs ht ht2,B.error]

#print axioms calibration
#print axioms bracket
#print axioms entropy_cap
#print axioms slope_cap

end YMR134
end
