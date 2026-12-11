import AxisCost

/-! Exact scalar estimates from the two positive center-sector traces.
A,B denote the even and odd partition values at time t; C,D are their values
at 2t. Their sum is the periodic partition and their difference the twist. -/
set_option autoImplicit false
noncomputable section
namespace YMA08
open Finset

theorem ratio_bounds {A B : ℝ} (ap : 0 < A) (bn : 0 ≤ B) (lt : B < A) :
    let r := B/A
    0 ≤ r ∧ r ≤ (Real.log (A+B)-Real.log (A-B))/2 ∧
      (r ≤ 1/100 → Real.log (A+B)-Real.log (A-B) ≤ 201/100*r) := by
  let r := B/A
  have rn : 0 ≤ r := div_nonneg bn ap.le
  have r1 : r < 1 := (div_lt_one ap).mpr lt
  have s : 0 < A+B := by linarith
  have d : 0 < A-B := by linarith
  have formula : Real.log (A+B)-Real.log (A-B) = Real.log ((1+r)/(1-r)) := by
    rw [←Real.log_div s.ne' d.ne']
    congr 1
    dsimp [r]
    field_simp
  change 0≤r ∧ _ ∧ _
  rw [formula]
  have low := Real.sum_range_le_log_div rn r1 1
  norm_num at low
  refine ⟨rn,by linarith,?_⟩
  intro small
  have high := Real.log_div_le_sum_range_add rn r1 0
  norm_num at high
  have sq := pow_le_pow_left₀ rn small 2
  have den : 0 < 1-r^2 := by nlinarith
  have room : 200/201 ≤ 1-r^2 := by nlinarith
  have pr := mul_le_mul_of_nonneg_right room rn
  have h : r/(1-r^2) ≤ (201/200)*r := (div_le_iff₀ den).mpr (by nlinarith only [pr])
  linarith

theorem exp_small {x a : ℝ} (xa : x ≤ a) (ha : a < 1) : Real.exp x ≤ 1/(1-a) := by
  have e := Real.add_one_le_exp (-x)
  rw [Real.exp_neg] at e
  have pos := Real.exp_pos x
  have h : (1-x)*Real.exp x ≤ 1 := by
    apply (le_div_iff₀ pos).mp
    simpa only [one_div,sub_eq_add_neg,add_comm] using e
  apply (le_div_iff₀ (sub_pos.mpr ha)).mpr
  nlinarith [mul_nonneg pos.le (sub_nonneg.mpr xa)]

/-- At a small periodic cost, the neutral-sector cost comparison and base
flux estimate are consequences of the two sector trace inequalities. -/
theorem sector_seed {A B C D : ℝ} (ap : 0 < A) (bp : 0 < B) (lt : B < A)
    (cp : 0 < C) (dp : 0 < D) (cA : C ≤ A^2) (dB : D ≤ B^2)
    (small : 2*Real.log (A+B)-Real.log (C+D) ≤ 1/200) :
    B/A ≤ 1/300 ∧ 2*Real.log A-Real.log C ≤ 2*Real.log (A+B)-Real.log (C+D) := by
  let p := 2*Real.log (A+B)-Real.log (C+D)
  let E := Real.exp p
  let r := B/A
  have rn : 0 ≤ r := div_nonneg bp.le ap.le
  have r1 : r ≤ 1 := (div_le_one ap).mpr lt.le
  have br : B=r*A := by dsimp [r]; field_simp
  have ep : 0 < E := Real.exp_pos _
  have er : E=(A+B)^2/(C+D) := by
    simp [E,p,Real.exp_sub,two_mul,Real.exp_add,pow_two,Real.exp_log (by linarith : 0 < A+B),Real.exp_log (by linarith : 0 < C+D)]
  have eq := (eq_div_iff (by linarith : C+D ≠ 0)).mp er
  have up : E ≤ 200/199 := by
    simpa only [show 1/(1-(1/200:ℝ))=200/199 by norm_num] using exp_small small (by norm_num)
  have purity : E*(C+D) ≤ E*(A^2+B^2) := mul_le_mul_of_nonneg_left (add_le_add cA dB) ep.le
  have frac : 2*r ≤ (E-1)*(1+r^2) := by
    apply (mul_le_mul_iff_of_pos_right (sq_pos_of_pos ap)).mp
    rw [br] at eq purity
    nlinarith only [eq,purity]
  have fr := mul_le_mul_of_nonneg_right (sub_le_sub_right up 1) (by positivity : 0 ≤ 1+r^2)
  have rsq1 : r^2 ≤ 1 := by simpa using pow_le_pow_left₀ rn r1 2
  have rough : r ≤ 1/199 := by nlinarith only [frac,fr,rsq1]
  have rsq := pow_le_pow_left₀ rn rough 2
  refine ⟨by nlinarith only [frac,fr,rsq],?_⟩
  have db : D ≤ r^2*A^2 := by simpa only [br,mul_pow] using dB
  have edb := mul_le_mul_of_nonneg_left db ep.le
  have eu := mul_le_mul_of_nonneg_right (show E≤2 by linarith) (by positivity : 0 ≤ r^2*A^2)
  have rp : 0 ≤ 2*r-r^2 := by nlinarith [mul_nonneg rn (sub_nonneg.mpr r1)]
  have exposure := mul_nonneg rp (sq_nonneg A)
  have neutral : A^2 ≤ E*C := by rw [br] at eq; nlinarith only [eq,edb,eu,exposure]
  apply Real.exp_le_exp.mp
  change Real.exp (2*Real.log A-Real.log C) ≤ E
  rw [Real.exp_sub,two_mul (Real.log A),Real.exp_add,Real.exp_log ap,Real.exp_log cp,←pow_two]
  exact (div_le_iff₀ cp).mpr neutral

#print axioms ratio_bounds
#print axioms sector_seed
end YMA08
end
