import SheetSimple
/-!
# YM-R110x: the Casimir number of `sheetGroup` is 288

`casimir_eq : sheetGroup.casimir = 288`, hence `slope_eq : sheetGroup.slopeConstant = 132 / π²` and
`slope_copy : sheetGroup.slopeConstant / 36 = 11 / (3 π²)`, the one-loop slope of SU(2) for each of the 36 copies.

`SheetSimple.casimir_ge` has the lower bound.  For the value one needs the whole Lie algebra: by `lie_copies` every colour
`y` has a matrix with a skew block `x c` of trace zero in every copy (`color_blocks`).  Then
`ad (qc 0) y = 2 a₁ qc 2 - 2 a₂ qc 1` with the coefficients `a = coef (x 0)` (`ad_q0`), `⟪qc k, y⟫ = a k / 36` (`inner_qc`),
so `‖ad (qc 0) y‖² = 4 (⟪vc 1, y⟫² + ⟪vc 2, y⟫²)` (`ad_point`), and the sum over an orthonormal basis is 8.
-/
set_option autoImplicit false
set_option maxHeartbeats 400000
noncomputable section
namespace YM.Sheets
open Matrix Set YM.Gauge
open scoped BigOperators InnerProductSpace Matrix.Norms.Frobenius

namespace Cas

/-- The matrix of a colour: a skew block of trace zero in every copy. -/
theorem color_blocks (y : sheetGroup.Color) :
    ∃ x : Copy → M2, (∀ c, Su (x c)) ∧ sheetGroup.colorMat y = copies numC x := by
  refine lie_copies sheetGroup numC (N := 12) (by norm_num) ?_ (sheetGroup.colorMat_mem y)
  rintro _ ⟨g, rfl⟩
  obtain ⟨x, u, rfl⟩ := Phi_surj g
  obtain ⟨v, hv⟩ := Phi_pow u x 12
  refine ⟨fun c => (v c).1, fun c => Q_mem (v c), ?_⟩
  rw [← mat_pow, hv, twelve, mat_Phi, smat_copies]
  rfl

/-- The bracket of the first quaternion unit with a skew matrix of trace zero. -/
theorem bracket_q0 {x : M2} (h : Su x) :
    quat 0 * x - x * quat 0 = (2 * coef x 1) • quat 2 - (2 * coef x 2) • quat 1 := by
  have hy := su_form h
  rw [Fin.sum_univ_three] at hy
  generalize coef x = a at hy ⊢
  subst hy
  ext i j
  apply Complex.ext <;> fin_cases i <;> fin_cases j <;> simp [quat] <;> ring

/-- The trace of a quaternion unit times a skew matrix of trace zero. -/
theorem trace_quat_su {z : M2} (h : Su z) (k : Fin 3) : (quat k * z).trace.re = -2 * coef z k := by
  have hy := su_form h
  rw [Fin.sum_univ_three] at hy
  generalize coef z = a at hy ⊢
  subst hy
  fin_cases k <;> simp [quat, Matrix.trace_fin_two] <;> ring

/-- The bracket of the first unit in the copy 0 with a matrix of the Lie algebra. -/
theorem raw_ad {x : Copy → M2} (hx : ∀ c, Su (x c)) :
    copies numC (Pi.single 0 (quat 0)) * copies numC x - copies numC x * copies numC (Pi.single 0 (quat 0)) =
      (2 * coef (x 0) 1) • copies numC (Pi.single 0 (quat 2)) -
        (2 * coef (x 0) 2) • copies numC (Pi.single 0 (quat 1)) := by
  rw [copies_bracket, bracket_q0 (hx 0), Pi.single_sub, Pi.single_smul, Pi.single_smul, map_sub, map_smul, map_smul]

/-- The trace of the unit `k` in the copy 0 times a matrix of the Lie algebra. -/
theorem raw_tr {x : Copy → M2} (hx : ∀ c, Su (x c)) (k : Fin 3) :
    (copies numC (Pi.single 0 (quat k)) * copies numC x).trace.re = -32 * coef (x 0) k := by
  rw [copies_mul, copies_trace, Finset.sum_eq_single 0]
  · rw [Pi.single_eq_same, show (16 : ℂ) = ((16 : ℝ) : ℂ) by norm_num, Complex.re_ofReal_mul, trace_quat_su (hx 0)]
    ring
  · intro c _ hc; simp [Pi.single_eq_of_ne hc]
  · intro h; exact absurd (Finset.mem_univ _) h

theorem ad_q0 (y : sheetGroup.Color) {x : Copy → M2} (hx : ∀ c, Su (x c))
    (hy : sheetGroup.colorMat y = copies numC x) :
    sheetGroup.ad (qc 0) y = (2 * coef (x 0) 1) • qc 2 - (2 * coef (x 0) 2) • qc 1 := by
  apply sheetGroup.colorMat_injective
  rw [colorMat_ad, map_sub, map_smul, map_smul, qc_mat, qc_mat, qc_mat, hy]
  exact raw_ad hx

theorem inner_qc (y : sheetGroup.Color) {x : Copy → M2} (hx : ∀ c, Su (x c))
    (hy : sheetGroup.colorMat y = copies numC x) (k : Fin 3) : ⟪qc k, y⟫_ℝ = coef (x 0) k / 36 := by
  have h1 := sheetGroup.trace_color (qc k) y
  have hd : (sheetGroup.repDim : ℝ) = 1152 := by
    change ((1151 + 1 : ℕ) : ℝ) = 1152
    norm_num
  rw [qc_mat, hy, hd] at h1
  have h2 : -(copies numC (Pi.single 0 (quat k)) * copies numC x).trace.re = 1152 * ⟪qc k, y⟫_ℝ := h1
  rw [raw_tr hx k] at h2
  linarith

/-- The adjoint action of the first unit, in terms of two inner products. -/
theorem ad_point (y : sheetGroup.Color) :
    ‖sheetGroup.ad (qc 0) y‖ ^ 2 = 4 * (‖⟪vc 1, y⟫_ℝ‖ ^ 2 + ‖⟪vc 2, y⟫_ℝ‖ ^ 2) := by
  obtain ⟨x, hx, hy⟩ := color_blocks y
  have e1 : ⟪vc 1, y⟫_ℝ = coef (x 0) 1 / 6 := by
    unfold vc; rw [real_inner_smul_left, inner_qc y hx hy]; ring
  have e2 : ⟪vc 2, y⟫_ℝ = coef (x 0) 2 / 6 := by
    unfold vc; rw [real_inner_smul_left, inner_qc y hx hy]; ring
  have n1 : ‖qc 1‖ ^ 2 = 1 / 36 := by rw [← real_inner_self_eq_norm_sq, qc_inner, if_pos rfl]
  have n2 : ‖qc 2‖ ^ 2 = 1 / 36 := by rw [← real_inner_self_eq_norm_sq, qc_inner, if_pos rfl]
  have o : ⟪qc 2, qc 1⟫_ℝ = 0 := by rw [qc_inner, if_neg (by decide)]
  rw [ad_q0 y hx hy, e1, e2, norm_sub_sq_real, norm_smul, norm_smul, mul_pow, mul_pow, n1, n2,
    real_inner_smul_left, real_inner_smul_right, o]
  simp only [Real.norm_eq_abs, sq_abs]
  ring

end Cas
open Cas

/-- **The Casimir number of the group.** -/
theorem casimir_eq : sheetGroup.casimir = 288 := by
  have h1 := trace_adjoint sheetGroup_simple (qc 0) (qc 0)
  rw [qc_inner, if_pos rfl] at h1
  let b := EuclideanSpace.basisFun sheetGroup.ColorIndex ℝ
  have h2 := minusKilling_sq (qc 0) b
  change - LinearMap.trace ℝ sheetGroup.Color (sheetGroup.ad (qc 0) * sheetGroup.ad (qc 0)) = _ at h2
  rw [h1] at h2
  have h3 : ∑ i, ‖sheetGroup.ad (qc 0) (b i)‖ ^ 2 = 8 := by
    simp_rw [ad_point]
    rw [← Finset.mul_sum, Finset.sum_add_distrib, b.sum_sq_norm_inner_left, b.sum_sq_norm_inner_left,
      vc_orthonormal.1 1, vc_orthonormal.1 2]
    norm_num
  rw [h3] at h2
  linarith

/-- The slope of the coupling. -/
theorem slope_eq : sheetGroup.slopeConstant = 132 / Real.pi ^ 2 := by
  have h : Real.pi ^ 2 ≠ 0 := pow_ne_zero 2 Real.pi_ne_zero
  unfold Gauge.slopeConstant
  rw [casimir_eq]
  field_simp
  ring

/-- For each of the 36 copies this is the one-loop slope of SU(2). -/
theorem slope_copy : sheetGroup.slopeConstant / 36 = 11 / (3 * Real.pi ^ 2) := by
  have h : Real.pi ^ 2 ≠ 0 := pow_ne_zero 2 Real.pi_ne_zero
  rw [slope_eq]
  field_simp
  ring

/-- The bound that Theorem 1 states. -/
theorem slope_13 : 13 ≤ sheetGroup.slopeConstant - 1 / 16 := by
  have h2 : Real.pi ^ 2 < 10 := by nlinarith [Real.pi_lt_d2, Real.pi_gt_three]
  have h3 : 0 < Real.pi ^ 2 := by positivity
  rw [slope_eq, le_sub_iff_add_le, le_div_iff₀ h3]
  linarith

end YM.Sheets
#print axioms YM.Sheets.casimir_eq
#print axioms YM.Sheets.slope_eq
#print axioms YM.Sheets.slope_copy
#print axioms YM.Sheets.slope_13
