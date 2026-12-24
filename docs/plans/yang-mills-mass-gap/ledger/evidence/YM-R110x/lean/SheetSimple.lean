import SheetGroup
import YM.Gauge.Casimir
import Mathlib.Analysis.Real.Pi.Bounds
/-!
# YM-R110x: the group `sheetGroup` satisfies the hypotheses of the source and of Proposition 8

* `sheetGroup_simple`: the hypothesis `Simple` of the patched source (the copies of SU(2) are permuted transitively);
* `casimir_ge`, `slope_ge`: the Casimir number is at least 288, so the slope is at least `11 * 288 / (24 π²) > 13`, more than
  the `9 + 1/16` that `SectorWeights.sectors_keep` needs.
-/
set_option autoImplicit false
noncomputable section
namespace YM.Sheets
open Matrix Set YM.Gauge
open scoped BigOperators InnerProductSpace Matrix.Norms.Frobenius

/-- The numbering in the form of `Copies.lean`. -/
def numC : Copy × Fin 2 × Mult ≃ Fin (1151 + 1) where
  toFun p := num (label (p.1, p.2.2), p.2.1)
  invFun a := ((label.symm (num.symm a).1).1, (num.symm a).2, (label.symm (num.symm a).1).2)
  left_inv p := by simp
  right_inv a := by simp

theorem smat_copies (u : Copy → M2) : smat u 0 = copies numC u := by
  apply ext_copies numC
  rintro ⟨c, i, m⟩ ⟨d, j, l⟩
  change smat u 0 (num (label (c, m), i)) (num (label (d, l), j)) = _
  rw [smat_apply, copies_apply, copy_label, th_zero, sg_zero, zero_add]
  simp [label.injective.eq_iff, Prod.mk.injEq]

/-- Matrices in SU(2) as elements of the group. -/
def toQ (u : Copy → M2) (hu : ∀ c, u c ∈ Gauge.SU2) : Copy → Q := fun c =>
  ⟨u c, Matrix.mem_specialUnitaryGroup_iff.2 ⟨Matrix.mem_unitaryGroup_iff.2 (hu c).1, (hu c).2⟩⟩

theorem copies_mem (u : Copy → M2) (hu : ∀ c, u c ∈ Gauge.SU2) : copies numC u ∈ range sheetGroup.mat :=
  ⟨Phi (toQ u hu) 0, smat_copies u⟩

theorem Phi_pow (u : Copy → Q) (x : Comp) (k : ℕ) : ∃ v, Phi u x ^ k = Phi v (k • x) := by
  induction k with
  | zero => exact ⟨fun _ => 1, by rw [pow_zero, zero_smul, Phi_one]⟩
  | succ k ih =>
    obtain ⟨v, hv⟩ := ih
    exact ⟨_, by rw [pow_succ, hv, Phi_mul, succ_nsmul]⟩

theorem mat_pow (g : sheetGroup.El) (k : ℕ) : sheetGroup.mat (g ^ k) = sheetGroup.mat g ^ k := by
  induction k with
  | zero => rfl
  | succ k ih => rw [pow_succ, pow_succ, ← ih]; rfl

theorem twelve : ∀ x : Comp, 12 • x = 0 := by
  have h1 : ∀ a : ZMod 6, 12 • a = 0 := by decide
  have h2 : ∀ a : ZMod 12, 12 • a = 0 := by decide
  have h3 : ∀ a : ZMod 2, 12 • a = 0 := by decide
  rintro ⟨a, b, c, d, e⟩
  exact Prod.ext (h1 a) (Prod.ext (h2 b) (Prod.ext (h3 c) (Prod.ext (h3 d) (h3 e))))

theorem Q_mem (u : Q) : u.1 ∈ Gauge.SU2 := ⟨Q_unitary u, (Matrix.mem_specialUnitaryGroup_iff.1 u.2).2⟩

theorem sheetGroup_simple : sheetGroup.Simple := by
  refine simple_of_copies sheetGroup numC (N := 12) (by norm_num) copies_mem ?_ ?_
  · rintro _ ⟨g, rfl⟩
    obtain ⟨x, u, rfl⟩ := Phi_surj g
    obtain ⟨v, hv⟩ := Phi_pow u x 12
    refine ⟨fun c => (v c).1, fun c => Q_mem (v c), ?_⟩
    rw [← mat_pow, hv, twelve, mat_Phi, smat_copies]
    rfl
  · intro c d
    obtain ⟨x, hx⟩ := copy_surj (d - c)
    refine ⟨Phi (fun _ => 1) x, 1, Gauge.SU2_one, fun y => ?_⟩
    rw [show star (1 : M2) * y * 1 = y by simp]
    change smat (fun _ => ((1 : Q) : M2)) x * copies numC (Pi.single c y) * star (smat (fun _ => ((1 : Q) : M2)) x) =
      copies numC (Pi.single d y)
    have h1 : ((1 : Q) : M2) = 1 := rfl
    have h2 : smat (fun _ => ((1 : Q) : M2)) x * star (smat (fun _ => ((1 : Q) : M2)) x) = 1 :=
      smat_unitary (fun _ => by rw [h1]; simp) x
    have h3 : smat (fun _ => ((1 : Q) : M2)) x * smat (Pi.single c y) 0 = smat (Pi.single d y) 0 * smat (fun _ => ((1 : Q) : M2)) x := by
      rw [smat_mul, smat_mul, add_zero, zero_add]
      congr 1
      funext a
      rw [om_zero_left, om_zero_right, sg_zero, h1, one_mul, mul_one, hx]
      congr 1
      by_cases h : a = d
      · subst h; simp
      · rw [Pi.single_eq_of_ne h, Pi.single_eq_of_ne]
        intro h4
        apply h
        have : a = a - (d - c) + (d - c) := by abel
        rw [this, h4]; abel
    rw [← smat_copies, ← smat_copies, h3, mul_assoc, h2, mul_one]

/-! ### The slope -/

/-- A quaternion unit in the copy 0. -/
def qm (k : Fin 3) : sheetGroup.Mat := copies numC (Pi.single 0 (quat k))
def qc (k : Fin 3) : sheetGroup.Color := sheetGroup.projectColor (qm k)

theorem qc_mat (k : Fin 3) : sheetGroup.colorMat (qc k) = qm k :=
  sheetGroup.colorMat_project_self (quat_mem sheetGroup numC copies_mem 0 k)

theorem quat_trace (k l : Fin 3) : (quat k * quat l).trace.re = if k = l then -2 else 0 := by
  fin_cases k <;> fin_cases l <;> simp [quat, Matrix.trace_fin_two] <;> norm_num

theorem copies_trace (u : Copy → M2) : (copies numC u).trace = 16 * ∑ c, (u c).trace := by
  rw [Matrix.trace, ← numC.sum_comp, Fintype.sum_prod_type, Finset.mul_sum]
  refine Finset.sum_congr rfl fun c _ => ?_
  rw [Fintype.sum_prod_type]
  simp only [Matrix.diag_apply, copies_apply, and_self, if_true, Finset.sum_const, Finset.card_univ, nsmul_eq_mul]
  rw [← Finset.mul_sum]
  congr 1

theorem raw_trace (k l : Fin 3) : (copies numC (Pi.single 0 (quat k)) * copies numC (Pi.single 0 (quat l))).trace.re =
    16 * (quat k * quat l).trace.re := by
  rw [copies_mul, copies_trace, Finset.sum_eq_single 0]
  · rw [Pi.single_eq_same, Pi.single_eq_same]
    rw [show (16 : ℂ) = ((16 : ℝ) : ℂ) by norm_num, Complex.re_ofReal_mul]
  · intro c _ hc; simp [Pi.single_eq_of_ne hc]
  · intro h; exact absurd (Finset.mem_univ _) h

theorem raw_bracket (k : Fin 3) : copies numC (Pi.single 0 (quat k)) * copies numC (Pi.single 0 (quat (k+1))) -
    copies numC (Pi.single 0 (quat (k+1))) * copies numC (Pi.single 0 (quat k)) =
      (2:ℝ) • copies numC (Pi.single 0 (quat (k+2))) := by
  rw [copies_bracket, Pi.single_eq_same, quat_bracket, Pi.single_smul, map_smul]

theorem qc_inner (k l : Fin 3) : ⟪qc k, qc l⟫_ℝ = if k = l then 1/36 else 0 := by
  have h1 := sheetGroup.trace_color (qc k) (qc l)
  have hd : (sheetGroup.repDim : ℝ) = 1152 := by
    change ((1151 + 1 : ℕ) : ℝ) = 1152
    norm_num
  rw [qc_mat, qc_mat, hd] at h1
  have h2 : (qm k * qm l).trace.re = 16 * (quat k * quat l).trace.re := raw_trace k l
  rw [h2, quat_trace] at h1
  split_ifs at h1 ⊢ <;> linarith

theorem qc_ad (k : Fin 3) : sheetGroup.ad (qc k) (qc (k+1)) = (2:ℝ) • qc (k+2) := by
  apply sheetGroup.colorMat_injective
  rw [colorMat_ad, map_smul, qc_mat, qc_mat, qc_mat]
  exact raw_bracket k

/-- The orthonormal vectors in the directions of the quaternion units. -/
def vc (k : Fin 3) : sheetGroup.Color := (6:ℝ) • qc k

theorem vc_orthonormal : Orthonormal ℝ vc := by
  rw [orthonormal_iff_ite]
  intro k l
  unfold vc
  rw [real_inner_smul_left, real_inner_smul_right, qc_inner]
  split_ifs <;> norm_num

theorem ad_vc (k : Fin 3) (hk : k ≠ 0) : ‖sheetGroup.ad (qc 0) (vc k)‖ ^ 2 = 4 := by
  have h1 : ∃ l : Fin 3, ∃ s : ℝ, s ^ 2 = 1 ∧ sheetGroup.ad (qc 0) (qc k) = (2 * s) • qc l := by
    have h0 : k = 1 ∨ k = 2 := by revert k; decide
    rcases h0 with rfl | rfl
    · exact ⟨2, 1, by norm_num, by have := qc_ad 0; simpa using this⟩
    · refine ⟨1, -1, by norm_num, ?_⟩
      have h2 : sheetGroup.ad (qc 2) (qc 0) = (2:ℝ) • qc 1 := qc_ad 2
      have h3 : sheetGroup.ad (qc 0) (qc 2) = - sheetGroup.ad (qc 2) (qc 0) := by
        apply sheetGroup.colorMat_injective
        rw [colorMat_ad, map_neg, colorMat_ad]; abel
      rw [h3, h2]; module
  obtain ⟨l, s, hs, h2⟩ := h1
  unfold vc
  rw [map_smul, h2, ← real_inner_self_eq_norm_sq, real_inner_smul_left, real_inner_smul_right, real_inner_smul_left,
    real_inner_smul_right, qc_inner, if_pos rfl]
  linear_combination 4 * hs

theorem casimir_ge : 288 ≤ sheetGroup.casimir := by
  have h1 := trace_adjoint sheetGroup_simple (qc 0) (qc 0)
  rw [qc_inner, if_pos rfl] at h1
  let b := EuclideanSpace.basisFun sheetGroup.ColorIndex ℝ
  have h2 := minusKilling_sq (qc 0) b
  change - LinearMap.trace ℝ sheetGroup.Color (sheetGroup.ad (qc 0) * sheetGroup.ad (qc 0)) = _ at h2
  rw [h1] at h2
  have h3 : ∀ i, ∑ k ∈ ({1, 2} : Finset (Fin 3)), ‖⟪sheetGroup.ad (qc 0) (vc k), b i⟫_ℝ‖ ^ 2 ≤
      ‖sheetGroup.ad (qc 0) (b i)‖ ^ 2 := by
    intro i
    refine le_trans (le_of_eq (Finset.sum_congr rfl fun k _ => ?_))
      (vc_orthonormal.sum_inner_products_le (sheetGroup.ad (qc 0) (b i)) (s := {1, 2}))
    rw [ad_skew, norm_neg]
  have h4 : ∑ i, ∑ k ∈ ({1, 2} : Finset (Fin 3)), ‖⟪sheetGroup.ad (qc 0) (vc k), b i⟫_ℝ‖ ^ 2 = 8 := by
    rw [Finset.sum_comm]
    have h5 : ∀ k ∈ ({1, 2} : Finset (Fin 3)), ∑ i, ‖⟪sheetGroup.ad (qc 0) (vc k), b i⟫_ℝ‖ ^ 2 = 4 := by
      intro k hk
      rw [b.sum_sq_norm_inner_left, ad_vc]
      rintro rfl
      simp at hk
    rw [Finset.sum_congr rfl h5, Finset.sum_pair (by decide)]; norm_num
  have h6 := Finset.sum_le_sum fun i (_ : i ∈ Finset.univ) => h3 i
  rw [h4, ← h2] at h6
  linarith

theorem slope_ge : 9 ≤ sheetGroup.slopeConstant - 1/16 := by
  have h1 := casimir_ge
  have h2 : Real.pi ^ 2 < 10 := by nlinarith [Real.pi_lt_d2, Real.pi_gt_three]
  have h3 : 0 < Real.pi ^ 2 := by positivity
  unfold Gauge.slopeConstant
  rw [le_sub_iff_add_le, le_div_iff₀ (by positivity)]
  linarith
end YM.Sheets
#print axioms YM.Sheets.sheetGroup_simple
#print axioms YM.Sheets.slope_ge
