import Copies
import Mathlib.Analysis.Real.Pi.Bounds
/-!
# YM-R110xy: the Casimir number and the slope of a group made of copies of SU(2)

`G` is a closed matrix group as in `simple_of_copies` (`Copies.lean`): its identity component consists of copies of SU(2),
numbered by `C`, with one multiplicity `M`, and some power of every element lies in it.  If `G` satisfies `Simple`, then

* **`casimir_of_copies`**: the Casimir number is `8 * card C`;
* **`slope_of_copies`**: the slope of the coupling is `card C` times `11 / (3 π²)`, the one-loop slope of SU(2).

For the group of the text (36 copies) this is `SheetCasimir.lean` (YM-R110xg).  The proof is the same.
-/
set_option autoImplicit false
set_option maxHeartbeats 400000
set_option linter.unusedSectionVars false
noncomputable section
namespace YM.Gauge
open Matrix Set
open scoped BigOperators InnerProductSpace Matrix.Norms.Frobenius

/-- The bracket of the first quaternion unit with a skew matrix of trace zero. -/
theorem quat_bracket_su {x : M2} (h : Su x) :
    quat 0 * x - x * quat 0 = (2 * coef x 1) • quat 2 - (2 * coef x 2) • quat 1 := by
  have hy := su_form h
  rw [Fin.sum_univ_three] at hy
  generalize coef x = a at hy ⊢
  subst hy
  ext i j
  apply Complex.ext <;> fin_cases i <;> fin_cases j <;> simp [quat] <;> ring

/-- The trace of a quaternion unit times a skew matrix of trace zero. -/
theorem quat_trace_su {z : M2} (h : Su z) (k : Fin 3) : (quat k * z).trace.re = -2 * coef z k := by
  have hy := su_form h
  rw [Fin.sum_univ_three] at hy
  generalize coef z = a at hy ⊢
  subst hy
  fin_cases k <;> simp [quat, Matrix.trace_fin_two] <;> ring

theorem coef_quat (k l : Fin 3) : coef (quat l) k = if k = l then 1 else 0 := by
  fin_cases k <;> fin_cases l <;> simp [coef, quat]

section
variable {C M : Type} [Fintype C] [DecidableEq C] [Fintype M] [DecidableEq M]

theorem trace_copies {r : ℕ} (e : C × Fin 2 × M ≃ Fin r) (u : C → M2) :
    (copies e u).trace = ((Fintype.card M : ℝ) : ℂ) * ∑ c, (u c).trace := by
  rw [Matrix.trace, ← e.sum_comp, Fintype.sum_prod_type, Finset.mul_sum]
  refine Finset.sum_congr rfl fun c _ => ?_
  rw [Fintype.sum_prod_type]
  simp only [Matrix.diag_apply, copies_apply, and_self, if_true, Finset.sum_const, Finset.card_univ, nsmul_eq_mul]
  rw [← Finset.mul_sum, Complex.ofReal_natCast]
  rfl

theorem trace_single {r : ℕ} (e : C × Fin 2 × M ≃ Fin r) (c : C) (a : M2) (x : C → M2) :
    (copies e (Pi.single c a) * copies e x).trace = ((Fintype.card M : ℝ) : ℂ) * (a * x c).trace := by
  rw [copies_mul, trace_copies, Finset.sum_eq_single c]
  · rw [Pi.single_eq_same]
  · intro d _ hd; simp [Pi.single_eq_of_ne hd]
  · intro h; exact absurd (Finset.mem_univ _) h

variable (G : Gauge) (e : C × Fin 2 × M ≃ Fin G.repDim)

include e in
theorem rep_card : (G.repDim : ℝ) = 2 * Fintype.card C * Fintype.card M := by
  have h := Fintype.card_congr e
  rw [Fintype.card_prod, Fintype.card_prod, Fintype.card_fin, Fintype.card_fin] at h
  rw [← h]; push_cast; ring

/-- The color of a quaternion unit in the copy `c`. -/
def unitColor (c : C) (k : Fin 3) : G.Color := G.projectColor (copies e (Pi.single c (quat k)))

variable {G}

theorem unit_mat (h1 : ∀ u : C → M2, (∀ c, u c ∈ SU2) → copies e u ∈ range G.mat) (c : C) (k : Fin 3) :
    G.colorMat (unitColor G e c k) = copies e (Pi.single c (quat k)) := G.colorMat_project_self (quat_mem G e h1 c k)

theorem unit_inner [Nonempty M] (h1 : ∀ u : C → M2, (∀ c, u c ∈ SU2) → copies e u ∈ range G.mat) (c : C) (k : Fin 3)
    (y : G.Color) {x : C → M2} (hx : ∀ c, Su (x c)) (hy : G.colorMat y = copies e x) :
    ⟪unitColor G e c k, y⟫_ℝ = coef (x c) k / Fintype.card C := by
  have h := G.trace_color (unitColor G e c k) y
  rw [unit_mat e h1, hy, trace_single, rep_card G e, Complex.re_ofReal_mul, quat_trace_su (hx c)] at h
  haveI : Nonempty C := ⟨c⟩
  have h2 : (Fintype.card C : ℝ) ≠ 0 := Nat.cast_ne_zero.2 Fintype.card_ne_zero
  have h3 : (Fintype.card M : ℝ) ≠ 0 := Nat.cast_ne_zero.2 Fintype.card_ne_zero
  rw [eq_div_iff h2]
  have h4 : (Fintype.card M : ℝ) * (⟪unitColor G e c k, y⟫_ℝ * Fintype.card C - coef (x c) k) = 0 := by
    change -((Fintype.card M : ℝ) * (-2 * coef (x c) k)) =
      2 * (Fintype.card C : ℝ) * (Fintype.card M : ℝ) * ⟪unitColor G e c k, y⟫_ℝ at h
    linear_combination (-1/2) * h
  exact sub_eq_zero.1 ((mul_eq_zero.1 h4).resolve_left h3)

theorem quat_single_su (c : C) (k : Fin 3) (d : C) : Su ((Pi.single c (quat k) : C → M2) d) := by
  by_cases h : d = c
  · subst h; rw [Pi.single_eq_same]; exact quat_su k
  · rw [Pi.single_eq_of_ne h]
    constructor <;> simp

theorem unit_units [Nonempty M] (h1 : ∀ u : C → M2, (∀ c, u c ∈ SU2) → copies e u ∈ range G.mat) (c : C) (k l : Fin 3) :
    ⟪unitColor G e c k, unitColor G e c l⟫_ℝ = if k = l then 1 / (Fintype.card C : ℝ) else 0 := by
  rw [unit_inner e h1 c k _ (quat_single_su c l) (unit_mat e h1 c l), Pi.single_eq_same, coef_quat]
  split_ifs <;> simp

/-- The adjoint action of the first unit, in terms of two inner products. -/
theorem unit_ad [Nonempty M] (h1 : ∀ u : C → M2, (∀ c, u c ∈ SU2) → copies e u ∈ range G.mat) (c : C)
    (y : G.Color) {x : C → M2} (hx : ∀ c, Su (x c)) (hy : G.colorMat y = copies e x) :
    ‖G.ad (unitColor G e c 0) y‖ ^ 2 =
      4 * Fintype.card C * (‖⟪unitColor G e c 1, y⟫_ℝ‖ ^ 2 + ‖⟪unitColor G e c 2, y⟫_ℝ‖ ^ 2) := by
  have hn : (Fintype.card C : ℝ) ≠ 0 := by
    haveI : Nonempty C := ⟨c⟩
    exact Nat.cast_ne_zero.2 Fintype.card_ne_zero
  have e0 : G.ad (unitColor G e c 0) y =
      (2 * coef (x c) 1) • unitColor G e c 2 - (2 * coef (x c) 2) • unitColor G e c 1 := by
    apply G.colorMat_injective
    rw [colorMat_ad, map_sub, map_smul, map_smul, unit_mat e h1, unit_mat e h1, unit_mat e h1, hy, copies_bracket,
      quat_bracket_su (hx c), Pi.single_sub, Pi.single_smul, Pi.single_smul, map_sub, map_smul, map_smul]
  have n1 : ‖unitColor G e c 1‖ ^ 2 = 1 / (Fintype.card C : ℝ) := by
    rw [← real_inner_self_eq_norm_sq, unit_units e h1, if_pos rfl]
  have n2 : ‖unitColor G e c 2‖ ^ 2 = 1 / (Fintype.card C : ℝ) := by
    rw [← real_inner_self_eq_norm_sq, unit_units e h1, if_pos rfl]
  have o : ⟪unitColor G e c 2, unitColor G e c 1⟫_ℝ = 0 := by rw [unit_units e h1, if_neg (by decide)]
  rw [e0, unit_inner e h1 c 1 y hx hy, unit_inner e h1 c 2 y hx hy, norm_sub_sq_real, norm_smul, norm_smul, mul_pow,
    mul_pow, n1, n2, real_inner_smul_left, real_inner_smul_right, o]
  simp only [Real.norm_eq_abs, sq_abs]
  field_simp
  ring

/-- **The Casimir number of a group made of copies of SU(2)** is 8 times the number of copies. -/
theorem casimir_of_copies [Nonempty C] [Nonempty M] {N : ℕ} (hN : 0 < N) (hs : G.Simple)
    (h1 : ∀ u : C → M2, (∀ c, u c ∈ SU2) → copies e u ∈ range G.mat)
    (h2 : ∀ A ∈ range G.mat, ∃ u : C → M2, (∀ c, u c ∈ SU2) ∧ A ^ N = copies e u) :
    G.casimir = 8 * Fintype.card C := by
  obtain ⟨c⟩ := ‹Nonempty C›
  have hn : (Fintype.card C : ℝ) ≠ 0 := by
    haveI : Nonempty C := ⟨c⟩
    exact Nat.cast_ne_zero.2 Fintype.card_ne_zero
  have a1 := trace_adjoint hs (unitColor G e c 0) (unitColor G e c 0)
  rw [unit_units e h1, if_pos rfl] at a1
  let b := EuclideanSpace.basisFun G.ColorIndex ℝ
  have a2 := minusKilling_sq (unitColor G e c 0) b
  change - LinearMap.trace ℝ G.Color (G.ad (unitColor G e c 0) * G.ad (unitColor G e c 0)) = _ at a2
  rw [a1] at a2
  have a3 : ∑ i, ‖G.ad (unitColor G e c 0) (b i)‖ ^ 2 = 8 := by
    have a4 : ∀ i, ‖G.ad (unitColor G e c 0) (b i)‖ ^ 2 =
        4 * Fintype.card C * (‖⟪unitColor G e c 1, b i⟫_ℝ‖ ^ 2 + ‖⟪unitColor G e c 2, b i⟫_ℝ‖ ^ 2) := by
      intro i
      obtain ⟨x, hx, hy⟩ := lie_copies G e hN h2 (G.colorMat_mem (b i))
      exact unit_ad e h1 c (b i) hx hy
    simp_rw [a4]
    rw [← Finset.mul_sum, Finset.sum_add_distrib, b.sum_sq_norm_inner_left, b.sum_sq_norm_inner_left,
      ← real_inner_self_eq_norm_sq, ← real_inner_self_eq_norm_sq, unit_units e h1, unit_units e h1, if_pos rfl, if_pos rfl]
    have a5 : (Fintype.card C : ℝ) * (1 / Fintype.card C) = 1 := mul_one_div_cancel hn
    linear_combination 8 * a5
  rw [a3, mul_one_div, div_eq_iff hn] at a2
  exact a2

/-- **The slope**: every copy contributes the one-loop slope `11 / (3 π²)` of SU(2). -/
theorem slope_of_copies [Nonempty C] [Nonempty M] {N : ℕ} (hN : 0 < N) (hs : G.Simple)
    (h1 : ∀ u : C → M2, (∀ c, u c ∈ SU2) → copies e u ∈ range G.mat)
    (h2 : ∀ A ∈ range G.mat, ∃ u : C → M2, (∀ c, u c ∈ SU2) ∧ A ^ N = copies e u) :
    G.slopeConstant = Fintype.card C * (11 / (3 * Real.pi ^ 2)) := by
  have h : Real.pi ^ 2 ≠ 0 := pow_ne_zero 2 Real.pi_ne_zero
  unfold Gauge.slopeConstant
  rw [casimir_of_copies e hN hs h1 h2]
  field_simp
  ring

/-- With 25 copies or more the slope is large enough for the sector estimates (`SectorWeights.lean`, `flow_test`). -/
theorem slope_nine [Nonempty C] [Nonempty M] {N : ℕ} (hN : 0 < N) (hs : G.Simple)
    (h1 : ∀ u : C → M2, (∀ c, u c ∈ SU2) → copies e u ∈ range G.mat)
    (h2 : ∀ A ∈ range G.mat, ∃ u : C → M2, (∀ c, u c ∈ SU2) ∧ A ^ N = copies e u) (hC : 25 ≤ Fintype.card C) :
    9 ≤ G.slopeConstant - 1 / 16 := by
  have p2 : Real.pi ^ 2 < 10 := by nlinarith [Real.pi_lt_d2, Real.pi_gt_three]
  have p3 : 0 < Real.pi ^ 2 := by positivity
  have p4 : (11 : ℝ) / 30 ≤ 11 / (3 * Real.pi ^ 2) := by
    rw [div_le_div_iff₀ (by norm_num) (by positivity)]
    linarith
  have p5 : (25 : ℝ) ≤ Fintype.card C := by exact_mod_cast hC
  rw [slope_of_copies e hN hs h1 h2]
  have p6 : (25 : ℝ) * (11 / 30) ≤ Fintype.card C * (11 / (3 * Real.pi ^ 2)) := by
    apply mul_le_mul p5 p4 (by norm_num) (by linarith)
  linarith
end
end YM.Gauge
#print axioms YM.Gauge.casimir_of_copies
#print axioms YM.Gauge.slope_of_copies
#print axioms YM.Gauge.slope_nine
