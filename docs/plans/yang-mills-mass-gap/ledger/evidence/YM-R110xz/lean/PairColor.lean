import PairGroup
import CopyCasimir
import Color
/-!
# YM-R110xz: the colors of the group `pairGroup C` and the vector parts in the copies

`iota C v`: the color vector of the group whose component in the copy `c` is `v c`.  This is the second half of `Color.lean`
(YM-R110x) for `pairGroup C`; the first half (`Ad`, `Xm`) does not mention the group and is imported.

* `iota_norm`: `‖iota v‖² = (∑_c |v c|²) / card C`;  `curv_Phi`: the curvature of `Phi u 1` is `iota (im ∘ u)`;
* `adj_Phi`: the adjoint action of `Phi v x` is `Ad (v c)` in each copy, after the translation of the copies by `x.s`;
* `chord_Phi`: `chord (Phi u 1)² = (2 / card C) ∑_c (1 - a0 (u c))`.
-/
set_option autoImplicit false
set_option maxHeartbeats 400000
set_option linter.unusedSectionVars false
noncomputable section
namespace YM.Pairs
open Matrix Set YM.Gauge
open YM.Sheets (Q sg cen_zero Q_unitary Xm Xm_im Xm_conj Xm_trace)
open YMR110x (a0 im sq2 Ad)
open scoped BigOperators InnerProductSpace Matrix.Norms.Frobenius

variable (C : Type) [AddCommGroup C] [Fintype C] [DecidableEq C]

/-- The color vector with the components `v`. -/
def iota : (C → Fin 3 → ℝ) →ₗ[ℝ] (pairGroup C).Color :=
  (pairGroup C).projectColor.comp ((copies (numC C)).comp (LinearMap.pi fun c => Xm.comp (LinearMap.proj c)))

variable {C}

theorem iota_apply (v : C → Fin 3 → ℝ) :
    iota C v = (pairGroup C).projectColor (copies (numC C) fun c => Xm (v c)) := rfl

theorem iota_mem (v : C → Fin 3 → ℝ) : (copies (numC C) fun c => Xm (v c)) ∈ (pairGroup C).lie := by
  have h1 : (fun c => Xm (v c)) = ∑ c, (v c 0 • (Pi.single c (quat 2) : C → M2) + v c 1 • (Pi.single c (quat 1) : C → M2) +
      v c 2 • (Pi.single c (quat 0) : C → M2)) := by
    funext d
    rw [Finset.sum_apply, Finset.sum_eq_single d]
    · simp only [Pi.add_apply, Pi.smul_apply, Pi.single_eq_same]; rfl
    · intro c _ hc
      simp only [Pi.add_apply, Pi.smul_apply, Pi.single_eq_of_ne hc.symm, smul_zero, add_zero]
    · intro h; exact absurd (Finset.mem_univ _) h
  have hq : ∀ (c : C) (k : Fin 3), copies (numC C) (Pi.single c (quat k)) ∈ (pairGroup C).lie := fun c k =>
    quat_mem (pairGroup C) (numC C) copies_mem c k
  rw [h1, map_sum]
  refine Submodule.sum_mem _ fun c _ => ?_
  rw [map_add, map_add, map_smul, map_smul, map_smul]
  exact Submodule.add_mem _ (Submodule.add_mem _ (Submodule.smul_mem _ _ (hq c 2)) (Submodule.smul_mem _ _ (hq c 1)))
    (Submodule.smul_mem _ _ (hq c 0))

theorem iota_mat (v : C → Fin 3 → ℝ) : (pairGroup C).colorMat (iota C v) = copies (numC C) fun c => Xm (v c) :=
  (pairGroup C).colorMat_project_self (iota_mem v)

theorem iota_norm (v : C → Fin 3 → ℝ) : ‖iota C v‖ ^ 2 = (∑ c, sq2 (v c)) / Fintype.card C := by
  have h1 := (pairGroup C).trace_color (iota C v) (iota C v)
  rw [iota_mat, card_dim, real_inner_self_eq_norm_sq] at h1
  have h2 : ((copies (numC C) fun c => Xm (v c)) * copies (numC C) fun c => Xm (v c)).trace.re =
      -((Fintype.card (Mlt C) : ℝ) * (2 * ∑ c, sq2 (v c))) := by
    have h3 : ((copies (numC C) fun c => Xm (v c)) * copies (numC C) fun c => Xm (v c)) =
        copies (numC C) fun c => Xm (v c) * Xm (v c) := copies_mul _ _ _
    rw [h3, trace_copies, Complex.re_ofReal_mul, Complex.re_sum]
    simp only [Xm_trace]
    rw [Finset.sum_neg_distrib, ← Finset.mul_sum]; ring
  have h5 : -((copies (numC C) fun c => Xm (v c)) * copies (numC C) fun c => Xm (v c)).trace.re =
      2 * ((Fintype.card C : ℝ) * Fintype.card (Mlt C)) * ‖iota C v‖ ^ 2 := h1
  rw [h2] at h5
  have hc : (Fintype.card C : ℝ) ≠ 0 := Nat.cast_ne_zero.2 Fintype.card_ne_zero
  have hm : (Fintype.card (Mlt C) : ℝ) ≠ 0 := Nat.cast_ne_zero.2 Fintype.card_ne_zero
  rw [eq_div_iff hc]
  have h6 : (Fintype.card (Mlt C) : ℝ) * (‖iota C v‖ ^ 2 * Fintype.card C - ∑ c, sq2 (v c)) = 0 := by
    linear_combination (-1/2) * h5
  exact sub_eq_zero.1 ((mul_eq_zero.1 h6).resolve_left hm)

theorem Phi_inv0 (u : C → Q) : (Phi u 1)⁻¹ = Phi (fun c => (u c)⁻¹) 1 := by
  rw [inv_eq_iff_mul_eq_one, Phi_mul, ← Phi_one, one_mul]
  congr 1
  funext c
  simp [star2, om_one_left, cen_zero, one_s]

/-- The curvature in the copies. -/
theorem curv_Phi (u : C → Q) : (pairGroup C).curvature (Phi u 1) = iota C fun c => im (u c) := by
  unfold Gauge.curvature
  rw [iota_apply, Phi_inv0, mat_Phi, mat_Phi, smat_copies, smat_copies]
  congr 1
  have h1 : (copies (numC C) fun c => (u c).1) - (copies (numC C) fun c => ((u c)⁻¹).1) =
      copies (numC C) fun c => (u c).1 - star (u c).1 := by
    rw [← map_sub]; rfl
  have h2 : (1/2 : ℝ) • (copies (numC C) fun c => (u c).1 - star (u c).1) = copies (numC C) fun c => Xm (im (u c)) := by
    rw [← map_smul]
    congr 1
    funext c
    exact Xm_im (u c)
  exact (congrArg (fun A => (1/2 : ℝ) • A) h1).trans h2

/-- The adjoint action in the copies. -/
theorem adj_Phi (v : C → Q) (x : Lab C) (w : C → Fin 3 → ℝ) :
    (pairGroup C).adjoint (Phi v x) (iota C w) = iota C fun c => Ad (v c) (w (c - x.s)) := by
  apply (pairGroup C).colorMat_injective
  rw [(pairGroup C).mat_adjoint, iota_mat, iota_mat]
  change smat (fun c => (v c).1) x * (copies (numC C) fun c => Xm (w c)) * star (smat (fun c => (v c).1) x) = _
  rw [← smat_copies, ← smat_copies, smat_mul, mul_one x]
  have h1 : (fun c => ((sg (om x 1 c) : ℝ) : ℂ) • ((v c).1 * Xm (w (c - x.s)))) =
      fun c => ((sg (om 1 x c) : ℝ) : ℂ) • ((fun c => Xm (Ad (v c) (w (c - x.s)))) c *
        (fun c => (v c).1) (c - (1 : Lab C).s)) := by
    funext c
    rw [om_one_left, om_one_right, one_s, sub_zero]
    change _ = _ • (Xm (Ad (v c) (w (c - x.s))) * (v c).1)
    rw [← Xm_conj, Matrix.mul_assoc _ (star _),
      Matrix.mem_unitaryGroup_iff'.1 (Matrix.mem_specialUnitaryGroup_iff.1 (v c).2).1, Matrix.mul_one]
  have h2 := smat_mul (fun c => Xm (Ad (v c) (w (c - x.s)))) (fun c => (v c).1) 1 x
  rw [one_mul x] at h2
  rw [h1, ← h2, Matrix.mul_assoc, smat_unitary (fun c => Q_unitary (v c)) x, Matrix.mul_one]

theorem chord_Phi (u : C → Q) :
    (pairGroup C).chord (Phi u 1) ^ 2 = 2 / Fintype.card C * ∑ c, (1 - a0 (u c)) := by
  rw [(pairGroup C).chord_price, price_Phi, if_pos rfl]; ring

end YM.Pairs
#print axioms YM.Pairs.iota_norm
#print axioms YM.Pairs.curv_Phi
#print axioms YM.Pairs.adj_Phi
#print axioms YM.Pairs.chord_Phi
