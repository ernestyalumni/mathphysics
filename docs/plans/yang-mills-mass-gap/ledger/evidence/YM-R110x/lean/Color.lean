import SheetSimple
import Quat
/-!
# YM-R110x, for Section 6: the colours of the group and the vector parts in the 36 copies

`Ad g`: the rotation of the vector part by conjugation with `g`.  `iota v`: the colour vector of the group whose component in
the copy `c` is `v c`.

* `iota_norm`: `‖iota v‖² = (1/36) ∑_c |v c|²`;  `curv_Phi`: the curvature of `Phi u 0` is `iota (im ∘ u)`;
* `adj_Phi`: the adjoint action of `Phi v x` is `Ad (v c)` in each copy, after the translation of the copies by `x`;
* `chord_Phi`: `chord (Phi u 0)² = (1/18) ∑_c (1 - a0 (u c))`.
-/
set_option autoImplicit false
set_option maxHeartbeats 400000
noncomputable section
namespace YMR110x
open Matrix
open scoped BigOperators

/-! ### Rotations -/

/-- The scalar product and the vector product. -/
def dt (x v : Fin 3 → ℝ) : ℝ := x 0 * v 0 + x 1 * v 1 + x 2 * v 2
def cr (x v : Fin 3 → ℝ) : Fin 3 → ℝ := ![x 1 * v 2 - x 2 * v 1, x 2 * v 0 - x 0 * v 2, x 0 * v 1 - x 1 * v 0]

def Ad (g : SU2) : (Fin 3 → ℝ) →ₗ[ℝ] (Fin 3 → ℝ) where
  toFun v a := 2 * dt (im g) v * im g a + (a0 g ^ 2 - dt (im g) (im g)) * v a - 2 * a0 g * cr (im g) v a
  map_add' u v := by funext a; fin_cases a <;> simp [dt, cr] <;> ring
  map_smul' s v := by funext a; fin_cases a <;> simp [dt, cr] <;> ring

theorem Ad_apply (g : SU2) (v : Fin 3 → ℝ) (a : Fin 3) :
    Ad g v a = 2 * dt (im g) v * im g a + (a0 g ^ 2 - dt (im g) (im g)) * v a - 2 * a0 g * cr (im g) v a := rfl
theorem sphere3 (g : SU2) : a0 g ^ 2 + (im g 0 ^ 2 + im g 1 ^ 2 + im g 2 ^ 2) = 1 := by
  have h := sphere g
  unfold sq2 at h
  rwa [Fin.sum_univ_three] at h
theorem sq2_three (v : Fin 3 → ℝ) : sq2 v = v 0 ^ 2 + v 1 ^ 2 + v 2 ^ 2 := by unfold sq2; rw [Fin.sum_univ_three]

theorem im_conj (g u : SU2) : im (g * u * g⁻¹) = Ad g (im u) := by
  funext a
  rw [Ad_apply]
  fin_cases a
  · change im (g * u * g⁻¹) 0 = 2 * dt (im g) (im u) * im g 0 + (a0 g ^ 2 - dt (im g) (im g)) * im u 0 - 2 * a0 g * (im g 1 * im u 2 - im g 2 * im u 1)
    rw [im_mul0, re_mul, im_mul0, im_mul1, im_mul2, re_inv, im_inv, im_inv, im_inv]; unfold dt; ring
  · change im (g * u * g⁻¹) 1 = 2 * dt (im g) (im u) * im g 1 + (a0 g ^ 2 - dt (im g) (im g)) * im u 1 - 2 * a0 g * (im g 2 * im u 0 - im g 0 * im u 2)
    rw [im_mul1, re_mul, im_mul0, im_mul1, im_mul2, re_inv, im_inv, im_inv, im_inv]; unfold dt; ring
  · change im (g * u * g⁻¹) 2 = 2 * dt (im g) (im u) * im g 2 + (a0 g ^ 2 - dt (im g) (im g)) * im u 2 - 2 * a0 g * (im g 0 * im u 1 - im g 1 * im u 0)
    rw [im_mul2, re_mul, im_mul0, im_mul1, im_mul2, re_inv, im_inv, im_inv, im_inv]; unfold dt; ring

/-- Every vector is a multiple of a vector part. -/
theorem im_scale (v : Fin 3 → ℝ) : v = len v • im (nn v) := by
  rw [im_nn, smul_smul, mul_inv_cancel₀ (len_pos v).ne', one_smul]

theorem sq2_Ad (g : SU2) (v : Fin 3 → ℝ) : sq2 (Ad g v) = sq2 v := by
  have h := sphere3 g
  rw [sq2_three, sq2_three]
  change (2 * dt (im g) v * im g 0 + (a0 g ^ 2 - dt (im g) (im g)) * v 0 - 2 * a0 g * (im g 1 * v 2 - im g 2 * v 1)) ^ 2 +
    (2 * dt (im g) v * im g 1 + (a0 g ^ 2 - dt (im g) (im g)) * v 1 - 2 * a0 g * (im g 2 * v 0 - im g 0 * v 2)) ^ 2 +
    (2 * dt (im g) v * im g 2 + (a0 g ^ 2 - dt (im g) (im g)) * v 2 - 2 * a0 g * (im g 0 * v 1 - im g 1 * v 0)) ^ 2 = _
  unfold dt
  linear_combination ((a0 g ^ 2 + (im g 0 ^ 2 + im g 1 ^ 2 + im g 2 ^ 2) + 1) * (v 0 ^ 2 + v 1 ^ 2 + v 2 ^ 2)) * h

/-- A rotation by an element near the center moves vectors little. -/
theorem Ad_near (g : SU2) (v : Fin 3 → ℝ) : sq2 (Ad g v - v) ≤ 4 * sq2 (im g) * sq2 v := by
  have h := sphere3 g
  have e : sq2 (Ad g v - v) = 4 * (sq2 (im g) * sq2 v - dt (im g) v ^ 2) := by
    rw [sq2_three, sq2_three, sq2_three]
    change (2 * dt (im g) v * im g 0 + (a0 g ^ 2 - dt (im g) (im g)) * v 0 - 2 * a0 g * (im g 1 * v 2 - im g 2 * v 1) - v 0) ^ 2 +
      (2 * dt (im g) v * im g 1 + (a0 g ^ 2 - dt (im g) (im g)) * v 1 - 2 * a0 g * (im g 2 * v 0 - im g 0 * v 2) - v 1) ^ 2 +
      (2 * dt (im g) v * im g 2 + (a0 g ^ 2 - dt (im g) (im g)) * v 2 - 2 * a0 g * (im g 0 * v 1 - im g 1 * v 0) - v 2) ^ 2 = _
    unfold dt
    have h2 : a0 g ^ 2 = 1 - (im g 0 ^ 2 + im g 1 ^ 2 + im g 2 ^ 2) := by linarith
    ring_nf
    have h4 : a0 g ^ 4 = (1 - (im g 0 ^ 2 + im g 1 ^ 2 + im g 2 ^ 2)) ^ 2 := by rw [← h2]; ring
    rw [h4, h2]; ring
  rw [e]
  nlinarith [sq_nonneg (dt (im g) v)]

theorem Ad_one (v : Fin 3 → ℝ) : Ad 1 v = v := by
  have h1 : ∀ a, im (1 : SU2) a = 0 := im_one
  funext a
  rw [Ad_apply]
  fin_cases a <;> simp [dt, cr, h1, re_one]

theorem Ad_mul (g h : SU2) (v : Fin 3 → ℝ) : Ad (g * h) v = Ad g (Ad h v) := by
  have key : ∀ u : SU2, Ad (g * h) (im u) = Ad g (Ad h (im u)) := by
    intro u
    rw [← im_conj, ← im_conj, ← im_conj]
    congr 1; group
  rw [im_scale v, map_smul, map_smul, map_smul, key]

theorem Ad_signs {g : SU2} {t : Fin 3 → ℝ} (h : Signs g t) (v : Fin 3 → ℝ) (a : Fin 3) : Ad g v a = t a * v a := by
  have h1 : Ad g (im (nn v)) a = t a * im (nn v) a := by rw [← im_conj]; exact h _ a
  rw [im_scale v, map_smul, Pi.smul_apply, h1, Pi.smul_apply, smul_eq_mul, smul_eq_mul]; ring
end YMR110x

namespace YM.Sheets
open Matrix Set YM.Gauge
open YMR110x (a0 im sq2 Ad nn len im_scale im_conj)
open scoped BigOperators InnerProductSpace Matrix.Norms.Frobenius

/-- The matrix with the vector part `v`. -/
def Xm : (Fin 3 → ℝ) →ₗ[ℝ] M2 where
  toFun v := v 0 • quat 2 + v 1 • quat 1 + v 2 • quat 0
  map_add' u v := by simp only [Pi.add_apply, add_smul]; abel
  map_smul' s v := by simp only [Pi.smul_apply, smul_eq_mul, mul_smul, smul_add, RingHom.id_apply]

theorem Xm_apply (v : Fin 3 → ℝ) : Xm v = v 0 • quat 2 + v 1 • quat 1 + v 2 • quat 0 := rfl

theorem Xm_im (u : Q) : (1/2 : ℝ) • (u.1 - star u.1) = Xm (im u) := by
  have h := YMR110x.entries u
  rw [Xm_apply, YMR110x.im0, YMR110x.im1, YMR110x.im2]
  ext i j
  fin_cases i <;> fin_cases j <;> apply Complex.ext <;>
    simp [quat, h.1, h.2, Matrix.star_apply] <;> ring

theorem Xm_conj (g : Q) (v : Fin 3 → ℝ) : g.1 * Xm v * star g.1 = Xm (Ad g v) := by
  have key : ∀ u : Q, g.1 * Xm (im u) * star g.1 = Xm (Ad g (im u)) := by
    intro u
    rw [← im_conj, ← Xm_im, ← Xm_im]
    have h1 : (g * u * g⁻¹).1 = g.1 * u.1 * star g.1 := rfl
    rw [h1, star_mul, star_mul, star_star, Matrix.mul_smul, Matrix.smul_mul, Matrix.mul_sub, Matrix.sub_mul]
    simp only [Matrix.mul_assoc]
  rw [im_scale v, map_smul, map_smul, map_smul, Matrix.mul_smul, Matrix.smul_mul, key]

theorem Xm_trace (v : Fin 3 → ℝ) : (Xm v * Xm v).trace.re = -(2 * sq2 v) := by
  rw [Xm_apply, YMR110x.sq2_three, Matrix.trace_fin_two]
  simp [quat, Matrix.mul_apply, Fin.sum_univ_two]
  ring

/-- The colour vector with the components `v`. -/
def iota : (Copy → Fin 3 → ℝ) →ₗ[ℝ] sheetGroup.Color :=
  sheetGroup.projectColor.comp ((copies numC).comp (LinearMap.pi fun c => Xm.comp (LinearMap.proj c)))

theorem iota_apply (v : Copy → Fin 3 → ℝ) : iota v = sheetGroup.projectColor (copies numC fun c => Xm (v c)) := rfl

theorem iota_mem (v : Copy → Fin 3 → ℝ) : (copies numC fun c => Xm (v c)) ∈ sheetGroup.lie := by
  have h1 : (fun c => Xm (v c)) = ∑ c, (v c 0 • (Pi.single c (quat 2) : Copy → M2) + v c 1 • (Pi.single c (quat 1) : Copy → M2) + v c 2 • (Pi.single c (quat 0) : Copy → M2)) := by
    funext d
    rw [Finset.sum_apply, Finset.sum_eq_single d]
    · simp only [Pi.add_apply, Pi.smul_apply, Pi.single_eq_same]; rfl
    · intro c _ hc
      simp only [Pi.add_apply, Pi.smul_apply, Pi.single_eq_of_ne hc.symm, smul_zero, add_zero]
    · intro h; exact absurd (Finset.mem_univ _) h
  rw [h1, map_sum]
  refine Submodule.sum_mem _ fun c _ => ?_
  rw [map_add, map_add, map_smul, map_smul, map_smul]
  exact Submodule.add_mem _ (Submodule.add_mem _ (Submodule.smul_mem _ _ (quat_mem sheetGroup numC copies_mem c 2))
    (Submodule.smul_mem _ _ (quat_mem sheetGroup numC copies_mem c 1))) (Submodule.smul_mem _ _ (quat_mem sheetGroup numC copies_mem c 0))

theorem iota_mat (v : Copy → Fin 3 → ℝ) : sheetGroup.colorMat (iota v) = copies numC fun c => Xm (v c) :=
  sheetGroup.colorMat_project_self (iota_mem v)

theorem iota_norm (v : Copy → Fin 3 → ℝ) : ‖iota v‖ ^ 2 = (1/36) * ∑ c, sq2 (v c) := by
  have h1 := sheetGroup.trace_color (iota v) (iota v)
  have hd : (sheetGroup.repDim : ℝ) = 1152 := by
    change ((1151 + 1 : ℕ) : ℝ) = 1152
    norm_num
  rw [iota_mat, hd, real_inner_self_eq_norm_sq] at h1
  have h2 : ((copies numC fun c => Xm (v c)) * copies numC fun c => Xm (v c)).trace.re = -(32 * ∑ c, sq2 (v c)) := by
    have h3 : ((copies numC fun c => Xm (v c)) * copies numC fun c => Xm (v c)) = copies numC fun c => Xm (v c) * Xm (v c) := copies_mul _ _ _
    rw [h3, copies_trace, show (16 : ℂ) = ((16 : ℝ) : ℂ) by norm_num, Complex.re_ofReal_mul, Complex.re_sum]
    simp only [Xm_trace]
    rw [Finset.sum_neg_distrib, ← Finset.mul_sum]; ring
  have h5 : -((copies numC fun c => Xm (v c)) * copies numC fun c => Xm (v c)).trace.re = 1152 * ‖iota v‖ ^ 2 := h1
  rw [h2] at h5
  linarith

theorem Phi_inv0 (u : Copy → Q) : (Phi u 0)⁻¹ = Phi (fun c => (u c)⁻¹) 0 := by
  rw [inv_eq_iff_mul_eq_one, Phi_mul, ← Phi_one, zero_add]
  congr 1
  funext c
  simp [star2, om_zero_left, cen_zero]

/-- The curvature in the copies. -/
theorem curv_Phi (u : Copy → Q) : sheetGroup.curvature (Phi u 0) = iota fun c => im (u c) := by
  unfold Gauge.curvature
  rw [iota_apply, Phi_inv0, mat_Phi, mat_Phi, smat_copies, smat_copies]
  congr 1
  have h1 : (copies numC fun c => (u c).1) - (copies numC fun c => ((u c)⁻¹).1) = copies numC fun c => (u c).1 - star (u c).1 := by
    rw [← map_sub]; rfl
  have h2 : (1/2 : ℝ) • (copies numC fun c => (u c).1 - star (u c).1) = copies numC fun c => Xm (im (u c)) := by
    rw [← map_smul]
    congr 1
    funext c
    exact Xm_im (u c)
  exact (congrArg (fun A => (1/2 : ℝ) • A) h1).trans h2

/-- The adjoint action in the copies. -/
theorem adj_Phi (v : Copy → Q) (x : Comp) (w : Copy → Fin 3 → ℝ) :
    sheetGroup.adjoint (Phi v x) (iota w) = iota fun c => Ad (v c) (w (c - copy x)) := by
  apply sheetGroup.colorMat_injective
  rw [sheetGroup.mat_adjoint, iota_mat, iota_mat]
  change smat (fun c => (v c).1) x * (copies numC fun c => Xm (w c)) * star (smat (fun c => (v c).1) x) = _
  rw [← smat_copies, ← smat_copies, smat_mul, add_zero]
  have h1 : (fun c => ((sg (om x 0 c) : ℝ) : ℂ) • ((v c).1 * Xm (w (c - copy x)))) =
      fun c => ((sg (om 0 x c) : ℝ) : ℂ) • ((fun c => Xm (Ad (v c) (w (c - copy x)))) c * (fun c => (v c).1) (c - copy 0)) := by
    funext c
    rw [om_zero_left, om_zero_right, map_zero, sub_zero]
    change _ = _ • (Xm (Ad (v c) (w (c - copy x))) * (v c).1)
    rw [← Xm_conj, Matrix.mul_assoc _ (star _),
      Matrix.mem_unitaryGroup_iff'.1 (Matrix.mem_specialUnitaryGroup_iff.1 (v c).2).1, Matrix.mul_one]
  have h2 := smat_mul (fun c => Xm (Ad (v c) (w (c - copy x)))) (fun c => (v c).1) 0 x
  rw [zero_add] at h2
  rw [h1, ← h2, Matrix.mul_assoc, smat_unitary (fun c => Q_unitary (v c)) x, Matrix.mul_one]

theorem chord_Phi (u : Copy → Q) : sheetGroup.chord (Phi u 0) ^ 2 = (1/18) * ∑ c, (1 - a0 (u c)) := by
  rw [sheetGroup.chord_price, price_Phi, if_pos rfl]; ring

theorem iota_cont : Continuous iota := iota.continuous_of_finiteDimensional
end YM.Sheets
#print axioms YM.Sheets.iota_norm
#print axioms YM.Sheets.curv_Phi
#print axioms YM.Sheets.adj_Phi
#print axioms YMR110x.Ad_near
