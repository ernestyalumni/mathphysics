import Mathlib
import AltDiff
import AltGrid
import AltProduct
import AltNum
import AltFree
import Alternating
import LogDet

/-!
# YM-R110xa, part 8: the curl, the planes, and series with exponential weights

* `det_ge_of_psd`: `det (c • 1 + B)` is real and at least `c^4` for `B` positive semidefinite.
* `Pl`: the six planes; `vc`, `vc'`, `dc`, `dc'`: the vector `exp(i p_j) - 1`, its mirror image,
  the curl and its mirror image; `curl_identity`: `dc' * dc + v ⊗ v' = (∑ v_j v'_j) • 1`.
* `series_strip`, `series_diff`: a series `∑ coef k * exp(i m_k · p)` with weights
  `‖coef k‖ exp(σ |m_k|_1)` summable is analytic and bounded in the strip `|Im p_1| < σ`, and its
  distance to `∑ coef k` is of first order in `exp(i p_j) - 1`.
-/

set_option maxHeartbeats 1000000

open Finset Real Matrix

noncomputable section

namespace YMAlt

/-! ### A determinant -/

open scoped ComplexOrder in
theorem det_ge_of_psd (c : ℝ) (hc : 0 ≤ c) (B : Matrix (Fin 4) (Fin 4) ℂ) (hB : B.PosSemidef) :
    (((c : ℂ) • (1 : Matrix (Fin 4) (Fin 4) ℂ)) + B).det.im = 0
      ∧ c ^ 4 ≤ (((c : ℂ) • (1 : Matrix (Fin 4) (Fin 4) ℂ)) + B).det.re := by
  have h1 : ((c : ℂ) • (1 : Matrix (Fin 4) (Fin 4) ℂ))
      = (c : ℝ) • (1 : Matrix (Fin 4) (Fin 4) ℂ) := by
    ext i j; simp
  have hK : (((c : ℂ) • (1 : Matrix (Fin 4) (Fin 4) ℂ)) + B).PosSemidef := by
    rw [h1]; exact (Matrix.PosSemidef.one.smul hc).add hB
  have hH := hK.isHermitian
  have hdet := hH.det_eq_prod_eigenvalues
  have hμ : ∀ i, c ≤ hH.eigenvalues i := by
    intro i
    have he := hH.mulVec_eigenvectorBasis i
    obtain ⟨e, hedef⟩ : ∃ e : Fin 4 → ℂ, e = (hH.eigenvectorBasis i).ofLp := ⟨_, rfl⟩
    rw [← hedef] at he
    have hne : e ≠ 0 := by
      intro h0
      apply hH.eigenvectorBasis.orthonormal.ne_zero i
      apply WithLp.ofLp_injective 2
      rw [← hedef, h0]; rfl
    have hpos : 0 < star e ⬝ᵥ e := Matrix.dotProduct_star_self_pos_iff.mpr hne
    have hBe : B *ᵥ e = ((hH.eigenvalues i : ℂ) - c) • e := by
      funext j
      have h2 := congrFun he j
      simp only [Matrix.add_mulVec, Matrix.smul_mulVec, Matrix.one_mulVec, Pi.add_apply,
        Pi.smul_apply, smul_eq_mul, Complex.real_smul] at h2
      simp only [Pi.smul_apply, smul_eq_mul]
      linear_combination h2
    have hnn := hB.dotProduct_mulVec_nonneg e
    rw [hBe, dotProduct_smul, smul_eq_mul] at hnn
    obtain ⟨hp1, hp2⟩ := Complex.pos_iff.mp hpos
    have h3 := (Complex.nonneg_iff.mp hnn).1
    rw [Complex.mul_re] at h3
    simp only [Complex.sub_re, Complex.ofReal_re, Complex.sub_im, Complex.ofReal_im, sub_self,
      zero_mul, sub_zero] at h3
    by_contra hcon
    rw [not_le] at hcon
    nlinarith
  have hprod : (∏ i, ((hH.eigenvalues i : ℝ) : ℂ)) = ((∏ i, hH.eigenvalues i : ℝ) : ℂ) := by
    rw [Complex.ofReal_prod]
  rw [hdet.trans hprod]
  refine ⟨Complex.ofReal_im _, ?_⟩
  rw [Complex.ofReal_re]
  calc c ^ 4 = ∏ _i : Fin 4, c := by simp
    _ ≤ ∏ i, hH.eigenvalues i := Finset.prod_le_prod (fun i _ => hc) (fun i _ => hμ i)

/-! ### Planes and the curl -/

/-- The planes of the four-dimensional lattice: pairs `(i, j)` with `i < j`. -/
abbrev Pl := {P : Fin 4 × Fin 4 // P.1 < P.2}

theorem card_Pl : Fintype.card Pl = 6 := by decide

theorem sum_Pl (G : Fin 4 × Fin 4 → ℂ) :
    ∑ P : Pl, G P.1 = G (0, 1) + G (0, 2) + G (0, 3) + G (1, 2) + G (1, 3) + G (2, 3) := by
  rw [← Finset.sum_subtype (Finset.univ.filter fun x : Fin 4 × Fin 4 => x.1 < x.2) (by simp) G,
    Finset.sum_filter, Fintype.sum_prod_type]
  simp [Fin.sum_univ_four]
  ring

/-- The vector with a complex first component and three real ones. -/
def pt (z : ℂ) (a b c : ℝ) : Fin 4 → ℂ := ![z, (a : ℂ), (b : ℂ), (c : ℂ)]

theorem pt_zero (z : ℂ) (a b c : ℝ) : pt z a b c 0 = z := rfl
theorem pt_one (z : ℂ) (a b c : ℝ) : pt z a b c 1 = a := rfl
theorem pt_two (z : ℂ) (a b c : ℝ) : pt z a b c 2 = b := rfl
theorem pt_three (z : ℂ) (a b c : ℝ) : pt z a b c 3 = c := rfl

/-- `exp(i p_j) - 1`. -/
def vc (p : Fin 4 → ℂ) (j : Fin 4) : ℂ := Complex.exp (Complex.I * p j) - 1

/-- `exp(-i p_j) - 1`: the complex conjugate of `vc` at real `p`, continued analytically. -/
def vc' (p : Fin 4 → ℂ) (j : Fin 4) : ℂ := Complex.exp (-(Complex.I * p j)) - 1

/-- The curl: `(d A)_(i,j) = v_i A_j - v_j A_i`. -/
def dc (p : Fin 4 → ℂ) : Matrix Pl (Fin 4) ℂ := fun P j =>
  (if j = P.1.2 then 1 else 0) * vc p P.1.1 - (if j = P.1.1 then 1 else 0) * vc p P.1.2

/-- The adjoint of the curl at real `p`, continued analytically. -/
def dc' (p : Fin 4 → ℂ) : Matrix (Fin 4) Pl ℂ := fun j P =>
  (if j = P.1.2 then 1 else 0) * vc' p P.1.1 - (if j = P.1.1 then 1 else 0) * vc' p P.1.2

/-- `∑ (2 - 2 cos p_j)`. -/
def wtot (p : Fin 4 → ℂ) : ℂ := ∑ j, vc p j * vc' p j

/-- One term of `(dc' * dc) j l`. -/
def dprod (p : Fin 4 → ℂ) (j l : Fin 4) (x : Fin 4 × Fin 4) : ℂ :=
  ((if j = x.2 then 1 else 0) * vc' p x.1 - (if j = x.1 then 1 else 0) * vc' p x.2)
    * ((if l = x.2 then 1 else 0) * vc p x.1 - (if l = x.1 then 1 else 0) * vc p x.2)

theorem dmul_apply (p : Fin 4 → ℂ) (j l : Fin 4) :
    (dc' p * dc p) j l = ∑ P : Pl, dprod p j l P.1 := by
  simp only [Matrix.mul_apply]; rfl

theorem curl_identity (p : Fin 4 → ℂ) :
    dc' p * dc p + Matrix.of (fun i j => vc p i * vc' p j)
      = wtot p • (1 : Matrix (Fin 4) (Fin 4) ℂ) := by
  ext j l
  rw [Matrix.add_apply, dmul_apply, sum_Pl, Matrix.smul_apply, Matrix.one_apply, Matrix.of_apply,
    smul_eq_mul, wtot, Fin.sum_univ_four]
  fin_cases j <;> fin_cases l <;> simp [dprod] <;> ring

theorem vv' (x : ℂ) :
    (Complex.exp (Complex.I * x) - 1) * (Complex.exp (-(Complex.I * x)) - 1)
      = 2 - 2 * Complex.cos x := by
  have h1 : Complex.exp (Complex.I * x) * Complex.exp (-(Complex.I * x)) = 1 := by
    rw [← Complex.exp_add]; simp
  have e1 : x * Complex.I = Complex.I * x := mul_comm _ _
  have e2 : -x * Complex.I = -(Complex.I * x) := by ring
  rw [Complex.cos, e1, e2]
  linear_combination h1

theorem wtot_pt (z : ℂ) (a b c : ℝ) : wtot (pt z a b c) = wc z a b c := by
  unfold wtot wc W3
  rw [Fin.sum_univ_four]
  unfold vc vc'
  rw [pt_zero, pt_one, pt_two, pt_three, vv', vv', vv', vv']
  push_cast
  ring

/-! ### Exponentials with integer frequencies -/

/-- `exp(i m · p)`. -/
def E (p : Fin 4 → ℂ) (m : Fin 4 → ℤ) : ℂ := Complex.exp (Complex.I * ∑ i, (m i : ℂ) * p i)

/-- `exp(-i m · p)`. -/
def E' (p : Fin 4 → ℂ) (m : Fin 4 → ℤ) : ℂ := Complex.exp (-(Complex.I * ∑ i, (m i : ℂ) * p i))

theorem E_pt (z : ℂ) (a b c : ℝ) (m : Fin 4 → ℤ) :
    E (pt z a b c) m = Complex.exp (Complex.I
      * ((m 0 : ℂ) * z + (m 1 : ℂ) * a + (m 2 : ℂ) * b + (m 3 : ℂ) * c)) := by
  unfold E; rw [Fin.sum_univ_four]; rfl

theorem E'_eq (p : Fin 4 → ℂ) (m : Fin 4 → ℤ) : E' p m = E p (fun i => -(m i)) := by
  unfold E E'
  congr 1
  simp only [Int.cast_neg, neg_mul, Finset.sum_neg_distrib, mul_neg]

theorem abs_sin_add_le (x y : ℝ) : |sin (x + y)| ≤ |sin x| + |sin y| := by
  rw [sin_add]
  have h1 := abs_cos_le_one x
  have h2 := abs_cos_le_one y
  have h3 := norm_add_le (sin x * cos y) (cos x * sin y)
  rw [Real.norm_eq_abs, Real.norm_eq_abs, Real.norm_eq_abs, abs_mul, abs_mul] at h3
  have h4 := mul_le_mul_of_nonneg_left h2 (abs_nonneg (sin x))
  have h5 := mul_le_mul_of_nonneg_right h1 (abs_nonneg (sin y))
  linarith

theorem abs_sin_nat_mul_le (k : ℕ) (x : ℝ) : |sin ((k : ℝ) * x)| ≤ (k : ℝ) * |sin x| := by
  induction k with
  | zero => simp
  | succ k ih =>
    have e : ((k + 1 : ℕ) : ℝ) * x = (k : ℝ) * x + x := by push_cast; ring
    rw [e]
    have h := abs_sin_add_le ((k : ℝ) * x) x
    push_cast
    linarith

theorem abs_sin_int_mul_le (n : ℤ) (x : ℝ) : |sin ((n : ℝ) * x)| ≤ |(n : ℝ)| * |sin x| := by
  obtain ⟨k, rfl | rfl⟩ := Int.eq_nat_or_neg n
  · have h := abs_sin_nat_mul_le k x
    simpa using h
  · have h := abs_sin_nat_mul_le k x
    have e : ((-(k : ℤ) : ℤ) : ℝ) * x = -((k : ℝ) * x) := by push_cast; ring
    rw [e, sin_neg, abs_neg]
    simpa using h

theorem norm_exp_sub_one_le' (w : ℂ) : ‖Complex.exp w - 1‖ ≤ 2 * ‖w‖ * Real.exp ‖w‖ := by
  have hw := norm_nonneg w
  have he : 1 ≤ Real.exp ‖w‖ := Real.one_le_exp hw
  by_cases h : ‖w‖ ≤ 1
  · have h1 := Complex.norm_exp_sub_one_le h
    nlinarith [mul_nonneg hw (sub_nonneg.mpr he)]
  · rw [not_le] at h
    have h1 : ‖Complex.exp w - 1‖ ≤ ‖Complex.exp w‖ + 1 := by
      have h2 := norm_sub_le (Complex.exp w) 1
      rwa [norm_one] at h2
    have h2 : ‖Complex.exp w‖ ≤ Real.exp ‖w‖ := Complex.norm_exp_le_exp_norm w
    nlinarith [mul_pos (sub_pos.mpr h) (lt_of_lt_of_le zero_lt_one he)]

theorem weight_ineq {σ y : ℝ} (hσ : 0 < σ) (hy : 0 ≤ y) :
    y * Real.exp (y * (σ / 4)) ≤ 2 / σ * Real.exp (σ * y) := by
  have h1 : σ * y / 2 + 1 ≤ Real.exp (σ * y / 2) := Real.add_one_le_exp _
  have h2 : Real.exp (σ * y)
      = Real.exp (σ * y / 2) * Real.exp (y * (σ / 4)) * Real.exp (y * (σ / 4)) := by
    rw [← Real.exp_add, ← Real.exp_add]; congr 1; ring
  have h3 : 1 ≤ Real.exp (y * (σ / 4)) := Real.one_le_exp (by positivity)
  have h4 : 0 < Real.exp (y * (σ / 4)) := Real.exp_pos _
  have h5 : y * σ ≤ 2 * Real.exp (σ * y / 2) := by nlinarith
  rw [h2, div_mul_eq_mul_div, le_div_iff₀ hσ]
  calc y * Real.exp (y * (σ / 4)) * σ = (y * σ) * Real.exp (y * (σ / 4)) := by ring
    _ ≤ (2 * Real.exp (σ * y / 2)) * Real.exp (y * (σ / 4)) :=
        mul_le_mul_of_nonneg_right h5 h4.le
    _ ≤ (2 * Real.exp (σ * y / 2)) * Real.exp (y * (σ / 4)) * Real.exp (y * (σ / 4)) :=
        le_mul_of_one_le_right (by positivity) h3
    _ = 2 * (Real.exp (σ * y / 2) * Real.exp (y * (σ / 4)) * Real.exp (y * (σ / 4))) := by ring

/-! ### Series -/

/-- The weight of the term `k`. -/
def wgt (σ : ℝ) (coef : ℕ → ℂ) (m : ℕ → Fin 4 → ℤ) (k : ℕ) : ℝ :=
  ‖coef k‖ * Real.exp (σ * ∑ i, |((m k i : ℤ) : ℝ)|)

theorem norm_E_pt_le {σ : ℝ} (z : ℂ) (a b c : ℝ) (m : Fin 4 → ℤ) (hz : |z.im| ≤ σ) :
    ‖E (pt z a b c) m‖ ≤ Real.exp (σ * ∑ i, |((m i : ℤ) : ℝ)|) := by
  rw [E_pt, Complex.norm_exp]
  apply Real.exp_le_exp.mpr
  have hre : (Complex.I * ((m 0 : ℂ) * z + (m 1 : ℂ) * a + (m 2 : ℂ) * b + (m 3 : ℂ) * c)).re
      = -((m 0 : ℝ) * z.im) := by
    simp
  rw [hre, Fin.sum_univ_four]
  have h1 : -((m 0 : ℝ) * z.im) ≤ |(m 0 : ℝ)| * |z.im| := by
    rw [← abs_mul]; exact neg_le_abs _
  have h2 : |(m 0 : ℝ)| * |z.im| ≤ |(m 0 : ℝ)| * σ := mul_le_mul_of_nonneg_left hz (abs_nonneg _)
  have hσ : 0 ≤ σ := le_trans (abs_nonneg _) hz
  nlinarith [mul_nonneg hσ (abs_nonneg (m 1 : ℝ)), mul_nonneg hσ (abs_nonneg (m 2 : ℝ)),
    mul_nonneg hσ (abs_nonneg (m 3 : ℝ))]

/-- The series is analytic and bounded in the strip. -/
theorem series_strip {σ C : ℝ} (coef : ℕ → ℂ) (m : ℕ → Fin 4 → ℤ)
    (hsum : Summable (wgt σ coef m)) (hC : ∑' k, wgt σ coef m k ≤ C) (a b c : ℝ) (z : ℂ)
    (hz : |z.im| < σ) :
    DifferentiableAt ℂ (fun z => ∑' k, coef k * E (pt z a b c) (m k)) z
      ∧ ‖∑' k, coef k * E (pt z a b c) (m k)‖ ≤ C := by
  have hterm : ∀ k (w : ℂ), |w.im| ≤ σ → ‖coef k * E (pt w a b c) (m k)‖ ≤ wgt σ coef m k := by
    intro k w hw
    rw [norm_mul]
    exact mul_le_mul_of_nonneg_left (norm_E_pt_le w a b c (m k) hw) (norm_nonneg _)
  constructor
  · have hU : IsOpen {w : ℂ | |w.im| < σ} :=
      isOpen_lt (continuous_abs.comp Complex.continuous_im) continuous_const
    have hd := Complex.differentiableOn_tsum_of_summable_norm
      (F := fun k w => coef k * E (pt w a b c) (m k)) hsum
      (fun k => by
        have h1 : Differentiable ℂ (fun w : ℂ => coef k * E (pt w a b c) (m k)) := by
          simp only [E_pt]; fun_prop
        exact h1.differentiableOn)
      hU (fun k w hw => hterm k w (le_of_lt hw))
    exact hd.differentiableAt (hU.mem_nhds hz)
  · exact (tsum_of_norm_bounded hsum.hasSum (fun k => hterm k z hz.le)).trans hC

theorem exp_sub_one_bound (m : Fin 4 → ℤ) (t a b c : ℝ) (u : ℂ) {ν : ℝ}
    (h0 : 2 * |sin (t / 2)| ≤ ν) (h1 : 2 * |sin (a / 2)| ≤ ν) (h2 : 2 * |sin (b / 2)| ≤ ν)
    (h3 : 2 * |sin (c / 2)| ≤ ν) :
    ‖E (pt ((t : ℂ) + u) a b c) m - 1‖
      ≤ (∑ i, |((m i : ℤ) : ℝ)|) * Real.exp ((∑ i, |((m i : ℤ) : ℝ)|) * ‖u‖) * (2 * ‖u‖ + ν) := by
  rw [E_pt, Fin.sum_univ_four]
  obtain ⟨Θ, hΘ⟩ : ∃ Θ : ℝ,
      Θ = (m 0 : ℝ) * t + (m 1 : ℝ) * a + (m 2 : ℝ) * b + (m 3 : ℝ) * c := ⟨_, rfl⟩
  have e : Complex.exp (Complex.I
        * ((m 0 : ℂ) * ((t : ℂ) + u) + (m 1 : ℂ) * a + (m 2 : ℂ) * b + (m 3 : ℂ) * c)) - 1
      = (Complex.exp (Complex.I * ((m 0 : ℂ) * u)) - 1) * Complex.exp (Complex.I * (Θ : ℂ))
        + (Complex.exp (Complex.I * (Θ : ℂ)) - 1) := by
    have e1 : Complex.I
          * ((m 0 : ℂ) * ((t : ℂ) + u) + (m 1 : ℂ) * a + (m 2 : ℂ) * b + (m 3 : ℂ) * c)
        = Complex.I * ((m 0 : ℂ) * u) + Complex.I * (Θ : ℂ) := by
      rw [hΘ]; push_cast; ring
    rw [e1, Complex.exp_add]; ring
  rw [e]
  have hB : ‖Complex.exp (Complex.I * (Θ : ℂ))‖ = 1 := by
    rw [Complex.norm_exp]; simp
  have hB1 : ‖Complex.exp (Complex.I * (Θ : ℂ)) - 1‖ = 2 * |sin (Θ / 2)| := by
    rw [Complex.norm_exp_I_mul_ofReal_sub_one, Real.norm_eq_abs, abs_mul, abs_two]
  have hs : |sin (Θ / 2)| ≤ |(m 0 : ℝ)| * |sin (t / 2)| + |(m 1 : ℝ)| * |sin (a / 2)|
      + |(m 2 : ℝ)| * |sin (b / 2)| + |(m 3 : ℝ)| * |sin (c / 2)| := by
    have e2 : Θ / 2 = (m 0 : ℝ) * (t / 2) + (m 1 : ℝ) * (a / 2) + (m 2 : ℝ) * (b / 2)
        + (m 3 : ℝ) * (c / 2) := by rw [hΘ]; ring
    rw [e2]
    have g1 := abs_sin_add_le ((m 0 : ℝ) * (t / 2) + (m 1 : ℝ) * (a / 2) + (m 2 : ℝ) * (b / 2))
      ((m 3 : ℝ) * (c / 2))
    have g2 := abs_sin_add_le ((m 0 : ℝ) * (t / 2) + (m 1 : ℝ) * (a / 2)) ((m 2 : ℝ) * (b / 2))
    have g3 := abs_sin_add_le ((m 0 : ℝ) * (t / 2)) ((m 1 : ℝ) * (a / 2))
    have k0 := abs_sin_int_mul_le (m 0) (t / 2)
    have k1 := abs_sin_int_mul_le (m 1) (a / 2)
    have k2 := abs_sin_int_mul_le (m 2) (b / 2)
    have k3 := abs_sin_int_mul_le (m 3) (c / 2)
    linarith
  have hA := norm_exp_sub_one_le' (Complex.I * ((m 0 : ℂ) * u))
  have hnA : ‖Complex.I * ((m 0 : ℂ) * u)‖ = |(m 0 : ℝ)| * ‖u‖ := by
    rw [norm_mul, Complex.norm_I, one_mul, norm_mul, Complex.norm_intCast]
  rw [hnA] at hA
  obtain ⟨a0, ha0⟩ : ∃ a0 : ℝ, a0 = |(m 0 : ℝ)| := ⟨_, rfl⟩
  obtain ⟨a1, ha1⟩ : ∃ a1 : ℝ, a1 = |(m 1 : ℝ)| := ⟨_, rfl⟩
  obtain ⟨a2, ha2⟩ : ∃ a2 : ℝ, a2 = |(m 2 : ℝ)| := ⟨_, rfl⟩
  obtain ⟨a3, ha3⟩ : ∃ a3 : ℝ, a3 = |(m 3 : ℝ)| := ⟨_, rfl⟩
  rw [← ha0] at hA
  rw [← ha0, ← ha1, ← ha2, ← ha3] at hs ⊢
  have p0 : 0 ≤ a0 := by rw [ha0]; exact abs_nonneg _
  have p1 : 0 ≤ a1 := by rw [ha1]; exact abs_nonneg _
  have p2 : 0 ≤ a2 := by rw [ha2]; exact abs_nonneg _
  have p3 : 0 ≤ a3 := by rw [ha3]; exact abs_nonneg _
  have hu0 := norm_nonneg u
  have hν : 0 ≤ ν := le_trans (by positivity) h0
  obtain ⟨Sg, hSg⟩ : ∃ Sg : ℝ, Sg = a0 + a1 + a2 + a3 := ⟨_, rfl⟩
  rw [← hSg]
  have hSg0 : 0 ≤ Sg := by rw [hSg]; linarith
  have hmono : Real.exp (a0 * ‖u‖) ≤ Real.exp (Sg * ‖u‖) :=
    Real.exp_le_exp.mpr (mul_le_mul_of_nonneg_right (by rw [hSg]; linarith) hu0)
  have hone : 1 ≤ Real.exp (Sg * ‖u‖) := Real.one_le_exp (mul_nonneg hSg0 hu0)
  have hnorm : ‖(Complex.exp (Complex.I * ((m 0 : ℂ) * u)) - 1) * Complex.exp (Complex.I * (Θ : ℂ))
      + (Complex.exp (Complex.I * (Θ : ℂ)) - 1)‖
      ≤ 2 * a0 * ‖u‖ * Real.exp (a0 * ‖u‖) + 2 * |sin (Θ / 2)| := by
    refine (norm_add_le _ _).trans ?_
    rw [norm_mul, hB, mul_one, hB1]
    linarith
  refine hnorm.trans ?_
  have q1 : 2 * a0 * ‖u‖ * Real.exp (a0 * ‖u‖) ≤ 2 * Sg * ‖u‖ * Real.exp (Sg * ‖u‖) :=
    mul_le_mul (by rw [hSg]; nlinarith) hmono (Real.exp_pos _).le (by positivity)
  have q2 : 2 * (a0 * |sin (t / 2)| + a1 * |sin (a / 2)| + a2 * |sin (b / 2)| + a3 * |sin (c / 2)|)
      ≤ Sg * ν := by
    have r0 := mul_le_mul_of_nonneg_left h0 p0
    have r1 := mul_le_mul_of_nonneg_left h1 p1
    have r2 := mul_le_mul_of_nonneg_left h2 p2
    have r3 := mul_le_mul_of_nonneg_left h3 p3
    rw [hSg]; linarith
  have q3 : Sg * ν ≤ Sg * Real.exp (Sg * ‖u‖) * ν := by
    have := mul_le_mul_of_nonneg_left hone (mul_nonneg hSg0 hν)
    linarith
  linarith

/-- The distance of the series to its value at `p = 0`. -/
theorem series_diff {σ C : ℝ} (hσ : 0 < σ) (coef : ℕ → ℂ) (m : ℕ → Fin 4 → ℤ)
    (hsum : Summable (wgt σ coef m)) (hC : ∑' k, wgt σ coef m k ≤ C) (t a b c : ℝ) (u : ℂ) {ν : ℝ}
    (hu : ‖u‖ ≤ σ / 4) (h0 : 2 * |sin (t / 2)| ≤ ν) (h1 : 2 * |sin (a / 2)| ≤ ν)
    (h2 : 2 * |sin (b / 2)| ≤ ν) (h3 : 2 * |sin (c / 2)| ≤ ν) :
    ‖(∑' k, coef k * E (pt ((t : ℂ) + u) a b c) (m k)) - ∑' k, coef k‖
      ≤ 2 / σ * (2 * ‖u‖ + ν) * C := by
  have hν : 0 ≤ ν := le_trans (by positivity) h0
  have hu0 := norm_nonneg u
  have him : |((t : ℂ) + u).im| ≤ σ := by
    have h4 : ((t : ℂ) + u).im = u.im := by simp
    rw [h4]
    have h5 := Complex.abs_im_le_norm u
    linarith
  have hterm : ∀ k, ‖coef k * E (pt ((t : ℂ) + u) a b c) (m k)‖ ≤ wgt σ coef m k := by
    intro k
    rw [norm_mul]
    exact mul_le_mul_of_nonneg_left (norm_E_pt_le _ a b c (m k) him) (norm_nonneg _)
  have hcoef : ∀ k, ‖coef k‖ ≤ wgt σ coef m k := by
    intro k
    unfold wgt
    exact le_mul_of_one_le_right (norm_nonneg _)
      (Real.one_le_exp (mul_nonneg hσ.le (Finset.sum_nonneg (fun i _ => abs_nonneg _))))
  have hs1 : Summable (fun k => coef k * E (pt ((t : ℂ) + u) a b c) (m k)) :=
    Summable.of_norm_bounded hsum hterm
  have hs2 : Summable coef := Summable.of_norm_bounded hsum hcoef
  rw [← hs1.tsum_sub hs2]
  have hκ : HasSum (fun k => 2 / σ * (2 * ‖u‖ + ν) * wgt σ coef m k)
      (2 / σ * (2 * ‖u‖ + ν) * ∑' k, wgt σ coef m k) := hsum.hasSum.mul_left _
  refine (tsum_of_norm_bounded hκ (fun k => ?_)).trans
    (mul_le_mul_of_nonneg_left hC (by positivity))
  have e : coef k * E (pt ((t : ℂ) + u) a b c) (m k) - coef k
      = coef k * (E (pt ((t : ℂ) + u) a b c) (m k) - 1) := by ring
  rw [e, norm_mul]
  have hb := exp_sub_one_bound (m k) t a b c u h0 h1 h2 h3
  obtain ⟨Sg, hSg⟩ : ∃ Sg : ℝ, Sg = ∑ i, |((m k i : ℤ) : ℝ)| := ⟨_, rfl⟩
  have hSg0 : 0 ≤ Sg := by rw [hSg]; exact Finset.sum_nonneg (fun i _ => abs_nonneg _)
  unfold wgt
  rw [← hSg] at hb ⊢
  have hw := weight_ineq hσ hSg0
  have hmono : Real.exp (Sg * ‖u‖) ≤ Real.exp (Sg * (σ / 4)) :=
    Real.exp_le_exp.mpr (mul_le_mul_of_nonneg_left hu hSg0)
  calc ‖coef k‖ * ‖E (pt ((t : ℂ) + u) a b c) (m k) - 1‖
      ≤ ‖coef k‖ * (Sg * Real.exp (Sg * ‖u‖) * (2 * ‖u‖ + ν)) :=
        mul_le_mul_of_nonneg_left hb (norm_nonneg _)
    _ ≤ ‖coef k‖ * (2 / σ * Real.exp (σ * Sg) * (2 * ‖u‖ + ν)) := by
        refine mul_le_mul_of_nonneg_left ?_ (norm_nonneg _)
        refine mul_le_mul_of_nonneg_right ?_ (by positivity)
        exact (mul_le_mul_of_nonneg_left hmono hSg0).trans hw
    _ = 2 / σ * (2 * ‖u‖ + ν) * (‖coef k‖ * Real.exp (σ * Sg)) := by ring

end YMAlt

end
