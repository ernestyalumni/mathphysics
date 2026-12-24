import Mathlib
import AltDiff
import AltGrid
import AltProduct
import AltNum
import AltFree
import Alternating
import LogDet
import SymDefs

/-!
# YM-R110xa, part 9: Lemma 11 for a symbol given by series

`Symbol S`: for every channel `s : S` and plane `P`, a sequence of real coefficients `c s P k`,
target planes `q s P k` and integer frequencies `n s P k`.  `Symbol.Admissible σ lam C`:
(B) `∑_k |c s P k| exp(σ |n s P k|_1) ≤ C`, (N) `lam + R0ᵀ R0 = 1` for every channel.
`Symbol.Kc lam p = dc' p * (lam + mean of Rc' Rc) * dc p + v ⊗ v'`, for complex `p`.
`symbol_alternating`: the bound `.004` of Lemma 11, with `l0` depending on `σ`, `lam`, `C` only.
-/

set_option maxHeartbeats 1000000

open Finset Real Matrix

noncomputable section

namespace YMAlt

/-! ### Small tools -/

theorem matmul_diff {m n o : Type} [Fintype n] (A : ℂ → Matrix m n ℂ) (B : ℂ → Matrix n o ℂ)
    (z : ℂ) (hA : ∀ i k, DifferentiableAt ℂ (fun z => A z i k) z)
    (hB : ∀ k j, DifferentiableAt ℂ (fun z => B z k j) z) (i : m) (j : o) :
    DifferentiableAt ℂ (fun z => (A z * B z) i j) z := by
  simp only [Matrix.mul_apply]
  fun_prop

theorem matmul_norm {m n o : Type} [Fintype n] (A : Matrix m n ℂ) (B : Matrix n o ℂ) {α β : ℝ}
    (hA : ∀ i k, ‖A i k‖ ≤ α) (hB : ∀ k j, ‖B k j‖ ≤ β) (hα : 0 ≤ α) (i : m) (j : o) :
    ‖(A * B) i j‖ ≤ Fintype.card n * (α * β) := by
  rw [Matrix.mul_apply]
  refine (norm_sum_le _ _).trans ?_
  calc ∑ k, ‖A i k * B k j‖ ≤ ∑ _k : n, α * β :=
        Finset.sum_le_sum (fun k _ => by
          rw [norm_mul]; exact mul_le_mul (hA i k) (hB k j) (norm_nonneg _) hα)
    _ = Fintype.card n * (α * β) := by simp

theorem avg_norm_le {S : Type} [Fintype S] [Nonempty S] (f : S → ℂ) {β : ℝ}
    (hf : ∀ s, ‖f s‖ ≤ β) : ‖((Fintype.card S : ℂ))⁻¹ * ∑ s, f s‖ ≤ β := by
  have hcard : (0 : ℝ) < Fintype.card S := by exact_mod_cast Fintype.card_pos
  rw [norm_mul, norm_inv, Complex.norm_natCast, inv_mul_le_iff₀ hcard]
  calc ‖∑ s, f s‖ ≤ ∑ s, ‖f s‖ := norm_sum_le _ _
    _ ≤ ∑ _s : S, β := Finset.sum_le_sum (fun s _ => hf s)
    _ = Fintype.card S * β := by simp

theorem norm_vc_le (p : Fin 4 → ℂ) (j : Fin 4) : ‖vc p j‖ ≤ Real.exp |(p j).im| + 1 := by
  unfold vc
  have h1 := norm_sub_le (Complex.exp (Complex.I * p j)) 1
  rw [norm_one, Complex.norm_exp] at h1
  have h2 : (Complex.I * p j).re = -(p j).im := by simp
  rw [h2] at h1
  have h3 : Real.exp (-(p j).im) ≤ Real.exp |(p j).im| := Real.exp_le_exp.mpr (neg_le_abs _)
  linarith

theorem norm_vc'_le (p : Fin 4 → ℂ) (j : Fin 4) : ‖vc' p j‖ ≤ Real.exp |(p j).im| + 1 := by
  unfold vc'
  have h1 := norm_sub_le (Complex.exp (-(Complex.I * p j))) 1
  rw [norm_one, Complex.norm_exp] at h1
  have h2 : (-(Complex.I * p j)).re = (p j).im := by simp
  rw [h2] at h1
  have h3 : Real.exp ((p j).im) ≤ Real.exp |(p j).im| := Real.exp_le_exp.mpr (le_abs_self _)
  linarith

theorem im_pt_le (z : ℂ) (a b c : ℝ) (j : Fin 4) : |(pt z a b c j).im| ≤ |z.im| := by
  fin_cases j
  · exact le_rfl
  · show |((a : ℂ)).im| ≤ |z.im|
    rw [Complex.ofReal_im, abs_zero]; exact abs_nonneg _
  · show |((b : ℂ)).im| ≤ |z.im|
    rw [Complex.ofReal_im, abs_zero]; exact abs_nonneg _
  · show |((c : ℂ)).im| ≤ |z.im|
    rw [Complex.ofReal_im, abs_zero]; exact abs_nonneg _

theorem pt_real (t a b c : ℝ) (j : Fin 4) :
    (starRingEnd ℂ) (pt (t : ℂ) a b c j) = pt (t : ℂ) a b c j := by
  fin_cases j <;> exact Complex.conj_ofReal _

theorem vc_diff (a b c : ℝ) (j : Fin 4) : Differentiable ℂ (fun z => vc (pt z a b c) j) := by
  fin_cases j
  · show Differentiable ℂ (fun z : ℂ => Complex.exp (Complex.I * z) - 1); fun_prop
  · show Differentiable ℂ (fun _ : ℂ => Complex.exp (Complex.I * (a : ℂ)) - 1); fun_prop
  · show Differentiable ℂ (fun _ : ℂ => Complex.exp (Complex.I * (b : ℂ)) - 1); fun_prop
  · show Differentiable ℂ (fun _ : ℂ => Complex.exp (Complex.I * (c : ℂ)) - 1); fun_prop

theorem vc'_diff (a b c : ℝ) (j : Fin 4) : Differentiable ℂ (fun z => vc' (pt z a b c) j) := by
  fin_cases j
  · show Differentiable ℂ (fun z : ℂ => Complex.exp (-(Complex.I * z)) - 1); fun_prop
  · show Differentiable ℂ (fun _ : ℂ => Complex.exp (-(Complex.I * (a : ℂ))) - 1); fun_prop
  · show Differentiable ℂ (fun _ : ℂ => Complex.exp (-(Complex.I * (b : ℂ))) - 1); fun_prop
  · show Differentiable ℂ (fun _ : ℂ => Complex.exp (-(Complex.I * (c : ℂ))) - 1); fun_prop

theorem norm_dc_le (p : Fin 4 → ℂ) {β : ℝ} (hβ : ∀ j, ‖vc p j‖ ≤ β) (P : Pl) (j : Fin 4) :
    ‖dc p P j‖ ≤ 2 * β := by
  unfold dc
  have i1 : ‖(if j = P.1.2 then (1 : ℂ) else 0)‖ ≤ 1 := by split_ifs <;> simp
  have i2 : ‖(if j = P.1.1 then (1 : ℂ) else 0)‖ ≤ 1 := by split_ifs <;> simp
  refine (norm_sub_le _ _).trans ?_
  rw [norm_mul, norm_mul]
  have b1 := mul_le_mul i1 (hβ P.1.1) (norm_nonneg _) zero_le_one
  have b2 := mul_le_mul i2 (hβ P.1.2) (norm_nonneg _) zero_le_one
  linarith

theorem norm_dc'_le (p : Fin 4 → ℂ) {β : ℝ} (hβ : ∀ j, ‖vc' p j‖ ≤ β) (j : Fin 4) (P : Pl) :
    ‖dc' p j P‖ ≤ 2 * β := by
  unfold dc'
  have i1 : ‖(if j = P.1.2 then (1 : ℂ) else 0)‖ ≤ 1 := by split_ifs <;> simp
  have i2 : ‖(if j = P.1.1 then (1 : ℂ) else 0)‖ ≤ 1 := by split_ifs <;> simp
  refine (norm_sub_le _ _).trans ?_
  rw [norm_mul, norm_mul]
  have b1 := mul_le_mul i1 (hβ P.1.1) (norm_nonneg _) zero_le_one
  have b2 := mul_le_mul i2 (hβ P.1.2) (norm_nonneg _) zero_le_one
  linarith

theorem norm_exp_near (x : ℝ) (u : ℂ) (hu : ‖u‖ ≤ 1) :
    ‖Complex.exp (Complex.I * ((x : ℂ) + u)) - 1‖ ≤ 2 * |sin (x / 2)| + 2 * ‖u‖ := by
  have e : Complex.exp (Complex.I * ((x : ℂ) + u)) - 1
      = Complex.exp (Complex.I * (x : ℂ)) * (Complex.exp (Complex.I * u) - 1)
        + (Complex.exp (Complex.I * (x : ℂ)) - 1) := by
    rw [mul_add, Complex.exp_add]; ring
  have hB : ‖Complex.exp (Complex.I * (x : ℂ))‖ = 1 := by rw [Complex.norm_exp]; simp
  have hB1 : ‖Complex.exp (Complex.I * (x : ℂ)) - 1‖ = 2 * |sin (x / 2)| := by
    rw [Complex.norm_exp_I_mul_ofReal_sub_one, Real.norm_eq_abs, abs_mul, abs_two]
  have hn : ‖Complex.I * u‖ = ‖u‖ := by rw [norm_mul, Complex.norm_I, one_mul]
  have hA := Complex.norm_exp_sub_one_le (x := Complex.I * u) (by rw [hn]; exact hu)
  rw [hn] at hA
  rw [e]
  refine (norm_add_le _ _).trans ?_
  rw [norm_mul, hB, one_mul, hB1]
  linarith

theorem vc_near (t a b c : ℝ) (u : ℂ) (hu : ‖u‖ ≤ 1) {ν : ℝ} (h0 : 2 * |sin (t / 2)| ≤ ν)
    (h1 : 2 * |sin (a / 2)| ≤ ν) (h2 : 2 * |sin (b / 2)| ≤ ν) (h3 : 2 * |sin (c / 2)| ≤ ν)
    (j : Fin 4) :
    ‖vc (pt ((t : ℂ) + u) a b c) j‖ ≤ ν + 2 * ‖u‖
      ∧ ‖vc' (pt ((t : ℂ) + u) a b c) j‖ ≤ ν + 2 * ‖u‖ := by
  have hu0 := norm_nonneg u
  have real1 : ∀ x : ℝ, ‖Complex.exp (Complex.I * (x : ℂ)) - 1‖ = 2 * |sin (x / 2)| := fun x => by
    rw [Complex.norm_exp_I_mul_ofReal_sub_one, Real.norm_eq_abs, abs_mul, abs_two]
  have real2 : ∀ x : ℝ, ‖Complex.exp (-(Complex.I * (x : ℂ))) - 1‖ = 2 * |sin (x / 2)| :=
    fun x => by
      have e : -(Complex.I * (x : ℂ)) = Complex.I * ((-x : ℝ) : ℂ) := by push_cast; ring
      rw [e, real1, neg_div, sin_neg, abs_neg]
  fin_cases j
  · constructor
    · show ‖Complex.exp (Complex.I * ((t : ℂ) + u)) - 1‖ ≤ ν + 2 * ‖u‖
      have h4 := norm_exp_near t u hu
      linarith
    · show ‖Complex.exp (-(Complex.I * ((t : ℂ) + u))) - 1‖ ≤ ν + 2 * ‖u‖
      have e : -(Complex.I * ((t : ℂ) + u)) = Complex.I * (((-t : ℝ) : ℂ) + (-u)) := by
        push_cast; ring
      have h4 := norm_exp_near (-t) (-u) (by rw [norm_neg]; exact hu)
      rw [← e, neg_div, sin_neg, abs_neg, norm_neg] at h4
      linarith
  · constructor
    · show ‖Complex.exp (Complex.I * (a : ℂ)) - 1‖ ≤ ν + 2 * ‖u‖
      rw [real1]; linarith
    · show ‖Complex.exp (-(Complex.I * (a : ℂ))) - 1‖ ≤ ν + 2 * ‖u‖
      rw [real2]; linarith
  · constructor
    · show ‖Complex.exp (Complex.I * (b : ℂ)) - 1‖ ≤ ν + 2 * ‖u‖
      rw [real1]; linarith
    · show ‖Complex.exp (-(Complex.I * (b : ℂ))) - 1‖ ≤ ν + 2 * ‖u‖
      rw [real2]; linarith
  · constructor
    · show ‖Complex.exp (Complex.I * (c : ℂ)) - 1‖ ≤ ν + 2 * ‖u‖
      rw [real1]; linarith
    · show ‖Complex.exp (-(Complex.I * (c : ℂ))) - 1‖ ≤ ν + 2 * ‖u‖
      rw [real2]; linarith

theorem two_sin_le (x w : ℝ) (h : 2 - 2 * cos x ≤ w) : 2 * |sin (x / 2)| ≤ √w := by
  have h1 : (2 * sin (x / 2)) ^ 2 ≤ w := by rw [← two_sub_two_cos]; exact h
  have h2 := Real.abs_le_sqrt h1
  rwa [abs_mul, abs_two] at h2

/-! ### Periodicity -/

theorem vc_per (z : ℂ) (a b c : ℝ) : vc (pt (z + ((2 * π : ℝ) : ℂ)) a b c) = vc (pt z a b c) := by
  funext j
  fin_cases j
  · show Complex.exp (Complex.I * (z + ((2 * π : ℝ) : ℂ))) - 1 = Complex.exp (Complex.I * z) - 1
    have e : Complex.I * (z + ((2 * π : ℝ) : ℂ)) = Complex.I * z + 2 * π * Complex.I := by
      push_cast; ring
    rw [e, Complex.exp_periodic (Complex.I * z)]
  · rfl
  · rfl
  · rfl

theorem vc'_per (z : ℂ) (a b c : ℝ) :
    vc' (pt (z + ((2 * π : ℝ) : ℂ)) a b c) = vc' (pt z a b c) := by
  funext j
  fin_cases j
  · show Complex.exp (-(Complex.I * (z + ((2 * π : ℝ) : ℂ)))) - 1
      = Complex.exp (-(Complex.I * z)) - 1
    have h := Complex.exp_periodic (-(Complex.I * (z + ((2 * π : ℝ) : ℂ))))
    have e : -(Complex.I * (z + ((2 * π : ℝ) : ℂ))) + 2 * π * Complex.I = -(Complex.I * z) := by
      push_cast; ring
    rw [e] at h
    rw [h]
  · rfl
  · rfl
  · rfl

theorem E_per (z : ℂ) (a b c : ℝ) (m : Fin 4 → ℤ) :
    E (pt (z + ((2 * π : ℝ) : ℂ)) a b c) m = E (pt z a b c) m := by
  rw [E_pt, E_pt]
  have e : Complex.I * ((m 0 : ℂ) * (z + ((2 * π : ℝ) : ℂ)) + (m 1 : ℂ) * a + (m 2 : ℂ) * b
        + (m 3 : ℂ) * c)
      = Complex.I * ((m 0 : ℂ) * z + (m 1 : ℂ) * a + (m 2 : ℂ) * b + (m 3 : ℂ) * c)
        + (m 0 : ℂ) * (2 * π * Complex.I) := by
    push_cast; ring
  rw [e, Complex.exp_add, Complex.exp_int_mul_two_pi_mul_I, mul_one]

theorem dc_per (z : ℂ) (a b c : ℝ) : dc (pt (z + ((2 * π : ℝ) : ℂ)) a b c) = dc (pt z a b c) := by
  unfold dc; rw [vc_per]

theorem dc'_per (z : ℂ) (a b c : ℝ) :
    dc' (pt (z + ((2 * π : ℝ) : ℂ)) a b c) = dc' (pt z a b c) := by
  unfold dc'; rw [vc'_per]

/-! ### Real points -/

theorem vc'_eq_star {p : Fin 4 → ℂ} (hp : ∀ j, (starRingEnd ℂ) (p j) = p j) (j : Fin 4) :
    vc' p j = star (vc p j) := by
  unfold vc vc'
  rw [star_sub, star_one, Complex.star_def, ← Complex.exp_conj, map_mul, Complex.conj_I, hp j,
    neg_mul]

theorem dc'_eq {p : Fin 4 → ℂ} (hp : ∀ j, (starRingEnd ℂ) (p j) = p j) : dc' p = (dc p)ᴴ := by
  ext j P
  rw [Matrix.conjTranspose_apply]
  unfold dc dc'
  rw [star_sub, star_mul', star_mul', ← vc'_eq_star hp, ← vc'_eq_star hp]
  congr 1 <;> congr 1 <;> split_ifs <;> simp

theorem E'_eq_star {p : Fin 4 → ℂ} (hp : ∀ j, (starRingEnd ℂ) (p j) = p j) (m : Fin 4 → ℤ) :
    E' p m = star (E p m) := by
  unfold E E'
  have e : ∑ i, (starRingEnd ℂ) ((m i : ℂ) * p i) = ∑ i, (m i : ℂ) * p i :=
    Finset.sum_congr rfl (fun i _ => by rw [map_mul, hp i, map_intCast])
  rw [Complex.star_def, ← Complex.exp_conj, map_mul, Complex.conj_I, map_sum, e, neg_mul]

/-! ### The symbol -/

/-- The data of the quadratic form: coefficients, target planes and frequencies. -/
structure Symbol (S : Type) where
  /-- the coefficient of the term `k` of the row `P` in the channel `s` -/
  c : S → Pl → ℕ → ℝ
  /-- its target plane -/
  q : S → Pl → ℕ → Pl
  /-- its frequency -/
  n : S → Pl → ℕ → Fin 4 → ℤ

namespace Symbol

variable {S : Type} (Y : Symbol S)

/-- The coefficient of the term `k` in the entry `(P, Q)`. -/
def coef (s : S) (P Q : Pl) (k : ℕ) : ℂ := if Y.q s P k = Q then (Y.c s P k : ℂ) else 0

/-- The matrix at `p = 0`. -/
def R0 (s : S) (P Q : Pl) : ℝ := ∑' k, if Y.q s P k = Q then Y.c s P k else 0

/-- The matrix `R` of the channel `s` at the complex point `p`. -/
def Rc (s : S) (p : Fin 4 → ℂ) : Matrix Pl Pl ℂ :=
  fun P Q => ∑' k, Y.coef s P Q k * E p (Y.n s P k)

/-- The adjoint of `R` at real `p`, continued analytically. -/
def Rc' (s : S) (p : Fin 4 → ℂ) : Matrix Pl Pl ℂ :=
  fun Q P => ∑' k, Y.coef s P Q k * E' p (Y.n s P k)

/-- Hypotheses (B) and (N). -/
structure Admissible (σ lam C : ℝ) : Prop where
  summable : ∀ s P, Summable (fun k => |Y.c s P k|
    * Real.exp (σ * ∑ i, |((Y.n s P k i : ℤ) : ℝ)|))
  bound : ∀ s P, ∑' k, |Y.c s P k| * Real.exp (σ * ∑ i, |((Y.n s P k i : ℤ) : ℝ)|) ≤ C
  normal : ∀ s Q Q', (if Q = Q' then lam else 0) + ∑ P, Y.R0 s P Q * Y.R0 s P Q'
    = if Q = Q' then 1 else 0

theorem norm_coef_le (s : S) (P Q : Pl) (k : ℕ) : ‖Y.coef s P Q k‖ ≤ |Y.c s P k| := by
  unfold coef; split_ifs
  · rw [Complex.norm_real, Real.norm_eq_abs]
  · rw [norm_zero]; exact abs_nonneg _

theorem wgt_facts {σ lam C : ℝ} (h : Y.Admissible σ lam C) (s : S) (P Q : Pl) :
    Summable (wgt σ (Y.coef s P Q) (Y.n s P))
      ∧ ∑' k, wgt σ (Y.coef s P Q) (Y.n s P) k ≤ C := by
  have hle : ∀ k, wgt σ (Y.coef s P Q) (Y.n s P) k
      ≤ |Y.c s P k| * Real.exp (σ * ∑ i, |((Y.n s P k i : ℤ) : ℝ)|) := by
    intro k; unfold wgt
    exact mul_le_mul_of_nonneg_right (Y.norm_coef_le s P Q k) (Real.exp_pos _).le
  have h0 : ∀ k, 0 ≤ wgt σ (Y.coef s P Q) (Y.n s P) k := fun k => by unfold wgt; positivity
  have hs : Summable (wgt σ (Y.coef s P Q) (Y.n s P)) :=
    Summable.of_nonneg_of_le h0 hle (h.summable s P)
  exact ⟨hs, (Summable.tsum_le_tsum hle hs (h.summable s P)).trans (h.bound s P)⟩

theorem wgt_neg (σ : ℝ) (coef : ℕ → ℂ) (m : ℕ → Fin 4 → ℤ) :
    wgt σ coef (fun k i => -(m k i)) = wgt σ coef m := by
  funext k; unfold wgt; simp

theorem coef_tsum (s : S) (P Q : Pl) : ∑' k, Y.coef s P Q k = ((Y.R0 s P Q : ℝ) : ℂ) := by
  unfold R0
  rw [Complex.ofReal_tsum]
  congr 1
  funext k
  unfold coef
  split_ifs <;> simp

theorem Rc'_eq_series (s : S) (p : Fin 4 → ℂ) (Q P : Pl) :
    Y.Rc' s p Q P = ∑' k, Y.coef s P Q k * E p (fun i => -(Y.n s P k i)) := by
  unfold Rc'; simp only [E'_eq]

theorem Rc_strip {σ lam C : ℝ} (h : Y.Admissible σ lam C) (a b c : ℝ) (z : ℂ) (hz : |z.im| < σ)
    (s : S) (P Q : Pl) :
    DifferentiableAt ℂ (fun z => Y.Rc s (pt z a b c) P Q) z ∧ ‖Y.Rc s (pt z a b c) P Q‖ ≤ C :=
  series_strip (Y.coef s P Q) (Y.n s P) (Y.wgt_facts h s P Q).1 (Y.wgt_facts h s P Q).2 a b c z hz

theorem Rc'_strip {σ lam C : ℝ} (h : Y.Admissible σ lam C) (a b c : ℝ) (z : ℂ)
    (hz : |z.im| < σ) (s : S) (Q P : Pl) :
    DifferentiableAt ℂ (fun z => Y.Rc' s (pt z a b c) Q P) z
      ∧ ‖Y.Rc' s (pt z a b c) Q P‖ ≤ C := by
  have hw := Y.wgt_facts h s P Q
  have h1 := series_strip (σ := σ) (C := C) (Y.coef s P Q) (fun k i => -(Y.n s P k i))
    (by rw [wgt_neg]; exact hw.1) (by rw [wgt_neg]; exact hw.2) a b c z hz
  simp only [Rc'_eq_series]
  exact h1

theorem Rc_diff {σ lam C : ℝ} (hσ : 0 < σ) (h : Y.Admissible σ lam C) (t a b c : ℝ) (u : ℂ)
    {ν : ℝ} (hu : ‖u‖ ≤ σ / 4) (h0 : 2 * |sin (t / 2)| ≤ ν) (h1 : 2 * |sin (a / 2)| ≤ ν)
    (h2 : 2 * |sin (b / 2)| ≤ ν) (h3 : 2 * |sin (c / 2)| ≤ ν) (s : S) (P Q : Pl) :
    ‖Y.Rc s (pt ((t : ℂ) + u) a b c) P Q - ((Y.R0 s P Q : ℝ) : ℂ)‖
      ≤ 2 / σ * (2 * ‖u‖ + ν) * C := by
  rw [← Y.coef_tsum s P Q]
  exact series_diff hσ (Y.coef s P Q) (Y.n s P) (Y.wgt_facts h s P Q).1 (Y.wgt_facts h s P Q).2
    t a b c u hu h0 h1 h2 h3

theorem Rc'_diff {σ lam C : ℝ} (hσ : 0 < σ) (h : Y.Admissible σ lam C) (t a b c : ℝ) (u : ℂ)
    {ν : ℝ} (hu : ‖u‖ ≤ σ / 4) (h0 : 2 * |sin (t / 2)| ≤ ν) (h1 : 2 * |sin (a / 2)| ≤ ν)
    (h2 : 2 * |sin (b / 2)| ≤ ν) (h3 : 2 * |sin (c / 2)| ≤ ν) (s : S) (Q P : Pl) :
    ‖Y.Rc' s (pt ((t : ℂ) + u) a b c) Q P - ((Y.R0 s P Q : ℝ) : ℂ)‖
      ≤ 2 / σ * (2 * ‖u‖ + ν) * C := by
  rw [← Y.coef_tsum s P Q, Rc'_eq_series]
  have hw := Y.wgt_facts h s P Q
  exact series_diff hσ (Y.coef s P Q) (fun k i => -(Y.n s P k i)) (by rw [wgt_neg]; exact hw.1)
    (by rw [wgt_neg]; exact hw.2) t a b c u hu h0 h1 h2 h3

theorem norm_R0_le {σ lam C : ℝ} (hσ : 0 ≤ σ) (h : Y.Admissible σ lam C) (s : S) (P Q : Pl) :
    ‖((Y.R0 s P Q : ℝ) : ℂ)‖ ≤ C := by
  rw [← Y.coef_tsum s P Q]
  have hw := Y.wgt_facts h s P Q
  refine (tsum_of_norm_bounded hw.1.hasSum (fun k => ?_)).trans hw.2
  unfold wgt
  exact le_mul_of_one_le_right (norm_nonneg _)
    (Real.one_le_exp (mul_nonneg hσ (Finset.sum_nonneg (fun i _ => abs_nonneg _))))

theorem Rc_per (s : S) (z : ℂ) (a b c : ℝ) :
    Y.Rc s (pt (z + ((2 * π : ℝ) : ℂ)) a b c) = Y.Rc s (pt z a b c) := by
  unfold Rc
  funext P Q
  congr 1
  funext k
  rw [E_per]

theorem Rc'_per (s : S) (z : ℂ) (a b c : ℝ) :
    Y.Rc' s (pt (z + ((2 * π : ℝ) : ℂ)) a b c) = Y.Rc' s (pt z a b c) := by
  unfold Rc'
  funext Q P
  congr 1
  funext k
  rw [E'_eq, E'_eq, E_per]

theorem Rc'_eq {p : Fin 4 → ℂ} (hp : ∀ j, (starRingEnd ℂ) (p j) = p j) (s : S) :
    Y.Rc' s p = (Y.Rc s p)ᴴ := by
  ext Q P
  rw [Matrix.conjTranspose_apply]
  unfold Rc Rc'
  rw [Complex.star_def, Complex.conj_tsum]
  congr 1
  funext k
  have hE : E' p (Y.n s P k) = (starRingEnd ℂ) (E p (Y.n s P k)) := by
    rw [E'_eq_star hp]; rfl
  rw [map_mul, ← hE]
  congr 1
  unfold coef
  split_ifs
  · exact (Complex.conj_ofReal _).symm
  · exact (map_zero _).symm

variable [Fintype S]

/-- `M = lam + mean over the channels of R' R`. -/
def Mc (lam : ℝ) (p : Fin 4 → ℂ) : Matrix Pl Pl ℂ :=
  (lam : ℂ) • (1 : Matrix Pl Pl ℂ) + ((Fintype.card S : ℂ))⁻¹ • ∑ s, Y.Rc' s p * Y.Rc s p

/-- `K = d' M d + v ⊗ v'`. -/
def Kc (lam : ℝ) (p : Fin 4 → ℂ) : Matrix (Fin 4) (Fin 4) ℂ :=
  dc' p * Y.Mc lam p * dc p + Matrix.of (fun i j => vc p i * vc' p j)

theorem Mc_apply (lam : ℝ) (p : Fin 4 → ℂ) (Q Q' : Pl) :
    Y.Mc lam p Q Q' = (lam : ℂ) * (if Q = Q' then 1 else 0)
      + ((Fintype.card S : ℂ))⁻¹ * ∑ s, ∑ P, Y.Rc' s p Q P * Y.Rc s p P Q' := by
  simp only [Mc, Matrix.add_apply, Matrix.smul_apply, Matrix.one_apply, Matrix.sum_apply,
    Matrix.mul_apply, smul_eq_mul]

theorem Kc_per (lam : ℝ) (z : ℂ) (a b c : ℝ) :
    Y.Kc lam (pt (z + ((2 * π : ℝ) : ℂ)) a b c) = Y.Kc lam (pt z a b c) := by
  unfold Kc Mc
  simp only [Y.Rc_per, Y.Rc'_per, dc_per, dc'_per, vc_per, vc'_per]

theorem Kc_sub (lam : ℝ) (p : Fin 4 → ℂ) :
    Y.Kc lam p - wtot p • (1 : Matrix (Fin 4) (Fin 4) ℂ) = dc' p * (Y.Mc lam p - 1) * dc p := by
  rw [← curl_identity p, Kc, Matrix.mul_sub, Matrix.sub_mul, Matrix.mul_one]
  abel

theorem Mc_strip [Nonempty S] {σ lam C : ℝ} (hlam : 0 < lam) (hlam1 : lam ≤ 1)
    (h : Y.Admissible σ lam C) (hC : 0 ≤ C) (a b c : ℝ) (z : ℂ) (hz : |z.im| < σ) (Q Q' : Pl) :
    DifferentiableAt ℂ (fun z => Y.Mc lam (pt z a b c) Q Q') z
      ∧ ‖Y.Mc lam (pt z a b c) Q Q'‖ ≤ 1 + 6 * C ^ 2 := by
  have hR : ∀ s P Q, DifferentiableAt ℂ (fun z => Y.Rc s (pt z a b c) P Q) z :=
    fun s P Q => (Y.Rc_strip h a b c z hz s P Q).1
  have hR' : ∀ s Q P, DifferentiableAt ℂ (fun z => Y.Rc' s (pt z a b c) Q P) z :=
    fun s Q P => (Y.Rc'_strip h a b c z hz s Q P).1
  constructor
  · simp only [Mc_apply]
    fun_prop
  · rw [Mc_apply]
    have h1 : ‖(lam : ℂ) * (if Q = Q' then 1 else 0)‖ ≤ 1 := by
      split_ifs
      · rw [mul_one, Complex.norm_real, Real.norm_of_nonneg hlam.le]; exact hlam1
      · simp
    have h2 : ‖((Fintype.card S : ℂ))⁻¹
        * ∑ s, ∑ P, Y.Rc' s (pt z a b c) Q P * Y.Rc s (pt z a b c) P Q'‖ ≤ 6 * C ^ 2 := by
      apply avg_norm_le
      intro s
      refine (norm_sum_le _ _).trans ?_
      calc ∑ P, ‖Y.Rc' s (pt z a b c) Q P * Y.Rc s (pt z a b c) P Q'‖ ≤ ∑ _P : Pl, C * C :=
            Finset.sum_le_sum (fun P _ => by
              rw [norm_mul]
              exact mul_le_mul (Y.Rc'_strip h a b c z hz s Q P).2
                (Y.Rc_strip h a b c z hz s P Q').2 (norm_nonneg _) hC)
        _ = 6 * C ^ 2 := by
            rw [Finset.sum_const, Finset.card_univ, card_Pl, nsmul_eq_mul]; push_cast; ring
    exact (norm_add_le _ _).trans (by linarith)

theorem Mc_sub_one [Nonempty S] {σ lam C : ℝ} (hσ : 0 < σ) (h : Y.Admissible σ lam C)
    (hC : 0 ≤ C) (t a b c : ℝ) (u : ℂ) {ν : ℝ} (hu : ‖u‖ ≤ σ / 4)
    (h0 : 2 * |sin (t / 2)| ≤ ν) (h1 : 2 * |sin (a / 2)| ≤ ν) (h2 : 2 * |sin (b / 2)| ≤ ν)
    (h3 : 2 * |sin (c / 2)| ≤ ν) (Q Q' : Pl) :
    ‖(Y.Mc lam (pt ((t : ℂ) + u) a b c) - 1) Q Q'‖ ≤ 12 * (2 / σ * (2 * ‖u‖ + ν)) * C ^ 2 := by
  have hν : 0 ≤ ν := le_trans (by positivity) h0
  have hu0 := norm_nonneg u
  obtain ⟨κ, hκ⟩ : ∃ κ : ℝ, κ = 2 / σ * (2 * ‖u‖ + ν) := ⟨_, rfl⟩
  have hκ0 : 0 ≤ κ := by rw [hκ]; positivity
  rw [← hκ]
  have him : |((t : ℂ) + u).im| < σ := by
    have h4 : ((t : ℂ) + u).im = u.im := by simp
    rw [h4]
    have h5 := Complex.abs_im_le_norm u
    linarith
  have hx : ∀ s, ∑ P, ((Y.R0 s P Q : ℝ) : ℂ) * ((Y.R0 s P Q' : ℝ) : ℂ)
      = (if Q = Q' then (1 : ℂ) else 0) - (lam : ℂ) * (if Q = Q' then 1 else 0) := by
    intro s
    have hN := h.normal s Q Q'
    by_cases hQ : Q = Q'
    · simp only [if_pos hQ] at hN ⊢
      have hNc : ((lam + ∑ P, Y.R0 s P Q * Y.R0 s P Q' : ℝ) : ℂ) = ((1 : ℝ) : ℂ) := by rw [hN]
      push_cast at hNc
      linear_combination hNc
    · simp only [if_neg hQ] at hN ⊢
      have hNc : ((0 + ∑ P, Y.R0 s P Q * Y.R0 s P Q' : ℝ) : ℂ) = ((0 : ℝ) : ℂ) := by rw [hN]
      push_cast at hNc
      linear_combination hNc
  have hcard : (Fintype.card S : ℂ) ≠ 0 := by exact_mod_cast Fintype.card_ne_zero
  have key : (Y.Mc lam (pt ((t : ℂ) + u) a b c) - 1) Q Q'
      = ((Fintype.card S : ℂ))⁻¹ * ∑ s,
          (∑ P, Y.Rc' s (pt ((t : ℂ) + u) a b c) Q P * Y.Rc s (pt ((t : ℂ) + u) a b c) P Q'
            - ∑ P, ((Y.R0 s P Q : ℝ) : ℂ) * ((Y.R0 s P Q' : ℝ) : ℂ)) := by
    rw [Matrix.sub_apply, Matrix.one_apply, Mc_apply, Finset.sum_sub_distrib, mul_sub]
    simp only [hx]
    rw [Finset.sum_const, Finset.card_univ, nsmul_eq_mul]
    field_simp
    ring
  rw [key]
  apply avg_norm_le
  intro s
  rw [← Finset.sum_sub_distrib]
  refine (norm_sum_le _ _).trans ?_
  calc ∑ P, ‖Y.Rc' s (pt ((t : ℂ) + u) a b c) Q P * Y.Rc s (pt ((t : ℂ) + u) a b c) P Q'
          - ((Y.R0 s P Q : ℝ) : ℂ) * ((Y.R0 s P Q' : ℝ) : ℂ)‖
      ≤ ∑ _P : Pl, (C * (κ * C) + κ * C * C) := Finset.sum_le_sum (fun P _ => by
        have e : Y.Rc' s (pt ((t : ℂ) + u) a b c) Q P * Y.Rc s (pt ((t : ℂ) + u) a b c) P Q'
              - ((Y.R0 s P Q : ℝ) : ℂ) * ((Y.R0 s P Q' : ℝ) : ℂ)
            = Y.Rc' s (pt ((t : ℂ) + u) a b c) Q P
                * (Y.Rc s (pt ((t : ℂ) + u) a b c) P Q' - ((Y.R0 s P Q' : ℝ) : ℂ))
              + (Y.Rc' s (pt ((t : ℂ) + u) a b c) Q P - ((Y.R0 s P Q : ℝ) : ℂ))
                * ((Y.R0 s P Q' : ℝ) : ℂ) := by ring
        rw [e]
        refine (norm_add_le _ _).trans ?_
        rw [norm_mul, norm_mul]
        have b1 := (Y.Rc'_strip h a b c _ him s Q P).2
        have b2 := Y.Rc_diff hσ h t a b c u hu h0 h1 h2 h3 s P Q'
        have b3 := Y.Rc'_diff hσ h t a b c u hu h0 h1 h2 h3 s Q P
        have b4 := Y.norm_R0_le hσ.le h s P Q'
        rw [← hκ] at b2 b3
        exact add_le_add (mul_le_mul b1 b2 (norm_nonneg _) hC)
          (mul_le_mul b3 b4 (norm_nonneg _) (mul_nonneg hκ0 hC)))
    _ = 12 * κ * C ^ 2 := by
        rw [Finset.sum_const, Finset.card_univ, card_Pl, nsmul_eq_mul]; push_cast; ring

/-- (K1): the entries of `K` are analytic and bounded in the strip. -/
theorem Kc_strip [Nonempty S] {σ lam C : ℝ} (hlam : 0 < lam) (hlam1 : lam ≤ 1)
    (h : Y.Admissible σ lam C) (hC : 0 ≤ C) (a b c : ℝ) (z : ℂ) (hz : |z.im| < σ) (i j : Fin 4) :
    DifferentiableAt ℂ (fun z => Y.Kc lam (pt z a b c) i j) z
      ∧ ‖Y.Kc lam (pt z a b c) i j‖
        ≤ 144 * (Real.exp σ + 1) ^ 2 * (1 + 6 * C ^ 2) + (Real.exp σ + 1) ^ 2 := by
  obtain ⟨Vb, hVb⟩ : ∃ Vb : ℝ, Vb = Real.exp σ + 1 := ⟨_, rfl⟩
  rw [← hVb]
  have hVb0 : 0 ≤ Vb := by rw [hVb]; positivity
  have hv : ∀ j, ‖vc (pt z a b c) j‖ ≤ Vb := by
    intro j
    refine (norm_vc_le _ j).trans ?_
    rw [hVb]
    have h1 := Real.exp_le_exp.mpr ((im_pt_le z a b c j).trans hz.le)
    linarith
  have hv' : ∀ j, ‖vc' (pt z a b c) j‖ ≤ Vb := by
    intro j
    refine (norm_vc'_le _ j).trans ?_
    rw [hVb]
    have h1 := Real.exp_le_exp.mpr ((im_pt_le z a b c j).trans hz.le)
    linarith
  have hM := fun Q Q' => Y.Mc_strip hlam hlam1 h hC a b c z hz Q Q'
  have hd := norm_dc_le (pt z a b c) hv
  have hd' := norm_dc'_le (pt z a b c) hv'
  have hvd : ∀ j, DifferentiableAt ℂ (fun z => vc (pt z a b c) j) z :=
    fun j => (vc_diff a b c j).differentiableAt
  have hvd' : ∀ j, DifferentiableAt ℂ (fun z => vc' (pt z a b c) j) z :=
    fun j => (vc'_diff a b c j).differentiableAt
  have hdd : ∀ P j, DifferentiableAt ℂ (fun z => dc (pt z a b c) P j) z := by
    intro P j; simp only [dc]; fun_prop
  have hdd' : ∀ j P, DifferentiableAt ℂ (fun z => dc' (pt z a b c) j P) z := by
    intro j P; simp only [dc']; fun_prop
  constructor
  · have h1 := matmul_diff (fun z => dc' (pt z a b c)) (fun z => Y.Mc lam (pt z a b c)) z hdd'
      (fun Q Q' => (hM Q Q').1)
    have h2 := matmul_diff (fun z => dc' (pt z a b c) * Y.Mc lam (pt z a b c))
      (fun z => dc (pt z a b c)) z h1 hdd i j
    have h3 : DifferentiableAt ℂ (fun z => vc (pt z a b c) i * vc' (pt z a b c) j) z :=
      (hvd i).mul (hvd' j)
    exact h2.add h3
  · have n1 := matmul_norm (dc' (pt z a b c)) (Y.Mc lam (pt z a b c)) hd'
      (fun Q Q' => (hM Q Q').2) (by positivity)
    have n2 := matmul_norm (dc' (pt z a b c) * Y.Mc lam (pt z a b c)) (dc (pt z a b c)) n1 hd
      (by positivity) i j
    have n3 : ‖vc (pt z a b c) i * vc' (pt z a b c) j‖ ≤ Vb * Vb := by
      rw [norm_mul]; exact mul_le_mul (hv i) (hv' j) (norm_nonneg _) hVb0
    have e : Y.Kc lam (pt z a b c) i j
        = (dc' (pt z a b c) * Y.Mc lam (pt z a b c) * dc (pt z a b c)) i j
          + vc (pt z a b c) i * vc' (pt z a b c) j := rfl
    rw [e]
    refine ((norm_add_le _ _).trans (add_le_add n2 n3)).trans (le_of_eq ?_)
    rw [card_Pl]; push_cast; ring

/-- (K2): `K - w` is of third order near the zeros of `w`. -/
theorem Kc_near [Nonempty S] {σ lam C : ℝ} (hσ : 0 < σ) (h : Y.Admissible σ lam C) (hC : 0 ≤ C)
    (t a b c : ℝ) (z : ℂ) (hz : ‖z - t‖ < min (1 / 4) (σ / 16) * √(wr t a b c)) (i j : Fin 4) :
    ‖(Y.Kc lam (pt z a b c) - wc z a b c • (1 : Matrix (Fin 4) (Fin 4) ℂ)) i j‖
      ≤ 11664 * C ^ 2 / σ * √(wr t a b c) ^ 3 := by
  have hσ0 : σ ≠ 0 := hσ.ne'
  have hw0 : 0 ≤ wr t a b c := (W3_nonneg a b c).trans (W3_le_wr t a b c)
  have hw16 : wr t a b c ≤ 16 := by
    unfold wr W3
    linarith [neg_one_le_cos t, neg_one_le_cos a, neg_one_le_cos b, neg_one_le_cos c]
  have h0 : 2 * |sin (t / 2)| ≤ √(wr t a b c) :=
    two_sin_le t _ (by unfold wr; linarith [W3_nonneg a b c])
  have h1 : 2 * |sin (a / 2)| ≤ √(wr t a b c) :=
    two_sin_le a _ (by unfold wr W3; linarith [cos_le_one t, cos_le_one b, cos_le_one c])
  have h2 : 2 * |sin (b / 2)| ≤ √(wr t a b c) :=
    two_sin_le b _ (by unfold wr W3; linarith [cos_le_one t, cos_le_one a, cos_le_one c])
  have h3 : 2 * |sin (c / 2)| ≤ √(wr t a b c) :=
    two_sin_le c _ (by unfold wr W3; linarith [cos_le_one t, cos_le_one a, cos_le_one b])
  obtain ⟨ν, hν⟩ : ∃ ν : ℝ, ν = √(wr t a b c) := ⟨_, rfl⟩
  rw [← hν] at hz h0 h1 h2 h3 ⊢
  have hν0 : 0 ≤ ν := by rw [hν]; exact Real.sqrt_nonneg _
  have hν2 : ν ^ 2 = wr t a b c := by rw [hν]; exact Real.sq_sqrt hw0
  have hν4 : ν ≤ 4 := by
    by_contra hcon
    rw [not_le] at hcon
    nlinarith
  obtain ⟨u, hu⟩ : ∃ u : ℂ, u = z - t := ⟨_, rfl⟩
  rw [← hu] at hz
  have hzt : z = (t : ℂ) + u := by rw [hu]; ring
  rw [hzt]
  have hc1 := mul_le_mul_of_nonneg_right (min_le_left (1 / 4 : ℝ) (σ / 16)) hν0
  have hc2 := mul_le_mul_of_nonneg_right (min_le_right (1 / 4 : ℝ) (σ / 16)) hν0
  have hun := norm_nonneg u
  have hu1 : ‖u‖ ≤ ν / 4 := by linarith
  have hu2 : ‖u‖ ≤ σ / 4 := by nlinarith
  have hu3 : ‖u‖ ≤ 1 := by linarith
  rw [← wtot_pt, Y.Kc_sub]
  have hv := fun j => (vc_near t a b c u hu3 h0 h1 h2 h3 j).1
  have hv' := fun j => (vc_near t a b c u hu3 h0 h1 h2 h3 j).2
  have hd := norm_dc_le (pt ((t : ℂ) + u) a b c) hv
  have hd' := norm_dc'_le (pt ((t : ℂ) + u) a b c) hv'
  have hM := fun Q Q' => Y.Mc_sub_one (lam := lam) hσ h hC t a b c u hu2 h0 h1 h2 h3 Q Q'
  have n1 := matmul_norm (dc' (pt ((t : ℂ) + u) a b c)) (Y.Mc lam (pt ((t : ℂ) + u) a b c) - 1)
    hd' hM (by positivity)
  have n2 := matmul_norm (dc' (pt ((t : ℂ) + u) a b c) * (Y.Mc lam (pt ((t : ℂ) + u) a b c) - 1))
    (dc (pt ((t : ℂ) + u) a b c)) n1 hd (by positivity) i j
  have hX : ν + 2 * ‖u‖ ≤ 3 / 2 * ν := by linarith
  have hbound : 3456 * C ^ 2 / σ * (ν + 2 * ‖u‖) ^ 3 ≤ 11664 * C ^ 2 / σ * ν ^ 3 := by
    have e2 : 11664 * C ^ 2 / σ * ν ^ 3 = 3456 * C ^ 2 / σ * (3 / 2 * ν) ^ 3 := by ring
    rw [e2]
    exact mul_le_mul_of_nonneg_left (pow_le_pow_left₀ (by positivity) hX 3) (by positivity)
  refine n2.trans (le_of_eq_of_le ?_ hbound)
  rw [card_Pl]; push_cast; field_simp; ring

open scoped ComplexOrder in
/-- (K3): on the real axis the determinant of `K` is real and at least `(lam w)^4`. -/
theorem Kc_real_det {lam : ℝ} (hlam : 0 < lam) (hlam1 : lam ≤ 1) (t a b c : ℝ) :
    ((Y.Kc lam (pt (t : ℂ) a b c)).det).im = 0
      ∧ lam ^ 4 * wr t a b c ^ 4 ≤ ((Y.Kc lam (pt (t : ℂ) a b c)).det).re := by
  obtain ⟨p, hpdef⟩ : ∃ p : Fin 4 → ℂ, p = pt (t : ℂ) a b c := ⟨_, rfl⟩
  have hp : ∀ j, (starRingEnd ℂ) (p j) = p j := by
    intro j; rw [hpdef]; exact pt_real t a b c j
  rw [← hpdef]
  have hw : wtot p = ((wr t a b c : ℝ) : ℂ) := by rw [hpdef, wtot_pt, wc_ofReal]
  have hw0 : 0 ≤ wr t a b c := (W3_nonneg a b c).trans (W3_le_wr t a b c)
  have hd : dc' p = (dc p)ᴴ := dc'_eq hp
  have hV : Matrix.of (fun i j => vc p i * vc' p j) = vecMulVec (vc p) (star (vc p)) := by
    ext i j
    rw [Matrix.of_apply, Matrix.vecMulVec_apply, Pi.star_apply, vc'_eq_star hp]
  obtain ⟨N, hNdef⟩ : ∃ N : Matrix Pl Pl ℂ,
      N = ((Fintype.card S : ℂ))⁻¹ • ∑ s, Y.Rc' s p * Y.Rc s p := ⟨_, rfl⟩
  have hN : N.PosSemidef := by
    have e : N = ((Fintype.card S : ℝ))⁻¹ • ∑ s, (Y.Rc s p)ᴴ * Y.Rc s p := by
      rw [hNdef]; simp only [Y.Rc'_eq hp]; ext i j; simp
    rw [e]
    refine Matrix.PosSemidef.smul ?_ (by positivity)
    exact Finset.sum_induction _ Matrix.PosSemidef (fun _ _ ha hb => ha.add hb)
      Matrix.PosSemidef.zero (fun s _ => Matrix.posSemidef_conjTranspose_mul_self _)
  obtain ⟨B, hBdef⟩ : ∃ B : Matrix (Fin 4) (Fin 4) ℂ,
      B = (dc p)ᴴ * N * dc p + (1 - lam) • vecMulVec (vc p) (star (vc p)) := ⟨_, rfl⟩
  have hB : B.PosSemidef := by
    rw [hBdef]
    exact (hN.conjTranspose_mul_mul_same (dc p)).add
      ((Matrix.posSemidef_vecMulVec_self_star (vc p)).smul (by linarith : (0 : ℝ) ≤ 1 - lam))
  have key : Y.Kc lam p = ((lam * wr t a b c : ℝ) : ℂ) • (1 : Matrix (Fin 4) (Fin 4) ℂ) + B := by
    have hcurl := curl_identity p
    rw [hV, hw, hd] at hcurl
    have e1 : (dc p)ᴴ * dc p = ((wr t a b c : ℝ) : ℂ) • (1 : Matrix (Fin 4) (Fin 4) ℂ)
        - vecMulVec (vc p) (star (vc p)) := eq_sub_of_add_eq hcurl
    have e2 : Y.Kc lam p = (lam : ℂ) • ((dc p)ᴴ * dc p) + (dc p)ᴴ * N * dc p
        + vecMulVec (vc p) (star (vc p)) := by
      unfold Kc Mc
      rw [← hNdef, hd, hV, Matrix.mul_add, Matrix.add_mul, Matrix.mul_smul, Matrix.smul_mul,
        Matrix.mul_one]
    rw [e2, e1, hBdef]
    ext i j
    simp only [Matrix.add_apply, Matrix.smul_apply, Matrix.sub_apply, smul_eq_mul,
      Complex.real_smul]
    push_cast
    ring
  rw [key]
  have h := det_ge_of_psd (lam * wr t a b c) (by positivity) B hB
  refine ⟨h.1, ?_⟩
  have e : lam ^ 4 * wr t a b c ^ 4 = (lam * wr t a b c) ^ 4 := by ring
  rw [e]; exact h.2

end Symbol

/-- **Lemma 11 of the small-torus text, for a symbol given by series.**  `l0` depends on `σ`,
`lam` and `C` only. -/
theorem symbol_alternating {σ lam C : ℝ} (hσ : 0 < σ) (hlam : 0 < lam) (hlam1 : lam ≤ 1)
    (hC : 0 ≤ C) :
    ∃ l0 : ℕ, ∀ (S : Type) [Fintype S] [Nonempty S] (Y : Symbol S), Y.Admissible σ lam C →
      ∀ l : ℕ, l0 ≤ l →
        -(1 / 2) * gridSum l (fun k2 m3 m4 => ∑ k ∈ range (6 * l),
            (-1 : ℝ) ^ k * (Real.log ((Y.Kc lam (pt (((k : ℝ) * (π / (3 * l)) : ℝ) : ℂ)
                  (π * k2 / (3 * l)) (π * m3 / l) (π * m4 / l))).det.re)
              - 2 * Real.log (wr ((k : ℝ) * (π / (3 * l))) (π * k2 / (3 * l)) (π * m3 / l)
                  (π * m4 / l))))
          ≤ 0.004 := by
  obtain ⟨CK, hCK⟩ : ∃ CK : ℝ,
      CK = 144 * (Real.exp σ + 1) ^ 2 * (1 + 6 * C ^ 2) + (Real.exp σ + 1) ^ 2 := ⟨_, rfl⟩
  obtain ⟨C2, hC2⟩ : ∃ C2 : ℝ, C2 = 11664 * C ^ 2 / σ := ⟨_, rfl⟩
  have hCK0 : 0 ≤ CK := by rw [hCK]; positivity
  have hC20 : 0 ≤ C2 := by rw [hC2]; positivity
  have hc0 : 0 < min (1 / 4 : ℝ) (σ / 16) := lt_min (by norm_num) (by positivity)
  obtain ⟨l0, hl0⟩ := alternating_K (σ := σ) (C := 1 + CK + C2) (lam := lam)
    (c0 := min (1 / 4) (σ / 16)) hσ (by linarith) hlam hlam1 hc0
  refine ⟨l0, fun S _ _ Y hY l hl => ?_⟩
  refine hl0 (fun a b c z => Y.Kc lam (pt z a b c)) ?_ ?_ ?_ ?_ l hl
  · intro a b c z
    exact Y.Kc_per lam z a b c
  · intro a b c z hz i j
    obtain ⟨h1, h2⟩ := Y.Kc_strip hlam hlam1 hY hC a b c z hz i j
    refine ⟨h1, h2.trans ?_⟩
    rw [← hCK]; linarith
  · intro a b c t z _ hz i j
    refine (Y.Kc_near hσ hY hC t a b c z hz i j).trans ?_
    rw [← hC2]
    have h3 : 0 ≤ √(wr t a b c) ^ 3 := by positivity
    nlinarith
  · intro a b c t _
    exact Y.Kc_real_det hlam hlam1 t a b c

end YMAlt

end
