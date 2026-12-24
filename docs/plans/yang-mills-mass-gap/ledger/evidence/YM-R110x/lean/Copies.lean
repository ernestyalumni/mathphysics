import YM.Gauge.Casimir
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Deriv

/-!
# YM-R110x: copies of SU(2) that a finite group permutes

`simple_of_copies`: a closed matrix group whose identity component consists of `card C` copies of
SU(2), possibly with a multiplicity, satisfies the weakened hypothesis `Simple` of the patched
source as soon as it permutes the copies transitively. `wreath Γ` is the group SU(2)^Γ ⋊ Γ on
`ℂ^Γ ⊗ ℂ²` for a finite group `Γ`.
-/

set_option autoImplicit false
noncomputable section
namespace YM.Gauge

open Matrix NormedSpace Set
open scoped Matrix.Norms.Frobenius

abbrev M2 := Matrix (Fin 2) (Fin 2) ℂ

/-- SU(2) as a set of matrices. -/
def SU2 : Set M2 := {u | u * star u = 1 ∧ u.det = 1}

/-- Quaternion units. -/
def quat : Fin 3 → M2 :=
  ![!![Complex.I, 0; 0, -Complex.I], !![0, 1; -1, 0], !![0, Complex.I; Complex.I, 0]]

/-- Skew matrices with trace zero. -/
def Su (y : M2) : Prop := star y = -y ∧ y.trace = 0

def coef (y : M2) : Fin 3 → ℝ := ![(y 0 0).im, (y 0 1).re, (y 0 1).im]

theorem su_form {y : M2} (h : Su y) : y = ∑ k, coef y k • quat k := by
  have h1 := h.1
  have h2 := h.2
  have e00 := congr_fun (congr_fun h1 0) 0
  have e01 := congr_fun (congr_fun h1 1) 0
  have e11 := congr_fun (congr_fun h1 1) 1
  simp only [Matrix.star_apply, Matrix.neg_apply] at e00 e01 e11
  rw [Matrix.trace_fin_two] at h2
  have a00 := congr_arg Complex.re e00
  have a01 := congr_arg Complex.re e01
  have b01 := congr_arg Complex.im e01
  have c1 := congr_arg Complex.re h2
  have c2 := congr_arg Complex.im h2
  simp only [Complex.star_def, Complex.conj_re, Complex.conj_im, Complex.neg_re, Complex.neg_im,
    Complex.add_re, Complex.add_im, Complex.zero_re, Complex.zero_im] at a00 a01 b01 c1 c2
  rw [Fin.sum_univ_three]
  ext i j
  apply Complex.ext <;> fin_cases i <;> fin_cases j <;>
    simp [coef, quat] <;> linarith

theorem quat_su (k : Fin 3) : Su (quat k) := by
  constructor
  · ext i j
    fin_cases k <;> fin_cases i <;> fin_cases j <;> simp [quat]
  · fin_cases k <;> simp [quat, Matrix.trace_fin_two]

theorem quat_bracket (k : Fin 3) :
    quat k * quat (k+1) - quat (k+1) * quat k = (2:ℝ) • quat (k+2) := by
  ext i j
  apply Complex.ext <;> fin_cases k <;> fin_cases i <;> fin_cases j <;>
    simp [quat] <;> norm_num

theorem quat_double {y : M2} (h : Su y) (k : Fin 3) :
    quat k * (quat (k+1) * y - y * quat (k+1)) - (quat (k+1) * y - y * quat (k+1)) * quat k =
      (4 * coef y k) • quat (k+1) := by
  have hy := su_form h
  rw [Fin.sum_univ_three] at hy
  generalize coef y = a at hy ⊢
  subst hy
  ext i j
  apply Complex.ext <;> fin_cases k <;> fin_cases i <;> fin_cases j <;>
    simp [quat] <;> ring

theorem quat_ne (k : Fin 3) : quat k ≠ 0 := by
  intro h
  have h1 := congr_fun (congr_fun h 0) 0
  have h2 := congr_fun (congr_fun h 0) 1
  fin_cases k <;> simp [quat] at h1 h2

/-- The circle in SU(2) with direction `quat k`. -/
theorem circle_mem (k : Fin 3) {a b : ℝ} (h : a ^ 2 + b ^ 2 = 1) :
    a • (1 : M2) + b • quat k ∈ SU2 := by
  constructor
  · ext i j
    apply Complex.ext <;> fin_cases k <;> fin_cases i <;> fin_cases j <;>
      simp [quat, Matrix.mul_apply, Fin.sum_univ_two] <;> nlinarith
  · rw [Matrix.det_fin_two]
    apply Complex.ext <;> fin_cases k <;> simp [quat] <;> nlinarith

section Copies

variable {C M : Type} [Fintype C] [DecidableEq C] [Fintype M] [DecidableEq M] {r : ℕ}

/-- The matrices `u c ⊗ 1` on the copies `c`, after a numbering of the basis. -/
def copies (e : C × Fin 2 × M ≃ Fin r) : (C → M2) →ₗ[ℝ] Matrix (Fin r) (Fin r) ℂ where
  toFun u := Matrix.of fun a b => if (e.symm a).1 = (e.symm b).1 ∧ (e.symm a).2.2 = (e.symm b).2.2
    then u (e.symm a).1 (e.symm a).2.1 (e.symm b).2.1 else 0
  map_add' u v := by
    ext a b
    simp only [Matrix.of_apply, Matrix.add_apply, Pi.add_apply]
    split_ifs <;> simp
  map_smul' s u := by
    ext a b
    simp only [Matrix.of_apply, Matrix.smul_apply, Pi.smul_apply, RingHom.id_apply]
    split_ifs <;> simp

variable (e : C × Fin 2 × M ≃ Fin r)

theorem copies_apply (u : C → M2) (p q : C × Fin 2 × M) :
    copies e u (e p) (e q) = if p.1 = q.1 ∧ p.2.2 = q.2.2 then u p.1 p.2.1 q.2.1 else 0 := by
  simp [copies]

theorem ext_copies {A B : Matrix (Fin r) (Fin r) ℂ} (h : ∀ p q, A (e p) (e q) = B (e p) (e q)) :
    A = B := by
  ext a b
  simpa using h (e.symm a) (e.symm b)

theorem copies_mul (u v : C → M2) : copies e u * copies e v = copies e (fun c => u c * v c) := by
  apply ext_copies e
  rintro ⟨c, i, m⟩ ⟨d, j, n⟩
  rw [Matrix.mul_apply, ← e.sum_comp]
  simp only [copies_apply, Fintype.sum_prod_type, Matrix.mul_apply]
  by_cases h : c = d ∧ m = n
  · obtain ⟨rfl, rfl⟩ := h
    simp [ite_and]
  · rw [if_neg h]
    refine Finset.sum_eq_zero fun a _ => Finset.sum_eq_zero fun k _ => Finset.sum_eq_zero fun l _ => ?_
    by_cases h1 : c = a ∧ m = l
    · obtain ⟨rfl, rfl⟩ := h1
      rw [if_neg h, mul_zero]
    · rw [if_neg h1, zero_mul]

theorem copies_star (u : C → M2) : star (copies e u) = copies e (fun c => star (u c)) := by
  apply ext_copies e
  rintro ⟨c, i, m⟩ ⟨d, j, n⟩
  rw [Matrix.star_apply]
  simp only [copies_apply]
  by_cases h : c = d ∧ m = n
  · obtain ⟨rfl, rfl⟩ := h
    simp
  · rw [if_neg h, if_neg (fun h' => h ⟨h'.1.symm, h'.2.symm⟩), star_zero]

theorem copies_one : copies e (fun _ => 1) = 1 := by
  apply ext_copies e
  rintro ⟨c, i, m⟩ ⟨d, j, n⟩
  rw [copies_apply]
  by_cases h : c = d ∧ m = n
  · obtain ⟨rfl, rfl⟩ := h
    simp [Matrix.one_apply]
  · rw [if_neg h, Matrix.one_apply_ne]
    intro h'
    have := e.injective h'
    simp only [Prod.mk.injEq] at this
    exact h ⟨this.1, this.2.2⟩

theorem copies_injective [Nonempty M] : Function.Injective (copies e) := by
  intro u v h
  obtain ⟨m⟩ := ‹Nonempty M›
  funext c
  ext i j
  have := congr_fun (congr_fun h (e (c, i, m))) (e (c, j, m))
  simpa [copies_apply] using this

/-- Bracket with a matrix in one copy. -/
theorem copies_bracket (c : C) (x : M2) (y : C → M2) :
    copies e (Pi.single c x) * copies e y - copies e y * copies e (Pi.single c x) =
      copies e (Pi.single c (x * y c - y c * x)) := by
  rw [copies_mul, copies_mul, ← map_sub]
  congr 1
  funext d
  by_cases h : d = c
  · subst h; simp
  · simp [Pi.single_eq_of_ne h]

end Copies

section Criterion

variable {C M : Type} [Fintype C] [DecidableEq C] [Fintype M] [DecidableEq M]
variable (G : Gauge) (e : C × Fin 2 × M ≃ Fin G.repDim)

theorem entry_derivative {f : ℝ → G.Mat} {X : G.Mat} (h : HasDerivAt f X 0) (a b : Fin G.repDim) :
    HasDerivAt (fun t => f t a b) (X a b) 0 :=
  (LinearMap.toContinuousLinearMap (Matrix.entryLinearMap ℝ ℂ a b)).hasFDerivAt.comp_hasDerivAt
    (0 : ℝ) h

/-- The Lie algebra: skew blocks with trace zero in every copy. -/
theorem lie_copies [Nonempty M] {N : ℕ} (hN : 0 < N)
    (h2 : ∀ A ∈ range G.mat, ∃ u : C → M2, (∀ c, u c ∈ SU2) ∧ A ^ N = copies e u)
    {X : G.Mat} (hX : X ∈ G.lie) : ∃ x : C → M2, (∀ c, Su (x c)) ∧ X = copies e x := by
  obtain ⟨m₀⟩ := ‹Nonempty M›
  have hg : G.Generates X := G.mem_lie.1 hX
  let F : ℝ → G.Mat := fun t => exp (t • X)
  have hF : HasDerivAt F X 0 := by simpa [F] using! hasDerivAt_exp_smul_const X (0 : ℝ)
  have hf (t : ℝ) : ∃ u : C → M2, (∀ c, u c ∈ SU2) ∧ F t = copies e u := by
    obtain ⟨u, hu, hh⟩ := h2 _ (hg ((N : ℝ)⁻¹ * t))
    refine ⟨u, hu, ?_⟩
    rw [← hh]
    haveI : NormedAlgebra ℚ G.Mat := .restrictScalars ℚ ℝ _
    have e0 : exp (N • (((N : ℝ)⁻¹ * t) • X)) = exp (((N : ℝ)⁻¹ * t) • X) ^ N := exp_nsmul N _
    rw [← e0, ← Nat.cast_smul_eq_nsmul ℝ, smul_smul, ← mul_assoc, mul_inv_cancel₀, one_mul]
    exact_mod_cast hN.ne'
  have hsk : star X = -X := G.generates_skew hg
  have hoff (p q : C × Fin 2 × M) (h : ¬ (p.1 = q.1 ∧ p.2.2 = q.2.2)) : X (e p) (e q) = 0 := by
    have h1 := entry_derivative G hF (e p) (e q)
    have h0 : (fun t => F t (e p) (e q)) = fun _ => 0 := by
      funext t
      obtain ⟨u, -, hu⟩ := hf t
      rw [hu, copies_apply, if_neg h]
    rw [h0] at h1
    exact h1.unique (hasDerivAt_const _ _)
  have heq (c : C) (i j : Fin 2) (m : M) :
      X (e (c, i, m)) (e (c, j, m)) = X (e (c, i, m₀)) (e (c, j, m₀)) := by
    have h1 := entry_derivative G hF (e (c, i, m)) (e (c, j, m))
    have h2 := entry_derivative G hF (e (c, i, m₀)) (e (c, j, m₀))
    have h0 : (fun t => F t (e (c, i, m)) (e (c, j, m))) =
        fun t => F t (e (c, i, m₀)) (e (c, j, m₀)) := by
      funext t
      obtain ⟨u, -, hu⟩ := hf t
      rw [hu, copies_apply, copies_apply]
      simp
    rw [h0] at h1
    exact h1.unique h2
  refine ⟨fun c => Matrix.of fun i j => X (e (c, i, m₀)) (e (c, j, m₀)), fun c => ⟨?_, ?_⟩, ?_⟩
  · ext i j
    have := congr_fun (congr_fun hsk (e (c, i, m₀))) (e (c, j, m₀))
    simpa [Matrix.star_apply] using this
  · have d (i j : Fin 2) := entry_derivative G hF (e (c, i, m₀)) (e (c, j, m₀))
    have hd := ((d 0 0).mul (d 1 1)).sub ((d 0 1).mul (d 1 0))
    have h0 : ((fun t => F t (e (c, 0, m₀)) (e (c, 0, m₀))) * (fun t => F t (e (c, 1, m₀)) (e (c, 1, m₀)))
        - (fun t => F t (e (c, 0, m₀)) (e (c, 1, m₀))) * (fun t => F t (e (c, 1, m₀)) (e (c, 0, m₀)))) =
        fun _ => (1 : ℂ) := by
      funext t
      obtain ⟨u, hu, hh⟩ := hf t
      have := (hu c).2
      rw [Matrix.det_fin_two] at this
      simp only [Pi.sub_apply, Pi.mul_apply, hh, copies_apply]
      simpa using this
    rw [h0] at hd
    have hz := hd.unique (hasDerivAt_const _ _)
    have F0 : F 0 = 1 := by simp [F]
    have o (p q : C × Fin 2 × M) : (1 : G.Mat) (e p) (e q) = if p = q then 1 else 0 := by
      rw [Matrix.one_apply]
      simp
    rw [F0] at hz
    simp only [o] at hz
    rw [Matrix.trace_fin_two]
    simpa [add_comm] using hz
  · apply ext_copies e
    rintro ⟨c, i, m⟩ ⟨d, j, n⟩
    rw [copies_apply]
    by_cases h : c = d ∧ m = n
    · obtain ⟨rfl, rfl⟩ := h
      simpa using heq c i j m
    · rw [if_neg h]
      exact hoff _ _ h

/-- One quaternion unit in one copy belongs to the Lie algebra. -/
theorem quat_mem (h1 : ∀ u : C → M2, (∀ c, u c ∈ SU2) → copies e u ∈ range G.mat) (c : C) (k : Fin 3) :
    copies e (Pi.single c (quat k)) ∈ G.lie := by
  rw [G.mem_lie]
  let P : G.Mat := copies e (Pi.single c 1)
  let Q : G.Mat := copies e (Pi.single c (quat k))
  let f : ℝ → G.Mat := fun t => 1 + (Real.cos t - 1) • P + Real.sin t • Q
  have hd : HasDerivAt f Q 0 := by
    have a := (((Real.hasDerivAt_cos 0).sub_const 1).smul_const P).const_add (1 : G.Mat)
    have b := (Real.hasDerivAt_sin 0).smul_const Q
    simpa [f] using! a.add b
  refine G.tangent_generates hd (by simp [f]) fun t => ?_
  have : f t = copies e (fun d => if d = c then Real.cos t • (1 : M2) + Real.sin t • quat k else 1) := by
    simp only [f, P, Q]
    rw [← copies_one e, ← map_smul, ← map_smul, ← map_add, ← map_add]
    congr 1
    funext d
    by_cases h : d = c
    · subst h
      simp only [Pi.add_apply, Pi.smul_apply, Pi.single_eq_same, if_true]
      module
    · simp [h]
  rw [this]
  apply h1
  intro d
  split_ifs
  · exact circle_mem k (Real.cos_sq_add_sin_sq t)
  · exact ⟨by simp, by simp⟩

/-- Copies of SU(2) that the group permutes transitively. -/
theorem simple_of_copies [Nonempty C] [Nonempty M] {N : ℕ} (hN : 0 < N)
    (h1 : ∀ u : C → M2, (∀ c, u c ∈ SU2) → copies e u ∈ range G.mat)
    (h2 : ∀ A ∈ range G.mat, ∃ u : C → M2, (∀ c, u c ∈ SU2) ∧ A ^ N = copies e u)
    (h3 : ∀ c d : C, ∃ g : G.El, ∃ v ∈ SU2, ∀ x : M2,
      G.conjugate g (copies e (Pi.single c (star v * x * v))) = copies e (Pi.single d x)) :
    G.Simple := by
  constructor
  · obtain ⟨c⟩ := ‹Nonempty C›
    refine ⟨_, quat_mem G e h1 c 0, _, quat_mem G e h1 c 1, ?_⟩
    rw [copies_bracket, Pi.single_eq_same]
    have := quat_bracket 0
    rw [zero_add, zero_add] at this
    rw [this]
    intro h
    have h' := copies_injective e (h.trans (map_zero (copies e)).symm)
    have h'' := congr_fun h' c
    rw [Pi.single_eq_same, Pi.zero_apply] at h''
    exact quat_ne 2 ((smul_eq_zero.1 h'').resolve_left (by norm_num))
  · intro I hI hb hg
    by_cases h0 : I = ⊥
    · exact Or.inl h0
    right
    refine le_antisymm hI ?_
    obtain ⟨Y, hY, hY0⟩ := (Submodule.ne_bot_iff I).1 h0
    obtain ⟨y, hy, rfl⟩ := lie_copies G e hN h2 (hI hY)
    obtain ⟨c, hc⟩ : ∃ c, y c ≠ 0 := by
      by_contra h
      push Not at h
      exact hY0 (by rw [show y = 0 from funext h, map_zero])
    obtain ⟨k, hk⟩ : ∃ k, coef (y c) k ≠ 0 := by
      by_contra h
      push Not at h
      exact hc (by rw [su_form (hy c)]; simp [h])
    have br (l : Fin 3) {z : C → M2} (hz : copies e z ∈ I) :
        copies e (Pi.single c (quat l * z c - z c * quat l)) ∈ I := by
      rw [← copies_bracket]
      exact hb _ (quat_mem G e h1 c l) _ hz
    have s1 : copies e (Pi.single c (quat (k+1))) ∈ I := by
      have a := br k (br (k+1) hY)
      rw [Pi.single_eq_same, quat_double (hy c), Pi.single_smul, map_smul] at a
      exact (I.smul_mem_iff (mul_ne_zero four_ne_zero hk)).1 a
    have next (l : Fin 3) (hl : copies e (Pi.single c (quat (l+1))) ∈ I) :
        copies e (Pi.single c (quat (l+2))) ∈ I := by
      have a := br l hl
      rw [Pi.single_eq_same, quat_bracket, Pi.single_smul, map_smul] at a
      exact (I.smul_mem_iff two_ne_zero).1 a
    have s2 := next k s1
    have s3 : copies e (Pi.single c (quat k)) ∈ I := by
      have a := next (k+1) (by rwa [add_assoc])
      have : k + 1 + 2 = k := by fin_cases k <;> rfl
      rwa [this] at a
    have all (l : Fin 3) : copies e (Pi.single c (quat l)) ∈ I := by
      have : ∀ k l : Fin 3, l = k ∨ l = k+1 ∨ l = k+2 := by decide
      rcases this k l with rfl | rfl | rfl
      exacts [s3, s1, s2]
    have su {z : M2} (hz : Su z) : copies e (Pi.single c z) ∈ I := by
      rw [su_form hz]
      have : (Pi.single c (∑ k, coef z k • quat k) : C → M2) =
          ∑ k, coef z k • (Pi.single c (quat k) : C → M2) := by
        funext d
        by_cases h : d = c
        · subst h; simp
        · simp [Pi.single_eq_of_ne h]
      rw [this, map_sum]
      refine I.sum_mem fun l _ => ?_
      rw [map_smul]
      exact I.smul_mem _ (all l)
    have every (d : C) {z : M2} (hz : Su z) : copies e (Pi.single d z) ∈ I := by
      obtain ⟨g, v, hv, H⟩ := h3 c d
      rw [← H z]
      refine hg g _ (su ⟨?_, ?_⟩)
      · rw [star_mul, star_mul, star_star, hz.1]
        simp [mul_assoc]
      · rw [Matrix.trace_mul_cycle, hv.1, one_mul]
        exact hz.2
    intro X hX
    obtain ⟨x, hx, rfl⟩ := lie_copies G e hN h2 hX
    rw [← Finset.univ_sum_single x, map_sum]
    exact I.sum_mem fun d _ => every d (hx d)

end Criterion

section Wreath

theorem SU2_mul {u v : M2} (hu : u ∈ SU2) (hv : v ∈ SU2) : u * v ∈ SU2 := by
  refine ⟨?_, by rw [Matrix.det_mul, hu.2, hv.2, one_mul]⟩
  rw [star_mul, mul_assoc, ← mul_assoc v, hv.1, one_mul, hu.1]

theorem SU2_one : (1 : M2) ∈ SU2 := ⟨by simp, by simp⟩

theorem SU2_star {u : M2} (hu : u ∈ SU2) : star u ∈ SU2 := by
  refine ⟨by rw [star_star]; exact mul_eq_one_comm.1 hu.1, ?_⟩
  rw [Matrix.star_eq_conjTranspose, Matrix.det_conjTranspose, hu.2, star_one]

theorem SU2_compact : IsCompact SU2 := by
  haveI := compactGaugeU 1
  have h : IsCompact (Set.range (Subtype.val : GaugeU 1 → M2)) :=
    isCompact_range continuous_subtype_val
  have hd : IsClosed {u : M2 | u.det = 1} :=
    isClosed_eq (Continuous.matrix_det continuous_id) continuous_const
  have he : SU2 = Set.range (Subtype.val : GaugeU 1 → M2) ∩ {u : M2 | u.det = 1} := by
    ext u
    constructor
    · rintro ⟨h1, h2⟩
      exact ⟨⟨⟨u, Matrix.mem_unitaryGroup_iff.2 h1⟩, rfl⟩, h2⟩
    · rintro ⟨⟨v, rfl⟩, h2⟩
      exact ⟨Matrix.mem_unitaryGroup_iff.1 v.2, h2⟩
  rw [he]
  exact h.inter_right hd

variable {Γ : Type} [Group Γ] [Fintype Γ] [DecidableEq Γ] {r : ℕ}

/-- First `u`, after a translation of the copies by `g`. -/
def mono (e : Γ × Fin 2 × Unit ≃ Fin r) (g : Γ) (u : Γ → M2) : Matrix (Fin r) (Fin r) ℂ :=
  Matrix.of fun a b => if (e.symm a).1 = g * (e.symm b).1
    then u (e.symm a).1 (e.symm a).2.1 (e.symm b).2.1 else 0

variable (e : Γ × Fin 2 × Unit ≃ Fin r)

theorem mono_apply (g : Γ) (u : Γ → M2) (p q : Γ × Fin 2 × Unit) :
    mono e g u (e p) (e q) = if p.1 = g * q.1 then u p.1 p.2.1 q.2.1 else 0 := by
  simp [mono]

theorem mono_one (u : Γ → M2) : mono e 1 u = copies e u := by
  apply ext_copies e
  rintro ⟨c, i, m⟩ ⟨d, j, n⟩
  rw [mono_apply, copies_apply]
  simp

theorem mono_mul (g h : Γ) (u v : Γ → M2) :
    mono e g u * mono e h v = mono e (g*h) (fun c => u c * v (g⁻¹ * c)) := by
  apply ext_copies e
  rintro ⟨c, i, m⟩ ⟨d, j, n⟩
  rw [Matrix.mul_apply, ← e.sum_comp]
  simp only [mono_apply, Fintype.sum_prod_type, Matrix.mul_apply, Finset.univ_unique,
    Finset.sum_singleton]
  by_cases hc : c = g * h * d
  · rw [if_pos hc, Finset.sum_eq_single (h * d)]
    · refine Finset.sum_congr rfl fun k _ => ?_
      have : g⁻¹ * c = h * d := by rw [hc]; group
      rw [if_pos (by rw [hc, mul_assoc]), if_pos rfl, this]
    · intro b _ hb
      refine Finset.sum_eq_zero fun k _ => ?_
      rw [if_neg hb, mul_zero]
    · intro hb
      exact absurd (Finset.mem_univ _) hb
  · rw [if_neg hc]
    refine Finset.sum_eq_zero fun b _ => Finset.sum_eq_zero fun k _ => ?_
    by_cases hb : b = h * d
    · rw [if_neg (by rw [hb, ← mul_assoc]; exact hc), zero_mul]
    · rw [if_neg hb, mul_zero]

theorem mono_star (g : Γ) (u : Γ → M2) :
    star (mono e g u) = mono e g⁻¹ (fun c => star (u (g * c))) := by
  apply ext_copies e
  rintro ⟨c, i, m⟩ ⟨d, j, n⟩
  rw [Matrix.star_apply, mono_apply, mono_apply]
  dsimp only
  by_cases h : d = g * c
  · subst h
    simp [Matrix.star_apply]
  · rw [if_neg h, if_neg (fun h' => h (by rw [h']; group)), star_zero]

theorem mono_unitary (g : Γ) {u : Γ → M2} (hu : ∀ c, u c ∈ SU2) :
    mono e g u * star (mono e g u) = 1 := by
  rw [mono_star, mono_mul, mul_inv_cancel, mono_one, ← copies_one e]
  congr 1
  funext c
  rw [mul_inv_cancel_left]
  exact (hu c).1

theorem mono_pow (g : Γ) {u : Γ → M2} (hu : ∀ c, u c ∈ SU2) (k : ℕ) :
    ∃ v : Γ → M2, (∀ c, v c ∈ SU2) ∧ mono e g u ^ k = mono e (g ^ k) v := by
  induction k with
  | zero => exact ⟨fun _ => 1, fun _ => SU2_one, by rw [pow_zero, pow_zero, mono_one, copies_one]⟩
  | succ k ih =>
    obtain ⟨v, hv, h⟩ := ih
    exact ⟨_, fun c => SU2_mul (hv c) (hu _), by rw [pow_succ, h, mono_mul, ← pow_succ]⟩

/-- The translation by `d * c⁻¹` moves copy `c` to copy `d`. -/
theorem mono_conj (c d : Γ) (x : M2) :
    mono e (d * c⁻¹) (fun _ => 1) * copies e (Pi.single c x) * star (mono e (d * c⁻¹) (fun _ => 1)) =
      copies e (Pi.single d x) := by
  rw [mono_star, ← mono_one, ← mono_one, mono_mul, mono_mul, mul_one, mul_inv_cancel]
  congr 1
  funext b
  simp only [star_one, one_mul, mul_one, Pi.single_apply]
  by_cases h : b = d
  · subst h; simp
  · rw [if_neg h, if_neg]
    intro h'
    apply h
    have : b = d * c⁻¹ * ((d * c⁻¹)⁻¹ * b) := by group
    rw [this, h']; group

theorem mono_trace (g : Γ) (u : Γ → M2) :
    (mono e g u).trace = if g = 1 then ∑ c, (u c).trace else 0 := by
  rw [Matrix.trace, ← e.sum_comp]
  simp only [Matrix.diag_apply, mono_apply, Fintype.sum_prod_type, Finset.univ_unique,
    Finset.sum_singleton]
  by_cases h : g = 1
  · subst h
    simp [Matrix.trace]
  · rw [if_neg h]
    refine Finset.sum_eq_zero fun c _ => Finset.sum_eq_zero fun k _ => ?_
    rw [if_neg]
    intro h'
    exact h (right_eq_mul.1 h')

variable (Γ) in
/-- A numbering of the basis of `ℂ^Γ ⊗ ℂ²`. -/
def numbering : Γ × Fin 2 × Unit ≃ Fin (2 * Fintype.card Γ - 1 + 1) :=
  Fintype.equivFinOfCardEq (by
    have := Fintype.card_pos (α := Γ)
    simp only [Fintype.card_prod, Fintype.card_fin, Fintype.card_unit]
    omega)

variable (Γ) in
/-- SU(2)^Γ ⋊ Γ on `ℂ^Γ ⊗ ℂ²`. -/
def wreath : Gauge where
  n := 2 * Fintype.card Γ - 1
  imageGroup :=
    { carrier := {A | ∃ g, ∃ u : Γ → M2, (∀ c, u c ∈ SU2) ∧ A.val = mono (numbering Γ) g u}
      one_mem' := ⟨1, fun _ => 1, fun _ => SU2_one, by rw [mono_one, copies_one]; rfl⟩
      mul_mem' := by
        rintro A B ⟨g, u, hu, hA⟩ ⟨h, v, hv, hB⟩
        refine ⟨g * h, _, fun c => SU2_mul (hu c) (hv (g⁻¹ * c)), ?_⟩
        rw [← mono_mul, ← hA, ← hB]
        rfl
      inv_mem' := by
        rintro A ⟨g, u, hu, hA⟩
        refine ⟨g⁻¹, _, fun c => SU2_star (hu (g * c)), ?_⟩
        rw [← mono_star, ← hA]
        rfl }
  closed_imageGroup := by
    have hc : IsCompact (⋃ g : Γ, mono (numbering Γ) g '' (Set.univ.pi fun _ : Γ => SU2)) := by
      refine isCompact_iUnion fun g => (isCompact_univ_pi fun _ => SU2_compact).image ?_
      refine continuous_matrix fun a b => ?_
      simp only [mono, Matrix.of_apply]
      split_ifs
      · fun_prop
      · exact continuous_const
    have he : {A : GaugeU (2 * Fintype.card Γ - 1) |
        ∃ g, ∃ u : Γ → M2, (∀ c, u c ∈ SU2) ∧ A.val = mono (numbering Γ) g u} =
        Subtype.val ⁻¹' (⋃ g : Γ, mono (numbering Γ) g '' (Set.univ.pi fun _ : Γ => SU2)) := by
      ext A
      simp only [Set.mem_setOf_eq, Set.mem_preimage, Set.mem_iUnion, Set.mem_image, Set.mem_univ_pi]
      constructor
      · rintro ⟨g, u, hu, h⟩
        exact ⟨g, u, hu, h.symm⟩
      · rintro ⟨g, u, hu, h⟩
        exact ⟨g, u, hu, h.symm⟩
    change IsClosed {A : GaugeU (2 * Fintype.card Γ - 1) |
        ∃ g, ∃ u : Γ → M2, (∀ c, u c ∈ SU2) ∧ A.val = mono (numbering Γ) g u}
    rw [he]
    exact hc.isClosed.preimage continuous_subtype_val

theorem wreath_range (A : (wreath Γ).Mat) : A ∈ range (wreath Γ).mat ↔
    ∃ g, ∃ u : Γ → M2, (∀ c, u c ∈ SU2) ∧ A = mono (numbering Γ) g u := by
  constructor
  · rintro ⟨a, rfl⟩
    exact a.2
  · rintro ⟨g, u, hu, rfl⟩
    exact ⟨⟨⟨_, Matrix.mem_unitaryGroup_iff.2 (mono_unitary _ g hu)⟩, g, u, hu, rfl⟩, rfl⟩

/-- The group SU(2)^Γ ⋊ Γ satisfies the weakened hypothesis. -/
theorem wreath_simple : (wreath Γ).Simple := by
  refine simple_of_copies (wreath Γ) (numbering Γ) (N := Fintype.card Γ) Fintype.card_pos
    (fun u hu => ?_) (fun A hA => ?_) (fun c d => ?_)
  · exact (wreath_range _).2 ⟨1, u, hu, (mono_one _ _).symm⟩
  · obtain ⟨g, u, hu, rfl⟩ := (wreath_range _).1 hA
    obtain ⟨v, hv, h⟩ := mono_pow (numbering Γ) g hu (Fintype.card Γ)
    rw [pow_card_eq_one, mono_one] at h
    exact ⟨v, hv, h⟩
  · obtain ⟨g, hg⟩ := (wreath_range (Γ := Γ) _).2 ⟨d * c⁻¹, fun _ => 1, fun _ => SU2_one, rfl⟩
    refine ⟨g, 1, SU2_one, fun x => ?_⟩
    rw [show star (1 : M2) * x * 1 = x by simp]
    exact (congr_arg (fun A : Matrix (Fin (2 * Fintype.card Γ - 1 + 1))
      (Fin (2 * Fintype.card Γ - 1 + 1)) ℂ =>
        A * copies (numbering Γ) (Pi.single c x) * star A) hg).trans (mono_conj _ c d x)

theorem wreath_dim : ((wreath Γ).repDim : ℝ) = 2 * Fintype.card Γ := by
  have : (wreath Γ).repDim = 2 * Fintype.card Γ := by
    have := Fintype.card_pos (α := Γ)
    change 2 * Fintype.card Γ - 1 + 1 = _
    omega
  rw [this]
  push_cast
  ring

theorem wreath_trace {a : (wreath Γ).El} {g : Γ} {u : Γ → M2}
    (h : (wreath Γ).mat a = mono (numbering Γ) g u) :
    ((wreath Γ).mat a).trace = if g = 1 then ∑ c, (u c).trace else 0 :=
  (congr_arg (fun A : Matrix (Fin (2 * Fintype.card Γ - 1 + 1))
    (Fin (2 * Fintype.card Γ - 1 + 1)) ℂ => A.trace) h).trans (mono_trace _ g u)

/-- On the identity component the price is the mean of the SU(2) prices of the copies. -/
theorem wreath_price_one (a : (wreath Γ).El) (u : Γ → M2)
    (h : (wreath Γ).mat a = mono (numbering Γ) 1 u) :
    (wreath Γ).price a = (∑ c, (1 - (u c).trace.re / 2)) / Fintype.card Γ := by
  have hq : (Fintype.card Γ : ℝ) ≠ 0 := Nat.cast_ne_zero.2 Fintype.card_ne_zero
  unfold price
  rw [wreath_trace h, wreath_dim, if_pos rfl, Complex.re_sum, Finset.sum_sub_distrib,
    ← Finset.sum_div]
  simp only [Finset.sum_const, Finset.card_univ, nsmul_eq_mul, mul_one]
  field_simp

/-- On every other component the price is one. -/
theorem wreath_price_shift (a : (wreath Γ).El) {g : Γ} (hg : g ≠ 1) (u : Γ → M2)
    (h : (wreath Γ).mat a = mono (numbering Γ) g u) : (wreath Γ).price a = 1 := by
  unfold price
  rw [wreath_trace h, if_neg hg]
  simp

end Wreath

/-- The group with 16 copies of section 9. -/
def seedGroup : Gauge := wreath (Multiplicative (Fin 4 → ZMod 2))

theorem seedGroup_simple : seedGroup.Simple := wreath_simple

theorem seedGroup_dim : seedGroup.repDim = 32 := by
  change 2 * Fintype.card (Multiplicative (Fin 4 → ZMod 2)) - 1 + 1 = 32
  simp [ZMod.card]

end YM.Gauge
#print axioms YM.Gauge.simple_of_copies
#print axioms YM.Gauge.seedGroup_simple
#print axioms YM.Gauge.wreath_price_one
#print axioms YM.Gauge.wreath_price_shift
#print axioms YM.Gauge.seedGroup_dim
