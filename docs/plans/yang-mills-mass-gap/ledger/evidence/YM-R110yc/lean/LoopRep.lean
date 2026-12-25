import Slices
/-!
# YM-R110yc: a pair of static charges

SU(2) × SU(2) acts on the real vector space of the complex 2×2 matrices, dimension 8, by `v ↦ a v b⁻¹`.

* `co u i`: the coordinates of `u`;  `co_inner`: `∑ i, co u i * co v i = 2 a0 (u v⁻¹)`;
* `D a b`: the matrix of the action;  `D_co`: `D a b` maps the coordinates of `u` to those of `a u b⁻¹`;
* `D_mul`, `D_inv`, `D_one`: it is a representation by orthogonal matrices;  `D_trace`: its trace is `8 a0 a * a0 b`.
-/
set_option autoImplicit false
set_option maxHeartbeats 1000000
noncomputable section
namespace YMR110x.Loop
open YMR110x

/-- The index of a coordinate: row, column, and `true` for the real part. -/
abbrev Idx := Fin 2 × Fin 2 × Bool

/-- The coordinates of a matrix. -/
def co (u : SU2) (i : Idx) : ℝ := if i.2.2 then (u.1 i.1 i.2.1).re else (u.1 i.1 i.2.1).im

theorem co_inner (u v : SU2) : ∑ i, co u i * co v i = 2 * a0 (u * v⁻¹) := by
  rw [a0_mul_inv, Fintype.sum_prod_type, Finset.mul_sum]
  refine Finset.sum_congr rfl fun j _ => ?_
  rw [Fintype.sum_prod_type, Finset.mul_sum]
  refine Finset.sum_congr rfl fun k _ => ?_
  rw [Fintype.sum_bool]
  simp only [co, if_true, Bool.false_eq_true, if_false]
  ring

theorem co_le (u : SU2) (i : Idx) : |co u i| ≤ 1 := by
  unfold co
  split_ifs
  · exact (entry_le u _ _).1
  · exact (entry_le u _ _).2

theorem co_cont (i : Idx) : Continuous fun u : SU2 => co u i := by
  unfold co
  split_ifs
  · exact Complex.continuous_re.comp (continuous_entry _ _)
  · exact Complex.continuous_im.comp (continuous_entry _ _)

/-- The entry of the complex matrix of the action. -/
def cc (a b : SU2) (i j : Idx) : ℂ := a.1 i.1 j.1 * (starRingEnd ℂ) (b.1 i.2.1 j.2.1)

/-- The matrix of `v ↦ a v b⁻¹`. -/
def D (a b : SU2) (i j : Idx) : ℝ :=
  if i.2.2 then (if j.2.2 then (cc a b i j).re else -(cc a b i j).im)
  else (if j.2.2 then (cc a b i j).im else (cc a b i j).re)

theorem inv_val (b : SU2) (j k : Fin 2) : (b⁻¹).1 j k = (starRingEnd ℂ) (b.1 k j) := rfl
theorem mul_val (a b : SU2) (j k : Fin 2) : (a * b).1 j k = a.1 j 0 * b.1 0 k + a.1 j 1 * b.1 1 k := by
  change (a.1 * b.1) j k = _
  rw [Matrix.mul_apply, Fin.sum_univ_two]

theorem D_co (a b u : SU2) (i : Idx) : ∑ j, D a b i j * co u j = co (a * u * b⁻¹) i := by
  obtain ⟨i1, i2, s⟩ := i
  rw [Fintype.sum_prod_type]
  simp only [Fintype.sum_prod_type, Fin.sum_univ_two, Fintype.sum_bool]
  cases s <;>
    simp only [D, cc, co, mul_val, inv_val, if_true, Bool.false_eq_true, if_false, Complex.add_re, Complex.add_im, Complex.mul_re,
      Complex.mul_im, Complex.conj_re, Complex.conj_im] <;> ring

theorem D_mul (a b a' b' : SU2) (i k : Idx) : ∑ j, D a b i j * D a' b' j k = D (a * a') (b * b') i k := by
  obtain ⟨i1, i2, s⟩ := i
  obtain ⟨k1, k2, t⟩ := k
  rw [Fintype.sum_prod_type]
  simp only [Fintype.sum_prod_type, Fin.sum_univ_two, Fintype.sum_bool]
  cases s <;> cases t <;>
    simp only [D, cc, mul_val, if_true, Bool.false_eq_true, if_false, map_add, map_mul, Complex.add_re, Complex.add_im, Complex.mul_re,
      Complex.mul_im, Complex.conj_re, Complex.conj_im] <;> ring

theorem D_inv (a b : SU2) (i j : Idx) : D a⁻¹ b⁻¹ i j = D a b j i := by
  obtain ⟨i1, i2, s⟩ := i
  obtain ⟨k1, k2, t⟩ := j
  cases s <;> cases t <;>
    simp only [D, cc, inv_val, if_true, Bool.false_eq_true, if_false, Complex.mul_re, Complex.mul_im, Complex.conj_re,
      Complex.conj_im] <;> ring

theorem D_one (i j : Idx) : D 1 1 i j = if i = j then 1 else 0 := by
  obtain ⟨i1, i2, s⟩ := i
  obtain ⟨k1, k2, t⟩ := j
  have h : ∀ j k : Fin 2, (1 : SU2).1 j k = if j = k then 1 else 0 := fun j k => by
    change (1 : Matrix (Fin 2) (Fin 2) ℂ) j k = _
    rw [Matrix.one_apply]
  unfold D cc
  simp only [h]
  fin_cases i1 <;> fin_cases i2 <;> fin_cases k1 <;> fin_cases k2 <;> cases s <;> cases t <;> simp

/-- The second diagonal entry of a matrix of SU(2) is the conjugate of the first one. -/
theorem diag_conj (u : SU2) : u.1 1 1 = (starRingEnd ℂ) (u.1 0 0) := by
  have h1 : u.1 * star u.1 = 1 := Matrix.mem_unitaryGroup_iff.1 (Matrix.mem_specialUnitaryGroup_iff.1 u.2).1
  have h2 : u.1.det = 1 := (Matrix.mem_specialUnitaryGroup_iff.1 u.2).2
  have h3 : star u.1 = u.1.adjugate := by
    calc star u.1 = (u.1.adjugate * u.1) * star u.1 := by rw [Matrix.adjugate_mul, h2, one_smul, one_mul]
      _ = u.1.adjugate := by rw [mul_assoc, h1, mul_one]
  have h4 := congrFun (congrFun h3 0) 0
  rw [Matrix.adjugate_fin_two] at h4
  have h5 : star u.1 0 0 = (starRingEnd ℂ) (u.1 0 0) := rfl
  rw [h5] at h4
  rw [h4]; rfl

theorem a0_diag (u : SU2) : a0 u = (u.1 0 0).re := by
  unfold a0
  rw [Matrix.trace_fin_two, diag_conj, Complex.add_re, Complex.conj_re]; ring

theorem D_trace (a b : SU2) : ∑ i, D a b i i = 8 * a0 a * a0 b := by
  rw [Fintype.sum_prod_type]
  simp only [Fintype.sum_prod_type, Fin.sum_univ_two, Fintype.sum_bool, D, cc, if_true, Bool.false_eq_true, if_false]
  rw [a0_diag, a0_diag, diag_conj a, diag_conj b]
  simp only [Complex.mul_re, Complex.conj_re, Complex.conj_im]
  ring

theorem D_le (a b : SU2) (i j : Idx) : |D a b i j| ≤ 1 := by
  have h1 := entry_le a i.1 j.1
  have h2 : ‖cc a b i j‖ ≤ 1 := by
    have n : ∀ (u : SU2) (j k : Fin 2), ‖u.1 j k‖ ≤ 1 := by
      intro u j k
      have h2 := (Matrix.mem_unitaryGroup_iff.1 (Matrix.mem_specialUnitaryGroup_iff.1 u.2).1)
      have h4 := congrArg Complex.re (congrFun (congrFun h2 j) j)
      simp only [Matrix.mul_apply, Matrix.star_eq_conjTranspose, Matrix.conjTranspose_apply, Complex.star_def,
        Complex.mul_conj, Complex.re_sum, Complex.ofReal_re, Matrix.one_apply_eq, Complex.one_re] at h4
      have h5 : Complex.normSq (u.1 j k) ≤ 1 := by
        rw [← h4]
        exact Finset.single_le_sum (f := fun k => Complex.normSq (u.1 j k)) (fun j _ => Complex.normSq_nonneg _) (Finset.mem_univ k)
      rw [Complex.normSq_eq_norm_sq] at h5
      nlinarith [norm_nonneg (u.1 j k)]
    unfold cc
    rw [norm_mul, RCLike.norm_conj]
    calc ‖a.1 i.1 j.1‖ * ‖b.1 i.2.1 j.2.1‖ ≤ 1 * 1 := mul_le_mul (n _ _ _) (n _ _ _) (norm_nonneg _) zero_le_one
      _ = 1 := one_mul 1
  have h3 := (Complex.abs_re_le_norm (cc a b i j)).trans h2
  have h4 := (Complex.abs_im_le_norm (cc a b i j)).trans h2
  unfold D
  split_ifs
  · exact h3
  · rw [abs_neg]; exact h4
  · exact h4
  · exact h3

theorem D_cont (i j : Idx) : Continuous fun p : SU2 × SU2 => D p.1 p.2 i j := by
  have h : Continuous fun p : SU2 × SU2 => cc p.1 p.2 i j := by
    unfold cc
    exact ((continuous_entry _ _).comp continuous_fst).mul (Complex.continuous_conj.comp ((continuous_entry _ _).comp continuous_snd))
  unfold D
  split_ifs
  · exact Complex.continuous_re.comp h
  · exact (Complex.continuous_im.comp h).neg
  · exact Complex.continuous_im.comp h
  · exact Complex.continuous_re.comp h
end YMR110x.Loop
#print axioms YMR110x.Loop.D_co
#print axioms YMR110x.Loop.D_mul
#print axioms YMR110x.Loop.D_trace
