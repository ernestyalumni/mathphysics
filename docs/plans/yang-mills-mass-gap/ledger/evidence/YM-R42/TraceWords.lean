import Mathlib.Analysis.Matrix.PosDef
import Mathlib.Analysis.Matrix.Spectrum

set_option autoImplicit false
set_option format.width 200
noncomputable section
namespace YM.Independent.FiniteTransfer
open Matrix Unitary
open scoped BigOperators ComplexOrder ComplexConjugate
variable {ι : Type*} [Fintype ι] [DecidableEq ι]
abbrev Mat (ι : Type*) := Matrix ι ι ℂ
def diagHeat (w : ι → ℝ) : Mat ι := diagonal fun i => (w i : ℂ)

theorem spectral_basis (K : Mat ι) (p : K.PosSemidef) :
    ∃ (U : unitary (Mat ι)) (w : ι → ℝ), (∀ i, 0≤w i) ∧
      K=conjStarAlgAut ℂ _ U (diagHeat w) := by
  exact ⟨p.isHermitian.eigenvectorUnitary,p.isHermitian.eigenvalues,p.eigenvalues_nonneg,p.isHermitian.spectral_theorem⟩

theorem trace_change (U : unitary (Mat ι)) (A : Mat ι) :
    (conjStarAlgAut ℂ _ U A).trace=A.trace := by
  rw [conjStarAlgAut_apply,trace_mul_cycle,Unitary.coe_star_mul_self,one_mul]

theorem diag_first (w : ι → ℝ) (A : Mat ι) (t : ℕ) :
    ((diagHeat w)^t*A).trace = ∑ i, ((w i : ℂ)^t)*A i i := by
  simp [diagHeat,diagonal_pow,Matrix.trace,diagonal_mul]

theorem diag_reflected (w : ι → ℝ) (A : Mat ι) (r h : ℕ) :
    ((diagHeat w)^r*A*(diagHeat w)^h*A.conjTranspose).trace =
      ((∑ i, ∑ j, (w i)^r*(w j)^h*‖A i j‖^2 : ℝ):ℂ) := by
  simp only [Matrix.trace,Complex.ofReal_sum]
  apply Finset.sum_congr rfl
  intro i _
  change ((diagHeat w)^r*A*(diagHeat w)^h*A.conjTranspose) i i = _
  rw [Matrix.mul_apply]
  apply Finset.sum_congr rfl
  intro j _
  change ((diagHeat w)^r*A*(diagHeat w)^h) i j * star (A i j) = _
  rw [diagHeat,diagonal_pow,diagonal_pow,mul_diagonal,diagonal_mul]
  simp only [Pi.pow_apply,Complex.ofReal_mul,Complex.ofReal_pow]
  have z : A i j * star (A i j) = ((‖A i j‖:ℝ):ℂ)^2 := by
    rw [Complex.star_def,Complex.mul_conj,←Complex.ofReal_pow,Complex.sq_norm]
  rw [← z]
  ring

/-- Basis and source coordinates are shared for first and second moments.
The two reflected gaps are independent, and A can be any complex matrix. -/
theorem common_trace_coordinates (K : Mat ι) (p : K.PosSemidef) :
    ∃ (U : unitary (Mat ι)) (w : ι → ℝ), (∀ i, 0≤w i) ∧
      K=conjStarAlgAut ℂ _ U (diagHeat w) ∧ ∀ A : Mat ι, ∃ D : Mat ι,
      A=conjStarAlgAut ℂ _ U D ∧
      (∀ t : ℕ, (K^t*A).trace = ∑ i, ((w i:ℂ)^t)*D i i) ∧
      (∀ r h : ℕ, (K^r*A*K^h*A.conjTranspose).trace =
        ((∑ i,∑ j, (w i)^r*(w j)^h*‖D i j‖^2 : ℝ):ℂ)) := by
  obtain ⟨U,w,nn,eq⟩ := spectral_basis K p
  refine ⟨U,w,nn,eq,?_⟩
  intro A
  let T := conjStarAlgAut ℂ (Mat ι) U
  let D := T.symm A
  have e : A=T D := (T.apply_symm_apply A).symm
  refine ⟨D,e,?_,?_⟩
  · intro t
    rw [eq,e,←map_pow,←map_mul,trace_change,diag_first]
  · intro r h
    change (K^r*A*K^h*star A).trace=_
    rw [eq,e,←map_star,←map_pow,←map_pow,←map_mul,←map_mul,←map_mul,trace_change]
    exact diag_reflected w D r h

#print axioms spectral_basis
#print axioms trace_change
#print axioms diag_first
#print axioms diag_reflected
#print axioms common_trace_coordinates
end YM.Independent.FiniteTransfer
end
