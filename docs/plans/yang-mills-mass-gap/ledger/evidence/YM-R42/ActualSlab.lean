import TopBasis

set_option autoImplicit false
set_option format.width 200
noncomputable section
namespace YM.Independent.FiniteTransfer
open Matrix Unitary
open scoped BigOperators ComplexOrder

/-- Put any top label into coordinate zero before invoking the original
finite thermal-variance lemma. The insertion is transformed only once. -/
theorem actual_slab {m : ℕ} (K : Mat (Idx m)) (pos : K.PosSemidef) (nz : K≠0) :
    ∃ (L : ℝ) (w : Idx m → ℝ) (o : Idx m) (U : unitary (Mat (Idx m))),
      0<L ∧ w o=1 ∧ (∀ i, 0≤w i ∧ w i≤1) ∧
      ((L⁻¹:ℝ):ℂ) • K=conjStarAlgAut ℂ _ U (diagHeat w) ∧
      ∀ A : Mat (Idx m), ∃ D : Mat (Idx m), A=conjStarAlgAut ℂ _ U D ∧
      ∀ d b r : ℕ, r≤2*b →
        let H := ((L⁻¹:ℝ):ℂ) • K
        let P := 2*(d+b)
        let e := Equiv.swap (0 : Idx m) o
        let u := ∑ i : Fin m, (w (e i.succ))^P
        let Z := 1+u
        let F := (H^(d+2*b)*A).trace / (H^P).trace
        let J := (H^r*A*H^(2*b-r)*A.conjTranspose).trace.re
        Z*‖F-D o o‖^2 ≤ u*(J-Z*‖F‖^2) := by
  classical
  obtain ⟨U,w,o,L,lp,one,range,eq⟩ := normalized_top_basis K pos nz
  refine ⟨L,w,o,U,lp,one,range,eq,?_⟩
  intro A
  let T := conjStarAlgAut ℂ (Mat (Idx m)) U
  let D := T.symm A
  have coord : A=T D := (T.apply_symm_apply A).symm
  refine ⟨D,coord,?_⟩
  intro d b r hr H P e u Z F J
  have eo : e 0=o := Equiv.swap_apply_left ..
  have wn (i : Idx m) : 0≤w (e i) := (range _).1
  have wo : w (e 0)=1 := eo ▸ one
  let D' : Mat (Idx m) := fun i j => D (e i) (e j)
  have var := YMFormal.finite_thermal_slab (fun i => w (e i)) wn wo D' d b r hr
  have Zsame : (H^P).trace=(Z:ℂ) := by
    change ((((L⁻¹:ℝ):ℂ) • K)^P).trace=_
    rw [eq,←map_pow,trace_change]
    have sum : ∑ i, w i^P = ∑ i, w (e i)^P := (Equiv.sum_comp e (fun i => w i^P)).symm
    simp only [diagHeat,diagonal_pow,trace_diagonal,Pi.pow_apply,← Complex.ofReal_pow,←Complex.ofReal_sum]
    rw [sum,Fin.sum_univ_succ,eo,one,one_pow]
  have fs : F=(∑ i, (w (e i)^(d+2*b):ℝ) • D' i i)/(Z:ℂ) := by
    dsimp only [F]
    rw [Zsame]
    congr 1
    change ((((L⁻¹:ℝ):ℂ) • K)^(d+2*b)*A).trace=_
    rw [eq, coord,←map_pow,←map_mul,trace_change,diag_first]
    have perm := (permuted_moments e w D (d+2*b) r (2*b-r)).1
    simpa only [D',Complex.real_smul,Complex.ofReal_pow] using perm.symm
  have js : J=∑ i,∑ j, w (e i)^r*w (e j)^(2*b-r)*‖D' i j‖^2 := by
    change (((((L⁻¹:ℝ):ℂ) • K)^r) * A * ((((L⁻¹:ℝ):ℂ) • K)^(2*b-r)) * star A).trace.re=_
    rw [eq,coord,←map_star,←map_pow,←map_pow,←map_mul,←map_mul,←map_mul,trace_change]
    rw [show ((diagHeat w)^r * D * (diagHeat w)^(2*b-r) * star D).trace=_ from diag_reflected w D r (2*b-r),Complex.ofReal_re]
    exact (permuted_moments e w D (d+2*b) r (2*b-r)).2.symm
  rw [fs,js,←eo]
  exact var

#print axioms actual_slab
end YM.Independent.FiniteTransfer
end
