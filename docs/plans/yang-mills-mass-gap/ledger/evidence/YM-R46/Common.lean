import FiniteMargin
import Limit

set_option autoImplicit false
set_option format.width 200
noncomputable section
namespace YM.Independent.FiniteTransfer
open Matrix Unitary Finset
open scoped BigOperators ComplexOrder

/-- The distinguished label is the very one used in the complete excited
weight. The quadrature dimension and ordering of the spectrum are arbitrary. -/
theorem spectral_variance {N : ℕ} (w : Fin N → ℝ) (o : Fin N) (nn : ∀ i, 0≤w i)
    (one : w o=1) (D : Mat (Fin N)) (d b r : ℕ) (hr : r≤2*b) :
    let u := oddsTail w o (2*(d+b))
    let Z := 1+u
    let F := (∑ i, (w i^(d+2*b):ℝ) • D i i)/(Z:ℂ)
    let J := ∑ i,∑ j, w i^r*w j^(2*b-r)*‖D i j‖^2
    Z*‖F-D o o‖^2 ≤ u*(J-Z*‖F‖^2) := by
  cases N with
  | zero => exact Fin.elim0 o
  | succ m =>
    intro u Z F J
    let e := Equiv.swap (0 : Fin (m+1)) o
    have eo : e 0=o := Equiv.swap_apply_left ..
    let E : Mat (Fin (m+1)) := fun i j => D (e i) (e j)
    have var := YMFormal.finite_thermal_slab (fun i => w (e i)) (fun i => nn _) (eo ▸ one) E d b r hr
    have sum := Equiv.sum_comp e (fun i => w i^(2*(d+b)))
    rw [Fin.sum_univ_succ,eo,one,one_pow,split_top w o one] at sum
    have tail : (∑ i : Fin m, w (e i.succ)^(2*(d+b)))=u := by linarith
    obtain ⟨f,j⟩ := permuted_moments e w D (d+2*b) r (2*b-r)
    dsimp only at var
    dsimp only [E] at var
    rw [tail,f,j,eo] at var
    exact var

variable {N : ℕ}
def coordinate (U : unitary (Mat (Fin N))) (c : ℝ) (d : ℕ) (A : Mat (Fin N)) : Mat (Fin N) :=
  (conjStarAlgAut ℂ _ U).symm (((c:ℂ)^d) • A)

/-- Original, unnormalized chronological first and reflected trace ratios.
All normalization factors cancel, including the duration of the source. -/
theorem periodic_error (K A : Mat (Fin N)) (U : unitary (Mat (Fin N))) (c : ℝ) (hc : c≠0)
    (w : Fin N → ℝ) (o : Fin N) (one : w o=1) (nn : ∀ i, 0≤w i)
    (diag : (c:ℂ) • K=conjStarAlgAut ℂ _ U (diagHeat w))
    (d b r : ℕ) (hr : r≤2*b) :
    let P := 2*(d+b)
    let F := (A*K^(d+2*b)).trace/(K^P).trace
    let J := (A.conjTranspose*K^r*A*K^(2*b-r)).trace/(K^P).trace
    ‖coordinate U c d A o o - F‖^2 ≤ oddsTail w o P * J.re := by
  intro P F J
  let u := oddsTail w o P
  let Z := 1+u
  let D := coordinate U c d A
  let T := conjStarAlgAut ℂ (Mat (Fin N)) U
  have coord : ((c:ℂ)^d) • A=T D := (T.apply_symm_apply _).symm
  have up : 0≤u := sum_nonneg fun i _ => pow_nonneg (nn i) _
  have zp : 0<Z := by dsimp [Z]; linarith
  have mass : (((c:ℂ) • K)^P).trace=(Z:ℂ) := by rw [diag,normalized_spectral_trace,split_top w o one]
  have eqF : F=(∑ i, (w i^(d+2*b):ℝ) • D i i)/(Z:ℂ) := by
    dsimp only [F]
    rw [trace_mul_comm A,show P=d+2*b+d by dsimp [P]; omega,←scale_first c hc,
      ←show P=d+2*b+d by dsimp [P]; omega,mass,diag,coord,←map_pow,←map_mul,trace_change,diag_first]
    simp only [Complex.real_smul,Complex.ofReal_pow]
  have eqJ : J.re=(∑ i,∑ j,w i^r*w j^(2*b-r)*‖D i j‖^2)/Z := by
    dsimp only [J]
    have cyc : (A.conjTranspose*K^r*A*K^(2*b-r)).trace=(K^r*A*K^(2*b-r)*A.conjTranspose).trace := by
      calc
        _ = (A.conjTranspose*(K^r*A*K^(2*b-r))).trace := by simp only [Matrix.mul_assoc]
        _ = _ := Matrix.trace_mul_comm ..
    rw [cyc,show P=r+d+(2*b-r)+d by dsimp [P]; omega,←scale_reflected c hc,
      ←show P=r+d+(2*b-r)+d by dsimp [P]; omega,mass,diag,coord]
    change (((T (diagHeat w))^r*T D*(T (diagHeat w))^(2*b-r)*star (T D)).trace/(Z:ℂ)).re=_
    rw [←map_star,←map_pow,←map_pow,←map_mul,←map_mul,←map_mul,trace_change,
      show ((diagHeat w)^r*D*(diagHeat w)^(2*b-r)*star D).trace=_ from diag_reflected w D r (2*b-r),
      ←Complex.ofReal_div,Complex.ofReal_re]
  have var := spectral_variance w o nn one D d b r hr
  dsimp only at var
  rw [eqJ]
  apply normalized_error Z u _ _ F (D o o) zp up _ le_rfl
  rw [eqF]
  exact var

/-- One normalized elementary matrix for each word suffices for its first
moment and for every compound variance. -/
theorem coordinate_compound (K A B : Mat (Fin N)) (U : unitary (Mat (Fin N))) (c : ℝ)
    (w : Fin N → ℝ) (diag : (c:ℂ) • K=conjStarAlgAut ℂ _ U (diagHeat w)) (d t e : ℕ) :
    coordinate U c (d+t+e) (A.conjTranspose*K^t*B) =
    (coordinate U c d A).conjTranspose*(diagHeat w)^t*(coordinate U c e B) := by
  unfold coordinate
  rw [←scale_compound]
  change _ = star _ * _ * _
  rw [map_mul,map_mul,map_pow,diag]
  simp only [StarAlgEquiv.symm_apply_apply]
  change (conjStarAlgAut ℂ _ U).symm (star (((c:ℂ)^d) • A)) * _ * _ = _
  rw [map_star]

#print axioms spectral_variance
#print axioms periodic_error
#print axioms coordinate_compound
end YM.Independent.FiniteTransfer
end
