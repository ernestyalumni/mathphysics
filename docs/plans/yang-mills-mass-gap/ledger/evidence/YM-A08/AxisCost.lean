import Regulator

/-! Transfer consequences along a single nominated axis. The other directions
of a twisted or charged partition need no positive transfer representation.
The scalar sharp-cost lemma below replays R56 WilsonRecursion.log_scalar. -/
set_option autoImplicit false
noncomputable section
namespace YMA08
open Finset Filter Matrix YMFormal YMA07
open scoped BigOperators Topology ComplexOrder

def Along (Z : Box → ℝ) (i : Fin 4) : Prop :=
  ∀ x, PositiveBox x → Nonempty (AxisQuadrature Z x i)

def Positive (Z : Box → ℝ) : Prop := ∀ x, PositiveBox x → 0 < Z x

theorem positive_double (x : Box) (i : Fin 4) (hx : PositiveBox x) :
    PositiveBox (sideDouble i x) := by
  intro k
  by_cases h : k=i
  · subst k; simp [sideDouble,hx i]
  · simpa [sideDouble,h] using hx k

theorem moment_logconvex {ι : Type*} [Fintype ι] (u : ι → ℝ) (nn : ∀ i, 0 ≤ u i) :
    (∑ i,u i^2)^3 ≤ (∑ i,u i)^2*(∑ i,u i^4) := by
  classical
  let A := ∑ i,u i
  let B := ∑ i,u i^2
  let D := ∑ i,u i^3
  let C := ∑ i,u i^4
  have c1 : B^2 ≤ A*D := sum_sq_le_sum_mul_sum_of_sq_le_mul univ
    (fun i _ => nn i) (fun i _ => pow_nonneg (nn i) 3) (fun i _ => by ring_nf; rfl)
  have c2 : D^2 ≤ B*C := sum_sq_le_sum_mul_sum_of_sq_le_mul univ
    (fun i _ => sq_nonneg (u i)) (fun i _ => pow_nonneg (nn i) 4) (fun i _ => by ring_nf; rfl)
  have bn : 0 ≤ B := sum_nonneg fun i _ => sq_nonneg (u i)
  have cn : 0 ≤ C := sum_nonneg fun i _ => pow_nonneg (nn i) 4
  change B^3 ≤ A^2*C
  rcases bn.eq_or_lt with e | bp
  · rw [←e]; simp; positivity
  · have h := pow_le_pow_left₀ (sq_nonneg B) c1 2
    have h2 := mul_le_mul_of_nonneg_left c2 (sq_nonneg A)
    apply (mul_le_mul_iff_of_pos_right bp).mp
    nlinarith only [h,h2]

theorem matrix_logconvex {ι : Type*} [Fintype ι] [DecidableEq ι]
    (K : Matrix ι ι ℂ) (p : K.PosSemidef) (t : ℕ) :
    ((K^(2*t)).trace).re^3 ≤ ((K^t).trace).re^2 * ((K^(4*t)).trace).re := by
  simp only [raw_trace _ p _,Complex.ofReal_re]
  have h := moment_logconvex (fun i => p.isHermitian.eigenvalues i^t)
    (fun i => pow_nonneg (p.eigenvalues_nonneg i) t)
  simpa only [←pow_mul,Nat.mul_comm t 2,Nat.mul_comm t 4] using h

private theorem log_scalar {A B C : ℝ} (ap : 0<A) (bp : 0<B) (cp : 0<C)
    (pur : B≤A^2) (coll : 2*(B^2-C)≤(A^2-B)^2) :
    let p := 2*Real.log A-Real.log B
    let r := 2*Real.log B-Real.log C
    0≤p ∧ (p≤1/9 → r≤29/50*p^2) ∧ (p≤3/16 → r≤5/8*p^2) := by
  let p := 2*Real.log A-Real.log B
  let q := C/B^2
  have ep : Real.exp p=A^2/B := by
    simp [p,Real.exp_sub,two_mul,Real.exp_add,Real.exp_log ap,Real.exp_log bp,pow_two]
  have pn : 0≤p := by rw [←Real.one_le_exp_iff,ep]; exact (one_le_div bp).mpr pur
  have qp : 0<q := div_pos cp (sq_pos_of_pos bp)
  have cost : 2*Real.log B-Real.log C = -Real.log q := by
    rw [show q=C/B^2 from rfl,Real.log_div cp.ne' (pow_ne_zero 2 bp.ne'),Real.log_pow]; push_cast; ring
  have col : 1-q≤(Real.exp p-1)^2/2 := by
    rw [ep]; unfold q
    field_simp [bp.ne']
    nlinarith only [coll]
  have yp : 0≤Real.exp p-1 := sub_nonneg.mpr (Real.one_le_exp_iff.mpr pn)
  change 0≤p ∧ (_ → _≤29/50*p^2) ∧ (_ → _≤5/8*p^2)
  rw [cost]
  refine ⟨pn,?_,?_⟩
  · intro sm
    have h := pow_le_pow_left₀ yp (exp_sub_one_le_ninth pn sm) 2
    have qmin : (99/100:ℝ)≤q := by nlinarith [pow_le_pow_left₀ pn sm 2]
    have lg := Real.log_le_sub_one_of_pos (inv_pos.mpr qp)
    rw [Real.log_inv] at lg
    apply lg.trans
    rw [sub_le_iff_le_add,inv_eq_one_div,div_le_iff₀ qp]
    nlinarith only [col,h,mul_nonneg (sq_nonneg p) (sub_nonneg.mpr qmin),sq_nonneg p]
  · intro sm
    apply log_collision_small pn sm qp
    have h := pow_le_pow_left₀ yp (exp_small_three_sixteenths pn sm) 2
    linarith


theorem one_axis (Z : Box → ℝ) (zp : Positive Z) {i : Fin 4} (T : Along Z i)
    {x : Box} (hx : PositiveBox x) :
    let g := fun y => Real.log (Z y)
    let p := sideCost g i x
    let r := sideCost g i (sideDouble i x)
    0 ≤ p ∧ r ≤ p ∧ (p ≤ 1/9 → r ≤ 29/50*p^2) := by
  obtain ⟨Q⟩ := T x hx
  let t := x i
  let A := Z x
  let B := Z (sideDouble i x)
  let C := Z (sideDouble i (sideDouble i x))
  have pa : 0 < A := zp _ hx
  have pb : 0 < B := zp _ (positive_double _ _ hx)
  have pc : 0 < C := zp _ (positive_double _ _ (positive_double _ _ hx))
  have l1 : Tendsto (fun q => (((Q.K q)^t).trace).re) atTop (𝓝 A) := by simpa [A,t] using Q.tends t (hx i)
  have l2 : Tendsto (fun q => (((Q.K q)^(2*t)).trace).re) atTop (𝓝 B) :=
    Q.tends (2*t) (by dsimp [t]; have := hx i; omega)
  have twice : sideDouble i (sideDouble i x) = Function.update x i (4*t) := by
    simp only [sideDouble,Function.update_self,Function.update_idem]
    congr 1; dsimp [t]; omega
  have l4 : Tendsto (fun q => (((Q.K q)^(4*t)).trace).re) atTop (𝓝 C) := by
    unfold C; rw [twice]; exact Q.tends _ (by dsimp [t]; have := hx i; omega)
  have coll (q : ℕ) := raw_collision (Q.K q) (Q.psd q) t
  have h1 := le_of_tendsto_of_tendsto' l2 (l1.pow 2) (fun q => (coll q).1)
  have h2 := le_of_tendsto_of_tendsto' (((l2.pow 2).sub l4).const_mul 2) (((l1.pow 2).sub l2).pow 2) (fun q => (coll q).2)
  have h3 := le_of_tendsto_of_tendsto' (l2.pow 3) ((l1.pow 2).mul l4) (fun q => matrix_logconvex (Q.K q) (Q.psd q) t)
  have h := log_scalar pa pb pc h1 h2
  have hlog := Real.log_le_log (pow_pos pb 3) h3
  rw [Real.log_mul (pow_ne_zero 2 pa.ne') pc.ne',Real.log_pow,Real.log_pow] at hlog
  change 0 ≤ 2*Real.log A - Real.log B ∧ 2*Real.log B - Real.log C ≤ 2*Real.log A - Real.log B ∧ _
  exact ⟨h.1,by push_cast at hlog; linarith,h.2.1⟩

#print axioms moment_logconvex
#print axioms matrix_logconvex
#print axioms one_axis
end YMA08
end
