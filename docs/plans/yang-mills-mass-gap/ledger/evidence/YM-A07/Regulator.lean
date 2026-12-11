import Transfer
import Geometry
import MatrixMargin

/-! A scalar theorem at one original regulator. The axis transfer input is a
single sequence for every time on a fixed transverse rectangle. The four
starting collision costs are a separate hypothesis at the common side b.

The finite collision induction and logarithmic conversion below replay
YM-R54 GraphCollision and YM-R56 WilsonRecursion in the current environment. -/
set_option autoImplicit false
noncomputable section
namespace YMA07
open Filter Finset Matrix YMFormal
open scoped Topology BigOperators ComplexOrder

/-- An actual nominated sequence of sampled positive matrices. No normalization
of its trace is allowed. Every positive time uses this same sequence. -/
structure AxisQuadrature (Z : Box → ℝ) (x : Box) (i : Fin 4) where
  size : ℕ → ℕ
  K : (q : ℕ) → Matrix (Fin (size q)) (Fin (size q)) ℂ
  psd : ∀ q, (K q).PosSemidef
  tends : ∀ t : ℕ, 0 < t →
    Tendsto (fun q => (((K q)^t).trace).re) atTop (𝓝 (Z (Function.update x i t)))

def HasTransfers (Z : Box → ℝ) : Prop :=
  ∀ x i, PositiveBox x → Nonempty (AxisQuadrature Z x i)

private theorem coordinate_moments (Z : Box → ℝ) (h : HasTransfers Z) : SliceMoments Z := by
  intro x i v hx hv
  obtain ⟨Q⟩ := h x i hx
  refine ⟨Q.size, fun q => (Q.psd q).isHermitian.eigenvalues, fun q => (Q.psd q).eigenvalues_nonneg, ?_,?_⟩
  · simpa only [raw_trace _ (Q.psd _) _,Complex.ofReal_re,Function.update_eq_self] using Q.tends (x i) (hx i)
  · simpa only [raw_trace _ (Q.psd _) _,Complex.ofReal_re] using Q.tends v ((hx i).trans_le hv)

private theorem atoms_collision {ι : Type*} [DecidableEq ι] (w : ι → ℝ)
    (nn : ∀ i,0≤w i) (s : Finset ι) :
    0≤(∑ i ∈ s,w i)^2-(∑ i ∈ s,w i^2) ∧
    2*((∑ i ∈ s,w i^2)^2-(∑ i ∈ s,w i^4))≤((∑ i ∈ s,w i)^2-(∑ i ∈ s,w i^2))^2 := by
  induction s using Finset.induction_on with
  | empty => simp
  | @insert i s hi ih =>
    simp only [sum_insert hi]
    let S := ∑ i ∈ s,w i
    let Q := ∑ i ∈ s,w i^2
    let W := ∑ i ∈ s,w i^4
    change 0≤S^2-Q ∧ 2*(Q^2-W)≤(S^2-Q)^2 at ih
    change 0≤(w i+S)^2-(w i^2+Q) ∧ 2*((w i^2+Q)^2-(w i^4+W))≤((w i+S)^2-(w i^2+Q))^2
    have hp : 0≤S := sum_nonneg fun j _ => nn j
    constructor
    · nlinarith [ih.1,mul_nonneg hp (nn i)]
    · nlinarith only [ih.2,mul_nonneg (mul_nonneg ih.1 (nn i)) (add_nonneg hp (nn i))]


/-- The finite spectra can have changing dimension, repeated levels and zeros. -/
theorem raw_collision {ι : Type*} [Fintype ι] [DecidableEq ι] (K : Matrix ι ι ℂ)
    (p : K.PosSemidef) (t : ℕ) :
    ((K^(2*t)).trace).re≤((K^t).trace).re^2 ∧
    2*(((K^(2*t)).trace).re^2-((K^(4*t)).trace).re)≤(((K^t).trace).re^2-((K^(2*t)).trace).re)^2 := by
  simp only [raw_trace _ p _,Complex.ofReal_re]
  let w := p.isHermitian.eigenvalues
  have h := atoms_collision (fun i => w i^t) (fun i => pow_nonneg (p.eigenvalues_nonneg i) t) univ
  simp only [←pow_mul,Nat.mul_comm t 2,Nat.mul_comm t 4] at h
  exact ⟨sub_nonneg.mp h.1,h.2⟩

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


private theorem pos_double (x : Box) (i : Fin 4) (hx : PositiveBox x) :
    PositiveBox (sideDouble i x) := by
  intro k
  by_cases e : k=i
  · subst k; simp [sideDouble,hx i]
  · simpa [sideDouble,e] using hx k

theorem directional_costs (Z : Box → ℝ) (zp : ∀ x, PositiveBox x → 0 < Z x)
    (T : HasTransfers Z) (i : Fin 4) (x : Box) (hx : PositiveBox x) :
    let g := fun y => Real.log (Z y)
    let p := sideCost g i x
    let r := sideCost g i (sideDouble i x)
    0≤p ∧ (p≤1/9 → r≤29/50*p^2) ∧ (p≤3/16 → r≤5/8*p^2) := by
  obtain ⟨Q⟩ := T x i hx
  let t := x i
  let A := Z x
  let B := Z (sideDouble i x)
  let C := Z (sideDouble i (sideDouble i x))
  have h1 : Tendsto (fun q => (((Q.K q)^t).trace).re) atTop (𝓝 A) := by
    simpa [t,A] using Q.tends t (hx i)
  have h2 : Tendsto (fun q => (((Q.K q)^(2*t)).trace).re) atTop (𝓝 B) :=
    Q.tends (2*t) (by dsimp [t]; have := hx i; omega)
  have twice : sideDouble i (sideDouble i x) = Function.update x i (4*t) := by
    simp only [sideDouble, Function.update_self,Function.update_idem]
    congr 1; dsimp [t]; omega
  have h4 : Tendsto (fun q => (((Q.K q)^(4*t)).trace).re) atTop (𝓝 C) := by
    unfold C; rw [twice]; exact Q.tends _ (by dsimp [t]; have := hx i; omega)
  have c (q : ℕ) := raw_collision (Q.K q) (Q.psd q) t
  have p := le_of_tendsto_of_tendsto' h2 (h1.pow 2) (fun q => (c q).1)
  have coll := le_of_tendsto_of_tendsto' (((h2.pow 2).sub h4).const_mul 2) (((h1.pow 2).sub h2).pow 2) (fun q => (c q).2)
  exact log_scalar (zp x hx) (zp _ (pos_double _ _ hx)) (zp _ (pos_double _ _ (pos_double _ _ hx))) p coll

/-- Every intermediate scale is derived from the initial four short costs.
The same rectangle function is used throughout the argument. -/
theorem costs_from_seed (Z : Box → ℝ) (zp : ∀ x, PositiveBox x → 0 < Z x)
    (T : HasTransfers Z) {b : ℕ} (hb : 0 < b)
    (seed : ∀ i, shortCost (fun y => Real.log (Z y)) b i ≤ 1/45) (k : ℕ) :
    ScaleCosts (fun y => Real.log (Z y)) (2^k*b) (z k/44) := by
  let g := fun y => Real.log (Z y)
  have h0 (i x hx) := (directional_costs Z zp T i x hx).1
  have h1 (i x hx) := (directional_costs Z zp T i x hx).2.1
  have h2 (i x hx) := (directional_costs Z zp T i x hx).2.2
  have short (l : ℕ) : ∀ i, shortCost g (2^l*b) i ≤ z l/44 := by
    induction l with
    | zero => rw [show z 0/44 = 1/45 by norm_num [z,alpha]]; simpa [g] using seed
    | succ l ih =>
      intro i
      have step := wide_box_short_recurrence g (Nat.one_le_iff_ne_zero.mpr (by positivity) : 1 ≤ 2^l*b) h0 h1 h2 (allowance_le l) ih i
      rw [show 2^(l+1)*b=2*(2^l*b) by ring,z_succ]
      linarith only [step]
  let r := 2^k*b
  have hpos : ∀ e : Exps, PositiveBox (fun i => r*2^(e i)) := by
    intro e i
    dsimp [r]
    positivity
  refine ⟨?_,?_,?_,allowance_le k,?_⟩
  · intro i e; rw [cost_atScale]; exact h0 i _ (hpos e)
  · intro i e he; simp only [cost_atScale] at he ⊢; rw [atScale_dbl]; exact h1 i _ (hpos e) he
  · intro i e he; simp only [cost_atScale] at he ⊢; rw [atScale_dbl]; exact h2 i _ (hpos e) he
  · intro i; rw [atScale_shortE]; exact short k i

/-- The arbitrary-period scalar strip bound obtained from the initial seed
and actual common-quadrature limits in each direction. -/
theorem strip_from_seed (Z : Box → ℝ) (zp : ∀ x, PositiveBox x → 0 < Z x)
    (T : HasTransfers Z) {b N : ℕ} (hb : 0 < b)
    (seed : ∀ i, shortCost (fun y => Real.log (Z y)) b i ≤ 1/45)
    (k : ℕ) (lo : 4*(2^k*b) ≤ N) (hi : N < 8*(2^k*b)) :
    let m := 2^(k+1)*b
    2*Real.log (Z (strip m N)) - Real.log (Z (strip (2*m) N)) < 3*z (k+1)/8 := by
  have c1 := costs_from_seed Z zp T hb seed k
  have c2 := costs_from_seed Z zp T hb seed (k+1)
  have m : 2^(k+1)*b = 2*(2^k*b) := by ring
  rw [m] at c2
  have sq1 : (z k/44)^2 = z (k+1)/44^2 := by rw [z_succ]; ring
  have sq2 : (z (k+1)/44)^2 = (z (k+1))^2/44^2 := by ring
  have h := strip_from_scales (fun y => Real.log (Z y))
    (pressure_antitone_of_moments Z zp (coordinate_moments Z T))
    (by positivity : 0 < 2^k*b) (by omega : 2*(2*(2^k*b)) ≤ N) (by omega : N < 4*(2*(2^k*b)))
    c1 c2 sq1 sq2
  simpa only [m] using h

#print axioms raw_collision
#print axioms directional_costs
#print axioms costs_from_seed
#print axioms strip_from_seed
end YMA07
end
