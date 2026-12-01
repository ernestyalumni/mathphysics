import AxisOriginal
import BoxRules

set_option autoImplicit false
noncomputable section
namespace YM.GraphWilson
open Set MeasureTheory Lattice Slice YMFormal Real
open scoped Topology BigOperators Classical ComplexOrder Matrix.Norms.Frobenius

def realBox (d : Axis → Side) (G : Gauge) (β : ℝ) : ℝ :=
  ∫ U : FullField d G, Real.exp (-β*spaceEnergy U) ∂fullLaw d G

theorem box_real (d : Axis → Side) (G : Gauge) (β : ℝ) : boxPart d G β=(realBox d G β:ℂ) :=
  integral_complex_ofReal

theorem realBox_pos (d : Axis → Side) (G : Gauge) (β : ℝ) : 0<realBox d G β := by
  let w := fun U : FullField d G => Real.exp (-β*spaceEnergy U)
  have c : Continuous w := by
    unfold w spaceEnergy
    apply Real.continuous_exp.comp
    apply Continuous.const_mul
    apply continuous_finsetSum; intro x _
    apply continuous_finsetSum; intro i _
    apply continuous_finsetSum; intro j _
    by_cases h : i<j <;> simp only [h,ite_true,ite_false] <;> first | exact continuous_const | unfold loop; fun_prop
  have hi := c.integrable_of_hasCompactSupport (μ:=fullLaw d G) (HasCompactSupport.of_compactSpace _)
  apply (integral_pos_iff_support_of_nonneg (fun U => (Real.exp_pos _).le) hi).mpr
  have hs : Function.support w=Set.univ := Set.eq_univ_of_forall (fun x => (Real.exp_pos _).ne')
  change 0 < (fullLaw d G) (Function.support w)
  simp [hs]

def natDims (x : Axis → ℕ) : Axis → Side := fun i => ⟨max 1 (x i),by omega⟩
def logBox (G : Gauge) (β : ℝ) (x : Axis → ℕ) := Real.log (realBox (natDims x) G β)

theorem native_axis (G : Gauge) (β : ℝ) (x : Axis → ℕ) (a : Axis) {t : ℕ} (ht : 0<t) :
    realBox (natDims (Function.update x a t)) G β=Z (lengths (natDims x) a) G β t := by
  have h := congr_arg Complex.re (box_axis (natDims (Function.update x a t)) a G β)
  rw [box_real] at h
  have e : lengths (natDims (Function.update x a t)) a=lengths (natDims x) a := by
    funext i; simp [lengths,natDims,i.property]
  have et : (natDims (Function.update x a t) a).val=t := by
    change max 1 (Function.update x a t a)=t
    rw [Function.update_self,max_eq_right (show 1≤t by omega)]
  simpa only [e,et,Complex.ofReal_re,Z] using h

theorem native_moments (G : Gauge) {β : ℝ} (bp : 0≤β) (x : Axis → ℕ) (a : Axis) (hx : 0<x a) :
    let A := realBox (natDims x) G β
    let B := realBox (natDims (sideDouble a x)) G β
    let C := realBox (natDims (sideDouble a (sideDouble a x))) G β
    B≤A^2 ∧ 2*(B^2-C)≤(A^2-B)^2 := by
  have p1 := native_axis G β x a hx
  rw [Function.update_eq_self] at p1
  have p2 := native_axis G β x a (t:=2*x a) (by omega)
  have p4 := native_axis G β x a (t:=4*x a) (by omega)
  have twice : sideDouble a (sideDouble a x)=Function.update x a (4*x a) := by
    simp only [sideDouble,Function.update_self,Function.update_idem]
    congr 1; omega
  dsimp only
  rw [p1,twice,p4,sideDouble,p2]
  exact rectangular_collision _ G bp hx

theorem log_scalar {A B C : ℝ} (ap : 0<A) (bp : 0<B) (cp : 0<C)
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

theorem native_costs (G : Gauge) {β : ℝ} (bp : 0≤β) (a : Axis) (x : Axis → ℕ) (hx : 0<x a) :
    let p := sideCost (logBox G β) a x
    let r := sideCost (logBox G β) a (sideDouble a x)
    0≤p ∧ (p≤1/9 → r≤29/50*p^2) ∧ (p≤3/16 → r≤5/8*p^2) := by
  have h := native_moments G bp x a hx
  exact log_scalar (realBox_pos _ G β) (realBox_pos _ G β) (realBox_pos _ G β) h.1 h.2

theorem wilson_short_recurrence (G : Gauge) {β : ℝ} (bp : 0≤β) {n : ℕ} (hn : 0<n)
    {κ : ℝ} (small : κ≤1/45) (seed : ∀ a,shortCost (logBox G β) n a≤κ) (a : Axis) :
    shortCost (logBox G β) (2*n) a≤44*κ^2 :=
  wide_box_short_recurrence _ hn (fun i x hx => (native_costs G bp i x (hx i)).1)
    (fun i x hx => (native_costs G bp i x (hx i)).2.1)
    (fun i x hx => (native_costs G bp i x (hx i)).2.2) small seed a

#print axioms box_real
#print axioms realBox_pos
#print axioms native_axis
#print axioms native_moments
#print axioms log_scalar
#print axioms native_costs
#print axioms wilson_short_recurrence
end YM.GraphWilson
end
