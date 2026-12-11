import Center

/-! Exact positive rank-one countermodel. Knowing the separate periodic
and twisted traces in every direction does not supply a common center seam. -/
set_option autoImplicit false
noncomputable section
namespace YMA08
open Matrix Filter YMA07 Finset
open scoped Topology BigOperators ComplexOrder Classical

def sideProduct (x : Box) := x 0*x 1*x 2*x 3
def oneLevel (r : ℝ) (x : Box) : ℝ := r^(sideProduct x)

private def transverse (x : Box) (i : Fin 4) : ℕ :=
  if i=0 then x 1*x 2*x 3 else if i=1 then x 0*x 2*x 3
  else if i=2 then x 0*x 1*x 3 else x 0*x 1*x 2

private theorem updated_volume (x : Box) (i : Fin 4) (t : ℕ) :
    sideProduct (Function.update x i t) = transverse x i*t := by
  fin_cases i <;> simp [sideProduct,transverse,Function.update] <;> ring

theorem one_level_transfers (r : ℝ) (rn : 0≤r) (i : Fin 4) : Along (oneLevel r) i := by
  intro x hx
  let a := r^(transverse x i)
  let K := Matrix.diagonal (fun _ : Fin 1 => (a:ℂ))
  have psd : K.PosSemidef := by
    apply Matrix.PosSemidef.diagonal
    intro j
    exact Complex.zero_le_real.mpr (pow_nonneg rn _)
  refine ⟨fun _ => 1,fun _ => K,fun _ => psd,?_⟩
  intro t ht
  have val : (K^t).trace.re = oneLevel r (Function.update x i t) := by
    simp [K,Matrix.diagonal_pow,Matrix.trace,oneLevel,updated_volume,a,pow_mul]
    simp only [←Complex.ofReal_pow,Complex.ofReal_re]
  simpa only [val] using (tendsto_const_nhds (x:=oneLevel r (Function.update x i t)) (f:=atTop))

theorem model_swapped (r : ℝ) : Swap (oneLevel r) 1 := by
  intro x _
  unfold oneLevel sideProduct
  change r ^ (x 1*x 0*x 2*x 3) = r ^ (x 0*x 1*x 2*x 3)
  congr 1; ring

private theorem zero_one : lifted (oneLevel 1) = fun _ _ _ _ => 0 := by
  funext a b c d; simp [lifted,extend,oneLevel]

theorem missing_center_witness :
    let Z := oneLevel 1
    let V := oneLevel (1/2)
    Positive Z ∧ Positive V ∧ (∀ x, PositiveBox x → V x < Z x) ∧ Swap Z 1 ∧ Swap V 1 ∧
      (∀ i, Along Z i) ∧ (∀ i, Along V i) ∧
      physicalFlux Z V 1 2 1 1 = 3/5 ∧ ¬ YMR118.Hyp (lifted Z) (lifted V) (physicalFlux Z V) := by
  let Z := oneLevel 1
  let V := oneLevel (1/2)
  have actual : physicalFlux Z V 1 2 1 1 = 3/5 := by
    have pos : PositiveBox (rect 1 2 1 1) := rect_pos.mpr (by decide)
    simp [physicalFlux,extend,pos]
    norm_num [Z,V,oneLevel,sideProduct,rect]
  refine ⟨?_,?_,?_,model_swapped _,model_swapped _,one_level_transfers _ zero_le_one,
    one_level_transfers _ (by norm_num),actual,?_⟩
  · intro x _; simp [oneLevel]
  · intro x _; exact pow_pos (by norm_num) _
  · intro x hx
    have h : 0 < sideProduct x := Nat.mul_pos (Nat.mul_pos (Nat.mul_pos (hx 0) (hx 1)) (hx 2)) (hx 3)
    simpa only [oneLevel,one_pow] using pow_lt_one₀ (by norm_num : 0≤(1/2:ℝ)) (by norm_num) h.ne'
  · intro H
    have seed : YMR118.p1 (lifted Z) 1 2 1 1 ≤ 1/200 := by rw [zero_one]; norm_num [YMR118.p1]
    have bad := H.base 1 1 1 seed
    change physicalFlux Z V 1 2 1 1 ≤ 1/300 at bad
    linarith

theorem missing_common_center :
    ¬ (∀ x, PositiveBox x → Nonempty (SignedQuadrature (oneLevel 1) (oneLevel (1/2)) x 0)) := by
  obtain ⟨zp,vp,lt,zs,vs,zt,vt,_,bad⟩ := missing_center_witness
  intro shared
  exact bad (r118_from_center _ _ zp vp lt zs vs shared (zt 2) (zt 3) (vt 2) (vt 3))

#print axioms missing_common_center
#print axioms one_level_transfers
#print axioms missing_center_witness
end YMA08
end
