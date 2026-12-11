import Seam

/-! A concrete finite Wilson interface: pair sampled configurations by the
center, use the ordinary transfer weights, and close the twisted path at the
paired endpoint. Commutation and the sector projections are consequences. -/
set_option autoImplicit false
noncomputable section
namespace YMA08
open Matrix Filter Finset YMA07
open scoped BigOperators Topology ComplexOrder Classical

variable {ι : Type*} [Fintype ι] [DecidableEq ι]
def pairingMatrix (c : ι → ι) : Mat ι := fun i j => if c i=j then 1 else 0

theorem paired_left (c : ι → ι) (K : Mat ι) (i j : ι) :
    (pairingMatrix c*K) i j = K (c i) j := by
  simp [Matrix.mul_apply,pairingMatrix,ite_mul]

theorem paired_right (c : ι → ι) (inv : Function.Involutive c) (K : Mat ι) (i j : ι) :
    (K*pairingMatrix c) i j = K i (c j) := by
  have h (k : ι) : c k=j ↔ k=c j := by
    constructor
    · intro eq; rw [←eq,inv]
    · intro eq; rw [eq,inv]
  simp [Matrix.mul_apply,pairingMatrix,mul_ite,h]

theorem paired_seam (c : ι → ι) (inv : Function.Involutive c)
    (K : Mat ι) (cov : ∀ i j, K (c i) (c j)=K i j) :
    (pairingMatrix c)ᴴ=pairingMatrix c ∧ pairingMatrix c*pairingMatrix c=1 ∧
      Commute (pairingMatrix c) K := by
  refine ⟨?_,?_,?_⟩
  · ext i j
    have e : c j=i ↔ c i=j := by
      constructor
      · rintro rfl; exact inv _
      · rintro rfl; exact inv _
    simp [Matrix.conjTranspose_apply,pairingMatrix,e]
  · ext i j; rw [paired_left]; simp [pairingMatrix,inv i,Matrix.one_apply]
  · change pairingMatrix c*K=K*pairingMatrix c
    ext i j
    rw [paired_left,paired_right c inv]
    simpa only [inv j] using cov i (c j)

theorem paired_trace (c : ι → ι) (K : Mat ι) (t : ℕ) :
    (pairingMatrix c*K^t).trace=∑ i,(K^t) (c i) i := by
  simp [Matrix.trace,Matrix.diag_apply,paired_left]

structure PairedWilsonTrace (Z V : Box → ℝ) (x : Box) (i : Fin 4) where
  periodic : AxisQuadrature Z x i
  c : (q : ℕ) → Fin (periodic.size q) → Fin (periodic.size q)
  involutive : ∀ q, Function.Involutive (c q)
  weights : ∀ q a b, periodic.K q (c q a) (c q b)=periodic.K q a b
  closed_path : ∀ t : ℕ, 0<t →
    Tendsto (fun q => (∑ a,((periodic.K q)^t) (c q a) a).re)
      atTop (𝓝 (V (Function.update x i t)))

theorem paired_kernel_seam {Z V : Box → ℝ} {x : Box} {i : Fin 4} (W : PairedWilsonTrace Z V x i) :
    Nonempty (WilsonSeam Z V x i) := by
  have props (q : ℕ) := paired_seam (W.c q) (W.involutive q) (W.periodic.K q) (W.weights q)
  refine ⟨W.periodic,fun q => pairingMatrix (W.c q),fun q => (props q).1,
    fun q => (props q).2.1,fun q => (props q).2.2,?_⟩
  intro t ht
  simpa only [paired_trace] using W.closed_path t ht

theorem r118_from_paired_kernel (Z V : Box → ℝ) (zp : Positive Z) (vp : Positive V)
    (odd : ∀ x, PositiveBox x → V x < Z x)
    (zs : Swap Z 1) (vs : Swap V 1)
    (paired : ∀ x, PositiveBox x → Nonempty (PairedWilsonTrace Z V x 0))
    (z3 : Along Z 2) (z4 : Along Z 3) (v3 : Along V 2) (v4 : Along V 3) :
    YMR118.Hyp (lifted Z) (lifted V) (physicalFlux Z V) :=
  r118_from_seam Z V zp vp odd zs vs (fun x hx => paired_kernel_seam (paired x hx).some) z3 z4 v3 v4

#print axioms paired_seam
#print axioms paired_trace
#print axioms r118_from_paired_kernel
end YMA08
end
