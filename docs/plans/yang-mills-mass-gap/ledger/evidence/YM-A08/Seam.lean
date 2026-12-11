import Center

/-! Supply the physically natural finite center insertion J directly:
a self-adjoint involution commuting with the positive transfer kernel. -/
set_option autoImplicit false
noncomputable section
namespace YMA08
open Matrix Filter YMA07
open scoped Topology ComplexOrder

variable {ι : Type*} [Fintype ι] [DecidableEq ι]

def neutralProjection (J : Mat ι) : Mat ι := (1/2:ℂ) • (1+J)

theorem projection_of_seam {K J : Mat ι} (selfadj : Jᴴ=J) (inv : J*J=1)
    (comm : Commute J K) : CenterProjection K (neutralProjection J) := by
  have square : (1+J)*(1+J) = (2:ℂ) • (1+J) := by
    rw [add_mul,one_mul,mul_add,mul_one,inv]
    ext a b
    simp only [Matrix.add_apply,Matrix.smul_apply,smul_eq_mul]
    ring
  constructor
  · simp [neutralProjection,selfadj]
  · unfold neutralProjection
    rw [smul_mul_assoc,mul_smul_comm,square,smul_smul,smul_smul]
    congr 1
    norm_num
  · change (1/2:ℂ) • (1+J)*K = K*((1/2:ℂ) • (1+J))
    rw [smul_mul_assoc,mul_smul_comm,add_mul,mul_add,one_mul,mul_one,comm.eq]

omit [Fintype ι] in
theorem recovered_seam (J : Mat ι) : centerSign (neutralProjection J) = J := by
  ext a b
  simp only [centerSign,neutralProjection,Matrix.add_apply,Matrix.sub_apply,Matrix.smul_apply,smul_eq_mul]
  ring

/-- Supply the physical twisted trace identity using the named involution,
without preconstructing a projected sector or exact continuum spectrum. -/
structure WilsonSeam (Z V : Box → ℝ) (x : Box) (i : Fin 4) where
  periodic : AxisQuadrature Z x i
  J : (q : ℕ) → Mat (Fin (periodic.size q))
  selfadjoint : ∀ q, (J q)ᴴ=J q
  involution : ∀ q, J q*J q=1
  commutes : ∀ q, Commute (J q) (periodic.K q)
  tends : ∀ t : ℕ, 0<t →
    Tendsto (fun q => ((J q*(periodic.K q)^t).trace).re) atTop (𝓝 (V (Function.update x i t)))

theorem sector_quadrature_of_seam {Z V : Box → ℝ} {x : Box} {i : Fin 4} (S : WilsonSeam Z V x i) :
    Nonempty (SignedQuadrature Z V x i) := by
  refine ⟨S.periodic,fun q => neutralProjection (S.J q),fun q =>
    projection_of_seam (S.selfadjoint q) (S.involution q) (S.commutes q),?_⟩
  intro t ht
  simpa only [recovered_seam] using S.tends t ht

theorem r118_from_seam (Z V : Box → ℝ) (zp : Positive Z) (vp : Positive V)
    (odd : ∀ x, PositiveBox x → V x < Z x)
    (zs : Swap Z 1) (vs : Swap V 1)
    (seam : ∀ x, PositiveBox x → Nonempty (WilsonSeam Z V x 0))
    (z3 : Along Z 2) (z4 : Along Z 3) (v3 : Along V 2) (v4 : Along V 3) :
    YMR118.Hyp (lifted Z) (lifted V) (physicalFlux Z V) :=
  r118_from_center Z V zp vp odd zs vs (fun x hx => sector_quadrature_of_seam (seam x hx).some) z3 z4 v3 v4

#print axioms projection_of_seam
#print axioms r118_from_seam
end YMA08
end
