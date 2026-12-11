import FieldBridge

/-! A commuting center projection can be kept inside each finite sampled
matrix. Its two positive compressed powers have the half-sum and
half-difference of the periodic and center-twisted traces at every time. -/
set_option autoImplicit false
noncomputable section
namespace YMA08
open Matrix Filter YMA07
open scoped Topology ComplexOrder

variable {ι : Type*} [Fintype ι] [DecidableEq ι]
abbrev Mat (ι : Type*) := Matrix ι ι ℂ

structure CenterProjection (K P : Mat ι) : Prop where
  selfadjoint : Pᴴ=P
  idem : P*P=P
  commutes : Commute P K

def centerSign (P : Mat ι) : Mat ι := P+P-1

theorem CenterProjection.complement {K P : Mat ι} (C : CenterProjection K P) :
    CenterProjection K (1-P) := by
  constructor
  · simp [C.selfadjoint]
  · rw [sub_mul,one_mul,mul_sub,mul_one,C.idem,sub_self,sub_zero]
  · exact (Commute.one_left _).sub_left C.commutes

omit [DecidableEq ι] in
theorem compressed_psd {K P : Mat ι} (h : K.PosSemidef) (C : CenterProjection K P) :
    (P*K).PosSemidef := by
  have pos := h.mul_mul_conjTranspose_same P
  rwa [C.selfadjoint,mul_assoc,←C.commutes.eq,←mul_assoc,C.idem] at pos

theorem compressed_power {K P : Mat ι} (C : CenterProjection K P) {t : ℕ} (ht : 0<t) :
    (P*K)^t=P*K^t := by
  have powP : ∀ n : ℕ, P^(n+1)=P := by
    intro n; induction n with
    | zero => simp
    | succ n ih => rw [pow_succ,ih,C.idem]
  obtain ⟨m,rfl⟩ := Nat.exists_eq_succ_of_ne_zero ht.ne'
  rw [C.commutes.mul_pow,powP]

theorem sector_traces {K P : Mat ι} (C : CenterProjection K P) {t : ℕ} (ht : 0<t) :
    (((P*K)^t).trace).re = (((K^t).trace).re+((centerSign P*K^t).trace).re)/2 ∧
    ((((1-P)*K)^t).trace).re = (((K^t).trace).re-((centerSign P*K^t).trace).re)/2 := by
  rw [compressed_power C ht,compressed_power C.complement ht]
  simp only [centerSign,sub_mul,add_mul,one_mul,trace_add,trace_sub,Complex.add_re,Complex.sub_re]
  constructor <;> ring

structure SignedQuadrature (Z V : Box → ℝ) (x : Box) (i : Fin 4) where
  periodic : AxisQuadrature Z x i
  projector : (q : ℕ) → Mat (Fin (periodic.size q))
  center : ∀ q, CenterProjection (periodic.K q) (projector q)
  signed_limit : ∀ t : ℕ, 0<t →
    Tendsto (fun q => ((centerSign (projector q)*(periodic.K q)^t).trace).re)
      atTop (𝓝 (V (Function.update x i t)))

theorem projected_quadratures {Z V : Box → ℝ} {x : Box} {i : Fin 4} (Q : SignedQuadrature Z V x i) :
    Nonempty (AxisQuadrature (evenPart Z V) x i) ∧ Nonempty (AxisQuadrature (oddPart Z V) x i) := by
  let K := Q.periodic.K
  let P := Q.projector
  constructor
  · refine ⟨Q.periodic.size,fun q => P q*K q,fun q => compressed_psd (Q.periodic.psd q) (Q.center q),?_⟩
    intro t ht
    have lim := ((Q.periodic.tends t ht).add (Q.signed_limit t ht)).div_const 2
    apply lim.congr'
    exact Filter.Eventually.of_forall (fun q => (sector_traces (Q.center q) ht).1.symm)
  · refine ⟨Q.periodic.size,fun q => (1-P q)*K q,fun q => compressed_psd (Q.periodic.psd q) (Q.center q).complement,?_⟩
    intro t ht
    have lim := ((Q.periodic.tends t ht).sub (Q.signed_limit t ht)).div_const 2
    apply lim.congr'
    exact Filter.Eventually.of_forall (fun q => (sector_traces (Q.center q) ht).2.symm)

/-- Only a single periodic kernel and its commuting center seam are supplied
for the plane. The positive sector quadratures and all R118 fields follow. -/
theorem r118_from_center (Z V : Box → ℝ) (zp : Positive Z) (vp : Positive V)
    (odd : ∀ x, PositiveBox x → V x < Z x)
    (zs : Swap Z 1) (vs : Swap V 1)
    (center : ∀ x, PositiveBox x → Nonempty (SignedQuadrature Z V x 0))
    (z3 : Along Z 2) (z4 : Along Z 3) (v3 : Along V 2) (v4 : Along V 3) :
    YMR118.Hyp (lifted Z) (lifted V) (physicalFlux Z V) := by
  have s (x : Box) (hx : PositiveBox x) := projected_quadratures (center x hx).some
  exact r118_hyp Z V zp vp odd zs vs (fun x hx => (s x hx).1) (fun x hx => (s x hx).2) z3 z4 v3 v4

#print axioms compressed_psd
#print axioms sector_traces
#print axioms projected_quadratures
#print axioms r118_from_center
end YMA08
end
