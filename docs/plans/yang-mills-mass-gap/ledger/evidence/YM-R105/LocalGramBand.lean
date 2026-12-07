import FourTimeBand
import YM.EveryPhase.Vacuum

set_option autoImplicit false
noncomputable section
open Set Function
open scoped InnerProductSpace NNReal Topology

namespace YMLocalGram
def polynomial (q x : ℝ) := (q-x)*(1-x)

theorem scalar_sign {q x : ℝ} (hx : x ≤ 1) :
    0 ≤ polynomial q x ↔ x ≤ q ∨ x=1 := by
  rcases eq_or_lt_of_le hx with he | he
  · simp [polynomial, he]
  · have hpos : 0 < 1-x := sub_pos.mpr he
    simpa [polynomial, he.ne, sub_nonneg] using
      (mul_nonneg_iff_of_pos_right hpos (b := q-x))

theorem stencil {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℂ E]
    [CompleteSpace E] (X : E →L[ℂ] E) (hX : IsSelfAdjoint X) (q : ℝ) :
    cfc (polynomial q) X = algebraMap ℝ (E →L[ℂ] E) q - (q+1) • X + X^2 := by
  calc
    _ = cfc (fun x : ℝ => q-(q+1)*x+x^2) X := by
      apply cfc_congr
      intro x _
      unfold polynomial
      ring
    _ = _ := by
      rw [cfc_add (a := X) (fun x : ℝ => q-(q+1)*x) (fun x : ℝ => x^2),
          cfc_sub (fun _ : ℝ => q) (fun x : ℝ => (q+1)*x) X,
          cfc_const q X hX, cfc_const_mul_id (q+1) X hX, cfc_pow_id X 2 hX]

theorem dense_criterion {E I : Type*} [NormedAddCommGroup E] [InnerProductSpace ℂ E]
    [CompleteSpace E] (X : E →L[ℂ] E) (hX : IsSelfAdjoint X) (h1 : ‖X‖ ≤ 1) (q : ℝ)
    (test : I → E) (hd : DenseRange test)
    (forms : ∀ i, 0 ≤ (inner ℂ (cfc (polynomial q) X (test i)) (test i)).re) :
    ∀ x ∈ spectrum ℝ X, x ≤ q ∨ x=1 := by
  have hc : Continuous (polynomial q) := by unfold polynomial; fun_prop
  have pos : 0 ≤ cfc (polynomial q) X := by
    apply (ContinuousLinearMap.nonneg_iff_isPositive _).mpr
    apply ContinuousLinearMap.isPositive_def'.mpr
    refine ⟨cfc_predicate (polynomial q) X, ?_⟩
    intro y
    change 0 ≤ (inner ℂ (cfc (polynomial q) X y) y).re
    refine hd.induction_on y ?_ forms
    apply isClosed_le continuous_const
    exact Complex.continuous_re.comp ((cfc (polynomial q) X).continuous.inner continuous_id)
  intro x hx
  cases subsingleton_or_nontrivial E
  · simp at hx
  exact (scalar_sign ((Real.le_norm_self x).trans ((spectrum.norm_le_norm_of_mem hx).trans h1))).mp
    ((cfc_nonneg_iff (polynomial q) X hc.continuousOn hX).mp pos x hx)

theorem thermal_reverse (q x : ℝ) (k : ℕ) :
    q*x^(k+2)-(q+1)*x^(k+1)+x^k = x^k*(1-x)*(1-q*x) := by
  simp only [pow_add]
  ring
end YMLocalGram

namespace YM.OS.Chamber
variable {G : Gauge} {L : Register G} {S : Table L} {a : Axis} (C : Chamber S a)

private theorem re_smul (r : ℝ) (x y : C.GNS.H) :
    (inner ℂ (r • x) y).re = r*(inner ℂ x y).re := by
  rw [← Complex.coe_smul,inner_smul_left]
  simp

private theorem pair_translate (s t : ℝ≥0) (v : C.GNS.H) :
    (inner ℂ (C.flow.E s v) (C.flow.E t (C.flow.E s v))) =
      inner ℂ v (C.flow.E (s+s+t) v) := by
  have ht : s+s+t = s+(t+s) := by ac_rfl
  rw [C.flow.swing,ht,C.flow.time s (t+s),C.flow.time t s]
  rfl

/-- Tests may be confined to any specified family with dense complex span, at three fixed times. -/
theorem local_three_spectrum {I : Type*} (t delay : ℝ≥0) (q : ℝ)
    (z : I → (Future L a →₀ ℂ)) (hd : DenseRange (fun i => C.GNS.stems (z i)))
    (forms : ∀ i, 0 ≤ q*C.wordCorrelation delay (z i) -
      (q+1)*C.wordCorrelation (delay+t) (z i) + C.wordCorrelation (delay+2 • t) (z i)) :
    ∀ x ∈ spectrum ℝ (C.flow.E t), x ≤ q ∨ x=1 := by
  let s := delay/2
  have dbl : s+s=delay := by simp [s]
  have hdE : DenseRange (C.flow.E s) := by
    change Dense (((C.flow.E s).range : Submodule ℂ C.GNS.H) : Set C.GNS.H)
    rw [Submodule.dense_iff_topologicalClosure_eq_top, Submodule.topologicalClosure_eq_top_iff,
      (C.flow.E s).orthogonal_range,C.flow.sym,C.heat_ker]
  apply YMLocalGram.dense_criterion _ (C.heat_selfAdjoint t) (C.flow.shrinks t) q
    (fun i => C.flow.E s (C.GNS.stems (z i))) (hdE.comp hd (C.flow.E s).continuous)
  intro i
  have vector (v : C.GNS.H) :
      (inner ℂ (cfc (YMLocalGram.polynomial q) (C.flow.E t) v) v).re =
      q*(inner ℂ v (C.flow.E 0 v)).re-(q+1)*(inner ℂ v (C.flow.E t v)).re+
      (inner ℂ v (C.flow.E (2 • t) v)).re := by
    rw [YMLocalGram.stencil _ (C.heat_selfAdjoint t) q]
    simp only [C.flow.eZero, ContinuousLinearMap.id_apply, sub_apply, add_apply, smul_apply,
      Algebra.algebraMap_eq_smul_one, one_apply_eq_self, inner_sub_left, inner_add_left,
      Complex.sub_re, Complex.add_re, C.re_smul, C.heat_pow, C.flow.swing]
  rw [vector]
  simp only [C.pair_translate, dbl, add_zero]
  exact forms i

end YM.OS.Chamber

namespace YM.EveryPhase
open Function Set Filter MeasureTheory Measure Boundary Probe Spec Next.BOUNDARY
open Spectral OS
variable {G : Gauge} {L : Register G} {S : Table L} (C : Chamber S timeAxis)

theorem local_three_band {I : Type*} (t delay : ℝ≥0) (ht : 0 < t) (q b : ℝ)
    (hq : 0 ≤ q) (h1 : q ≤ 1) (hb : q < Real.exp (-(t:ℝ)*b))
    (z : I → (Future L timeAxis →₀ ℂ)) (hd : DenseRange (fun i => C.GNS.stems (z i)))
    (forms : ∀ i, 0 ≤ q*C.wordCorrelation delay (z i) -
      (q+1)*C.wordCorrelation (delay+t) (z i) + C.wordCorrelation (delay+2 • t) (z i)) :
    C.flow.ℚmeasure.region (energyBand b) = 0 := by
  have hs := C.local_three_spectrum t delay q z hd forms
  have pos := (YMFourTime.spectrum_criterion (C.flow.E t) (C.heat_selfAdjoint t) q).mpr hs
  have form := (ContinuousLinearMap.isPositive_def'.mp
    ((ContinuousLinearMap.nonneg_iff_isPositive _).mp pos)).2
  apply four_time_chamber_band C t 0 ht q b hq h1 hb
  intro w
  simp only [zero_add, ← C.stencil_form]
  exact form (C.GNS.stems w)

variable {F : Family G} {U : Table F.book} {T : Table F.book}
    {X : Wightman U} {R : U.Rotation} {W : Surface U} {s : U.RealSpin}
    {V : Chamber T timeAxis} {J : X.operators.H →L[ℂ] V.H}
theorem attached_local_three_band {A : Type*} (I : Attachment X V J) (H : FieldCore W R s X)
    (t delay : ℝ≥0) (ht : 0 < t) (q b : ℝ) (hq : 0 ≤ q) (h1 : q ≤ 1)
    (hb : q < Real.exp (-(t:ℝ)*b)) (z : A → (Future F.book timeAxis →₀ ℂ))
    (hd : DenseRange (fun i => V.GNS.stems (z i)))
    (forms : ∀ i, 0 ≤ q*V.wordCorrelation delay (z i) -
      (q+1)*V.wordCorrelation (delay+t) (z i) + V.wordCorrelation (delay+2 • t) (z i)) :
    X.momentum.region (energyBand b) = 0 := by
  ext1 x
  apply (show Injective J from
    (⟨J.toLinearMap,I.acts.scale⟩ : X.operators.H →ₗᵢ[ℂ] V.H).injective)
  rw [I.projections H _ (measurable_energyBand b), local_three_band V t delay ht q b hq h1 hb z hd forms]
  simp


/-- A single fixed time step and the time-zero norm suffice when the entire fixed
component is subtracted. In an actual phase its norm is an ordinary vacuum reading. -/
theorem two_time_band {A : Type*} (t : ℝ≥0) (q b : ℝ) (hb : q < Real.exp (-(t:ℝ)*b))
    (v : A → C.GNS.H) (hd : DenseRange v) (forms : ∀ i,
      (inner ℂ (v i) (C.flow.E t (v i))).re - ‖C.flow.orth (v i)‖^2 ≤
      q*(‖v i‖^2-‖C.flow.orth (v i)‖^2)) :
    C.flow.ℚmeasure.region (energyBand b) = 0 := by
  have allForms (y : C.GNS.H) :
      (inner ℂ y (C.flow.E t y)).re - ‖C.flow.orth y‖^2 ≤ q*(‖y‖^2-‖C.flow.orth y‖^2) := by
    refine hd.induction_on y ?_ forms
    apply isClosed_le <;> fun_prop
  let P := C.flow.ℚmeasure
  let B := energyBand b
  have hB : MeasurableSet B := measurable_energyBand b
  ext1 u
  let y := P.region B u
  have disjoint : zeroE ∩ B = ∅ := by
    apply Set.eq_empty_iff_forall_notMem.mpr
    rintro p ⟨h0,hi⟩
    exact hi.1.ne' h0
  have z : C.flow.orth y=0 := by
    rw [reflection_projection C.flow]
    change P.region zeroE (P.region B u)=0
    rw [← ContinuousLinearMap.comp_apply,P.joins zeroE_m hB,disjoint,P.none]
    rfl
  have support : ∀ᵐ p ∂P.diagonal y, p ∈ B := by
    rw [ae_iff]
    change P.diagonal y Bᶜ=0
    apply (P.null_pair hB.compl y).mpr
    dsimp only [y]
    rw [← ContinuousLinearMap.comp_apply,P.joins hB.compl hB,compl_inter_self,P.none]
    rfl
  have mass : (P.diagonal y).real univ = ‖y‖^2 := by
    rw [P.same MeasurableSet.univ,P.all,ContinuousLinearMap.id_apply]
  have bound : Real.exp (-(t:ℝ)*b)*‖y‖^2 ≤ ∫ p,boltz t p ∂P.diagonal y := by
    have pt : ∀ᵐ p ∂P.diagonal y, Real.exp (-(t:ℝ)*b) ≤ boltz t p := by
      filter_upwards [support] with p hp
      exact Real.exp_le_exp.mpr (mul_le_mul_of_nonpos_left hp.2 (neg_nonpos.mpr t.property))
    have h := integral_mono_ae (integrable_const (Real.exp (-(t:ℝ)*b)))
      (boltz_int (P.diagonal y) (C.flow.bright y) t) pt
    simpa only [integral_const,smul_eq_mul,mass,mul_comm (‖y‖^2)] using h
  have h := allForms y
  rw [z] at h
  simp only [norm_zero, zero_pow (by decide : (2:ℕ) ≠ 0), sub_zero] at h
  have heat := congrArg Complex.re (boltzmann C.flow y t)
  change (inner ℂ y (C.flow.E t y)).re = ∫ p,boltz t p ∂P.diagonal y at heat
  rw [← heat] at bound
  change y=0
  by_contra hn
  exact (not_lt_of_ge (bound.trans h)) (mul_lt_mul_of_pos_right hb (sq_pos_of_pos (norm_pos_iff.mpr hn)))

section actualAlmanac
variable {A : Family G} {f : Extraction.Order} {T₀ : Table A.book}
    {F₀ : Final A f T₀} (M : Almanac F₀)

/-- The actual attachment in the phase construction preserves absence and presence
of *every* measurable spectral set in both directions. -/
theorem almanac_region_iff (i : F₀.α.space.X) (B : Set E4) (hB : MeasurableSet B) :
    (M.actors i).momentum.region B = 0 ↔ (M.chambers i).flow.ℚmeasure.region B = 0 := by
  constructor
  · intro h
    ext1 y
    obtain ⟨x,rfl⟩ := reaches M i y
    rw [← (M.links i).projections (M.cores i) B hB,h]
    simp
  · intro h
    ext1 x
    apply (show Injective (M.J i) from
      (⟨(M.J i).toLinearMap,(M.links i).acts.scale⟩ : (M.actors i).operators.H →ₗᵢ[ℂ] (M.chambers i).H).injective)
    rw [(M.links i).projections (M.cores i) B hB,h]
    simp

/-- On an actual chamber the fixed projection is the vacuum coefficient, including
at the distinguished character whose two Hilbert spaces are the source's originals. -/
theorem almanac_center (i : F₀.α.space.X) (y : (M.chambers i).H) :
    (M.chambers i).flow.orth y = inner ℂ (M.chambers i).omega y • (M.chambers i).omega := by
  obtain ⟨x,rfl⟩ := reaches M i y
  rw [reflection_projection,← (M.links i).projections (M.cores i) _ zeroE_m,
      all_plant,map_smul,(M.links i).acts.start]
  congr 1
  let J := (⟨(M.J i).toLinearMap,(M.links i).acts.scale⟩ :
    (M.actors i).operators.H →ₗᵢ[ℂ] (M.chambers i).H)
  have hi := J.inner_map_map (𝕜 := ℂ) (M.actors i).operators.vacuum x
  change inner ℂ ((M.J i) _) ((M.J i) x) = _ at hi
  rw [(M.links i).acts.start] at hi
  exact hi.symm
end actualAlmanac

#print axioms two_time_band
#print axioms almanac_region_iff
#print axioms almanac_center
#print axioms YMLocalGram.scalar_sign
#print axioms YMLocalGram.dense_criterion
#print axioms YMLocalGram.thermal_reverse
#print axioms YM.OS.Chamber.local_three_spectrum
#print axioms local_three_band
#print axioms attached_local_three_band
end YM.EveryPhase
