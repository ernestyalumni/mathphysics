import YM.EveryPhase.Extension
import WordDifferenceBand
import Mathlib.Algebra.QuadraticDiscriminant
import Mathlib.MeasureTheory.Measure.OpenPos

set_option autoImplicit false
noncomputable section
namespace YMPhaseSupport
open Function Set Filter MeasureTheory Measure
open scoped Topology

/-- A positive continuous band reading with zero unselected mean vanishes even
at characters that individually have zero probability. -/
theorem all_of_zero {I : Type*} [TopologicalSpace I] [MeasurableSpace I]
    (μ : Measure I) [μ.IsOpenPosMeasure] (f : I → ℝ) (hf : Continuous f)
    (hi : Integrable f μ) (hp : ∀ i, 0 ≤ f i) (zero : ∫ i, f i ∂μ = 0) :
    ∀ i, f i=0 := by
  have he := (integral_eq_zero_iff_of_nonneg_ae (ae_of_all μ hp) hi).mp zero
  have hall : f = 0 := (Continuous.ae_eq_iff_eq μ hf continuous_const).mp he
  intro i
  exact congrFun hall i

theorem persistent {a : ℕ → ℝ} (convex : ∀ n, a (n+1)^2 ≤ a n*a (n+2))
    (n : ℕ) (r : ℝ) (hr : 0<r) (ha : 0<a n) (h : r*a n ≤ a (n+1)) :
    ∀ k, r^k*a n ≤ a (n+k) := by
  have step (k : ℕ) : 0<a (n+k) ∧ r*a (n+k) ≤ a (n+k+1) := by
    induction k with
    | zero => simpa using And.intro ha h
    | succ k ih =>
      have p : 0<a (n+k+1) := (mul_pos hr ih.1).trans_le ih.2
      refine ⟨p,(le_of_mul_le_mul_left ?_ ih.1)⟩
      calc
        a (n+k)*(r*a (n+k+1)) = (r*a (n+k))*a (n+k+1) := by ring
        _ ≤ a (n+k+1)*a (n+k+1) := mul_le_mul_of_nonneg_right ih.2 p.le
        _ ≤ _ := by simpa only [sq,Nat.add_assoc] using convex (n+k)
  intro k
  induction k with
  | zero => simp
  | succ k ih =>
    calc
      r^(k+1)*a n = r*(r^k*a n) := by ring
      _ ≤ r*a (n+k) := mul_le_mul_of_nonneg_left ih hr.le
      _ ≤ a (n+k+1) := (step k).2

/-- An exponential bound on the undecorated integral forces every finite
log-convex forward ratio below that rate, in every character. -/
theorem every_ratio {I : Type*} [TopologicalSpace I] [MeasurableSpace I] [BorelSpace I]
    (μ : Measure I) [IsFiniteMeasure μ] [μ.IsOpenPosMeasure]
    (D : ℕ → I → ℝ) (cont : ∀ n, Continuous (D n)) (integrable : ∀ n, Integrable (D n) μ)
    (nonneg : ∀ n i, 0≤D n i)
    (convex : ∀ n i, D (n+1) i^2 ≤ D n i*D (n+2) i)
    (q K : ℝ) (hq : 0≤q) (mean : ∀ n, (∫ i,D n i ∂μ) ≤ K*q^n) :
    ∀ n i, D (n+1) i ≤ q*D n i := by
  intro n i
  by_contra! bad
  have hp : 0<D n i := by
    rcases (nonneg n i).eq_or_lt with h | h
    · have hc := convex n i
      rw [← h,zero_mul] at hc
      have hnext : D (n+1) i=0 := by nlinarith [sq_nonneg (D (n+1) i)]
      rw [← h,hnext,mul_zero] at bad
      exact False.elim ((lt_irrefl 0) bad)
    · exact h
  obtain ⟨r,hrq,hri⟩ := exists_between ((lt_div_iff₀ hp).mpr bad)
  have hr := hq.trans_lt hrq
  let a := D n i / 2
  have ha : 0<a := half_pos hp
  let U := {j | a<D n j} ∩ {j | r*D n j < D (n+1) j}
  have hu : IsOpen U := (isOpen_lt continuous_const (cont n)).inter
    (isOpen_lt (continuous_const.mul (cont n)) (cont (n+1)))
  have existsU : U.Nonempty := ⟨i,half_lt_self hp,(lt_div_iff₀ hp).mp hri⟩
  have hc : 0<μ.real U := ENNReal.toReal_pos (IsOpenPosMeasure.open_pos U hu existsU) (measure_ne_top μ U)
  have lower (k : ℕ) : (μ.real U*a)*r^k ≤ K*q^(n+k) := by
    calc
      _ = ∫ _ in U,r^k*a ∂μ := by
        simp only [setIntegral_const,smul_eq_mul]
        ring
      _ ≤ ∫ j in U,D (n+k) j ∂μ := by
        apply setIntegral_mono_on (integrable_const _) (integrable (n+k)).integrableOn hu.measurableSet
        intro j hj
        exact (mul_le_mul_of_nonneg_left hj.1.le (pow_nonneg hr.le k)).trans
          (persistent (a := fun k => D k j) (fun n => convex n j) n r hr (ha.trans hj.1) hj.2.le k)
      _ ≤ ∫ j,D (n+k) j ∂μ := setIntegral_le_integral (integrable _) (ae_of_all μ (nonneg _))
      _ ≤ _ := mean _
  have small (k : ℕ) : μ.real U*a ≤ K*q^n*(q/r)^k := by
    rw [div_pow,← mul_div_assoc (K*q^n) (q^k) (r^k),le_div_iff₀ (pow_pos hr k)]
    simpa [pow_add,mul_assoc] using lower k
  have tends := tendsto_pow_atTop_nhds_zero_of_lt_one (div_nonneg hq hr.le) ((div_lt_one hr).mpr hrq)
  exact (mul_pos hc ha).not_ge (by simpa only [mul_zero] using ge_of_tendsto' (tends.const_mul (K*q^n)) small)

end YMPhaseSupport

namespace YM.EveryPhase
open Function Set Filter MeasureTheory Measure Boundary Probe Spec Next.BOUNDARY OS
open Spectral
open scoped Topology NNReal InnerProductSpace
variable {G : Gauge} {A : Family G} {f : Extraction.Order} {S : Table A.book}
    {F : Final A f S} (M : Almanac F)

/-- Continuity of a raw separated word as a function on the actual compact
character space follows directly from the slab represented by that word. -/
theorem continuous_raw_word (w : A.book.Word) (hw : Word.distinct w) :
    Continuous (fun i => (F.α.ensemble i).expect w) := by
  obtain ⟨s,d,hd⟩ := OS.Spread.Resolution.place_exists hw
  have vals (i) := F.phase.phase.chosen i w hw s d hd
  simp_rw [vals]
  exact F.phase.phase.decomposition.weak _

/-- Cross moments for the unselected OS time step are exactly the means of the
corresponding physical character moments before any vacuum centering. -/
theorem averaged_gram (done : Completed F M) (w v : Future A.book timeAxis) (s : ℝ≥0) :
    (∫ i, inner ℂ ((M.chambers i).GNS.plant w)
      ((M.chambers i).flow.E s ((M.chambers i).GNS.plant v)) ∂F.α.space.μ) =
    inner ℂ (F.α.room.GNS.plant w) (F.α.room.flow.E s (F.α.room.GNS.plant v)) := by
  have key {T : Table A.book} (C : Chamber T timeAxis) :
    inner ℂ (C.GNS.plant w) (C.flow.E s (C.GNS.plant v)) =
      T.expect (Word.reflect w.val timeAxis ++ (travel v s).val) := by
    rw [← C.atBirth,C.GNS.measure]
    rfl
  simp_rw [key]
  exact done.at_words _ (Word.twoSides w.property (travel v s).property)


private def dif {L : Register G} {T : Table L} (C : Chamber T timeAxis)
    (w : Future L timeAxis) (d t : ℝ≥0) (n : ℕ) : ℝ :=
  oneCorrelation C w (d+n • t)-oneCorrelation C w (d+n • t+t)

private theorem boltz_plus (u v : ℝ≥0) (p : E4) :
    boltz (u+v) p=boltz u p*boltz v p := by
  simp only [boltz,NNReal.coe_add,neg_add,add_mul,Real.exp_add]

private theorem native_moment {L : Register G} {T : Table L} (C : Chamber T timeAxis)
    (w : Future L timeAxis) (d t : ℝ≥0) (n : ℕ) :
    0 ≤ dif C w d t n ∧ (dif C w d t (n+1))^2 ≤ dif C w d t n * dif C w d t (n+2) := by
  let μ := C.flow.ℚmeasure.diagonal (C.GNS.plant w)
  let a := fun (k : ℕ) (p : E4) => boltz (d+k • t) p-boltz (d+k • t+t) p
  have integrable (k : ℕ) : Integrable (a k) μ :=
    (boltz_int μ (C.flow.bright _) _).sub (boltz_int μ (C.flow.bright _) _)
  have eqn (k) : dif C w d t k = ∫ p,a k p ∂μ := by
    have e1 := congrArg Complex.re (boltzmann C.flow (C.GNS.plant w) (d+k • t))
    have e2 := congrArg Complex.re (boltzmann C.flow (C.GNS.plant w) (d+k • t+t))
    change oneCorrelation C w (d+k • t) = ∫ p,boltz (d+k • t) p ∂μ at e1
    change oneCorrelation C w (d+k • t+t) = ∫ p,boltz (d+k • t+t) p ∂μ at e2
    unfold dif
    rw [e1,e2,← integral_sub (boltz_int μ (C.flow.bright _) _) (boltz_int μ (C.flow.bright _) _)]
  have prod (k : ℕ) (p) : a (k+1) p=a k p*boltz t p := by
    simp only [a,succ_nsmul,boltz_plus]
    ring
  have pos : 0 ≤ᵐ[μ] a n := by
    filter_upwards [C.flow.bright (C.GNS.plant w)] with p hp
    change 0≤boltz (d+n • t) p-boltz (d+n • t+t) p
    rw [boltz_plus (d+n • t) t p,← mul_one_sub]
    exact mul_nonneg (Real.exp_pos _).le (sub_nonneg.mpr
      (Real.exp_le_one_iff.mpr (mul_nonpos_of_nonpos_of_nonneg (neg_nonpos.mpr t.property) hp)))
  refine ⟨(eqn n).symm ▸ integral_nonneg_of_ae pos,?_⟩
  have poly (z : ℝ) : 0 ≤ dif C w d t n * (z*z) + (-2*dif C w d t (n+1))*z
          + dif C w d t (n+2) := by
    have pp : 0 ≤ ∫ p, (z*z*a n p+(-2*z)*a (n+1) p)+a (n+2) p ∂μ := by
      apply integral_nonneg_of_ae
      filter_upwards [pos] with p h
      have h2 := prod (n+1) p
      have h1 := prod n p
      change 0 ≤ z*z*a n p+(-2*z)*a (n+1) p+a (n+1+1) p
      rw [h2,h1]
      calc
        0 ≤ a n p * (z-boltz t p)^2 := mul_nonneg h (sq_nonneg _)
        _ = _ := by ring
    have la : Integrable (fun p => z*z*a n p) μ := (integrable n).const_mul (z*z)
    have lb : Integrable (fun p => (-2*z)*a (n+1) p) μ := (integrable (n+1)).const_mul (-2*z)
    have lab : Integrable (fun p => z*z*a n p+(-2*z)*a (n+1) p) μ := la.add lb
    rw [integral_add lab (integrable (n+2)),integral_add la lb,
      integral_const_mul,integral_const_mul,← eqn n,← eqn (n+1),← eqn (n+2)] at pp
    linarith
  have disc := discrim_le_zero poly
  unfold discrim at disc
  nlinarith

/-- A decay estimate using ordinary, undecorated returned words removes an energy
band in every actual Minkowski character, including the selected one. -/
theorem undecorated_every_band (done : Completed F M) (t d : ℝ≥0) (ht : 0<t)
    (q b : ℝ) (hq : 0≤q) (hb : q<Real.exp (-(t:ℝ)*b))
    (raw : ∀ w : Future A.book timeAxis, ∃ K : ℝ, ∀ n : ℕ,
      oneCorrelation F.α.room w (d+n • t)-oneCorrelation F.α.room w (d+n • t+t) ≤ K*q^n)
    (i : F.α.space.X) : (M.actors i).momentum.region (energyBand b)=0 := by
  apply attached_word_difference_band (M.links i) (M.cores i) t d ht q b hq hb
  intro w
  let μ := F.α.space.μ
  letI : IsProbabilityMeasure μ := F.phase.phase.decomposition.normalized
  letI : μ.IsOpenPosMeasure := F.phase.phase.decomposition.support
  let D := fun (n : ℕ) (j : F.α.space.X) => dif (M.chambers j) w d t n
  have ctxt (s : ℝ≥0) : Continuous fun j => inner ℂ ((M.chambers j).GNS.plant w)
      ((M.chambers j).flow.E s ((M.chambers j).GNS.plant w)) := by
    have h (j) : inner ℂ ((M.chambers j).GNS.plant w) ((M.chambers j).flow.E s ((M.chambers j).GNS.plant w)) =
        (F.α.ensemble j).expect (Word.reflect w.val timeAxis ++ (travel w s).val) := by
      rw [← (M.chambers j).atBirth,(M.chambers j).GNS.measure]
      rfl
    simp_rw [h]
    exact continuous_raw_word _ (Word.twoSides w.property (travel w s).property)
  have cont (s : ℝ≥0) : Continuous fun j => oneCorrelation (M.chambers j) w s :=
    Complex.continuous_re.comp (ctxt s)
  have hint (s : ℝ≥0) : Integrable (fun j => oneCorrelation (M.chambers j) w s) μ :=
    (cont s).integrable_of_hasCompactSupport (HasCompactSupport.of_compactSpace _)
  have ident (s : ℝ≥0) : (∫ j,oneCorrelation (M.chambers j) w s ∂μ)=oneCorrelation F.α.room w s := by
    have h := averaged_gram M done w w s
    have hi := (ctxt s).integrable_of_hasCompactSupport (μ := μ) (HasCompactSupport.of_compactSpace _)
    unfold oneCorrelation
    rw [← h]
    exact integral_re hi
  have DC (n : ℕ) : Continuous (D n) := (cont _).sub (cont _)
  obtain ⟨K,hK⟩ := raw w
  have mean (n : ℕ) : (∫ j,D n j ∂μ)≤K*q^n := by
    change (∫ j, oneCorrelation (M.chambers j) w _-oneCorrelation (M.chambers j) w _ ∂μ)≤_
    rw [integral_sub (hint _) (hint _),ident,ident]
    exact hK n
  have ratio := YMPhaseSupport.every_ratio μ D DC
    (fun n => (DC n).integrable_of_hasCompactSupport (HasCompactSupport.of_compactSpace _))
    (fun n j => (native_moment (M.chambers j) w d t n).1)
    (fun n j => (native_moment (M.chambers j) w d t n).2) q K hq mean
  refine ⟨D 0 i,?_⟩
  intro n
  change D n i ≤ D 0 i*q^n
  induction n with
  | zero => simp
  | succ n ih =>
    calc
      D (n+1) i ≤ q*D n i := ratio n i
      _ ≤ q*(D 0 i*q^n) := mul_le_mul_of_nonneg_left ih hq
      _ = D 0 i*q^(n+1) := by ring

#print axioms undecorated_every_band
#print axioms YMPhaseSupport.all_of_zero
#print axioms YMPhaseSupport.persistent
#print axioms YMPhaseSupport.every_ratio
#print axioms continuous_raw_word
#print axioms averaged_gram
end YM.EveryPhase
