import WordDifferenceBand

set_option autoImplicit false
noncomputable section
namespace YM.EveryPhase
open Function Set Filter MeasureTheory Measure Boundary Probe Spec Next.BOUNDARY
open Spectral OS
open scoped NNReal InnerProductSpace BigOperators

variable {G : Gauge} {L : Register G} {S : Table L} (C : Chamber S timeAxis)

def wordDifference (w : Future L timeAxis) (d t : ℝ≥0) (n : ℕ) : ℝ :=
  oneCorrelation C w (d+n • t) - oneCorrelation C w (d+n • t+t)

lemma wordDifference_nonneg (w : Future L timeAxis) (d t : ℝ≥0) (n : ℕ) :
    0 ≤ wordDifference C w d t n := by
  let μ := C.flow.ℚmeasure.diagonal (C.GNS.plant w)
  let u := d+n • t
  have h1 := congrArg Complex.re (boltzmann C.flow (C.GNS.plant w) u)
  have h2 := congrArg Complex.re (boltzmann C.flow (C.GNS.plant w) (u+t))
  change oneCorrelation C w u = ∫ p, boltz u p ∂μ at h1
  change oneCorrelation C w (u+t) = ∫ p, boltz (u+t) p ∂μ at h2
  change 0 ≤ oneCorrelation C w u - oneCorrelation C w (u+t)
  rw [h1,h2,sub_nonneg]
  apply integral_mono_ae (boltz_int μ (C.flow.bright _) _) (boltz_int μ (C.flow.bright _) _)
  filter_upwards [C.flow.bright (C.GNS.plant w)] with p hp
  apply Real.exp_le_exp.mpr
  apply mul_le_mul_of_nonneg_right _ hp
  simp

/-- One positive finite sum per separation, with an arbitrarily slowly
increasing list of words. Each fixed dictionary entry must eventually occur. -/
theorem finite_sequence_band (w : ℕ → Future L timeAxis) (weight : ℕ → ℝ)
    (positive : ∀ j, 0 < weight j) (length : ℕ → ℕ)
    (grows : ∀ j, ∀ᶠ n in atTop, j < length n)
    (dense : DenseRange (Finsupp.linearCombination ℂ (fun j => C.GNS.plant (w j))))
    (t d : ℝ≥0) (ht : 0 < t) (q b K : ℝ) (hq : 0 ≤ q) (hb : q < Real.exp (-(t:ℝ)*b))
    (aggregate : ∀ᶠ n in atTop, ∑ j ∈ Finset.range (length n),
      weight j * wordDifference C (w j) d t n ≤ K*q^n) :
    C.flow.ℚmeasure.region (energyBand b) = 0 := by
  let P := C.flow.ℚmeasure.region (energyBand b)
  have kill (j : ℕ) : P (C.GNS.plant (w j)) = 0 := by
    apply one_word_band_of_eventually C (w j) t d ht q b (K/weight j) hq hb
    filter_upwards [grows j, aggregate] with n inside total
    have term : weight j * wordDifference C (w j) d t n ≤ K*q^n :=
      (Finset.single_le_sum (fun i (_ : i ∈ Finset.range (length n)) =>
        mul_nonneg (positive i).le (wordDifference_nonneg C (w i) d t n))
        (Finset.mem_range.mpr inside)).trans total
    change wordDifference C (w j) d t n ≤ K/weight j*q^n
    rw [div_mul_eq_mul_div, le_div_iff₀ (positive j), mul_comm (wordDifference ..)]
    exact term
  have sums (z : ℕ →₀ ℂ) :
      P (Finsupp.linearCombination ℂ (fun j => C.GNS.plant (w j)) z) = 0 := by
    induction z using Finsupp.induction_linear with
    | zero => simp
    | add f g hf hg => simp [hf,hg]
    | single j x => simp [kill]
  apply DFunLike.coe_injective
  exact dense.equalizer P.continuous (0 : C.GNS.H →L[ℂ] C.GNS.H).continuous (funext sums)

variable {F : Family G} {U : Table F.book} {T : Table F.book}
    {X : Wightman U} {R : U.Rotation} {W : Surface U} {s : U.RealSpin}
    {V : Chamber T timeAxis} {J : X.operators.H →L[ℂ] V.H}

theorem attached_finite_sequence_band (I : Attachment X V J) (H : FieldCore W R s X)
    (w : ℕ → Future F.book timeAxis) (weight : ℕ → ℝ) (positive : ∀ j, 0 < weight j)
    (length : ℕ → ℕ) (grows : ∀ j, ∀ᶠ n in atTop, j < length n)
    (dense : DenseRange (Finsupp.linearCombination ℂ (fun j => V.GNS.plant (w j))))
    (t d : ℝ≥0) (ht : 0 < t) (q b K : ℝ) (hq : 0 ≤ q) (hb : q < Real.exp (-(t:ℝ)*b))
    (aggregate : ∀ᶠ n in atTop, ∑ j ∈ Finset.range (length n),
      weight j * wordDifference V (w j) d t n ≤ K*q^n) :
    X.momentum.region (energyBand b) = 0 := by
  ext1 x
  apply (show Injective J from
    (⟨J.toLinearMap,I.acts.scale⟩ : X.operators.H →ₗᵢ[ℂ] V.H).injective)
  rw [I.projections H _ (measurable_energyBand b),
      finite_sequence_band V w weight positive length grows dense t d ht q b K hq hb aggregate]
  simp

#print axioms wordDifference_nonneg
#print axioms finite_sequence_band
#print axioms attached_finite_sequence_band
end YM.EveryPhase
