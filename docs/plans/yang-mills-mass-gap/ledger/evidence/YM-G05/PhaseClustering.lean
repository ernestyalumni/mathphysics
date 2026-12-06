import PhaseLaw

/-! Factorization for two separated copies of one Wilson word detects the variance
of its phase reading in the public observable phase law. -/
set_option autoImplicit false
set_option format.width 240
noncomputable section
open Filter MeasureTheory
open scoped Topology ComplexConjugate
namespace YangMills.Wilson.ObservablePhases

private theorem constant_of_second_moment {X : Type*} [MetricSpace X] [CompactSpace X]
    [MeasurableSpace X] [BorelSpace X] (μ : Measure X) [IsProbabilityMeasure μ]
    [μ.IsOpenPosMeasure] {s : X → ℂ} (cont : Continuous s) (m : ℂ)
    (mean : (∫ x, s x ∂μ) = m) (moment : (∫ x, conj (s x) * s x ∂μ) = conj m * m) :
    ∀ x, s x = m := by
  have integ {h : X → ℂ} (hc : Continuous h) : Integrable h μ :=
    hc.integrable_of_hasCompactSupport (HasCompactSupport.of_compactSpace _)
  have subSq (z : ℂ) : (Complex.normSq (z-m) : ℂ) =
      (conj z*z - conj z*m) - conj m*z + conj m*m := by
    rw [Complex.normSq_eq_conj_mul_self, map_sub]
    ring
  have vanish : (∫ x, Complex.normSq (s x - m) ∂μ) = 0 := by
    apply Complex.ofReal_injective
    rw [← integral_complex_ofReal]
    simp_rw [subSq]
    rw [integral_add (integ (by fun_prop)) (integrable_const _),
      integral_sub (integ (by fun_prop)) (integ (by fun_prop)),
      integral_sub (integ (by fun_prop)) (integ (by fun_prop)),
      integral_mul_const, integral_const_mul, integral_conj, mean, moment]
    simp
  have hc : Continuous (fun x => Complex.normSq (s x - m)) := by fun_prop
  have ae := (integral_eq_zero_iff_of_nonneg (fun x => Complex.normSq_nonneg (s x-m))
    (hc.integrable_of_hasCompactSupport (HasCompactSupport.of_compactSpace _))).mp vanish
  have point := Measure.eq_of_ae_eq ae hc continuous_zero
  intro x
  exact sub_eq_zero.mp (Complex.normSq_eq_zero.mp (congrFun point x))

variable {g : GaugeGroup} {C : WilsonFamily g} {B : Maxwell.Reference g}

/-- The positions of a public separated word are a separated configuration of sites. -/
private theorem sites_separated (w : SeparatedWord C) :
    WithLp.toLp 2 (fun i : Fin w.val.length => (w.val.get i).1) ∈
      WilsonFamily.separated w.val.length := by
  change Function.Injective (fun i : Fin w.val.length => (w.val.get i).1)
  intro i j e
  have h := w.property.injective_get (a₁ := i.cast (by simp))
    (a₂ := j.cast (by simp)) (by simpa using e)
  exact Fin.ext (congrArg (fun k : Fin (w.val.map Prod.fst).length => k.val) h)

/-- The adjointed first word and the unadjointed second word are both copies of
the same test. Factorization is only required for this collection of trains. -/
def DiagonalClustering (D : WilsonData B C) (T : Hierarchy C) : Prop :=
  ∀ w : SeparatedWord C,
    Tendsto (fun n => read T none (train D (fun _ : Fin 2 => w) (fun j => decide (j = 0)) n))
      atTop (𝓝 (conj (read T none w.val) * read T none w.val))

theorem singlePhase_of_diagonal_clustering (D : WilsonData B C) (T : Hierarchy C)
    (rec : T.Reconstructed) (law : Law D T) (cluster : DiagonalClustering D T) :
    SinglePhase T := by
  letI := rec.normalized
  letI := rec.fullSupport
  have equal (w : SeparatedWord C) : ∀ x, signature T x w = read T none w.val := by
    have obs := law.trains 2 (fun _ => w) (fun j => decide (j = 0))
    have moment := tendsto_nhds_unique obs (cluster w)
    apply constant_of_second_moment T.phaseMeasure (s := fun x => signature T x w) (rec.characterContinuity _ _ (sites_separated w))
      (read T none w.val) (rec.mixture _ _ (sites_separated w))
    simpa [Fin.prod_univ_two] using moment
  letI : Subsingleton T.Character := ⟨fun i j => law.separates <|
    funext fun w => (equal w i).trans (equal w j).symm⟩
  exact ⟨inferInstance, dirac_of_single_phase T.phaseMeasure T.selected⟩

/-- Once the measure is concentrated at the selected character, the public mixture
and every phase give the same reading of each separated Wilson word. -/
theorem signature_eq_mixed (T : Hierarchy C) (rec : T.Reconstructed) (one : SinglePhase T)
    (w : SeparatedWord C) (x : T.Character) : signature T x w = read T none w.val := by
  letI := one.1
  have bary : (∫ y, signature T y w ∂T.phaseMeasure) = read T none w.val :=
    rec.mixture _ _ (sites_separated w)
  rw [one.2, integral_dirac] at bary
  exact (Subsingleton.elim x T.selected) ▸ bary

/-- The two-copy factorization characterization is internal to a single hierarchy. -/
theorem diagonal_clustering_iff_singlePhase (D : WilsonData B C) (T : Hierarchy C)
    (rec : T.Reconstructed) (law : Law D T) : DiagonalClustering D T ↔ SinglePhase T := by
  refine ⟨singlePhase_of_diagonal_clustering D T rec law, ?_⟩
  intro one w
  have obs := law.trains 2 (fun _ => w) (fun j => decide (j = 0))
  rw [one.2, integral_dirac] at obs
  simpa [Fin.prod_univ_two, signature_eq_mixed T rec one] using obs

#print axioms signature_eq_mixed
#print axioms diagonal_clustering_iff_singlePhase
#print axioms singlePhase_of_diagonal_clustering
end YangMills.Wilson.ObservablePhases
end
