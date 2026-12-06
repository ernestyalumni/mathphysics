import PhaseExistence
import IsotropicBox

/-! A criterion on one pair of ordinary periodic Wilson integrals at each regulator. -/
set_option autoImplicit false
noncomputable section
namespace YangMills
open Filter YM YM.GraphWilson YMFormal

/-- Nonemptiness of each specified bare interval forces its lower endpoint to be nonnegative. -/
theorem Wilson.WilsonTrajectory.beta_nonnegative {g : GaugeGroup} {B : Maxwell.Reference g}
    {C : WilsonFamily g} (tr : Wilson.WilsonTrajectory B C) (N i : ℕ) : 0 ≤ C.beta N i := by
  obtain ⟨ref, _, _, bounds⟩ := tr.bare
  obtain ⟨lo, hi⟩ := bounds N i
  linarith

/-- Ratio of the cubic partition function to the square of its half-length periodic strip. -/
def periodicPurity (G : Gauge) (β : ℝ) (t : ℕ) (a : Fin 4) : ℝ :=
  realBox (natDims (fun _ => 2*t)) G β / (realBox (natDims (shortBox t a)) G β)^2

theorem periodicPurity_eq (G : Gauge) (β : ℝ) (t : ℕ) (a : Fin 4) :
    periodicPurity G β t a = Real.exp (-shortCost (logBox G β) t a) := by
  rw [shortCost_eq, neg_sub, Real.exp_sub]
  simp [periodicPurity, logBox, two_mul, Real.exp_add, Real.exp_log (realBox_pos _ G β), pow_two]

/-- At every regulator the one-axis ratio test is equivalent to the simultaneous four-axis bound. -/
theorem periodicPurity_iff (G : Gauge) (β : ℝ) (t : ℕ) (a : Fin 4) :
    Real.exp (-(1/45:ℝ)) ≤ periodicPurity G β t a ↔ ∀ d, shortCost (logBox G β) t d ≤ 1/45 := by
  rw [periodicPurity_eq, Real.exp_le_exp, neg_le_neg_iff]
  exact ⟨fun h d => (short_isotropic G β t d a).trans_le h, fun h => h a⟩

theorem recurrentRow_iff_periodicPurity {g : GaugeGroup} {B : Maxwell.Reference g}
    {C : WilsonFamily g} (tr : Wilson.WilsonTrajectory B C) (L i : ℕ) (a : Fin 4) :
    C.RecurrentShortSeedRow L i ↔ ∃ᶠ N : ℕ in atTop,
      Real.exp (-(1/45:ℝ)) ≤ periodicPurity g.core (C.beta N i) (L*(C.denominator N).val) a := by
  constructor
  · exact fun h => h.mono fun N good => (periodicPurity_iff _ _ _ a).2 good.2
  · exact fun h => h.mono fun N good => ⟨tr.beta_nonnegative N i, (periodicPurity_iff _ _ _ a).1 good⟩

/-- One periodic purity inequality at arbitrarily fine cutoffs in arbitrarily large compatible
volume rows suffices for a single gapped continuum hierarchy of the realized construction. -/
theorem jointExistence_from_periodicPurity (g : GaugeGroup) (simple : g.IsSimple) :
    ∃ (free : Maxwell.Reference g) (run : Wilson.Construction g),
      run.Realizes free ∧ ∀ (L : ℕ), 0 < L → ∀ a : Fin 4,
        (∃ᶠ i : ℕ in atTop, run.family.DyadicRow L i ∧ ∃ᶠ N : ℕ in atTop,
          Real.exp (-(1/45:ℝ)) ≤ periodicPurity g.core (run.family.beta N i)
            (L*(run.family.denominator N).val) a) →
        ∃ (p : ℕ → ℕ) (hp : StrictMono p),
          SinglePhase (run.refine p hp).hierarchy ∧
          ∀ b : ℝ, (44/45 : ℝ) < Real.exp (-(L:ℝ)*b) → GapAbove (run.refine p hp).hierarchy b := by
  obtain ⟨free, run, realized, select⟩ := jointExistence_singlePhase_and_gap_from_frequent_rows g simple
  refine ⟨free, run, realized, ?_⟩
  intro L hL a good
  obtain ⟨p, hp, _, phase, gap⟩ := select L hL (good.mono fun i row =>
    ⟨row.1, (recurrentRow_iff_periodicPurity realized.1 L i a).2 row.2⟩)
  exact ⟨p, hp, phase, gap⟩

#print axioms jointExistence_from_periodicPurity
#print axioms Wilson.WilsonTrajectory.beta_nonnegative
#print axioms periodicPurity_eq
#print axioms periodicPurity_iff
#print axioms recurrentRow_iff_periodicPurity
end YangMills
end
