import NamedFamily

set_option autoImplicit false
noncomputable section
open Filter
open scoped Topology
namespace YangMills.ReviewG05b
open YangMills.Wilson

theorem shared_coarsest {g : GaugeGroup} (simple : g.IsSimple) (N i j : ℕ) :
    (periodRunOf simple).family.path.β N i 0 = (periodRunOf simple).family.path.β N j 0 := by
  let R := periodRunOf simple
  exact (R.makes.wilson.reaches N i).trans (R.makes.wilson.reaches N j).symm

/-- One request witnesses recurrence, the selected continuum limit, clustering and a
strictly positive lower spectral cutoff. -/
theorem joint_caller (g : GaugeGroup) (simple : g.IsSimple) (L : ℕ) (hL : 0 < L)
    (a : Fin 4)
    (h : ∃ᶠ i : ℕ in atTop, (wilsonFamily (periodRunOf simple).family).DyadicRow L i ∧
      ∃ᶠ N : ℕ in atTop, Real.exp (-(1/45:ℝ)) ≤ periodicPurity g.core
        ((wilsonFamily (periodRunOf simple).family).beta N i)
        (L*((wilsonFamily (periodRunOf simple).family).denominator N).val) a) :
    ∃ (free : Maxwell.Reference g) (run : Wilson.Construction g),
      run.Realizes free ∧ run.family = wilsonFamily (periodRunOf simple).family ∧
      ∃ (p : ℕ → ℕ) (hp : StrictMono p) (lattice : WilsonData free run.family)
        (values : PeriodPointTable run.family) (b : ℝ),
        (∀ k, run.family.DyadicRow L (p k) ∧ run.family.RecurrentShortSeedRow L (p k)) ∧
        FixedPointReturns run.family values ∧
        ContinuumLimit lattice values (p ∘ (run.refine p hp).indices) (run.refine p hp).hierarchy ∧
        SinglePhase (run.refine p hp).hierarchy ∧
        ObservablePhases.DiagonalClustering lattice (run.refine p hp).hierarchy ∧
        0 < b ∧ GapAbove (run.refine p hp).hierarchy b := by
  obtain ⟨free, run, real, eq, pick⟩ := jointExistence_from_periodicPurity_named g simple
  obtain ⟨p, hp, rows, ⟨data, table, fixed, lim⟩, one, gap⟩ :=
    pick L hL a (by rw [eq]; exact h)
  let b : ℝ := -Real.log (44/45:ℝ) / (2 * (L:ℝ))
  have hl : 0 < (L:ℝ) := by exact_mod_cast hL
  have hlog : Real.log (44/45:ℝ) < 0 := Real.log_neg (by norm_num) (by norm_num)
  have pos : 0 < b := div_pos (neg_pos.mpr hlog) (by positivity)
  have value : -(L:ℝ) * b = Real.log (44/45:ℝ) / 2 := by
    dsimp [b]; field_simp
  have thresh : (44/45:ℝ) < Real.exp (-(L:ℝ) * b) := by
    rw [← Real.exp_log (x := (44/45:ℝ)) (by norm_num)] at ⊢
    apply Real.exp_lt_exp.mpr
    rw [value]; linarith
  exact ⟨free, run, real, eq, p, hp, data, table, b, rows, fixed, lim, one,
    (ObservablePhases.diagonal_clustering_iff_singlePhase data _ lim.reconstruction
      lim.phaseCorrelations).2 one, pos, gap b thresh⟩

#print axioms shared_coarsest
#print axioms joint_caller
end YangMills.ReviewG05b
