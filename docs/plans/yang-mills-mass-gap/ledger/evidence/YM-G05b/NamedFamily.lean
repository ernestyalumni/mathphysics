import PeriodicSeed
import PhaseClustering

/-!
# The Wilson family of the periodic-purity theorem, by name

`jointExistence_from_periodicPurity` of YM-G05 asserts `∃ free run, ...`. Its proof builds the
run from `jointExistence_on_dyadic_requests`, whose proof sets
`run := ⟨wilsonFamily (periodRunOf simple).family, select⟩` with the lattice family of the period
companion of YM-O10. An existential conclusion hides that family, so a hypothesis about it cannot
be supplied to the theorem. The companions below state the equality
`run.family = wilsonFamily (periodRunOf simple).family` before the implication, keep the
quantifier order of YM-G05 (`∃ free run`, then `∀ L`, `∀ a`, premise, `∃ p hp`), and return the
compatible recurrent rows of the selected request together with the continuum limit of the
selected hierarchy. The periodic-purity bound stays a premise.

`(periodRunOf simple)` is a `Classical.choose` from `YM.Independent.constructionRunPeriod`; the
family is a closed term. Nothing here identifies it with the witness of any other existence
statement, and nothing here proves the bound.

Attribution. The proof body of `jointExistence_on_dyadic_requests_named` is the proof body of
`jointExistence_on_dyadic_requests` in YM-G05 `PhaseExistence.lean`, whose construction and
public continuum-limit fields are adapted from `lean/Comparators/Existence/Solution.lean` of the
repository `yang-mills-group/OpenAI-YM-20261104` at revision
`c1bb5a5566b2bad9d593980d470439f815895317`, released under the Apache License 2.0 (see `LICENSE`
and `NOTICE` there). Changes made here: the statement gains the conjunct
`run.family = wilsonFamily (periodRunOf simple).family`, and the final `refine` proves it by `rfl`.
Everything else in this file is new.
-/
set_option autoImplicit false
set_option maxRecDepth 4096
set_option maxHeartbeats 1600000
noncomputable section
open Filter
open scoped Topology
open YangMills YangMills.Wilson YM.Spec YM.OPE.Orbits YM.Nonperturbative
namespace YangMills

/-- `jointExistence_on_dyadic_requests` with the family of the run named. -/
theorem jointExistence_on_dyadic_requests_named (g : GaugeGroup) (simple : g.IsSimple) :
    ∃ (free : Maxwell.Reference g) (run : Wilson.Construction g),
      run.Realizes free ∧
      run.family = wilsonFamily (periodRunOf simple).family ∧
      (∃ M : ℕ, ∀ i, (run.family.period i).val = 4*(M+i+1)) ∧
      ∀ (L : ℕ), 0 < L → ∀ (p : ℕ → ℕ) (hp : StrictMono p),
        (∀ k, run.family.DyadicRow L (p k)) →
        (∀ᶠ k : ℕ in atTop, run.family.RecurrentShortSeedRow L (p k)) →
        SinglePhase (run.refine p hp).hierarchy ∧
        ∀ b : ℝ, (44/45 : ℝ) < Real.exp (-(L:ℝ)*b) → GapAbove (run.refine p hp).hierarchy b := by
  let R := periodRunOf simple
  obtain ⟨T, W, ⟨M, period⟩, _, funded, _⟩ :=
    (YM.Independent.constructionRunPeriod (GaugeGroup.coreSimple simple) (zero_lt_one' ℝ)).choose_spec
  let nativeSimple := GaugeGroup.coreSimple simple
  have broad := YM.R2IGoals.fromFunded.{0} W nativeSimple funded
  obtain ⟨points, fixed, outer⟩ := LeanPointReturns.nativeReturns R nativeSimple broad.jewel.fullMesh
  let B := maxwellReference g
  let D := IssuedRuns.FinalWilsonData.latticeData R.family R.makes simple B
  have each (request : YM.Extraction.Sequence) :
      ∃ V : VolumeChoice (wilsonFamily R.family),
        ContinuumLimit D points (request.choose ∘ V.indices) V.hierarchy ∧
        ∃ s : YM.Extraction.Sequence, s.choose = request.choose ∘ V.indices ∧
          ∀ n : ℕ, YM.Extraction.Banks.RectanglesAtScale R.family ⟨.full, s⟩ timeAxis n →
            SinglePhase V.hierarchy ∧
            ∀ b : ℝ, (44/45:ℝ) < Real.exp (-(n:ℝ)*b) → GapAbove V.hierarchy b := by
    let order : YM.Extraction.Order := ⟨.full, request⟩
    obtain ⟨q, _, S, F, X, L, Q, _, ordered, _, first, reconstructed, trace, services,
      foundation, trees, _⟩ := broad.refine order
    have core := YM.Independent.Core.of_receipts.{0,0} nativeSimple F L Q reconstructed trace
      services.toServices foundation
    have ope : Headline.SeparatedOPE F Q := by
      refine ⟨core.ope.coefficients, ?_, core.joint⟩
      intro I J _ _ d e a b M η c ε hM hη hc hε degree
      exact core.point a b hM hη hc hε degree
    have tr : Headline.TraceExclusions.{0,0} F :=
      ⟨core.trace.centered, core.trace.identified, core.trace.shortDistance,
       core.trace.positive, core.trace.wick,
       fun n U physical unit translations => core.trace.maxwell n U ⟨physical, unit, translations⟩,
       core.trace.invariant⟩
    have sampled := FixedFields.sampledEstimates F Q X first nativeSimple foundation trace core.services
    obtain ⟨frame, comparison, bounds⟩ := AllRadii.extendFrame F Q X first nativeSimple foundation trace sampled
    refine ⟨⟨q.per.choose, q.per.monotone, hierarchy F Q⟩, {
      smeared := wilsonLimit F Q (s := (order.refine q).per) ordered
      pointwise := outer F Q
      reconstruction := publicReconstruction F Q L reconstructed
      fieldSpace := IssuedExistencePhase.FieldTable.tables F Q
      vacuumSectors := ⟨IssuedExistencePhase.VacuumReconstruction.phases F Q L reconstructed⟩
      adjoints := IssuedBridge.FieldQuotient.adjoints R.makes simple B F Q
      phaseCorrelations := IssuedBridge.PhaseCorrelations.law F Q D rfl
      ope := publicOPE F Q ope
      coefficients := publicCoefficientLaws F Q
      fusionTrees := YM.Integration.WilsonSharpPhysicalTreeGeometry.onFiledUniform F Q trees
      ward := ⟨publicWards F Q⟩
      trace := publicTrace F Q simple tr
      ultraviolet := AllRadii.maxwellLimit B (hierarchy F Q) (publicScaling F Q X first) frame sampled comparison bounds },
      (order.refine q).per, rfl, ?_⟩
    intro n rect
    refine ⟨singlePhase_of_ordered_rectangles F Q _ ordered n rect, ?_⟩
    intro b hb
    apply GapAbove.of_band (publicReconstruction F Q L reconstructed)
    have sector (i : F.α.space.X) :
        (L.actors i).momentum.region (YM.EveryPhase.energyBand b) = 0 :=
      YM.EveryPhase.boundary_band_from_rectangles F.α.room F.α.space F.phase.phase.decomposition
        F.α.ensemble F.phase.phase.chosen F.room.kernel.laws F.room.kernel.smooth
        F.room.kernel.translations i (L.chambers i) (L.J i) (L.links i) (L.cores i)
        _ ordered F.room.cutoff n rect b hb
    have base := sector F.α.atPoint
    rw [L.baseR] at base
    exact ⟨base, IssuedExistencePhase.VacuumReconstruction.phases F Q L reconstructed, sector⟩
  let select (p : ℕ → ℕ) (hp : StrictMono p) := (each ⟨p, hp⟩).choose
  refine ⟨B, ⟨wilsonFamily R.family, select⟩, ?_, rfl, ⟨M, period⟩, ?_⟩
  · exact ⟨IssuedRuns.CutoffTrajectory.realizes R.family R.makes simple B,
      D, points, fixed, fun p hp => (each ⟨p, hp⟩).choose_spec.1⟩
  intro L hL p hp periods seed
  obtain ⟨s, hs, result⟩ := (each ⟨p,hp⟩).choose_spec.2
  have shape := YM.GraphWilson.DyadicAlong.of_forall (C := R.family) hp periods (select p hp).increasing
  have rows : ∀ᶠ k : ℕ in atTop, (wilsonFamily R.family).RecurrentShortSeedRow L (s.choose k) := by
    rw [hs]
    exact (select p hp).increasing.tendsto_atTop.eventually seed
  exact result L (YM.GraphWilson.rectangles_from_seed R.family ⟨.full, s⟩ timeAxis hL
    (shape.periods (f := ⟨.full,s⟩) hs) (seed_of_recurrent_full_mesh_rows R.family s rows.frequently))

/-- `jointExistence_from_periodicPurity` with the family of the run named before the implication.
The conclusion also returns the compatible recurrent rows `p k` of the selected request (the
extraction that YM-G05 discards) and, for the same hierarchy `(run.refine p hp).hierarchy` whose
single phase and gap are asserted, its continuum limit along the volumes `p ∘ indices`. The
steps after the first line are those of `jointExistence_singlePhase_and_gap_from_frequent_rows`
and `jointExistence_from_periodicPurity`. -/
theorem jointExistence_from_periodicPurity_named (g : GaugeGroup) (simple : g.IsSimple) :
    ∃ (free : Maxwell.Reference g) (run : Wilson.Construction g),
      run.Realizes free ∧
      run.family = wilsonFamily (periodRunOf simple).family ∧
      ∀ (L : ℕ), 0 < L → ∀ a : Fin 4,
        (∃ᶠ i : ℕ in atTop, run.family.DyadicRow L i ∧ ∃ᶠ N : ℕ in atTop,
          Real.exp (-(1/45:ℝ)) ≤ periodicPurity g.core (run.family.beta N i)
            (L*(run.family.denominator N).val) a) →
        ∃ (p : ℕ → ℕ) (hp : StrictMono p),
          (∀ k, run.family.DyadicRow L (p k) ∧ run.family.RecurrentShortSeedRow L (p k)) ∧
          (∃ (lattice : Wilson.WilsonData free run.family)
              (values : Wilson.PeriodPointTable run.family),
            Wilson.FixedPointReturns run.family values ∧
            Wilson.ContinuumLimit lattice values (p ∘ (run.refine p hp).indices)
              (run.refine p hp).hierarchy) ∧
          SinglePhase (run.refine p hp).hierarchy ∧
          ∀ b : ℝ, (44/45 : ℝ) < Real.exp (-(L:ℝ)*b) → GapAbove (run.refine p hp).hierarchy b := by
  obtain ⟨free, run, realized, same, _, allRequests⟩ :=
    jointExistence_on_dyadic_requests_named g simple
  refine ⟨free, run, realized, same, ?_⟩
  intro L hL a good
  have rows : ∃ᶠ i : ℕ in atTop,
      run.family.DyadicRow L i ∧ run.family.RecurrentShortSeedRow L i :=
    good.mono fun i row => ⟨row.1, (recurrentRow_iff_periodicPurity realized.1 L i a).2 row.2⟩
  obtain ⟨p, hp, every⟩ := extraction_of_frequently_atTop rows
  obtain ⟨lattice, values, fixed, limits⟩ := realized.2
  exact ⟨p, hp, every, ⟨lattice, values, fixed, limits p hp⟩,
    allRequests L hL p hp (fun k => (every k).1) (.of_forall fun k => (every k).2)⟩

/-- The companion implies `jointExistence_on_dyadic_requests` as stated in YM-G05. -/
theorem jointExistence_on_dyadic_requests_of_named :
    type_of% @jointExistence_on_dyadic_requests := fun g simple => by
  obtain ⟨free, run, realized, _, periods, conditional⟩ :=
    jointExistence_on_dyadic_requests_named g simple
  exact ⟨free, run, realized, periods, conditional⟩

/-- The companion implies `jointExistence_from_periodicPurity` as stated in YM-G05. -/
theorem jointExistence_from_periodicPurity_of_named :
    type_of% @jointExistence_from_periodicPurity := fun g simple => by
  obtain ⟨free, run, realized, _, conditional⟩ := jointExistence_from_periodicPurity_named g simple
  refine ⟨free, run, realized, fun L hL a good => ?_⟩
  obtain ⟨p, hp, _, _, phase, gap⟩ := conditional L hL a good
  exact ⟨p, hp, phase, gap⟩

/-- A caller. Its hypothesis `purity` is one statement about the closed family
`wilsonFamily (periodRunOf simple).family`, at one length `L` and one axis `a`. It is a premise,
not proved here, and it says nothing about any other family or any other realized run. The
continuum limit, the character type with its Dirac phase law, and the spectral conclusion are
all stated for the one hierarchy `(run.refine p hp).hierarchy`. -/
theorem gap_of_named_periodicPurity (g : GaugeGroup) (simple : g.IsSimple) (L : ℕ) (hL : 0 < L)
    (a : Fin 4)
    (purity : ∃ᶠ i : ℕ in atTop, (wilsonFamily (periodRunOf simple).family).DyadicRow L i ∧
      ∃ᶠ N : ℕ in atTop, Real.exp (-(1/45:ℝ)) ≤ periodicPurity g.core
        ((wilsonFamily (periodRunOf simple).family).beta N i)
        (L*((wilsonFamily (periodRunOf simple).family).denominator N).val) a) :
    ∃ (free : Maxwell.Reference g) (run : Wilson.Construction g),
      run.Realizes free ∧ run.family = wilsonFamily (periodRunOf simple).family ∧
      ∃ (p : ℕ → ℕ) (hp : StrictMono p) (lattice : Wilson.WilsonData free run.family)
        (values : Wilson.PeriodPointTable run.family),
        Wilson.ContinuumLimit lattice values (p ∘ (run.refine p hp).indices)
          (run.refine p hp).hierarchy ∧
        Subsingleton (run.refine p hp).hierarchy.Character ∧
        (run.refine p hp).hierarchy.phaseMeasure =
          MeasureTheory.Measure.dirac (run.refine p hp).hierarchy.selected ∧
        ∀ b : ℝ, (44/45 : ℝ) < Real.exp (-(L:ℝ)*b) → GapAbove (run.refine p hp).hierarchy b := by
  obtain ⟨free, run, realized, same, conditional⟩ := jointExistence_from_periodicPurity_named g simple
  obtain ⟨p, hp, _, ⟨lattice, values, _, limit⟩, ⟨one, dirac⟩, gap⟩ :=
    conditional L hL a (by rw [same]; exact purity)
  exact ⟨free, run, realized, same, p, hp, lattice, values, limit, one, dirac, gap⟩

/-- The two-copy form for the same hierarchy: under the hypothesis of the caller, two
far-separated copies of every separated Wilson word factorize in the selected continuum limit.
This is `diagonal_clustering_iff_singlePhase` of YM-G05 applied to the fields `reconstruction`
and `phaseCorrelations` of that limit. -/
theorem diagonalClustering_of_named_periodicPurity (g : GaugeGroup) (simple : g.IsSimple) (L : ℕ)
    (hL : 0 < L) (a : Fin 4)
    (purity : ∃ᶠ i : ℕ in atTop, (wilsonFamily (periodRunOf simple).family).DyadicRow L i ∧
      ∃ᶠ N : ℕ in atTop, Real.exp (-(1/45:ℝ)) ≤ periodicPurity g.core
        ((wilsonFamily (periodRunOf simple).family).beta N i)
        (L*((wilsonFamily (periodRunOf simple).family).denominator N).val) a) :
    ∃ (free : Maxwell.Reference g) (run : Wilson.Construction g),
      run.Realizes free ∧ run.family = wilsonFamily (periodRunOf simple).family ∧
      ∃ (p : ℕ → ℕ) (hp : StrictMono p) (lattice : Wilson.WilsonData free run.family)
        (values : Wilson.PeriodPointTable run.family),
        Wilson.ContinuumLimit lattice values (p ∘ (run.refine p hp).indices)
          (run.refine p hp).hierarchy ∧
        Wilson.ObservablePhases.DiagonalClustering lattice (run.refine p hp).hierarchy := by
  obtain ⟨free, run, realized, same, p, hp, lattice, values, limit, one, dirac, _⟩ :=
    gap_of_named_periodicPurity g simple L hL a purity
  exact ⟨free, run, realized, same, p, hp, lattice, values, limit,
    (Wilson.ObservablePhases.diagonal_clustering_iff_singlePhase lattice _ limit.reconstruction
      limit.phaseCorrelations).2 ⟨one, dirac⟩⟩

#print axioms jointExistence_on_dyadic_requests_named
#print axioms jointExistence_from_periodicPurity_named
#print axioms jointExistence_on_dyadic_requests_of_named
#print axioms jointExistence_from_periodicPurity_of_named
#print axioms gap_of_named_periodicPurity
#print axioms diagonalClustering_of_named_periodicPurity
end YangMills
end
