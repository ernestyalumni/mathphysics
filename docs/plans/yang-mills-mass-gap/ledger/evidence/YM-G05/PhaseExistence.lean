import SeedCollapse
import GapForm

/-!
# A single-phase continuum limit from recurrent short-side bounds

The construction and its public continuum-limit fields in the middle of this proof
are adapted from YM-O10, `ExistenceBand.lean`, itself adapted from
`lean/Comparators/Existence/Solution.lean` in yang-mills-group/OpenAI-YM-20261104,
revision c1bb5a5566b2bad9d593980d470439f815895317 (Apache License 2.0, see
LICENSE and NOTICE in the source). The selection here retains phase collapse
and the gap together. The dyadic period selection is as in YM-O10.
-/
set_option autoImplicit false
set_option maxRecDepth 4096
set_option maxHeartbeats 1600000
noncomputable section
open Filter
open scoped Topology
open YangMills YangMills.Wilson YM.Spec YM.OPE.Orbits YM.Nonperturbative
namespace YangMills

/-- Good cutoff indices are unbounded within this physical volume row.
No common subsequence of cutoffs is required across volume rows. -/
def WilsonFamily.RecurrentShortSeedRow {g : GaugeGroup} (C : WilsonFamily g) (L i : ℕ) : Prop :=
  ∃ᶠ N : ℕ in atTop, 0 ≤ C.beta N i ∧
    ∀ a, YMFormal.shortCost (YM.GraphWilson.logBox g.core (C.beta N i))
      (L * (C.denominator N).val) a ≤ 1/45

theorem seed_of_recurrent_full_mesh_rows {g : GaugeGroup} (C : YM.Family g.core)
    (v : YM.Extraction.Sequence) {L : ℕ}
    (rows : ∃ᶠ k : ℕ in atTop, (wilsonFamily C).RecurrentShortSeedRow L (v k)) :
    YM.GraphWilson.SeedAtScale C ⟨.full, v⟩ L := by
  intro bad
  change ∀ᶠ i : ℕ × ℕ in Filter.map _ (atTop.curry atTop), _ at bad
  rw [Filter.eventually_map, Filter.eventually_curry_iff] at bad
  obtain ⟨k, good, absent⟩ := (rows.and_eventually bad).exists
  exact good absent

/-- The period has the shape used by the Wilson doubling argument at this length. -/
def WilsonFamily.DyadicRow {g : GaugeGroup} (C : WilsonFamily g) (L i : ℕ) : Prop :=
  ∃ j : ℕ, (C.period i).val = 2*2^j*L

/-- One construction works for every strictly increasing request of compatible volumes
whose sufficiently late rows each contain arbitrarily fine good cutoffs. The hierarchy is the refinement returned for that request. -/
theorem jointExistence_on_dyadic_requests (g : GaugeGroup) (simple : g.IsSimple) :
    ∃ (free : Maxwell.Reference g) (run : Wilson.Construction g),
      run.Realizes free ∧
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
  refine ⟨B, ⟨wilsonFamily R.family, select⟩, ?_, ⟨M, period⟩, ?_⟩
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

theorem jointExistence_singlePhase_and_gap_from_seed (g : GaugeGroup) (simple : g.IsSimple) :
    ∃ (free : Maxwell.Reference g) (run : Wilson.Construction g),
      run.Realizes free ∧
      ∀ L : ℕ, 0 < L → ∃ (K : ℕ) (p : ℕ → ℕ) (hp : StrictMono p),
        (∀ k, (run.family.period (p k)).val = 2*2^(K+k+1)*L) ∧
        ((∀ᶠ k : ℕ in atTop, ∀ᶠ N : ℕ in atTop,
          0 ≤ run.family.beta N (p k) ∧
          ∀ a, YMFormal.shortCost (YM.GraphWilson.logBox g.core (run.family.beta N (p k)))
            (L * (run.family.denominator N).val) a ≤ 1/45) →
          SinglePhase (run.refine p hp).hierarchy ∧
          ∀ b : ℝ, (44/45 : ℝ) < Real.exp (-(L:ℝ)*b) →
            GapAbove (run.refine p hp).hierarchy b) := by
  obtain ⟨free, run, real, ⟨M, period⟩, allRequests⟩ := jointExistence_on_dyadic_requests g simple
  refine ⟨free, run, real, ?_⟩
  intro L hL
  obtain ⟨K, p, hp, hper⟩ := PeriodSelection.dyadic_request M L hL
  have periods : ∀ k, (run.family.period (p k)).val = 2*2^(K+k+1)*L := by
    intro k
    rw [period, hper, pow_succ]
    ring
  exact ⟨K, p, hp, periods, fun seed => allRequests L hL p hp (fun k => ⟨K+k+1, periods k⟩)
    (seed.mono fun _ fine => fine.frequently)⟩

/-- For existence of a limit one may preselect an unbounded set of good rows.
Arbitrarily fine good cutoffs in each such row suffice because the public smeared
limit uses the full mesh sequence at fixed volume. -/
theorem jointExistence_singlePhase_and_gap_from_frequent_rows (g : GaugeGroup) (simple : g.IsSimple) :
    ∃ (free : Maxwell.Reference g) (run : Wilson.Construction g),
      run.Realizes free ∧ ∀ (L : ℕ), 0 < L →
        (∃ᶠ i : ℕ in atTop, run.family.DyadicRow L i ∧ run.family.RecurrentShortSeedRow L i) →
        ∃ (p : ℕ → ℕ) (hp : StrictMono p),
          (∀ k, run.family.DyadicRow L (p k) ∧ run.family.RecurrentShortSeedRow L (p k)) ∧
          SinglePhase (run.refine p hp).hierarchy ∧
          ∀ b : ℝ, (44/45 : ℝ) < Real.exp (-(L:ℝ)*b) → GapAbove (run.refine p hp).hierarchy b := by
  obtain ⟨free, run, real, _, allRequests⟩ := jointExistence_on_dyadic_requests g simple
  refine ⟨free, run, real, ?_⟩
  intro L hL good
  obtain ⟨p, hp, every⟩ := extraction_of_frequently_atTop good
  exact ⟨p, hp, every, allRequests L hL p hp (fun k => (every k).1)
    (.of_forall fun k => (every k).2)⟩

#print axioms seed_of_recurrent_full_mesh_rows
#print axioms jointExistence_on_dyadic_requests
#print axioms jointExistence_singlePhase_and_gap_from_seed
#print axioms jointExistence_singlePhase_and_gap_from_frequent_rows
end YangMills
end
