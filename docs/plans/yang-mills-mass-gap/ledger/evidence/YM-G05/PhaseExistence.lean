import SeedCollapse
import GapForm

/-!
# A single-phase continuum limit under the eventual seed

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
        ∃ f : YM.Extraction.Order, f.per.choose = request.choose ∘ V.indices ∧
          ∀ n : ℕ, YM.Extraction.Banks.RectanglesAtScale R.family f timeAxis n →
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
      order.refine q, rfl, ?_⟩
    intro n rect
    refine ⟨singlePhase_of_rectangles F Q n rect, ?_⟩
    intro b hb
    apply GapAbove.of_band (publicReconstruction F Q L reconstructed)
    unfold BandEmpty
    exact ⟨YM.EveryPhase.final_band_from_rectangles F n rect b hb,
      IssuedExistencePhase.VacuumReconstruction.phases F Q L reconstructed,
      fun i => YM.EveryPhase.public_phase_band_from_rectangles F Q L reconstructed i n rect b hb⟩
  let select (p : ℕ → ℕ) (hp : StrictMono p) := (each ⟨p, hp⟩).choose
  refine ⟨B, ⟨wilsonFamily R.family, select⟩, ?_, ?_⟩
  · exact ⟨IssuedRuns.CutoffTrajectory.realizes R.family R.makes simple B,
      D, points, fixed, fun p hp => (each ⟨p, hp⟩).choose_spec.1⟩
  intro L hL
  obtain ⟨K, p, hp, hper⟩ := PeriodSelection.dyadic_request M L hL
  have periods : ∀ k, ((wilsonFamily R.family).period (p k)).val = 2*2^(K+k+1)*L := by
    intro k
    rw [show ((wilsonFamily R.family).period (p k)).val = 4*(M+p k+1) from period _, hper, pow_succ]
    ring
  refine ⟨K, p, hp, periods, ?_⟩
  intro seed
  obtain ⟨f, hf, result⟩ := (each ⟨p,hp⟩).choose_spec.2
  have shape := YM.GraphWilson.DyadicAlong.of_forall (C := R.family) hp
    (fun k => ⟨K+k+1, periods k⟩) (select p hp).increasing
  have along := YM.GraphWilson.SeedAlong.of_eventually (C := R.family) (L := L) seed (select p hp).increasing
  exact result L (YM.GraphWilson.rectangles_from_seed R.family f timeAxis hL (shape.periods hf) (along.seed hf))

#print axioms jointExistence_singlePhase_and_gap_from_seed
end YangMills
end
