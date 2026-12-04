import YangMills.LatticeSections
import YangMills.Existence
import YangMills.WilsonProof.TreeUniform
import Solution.OPECoefficients
import MaxwellBridge
import WardBridge
import TraceBridge
import YM.Independent.Core
import YM.Independent.ConstructionRun
import Solution.PhaseReconstruction
import Solution.PhaseObservable
import Solution.AllRadiiBridge
import Solution.PointReturns
import Solution.Research.IssuedRuns.CutoffTrajectory
import Solution.Research.IssuedBridge.FieldQuotient
import PublicBand
import SeedForms

/-!
# The November existence theorem with a conditional band clause

`YangMills.jointExistence` of the November 4 source asserts `∃ free run, run.Realizes free`.
`realizes_with_band` below is the assembly of that proof (`Comparators/Existence/Solution.lean`,
76 lines) for an arbitrary funded Wilson run, with one change: the statement proved for every
requested sequence of volumes carries, besides the continuum limit, the conclusion of
`public_phase_band_from_rectangles` for the record `Spec.Final` from which the limit is built.
The fields of the continuum limit are those of the original proof. The additional clause is
conditional on the rectangle premise, respectively on the short-side seed; neither is proved here.

The three theorems `jointExistence_band_from_*` apply the assembly to `fundedRun` at penalty 1,
the run of the original proof.

Attribution. The import list and the proof body of `realizes_with_band` are adapted from
`lean/Comparators/Existence/Solution.lean` of the repository `yang-mills-group/OpenAI-YM-20261104`
at revision `c1bb5a5566b2bad9d593980d470439f815895317`, released under the Apache License 2.0 (see
`LICENSE` and `NOTICE` there). Changes made here: the run, its campaign, its pillars and the proof
that it is funded are hypotheses instead of being obtained from `constructionRun`; the statement
of the theorem and of the auxiliary `each`; the last three components of the anonymous constructor
that closes `each`, with the lines that prove the third; the final `refine` and the two bullets
that close the theorem. Everything else in this file is new.
-/
set_option autoImplicit false
set_option maxRecDepth 4096
set_option maxHeartbeats 1600000

noncomputable section
open Filter
open scoped Topology

open YangMills YangMills.Wilson YM.Spec YM.OPE.Orbits YM.Nonperturbative

namespace YangMills

/-- The public energy–momentum measure has no mass in the band `0 < E ≤ b`, for the Wightman
theory of the hierarchy and for the Wightman theory of every vacuum sector of one phase
reconstruction of it. -/
def BandEmpty {g : GaugeGroup} {C : WilsonFamily g} (T : Hierarchy C) (b : ℝ) : Prop :=
  T.theory.energyMomentum.projection {p : Spacetime | 0 < p timeAxis ∧ p timeAxis ≤ b} = 0 ∧
  ∃ P : Reconstruction.Phases T, ∀ i : T.Character,
    (P.phaseTheory i).2.energyMomentum.projection
      {p : Spacetime | 0 < p timeAxis ∧ p timeAxis ≤ b} = 0

/-- The assembly of the November existence proof for a funded Wilson run `R`, with the rectangle
premise attached. The premise refers to the lattice family of `R` and to an extraction order whose
volumes are those of the continuum limit. -/
theorem realizes_with_band {g : GaugeGroup} (simple : g.IsSimple)
    (R : YM.PhysicalNext.Repeat.Legato.Run g.core)
    (T : YM.PhysicalNext.Repeat.Legato.Campaign R)
    (W : YM.PhysicalNext.Repeat.Legato.Campaign.Pillars R T)
    (funded : YM.PhysicalNext.Repeat.Legato.R2I.Funded
      (YM.PhysicalNext.Repeat.Daisy.Charity.RG12.garment10 g.core) R T) :
    ∃ (free : Maxwell.Reference g) (run : Wilson.Construction g),
      run.Realizes free ∧ run.family = wilsonFamily R.family ∧
      ∀ (p : ℕ → ℕ) (increasing : StrictMono p), ∃ f : YM.Extraction.Order,
        f.per.choose = p ∘ (run.refine p increasing).indices ∧
        ∀ n : ℕ, YM.Extraction.Banks.RectanglesAtScale R.family f timeAxis n →
          ∀ b : ℝ, (44/45:ℝ) < Real.exp (-(n:ℝ)*b) →
            BandEmpty (run.refine p increasing).hierarchy b := by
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
            ∀ b : ℝ, (44/45:ℝ) < Real.exp (-(n:ℝ)*b) → BandEmpty V.hierarchy b := by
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
    intro n seed b hb
    unfold BandEmpty
    exact ⟨YM.EveryPhase.final_band_from_rectangles F n seed b hb,
      IssuedExistencePhase.VacuumReconstruction.phases F Q L reconstructed,
      fun i => YM.EveryPhase.public_phase_band_from_rectangles F Q L reconstructed i n seed b hb⟩
  let select (p : ℕ → ℕ) (hp : StrictMono p) := (each ⟨p, hp⟩).choose
  refine ⟨B, ⟨wilsonFamily R.family, select⟩, ?_, rfl, ?_⟩
  · exact ⟨IssuedRuns.CutoffTrajectory.realizes R.family R.makes simple B,
      D, points, fixed, fun p hp => (each ⟨p, hp⟩).choose_spec.1⟩
  · intro p hp
    exact (each ⟨p, hp⟩).choose_spec.2

/-- From the rectangle clause of `realizes_with_band` to the seed along the volumes of the
limit: dyadic periods and a seed that holds frequently in the volume, and then for all
sufficiently fine cutoffs, empty the band. -/
theorem band_of_seed_along {g : GaugeGroup} (C : YM.Family g.core)
    (choice : (p : ℕ → ℕ) → StrictMono p → VolumeChoice (wilsonFamily C))
    (band : ∀ (p : ℕ → ℕ) (increasing : StrictMono p), ∃ f : YM.Extraction.Order,
      f.per.choose = p ∘ (choice p increasing).indices ∧
      ∀ n : ℕ, YM.Extraction.Banks.RectanglesAtScale C f timeAxis n →
        ∀ b : ℝ, (44/45:ℝ) < Real.exp (-(n:ℝ)*b) → BandEmpty (choice p increasing).hierarchy b)
    (p : ℕ → ℕ) (increasing : StrictMono p) {L : ℕ} (hL : 0 < L)
    (shape : YM.GraphWilson.DyadicAlong C (p ∘ (choice p increasing).indices) L)
    (seed : YM.GraphWilson.SeedAlong C (p ∘ (choice p increasing).indices) L)
    (b : ℝ) (hb : (44/45:ℝ) < Real.exp (-(L:ℝ)*b)) :
    BandEmpty (choice p increasing).hierarchy b := by
  obtain ⟨f, hf, rect⟩ := band p increasing
  exact rect L (YM.GraphWilson.rectangles_from_seed C f timeAxis hL
    (shape.periods hf) (seed.seed hf)) b hb

/-- The lattice family on which the November existence proof is built. -/
def existenceFamily {g : GaugeGroup} (simple : g.IsSimple) : YM.Family g.core :=
  (YM.Independent.fundedRun (GaugeGroup.coreSimple simple) (zero_lt_one' ℝ)).family

/-- The existence theorem with the rectangle premise, for the run of the original proof. -/
theorem jointExistence_band_from_rectangles (g : GaugeGroup) (simple : g.IsSimple) :
    ∃ (free : Maxwell.Reference g) (run : Wilson.Construction g),
      run.Realizes free ∧ run.family = wilsonFamily (existenceFamily simple) ∧
      ∀ (p : ℕ → ℕ) (increasing : StrictMono p), ∃ f : YM.Extraction.Order,
        f.per.choose = p ∘ (run.refine p increasing).indices ∧
        ∀ n : ℕ, YM.Extraction.Banks.RectanglesAtScale (existenceFamily simple) f timeAxis n →
          ∀ b : ℝ, (44/45:ℝ) < Real.exp (-(n:ℝ)*b) →
            BandEmpty (run.refine p increasing).hierarchy b := by
  obtain ⟨T, W, _, funded, _⟩ :=
    (YM.Independent.constructionRun (GaugeGroup.coreSimple simple) (zero_lt_one' ℝ)).choose_spec
  exact realizes_with_band simple
    (YM.Independent.fundedRun (GaugeGroup.coreSimple simple) (zero_lt_one' ℝ)) T W funded

/-- The existence theorem with the short-side seed, stated with the public lattice data of the
Wilson family. For every sequence of volumes `p`, let `v` be the volumes of the continuum limit
that the construction returns. If the periods along `v` are eventually `2·2^j·L` with `j → ∞`,
and if, frequently along `v` and then for all sufficiently fine cutoffs, the coupling is
nonnegative and the short-side cost at physical length `L` is at most `1/45` in every direction,
then the limit has no spectrum in `0 < E ≤ b` for every `b` with `44/45 < exp (-L b)`. -/
theorem jointExistence_band_from_seed (g : GaugeGroup) (simple : g.IsSimple) :
    ∃ (free : Maxwell.Reference g) (run : Wilson.Construction g),
      run.Realizes free ∧
      ∀ (p : ℕ → ℕ) (increasing : StrictMono p) (L : ℕ), 0 < L →
        (∃ j : ℕ → ℕ, Tendsto j atTop atTop ∧ ∀ᶠ k : ℕ in atTop,
          (run.family.period (p ((run.refine p increasing).indices k))).val = 2*2^(j k)*L) →
        (∃ᶠ k : ℕ in atTop, ∀ᶠ N : ℕ in atTop,
          0 ≤ run.family.beta N (p ((run.refine p increasing).indices k)) ∧
          ∀ a, YMFormal.shortCost
            (YM.GraphWilson.logBox g.core
              (run.family.beta N (p ((run.refine p increasing).indices k))))
            (L*(run.family.denominator N).val) a ≤ 1/45) →
        ∀ b : ℝ, (44/45:ℝ) < Real.exp (-(L:ℝ)*b) →
          BandEmpty (run.refine p increasing).hierarchy b := by
  obtain ⟨free, ⟨family, choice⟩, real, same, band⟩ := jointExistence_band_from_rectangles g simple
  dsimp only at same
  subst same
  refine ⟨free, ⟨_, choice⟩, real, ?_⟩
  intro p increasing L hL shape seed b hb
  exact band_of_seed_along (existenceFamily simple) choice band p increasing hL shape seed b hb

/-- The same theorem with premises on the requested volumes only. If every period along `p` is
`2·2^j·L`, and if for all large volumes of `p` and all fine cutoffs the short-side cost at physical
length `L` is at most `1/45`, then every continuum limit that the construction returns for `p` has
no spectrum in `0 < E ≤ b`. -/
theorem jointExistence_band_from_uniform_seed (g : GaugeGroup) (simple : g.IsSimple) :
    ∃ (free : Maxwell.Reference g) (run : Wilson.Construction g),
      run.Realizes free ∧
      ∀ (p : ℕ → ℕ) (increasing : StrictMono p) (L : ℕ), 0 < L →
        (∀ k, ∃ j : ℕ, (run.family.period (p k)).val = 2*2^j*L) →
        (∀ᶠ k : ℕ in atTop, ∀ᶠ N : ℕ in atTop,
          0 ≤ run.family.beta N (p k) ∧
          ∀ a, YMFormal.shortCost
            (YM.GraphWilson.logBox g.core (run.family.beta N (p k)))
            (L*(run.family.denominator N).val) a ≤ 1/45) →
        ∀ b : ℝ, (44/45:ℝ) < Real.exp (-(L:ℝ)*b) →
          BandEmpty (run.refine p increasing).hierarchy b := by
  obtain ⟨free, ⟨family, choice⟩, real, same, band⟩ := jointExistence_band_from_rectangles g simple
  dsimp only at same
  subst same
  refine ⟨free, ⟨_, choice⟩, real, ?_⟩
  intro p increasing L hL shape seed b hb
  exact band_of_seed_along (existenceFamily simple) choice band p increasing hL
    (YM.GraphWilson.DyadicAlong.of_forall increasing shape (choice p increasing).increasing)
    (YM.GraphWilson.SeedAlong.of_eventually seed (choice p increasing).increasing) b hb

#print axioms realizes_with_band
#print axioms band_of_seed_along
#print axioms jointExistence_band_from_rectangles
#print axioms jointExistence_band_from_seed
#print axioms jointExistence_band_from_uniform_seed
end YangMills
end
