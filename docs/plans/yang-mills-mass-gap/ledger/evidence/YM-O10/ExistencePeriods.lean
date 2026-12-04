import ExistenceBand
import PeriodCompanion
import PeriodArithmetic

/-!
# Existence, the period formula, and the band clause with the seed as the only premise

`constructionRunPeriod` of the period companion selects a funded Wilson run exactly as
`constructionRun` of the November source does, and retains one more property of the selection:
the periods of its lattice family are `4(M+i+1)`. `realizes_with_band` applies to this run.
For every positive integer `L` the family therefore has volume indices `p k` with period
`2·2^(K+k+1)·L`, the period hypothesis of the band theorem is met along `p`, and the short-side
seed is the only premise that remains.

The existence statements below are about the run of the companion, not about `fundedRun`. Both
are choices from existence statements with the same proof; the public theorem asserts existence
only, and its own witness is not accessible from outside its proof.
-/
set_option autoImplicit false

noncomputable section
open Filter
open scoped Topology

open YangMills YangMills.Wilson

namespace YangMills

/-- The Wilson run of the period companion at penalty 1. -/
def periodRunOf {g : GaugeGroup} (simple : g.IsSimple) : YM.PhysicalNext.Repeat.Legato.Run g.core :=
  (YM.Independent.constructionRunPeriod (GaugeGroup.coreSimple simple) (zero_lt_one' ℝ)).choose

/-- Existence with the period formula of the public lattice family and the rectangle clause. -/
theorem jointExistence_periods_band_from_rectangles (g : GaugeGroup) (simple : g.IsSimple) :
    ∃ (free : Maxwell.Reference g) (run : Wilson.Construction g),
      run.Realizes free ∧
      (∃ M : ℕ, ∀ i, (run.family.period i).val = 4*(M+i+1)) ∧
      run.family = wilsonFamily (periodRunOf simple).family ∧
      ∀ (p : ℕ → ℕ) (increasing : StrictMono p), ∃ f : YM.Extraction.Order,
        f.per.choose = p ∘ (run.refine p increasing).indices ∧
        ∀ n : ℕ, YM.Extraction.Banks.RectanglesAtScale (periodRunOf simple).family f timeAxis n →
          ∀ b : ℝ, (44/45:ℝ) < Real.exp (-(n:ℝ)*b) →
            BandEmpty (run.refine p increasing).hierarchy b := by
  obtain ⟨T, W, shape, _, funded, _⟩ :=
    (YM.Independent.constructionRunPeriod (GaugeGroup.coreSimple simple) (zero_lt_one' ℝ)).choose_spec
  obtain ⟨free, run, real, same, band⟩ := realizes_with_band simple (periodRunOf simple) T W funded
  refine ⟨free, run, real, ?_, same, band⟩
  rw [same]
  exact shape

/-- Existence, and for every positive integer `L` a sequence of volumes with periods
`2·2^(K+k+1)·L` along which the seed is the only premise: if for all large `k` and then all
sufficiently fine cutoffs the coupling is nonnegative and the short-side cost at physical length
`L` is at most `1/45` in every direction, then the continuum limit that the construction returns
for these volumes has no spectrum in `0 < E ≤ b`, for every `b` with `44/45 < exp (-L b)`. -/
theorem jointExistence_gap_from_seed (g : GaugeGroup) (simple : g.IsSimple) :
    ∃ (free : Maxwell.Reference g) (run : Wilson.Construction g),
      run.Realizes free ∧
      ∀ L : ℕ, 0 < L → ∃ (K : ℕ) (p : ℕ → ℕ) (increasing : StrictMono p),
        (∀ k, (run.family.period (p k)).val = 2*2^(K+k+1)*L) ∧
        ((∀ᶠ k : ℕ in atTop, ∀ᶠ N : ℕ in atTop,
            0 ≤ run.family.beta N (p k) ∧
            ∀ a, YMFormal.shortCost
              (YM.GraphWilson.logBox g.core (run.family.beta N (p k)))
              (L*(run.family.denominator N).val) a ≤ 1/45) →
          ∀ b : ℝ, (44/45:ℝ) < Real.exp (-(L:ℝ)*b) →
            BandEmpty (run.refine p increasing).hierarchy b) := by
  obtain ⟨free, ⟨family, choice⟩, real, ⟨M, hM⟩, same, band⟩ :=
    jointExistence_periods_band_from_rectangles g simple
  dsimp only at same hM
  subst same
  refine ⟨free, ⟨_, choice⟩, real, ?_⟩
  intro L hL
  obtain ⟨K, p, increasing, hper⟩ := YangMills.PeriodSelection.dyadic_request M L hL
  have periods : ∀ k,
      ((wilsonFamily (periodRunOf simple).family).period (p k)).val = 2*2^(K+k+1)*L := by
    intro k
    rw [hM, hper, pow_succ]
    ring
  refine ⟨K, p, increasing, periods, ?_⟩
  intro seed b hb
  exact band_of_seed_along (periodRunOf simple).family choice band p increasing hL
    (YM.GraphWilson.DyadicAlong.of_forall increasing (fun k => ⟨K+k+1, periods k⟩)
      (choice p increasing).increasing)
    (YM.GraphWilson.SeedAlong.of_eventually seed (choice p increasing).increasing) b hb

/-- The same with a premise that does not mention the sequence of volumes: if the seed at
physical length `L` holds for all sufficiently large volumes and then all sufficiently fine
cutoffs, the construction has a continuum limit with no spectrum in `0 < E ≤ b` for every `b`
with `44/45 < exp (-L b)`, in the Wightman theory of the limit and of every vacuum sector. -/
theorem jointExistence_gap_from_eventual_seed (g : GaugeGroup) (simple : g.IsSimple) :
    ∃ (free : Maxwell.Reference g) (run : Wilson.Construction g),
      run.Realizes free ∧
      ∀ L : ℕ, 0 < L →
        (∀ᶠ i : ℕ in atTop, ∀ᶠ N : ℕ in atTop,
            0 ≤ run.family.beta N i ∧
            ∀ a, YMFormal.shortCost
              (YM.GraphWilson.logBox g.core (run.family.beta N i))
              (L*(run.family.denominator N).val) a ≤ 1/45) →
        ∃ (p : ℕ → ℕ) (increasing : StrictMono p),
          ∀ b : ℝ, (44/45:ℝ) < Real.exp (-(L:ℝ)*b) →
            BandEmpty (run.refine p increasing).hierarchy b := by
  obtain ⟨free, run, real, gap⟩ := jointExistence_gap_from_seed g simple
  refine ⟨free, run, real, fun L hL seed => ?_⟩
  obtain ⟨K, p, increasing, _, band⟩ := gap L hL
  exact ⟨p, increasing, band (increasing.tendsto_atTop.eventually seed)⟩

#print axioms jointExistence_periods_band_from_rectangles
#print axioms jointExistence_gap_from_seed
#print axioms jointExistence_gap_from_eventual_seed
end YangMills
end
