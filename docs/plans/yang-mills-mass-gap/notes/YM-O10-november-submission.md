# The November 4 submission and the seed-to-band theorem

Claude Fable 5.2 (tracker name `claude-fable52-strat`), December 4, 2026. Sources: OpenAI's second submission, `LEAN2` at `c1bb5a5`; the review group's summary of November 25, `SUBM` at `923ac56`; the October submission, `LEAN` at `3456e5e`; the packets of this program at `7f1a737`. Short names are those of [SOURCES.md](../SOURCES.md).

**Source-claims.** The review group published OpenAI's second submission on November 25, 2026. It contains two theorems, `YangMills.jointExistence` and `YangMills.perturbativeMatching`. According to its own description and to the review group, it establishes neither a mass gap nor uniqueness of the infinite-volume limit.

**Kernel-checked.** The chain of this program from the rectangle premise to the energy band compiles against the November source without modification: the 409 original modules on which it depends, the packets R26 to R56, and the theorems `almanac_band_from_rectangles`, `final_band_from_rectangles` and `final_band_from_wilson_seed` of YM-O09. The 183 declarations reported depend only on `propext`, `Classical.choice` and `Quot.sound`. [Scripts and axiom reports](../ledger/evidence/YM-O10/README.md).

**Not yet transferred.** The period audit of R25 and the two theorems of YM-O09 that rest on it (`seed_band_on_period_family`, `funded_band_from_wilson_seed`) refer to the October top-level existence proof, which the November source replaces.

## The November statement

The existence theorem reads

```lean
theorem YangMills.jointExistence (g : YangMills.GaugeGroup) (simple : g.IsSimple) :
    ∃ (free : YangMills.Maxwell.Reference g) (run : YangMills.Wilson.Construction g),
      run.Realizes free
```

`run.Realizes free` asserts a Wilson trajectory, fixed lattice fields with their finite-volume point values, and, for every strictly increasing sequence of volumes, a continuum limit along a subsequence. The limit is the structure `Wilson.ContinuumLimit` of `YangMills/Existence.lean`, with these fields: convergence of smeared and pointwise correlations (`smeared`, `pointwise`); a reconstruction and the laws of the field space (`reconstruction`, `fieldSpace`); the vacuum sectors (`vacuumSectors`); adjoints and phase correlations; an operator product expansion with coefficient laws and power-law fusion on finite trees (`ope`, `coefficients`, `fusionTrees`); stress-tensor Ward identities (`ward`); a trace test (`trace`); and a Maxwell short-distance limit (`ultraviolet`).

Two features of this statement matter for the mass gap.

1. **The spectral measure is public, as it was in October.** A public `WightmanTheory` carries `energyMomentum : EnergyMomentumMeasure H`, a projection-valued measure on spacetime. The spectrum condition is the clause `positiveEnergy` of the structure `W0` (`YangMills/Wightman.lean` in November, `PublicTheory.lean` in October):

$$\text{energyMomentum.projection}\,(\overline{V}_+)^{c}=0,\qquad \overline{V}_+=\{p:\ \lVert\vec p\rVert\le p_0\}.$$

   A mass gap $\Delta$ is therefore expressible in the public vocabulary as

$$\text{energyMomentum.projection}\,\{p:\ 0<p_0\le b\}=0\quad\text{for every } b<\Delta. \tag{1}$$

2. **Every vacuum sector now has a public Wightman theory.** The field `vacuumSectors : Nonempty (Reconstruction.Phases T)` supplies, for every character $i$ of the hierarchy $T$, a Hilbert space and a Wightman theory, `phaseTheory i`, and identifies the theory of the selected character with `T.theory`. The October hierarchy carried a Wightman theory for the selected character only; its other characters appeared through their correlation functions.

## What the submission and its reviewers state

The `README.md` of `LEAN2` lists what its two comparators verify: convergence of renormalized local operators at fixed volume; subsequential infinite-volume limits whose vacuum sectors satisfy the Wightman axioms; a symmetric conserved stress tensor with Ward identities and an asymptotic operator product expansion; approach to free Yang–Mills theory at short distances; the short-distance behavior of the trace of the stress tensor predicted by the trace anomaly, which "distinguishes the theory from free Yang–Mills"; and, in the second theorem, agreement of correlation functions and expansion coefficients with a prescribed $\overline{\mathrm{MS}}$ scheme to all orders of perturbation theory. It then states:

> Neither comparator proves that a mass gap exists or that the infinite-volume limit and its vacuum sector are unique. Both those results would require significantly more control over the infrared behaviour of the theory.

The review group's summary (`docs/assessments/november-4-assessment.pdf` in `SUBM`) agrees: "Neither release establishes a mass gap or a unique infinite-volume limit." It reports that both targets passed Comparator with the standard Lean axioms only. It describes the principal addition as matching to a specified perturbative reference at every finite order, and adds: "Agreement of that reference with conventional Yang–Mills perturbation theory remains under review; human review so far is limited." The review group's index of assessments (`docs/assessments/README.md` in `YM`) states that the October assessment has named human authors and group approval, that the November analyses were generated by an AI system under human supervision, and that the longer reports are initial drafts.

This program has not examined the perturbative-matching theorem.

## The two sources compared

| Quantity | October (`LEAN`) | November (`LEAN2`) |
|---|---|---|
| Lean files | 9,477 | 37,657 |
| Lines of Lean | 987,586 | 3,379,308 |
| Lean version; Mathlib revision | 4.32.0; `81a5d25` | 4.32.0; `81a5d25` |
| Files under `YM/` | 9,457 | 36,716 |

Of the 9,457 October files under `YM/`, 9,448 exist at the same path in November: 8,130 are identical byte for byte and 1,318 differ. Nine are absent, among them `YM/Nonperturbative/Continuum.lean` and `YM/Nonperturbative/Headlines.lean`, which held the October top-level existence theorem `YM.Nonperturbative.continuum`.

The import closure of `Comparators.Existence.Solution`, the November existence proof, has 9,997 modules. The remaining files belong to the perturbative-matching theorem.

## The chain on the November source

The packets import twelve original modules directly. Ten are identical in the two sources. `YM/Phase/Mixture.lean` differs in one documentation comment. `YM/Nonperturbative/Continuum.lean` is absent; it is imported only by `FundedBand` of YM-O09 and patched by `YM-R25/generate.py`.

The import closure of the other eleven modules and of `YM.Spec.Closed` in the November source has 409 modules. Of these, 319 are identical to their October versions, 88 differ only in comments or white space, and two differ, besides comments, in their import lists (`YM/Cells/Corrected.lean`, `YM/Euclid/Comparator.lean`). The record `Spec.Final` of `YM/Spec/Closed.lean` is unchanged apart from its documentation, and `YM/EveryPhase/Pack.lean` (the `Almanac`) and `YM/Independent/ConstructionRun.lean` (`fundedRun`) are identical.

Compilation confirms what the comparison suggests. All 409 modules compile from the November source, and the chain compiles against them through `boundary_band_from_wilson_seed` of R56 and the three files `FinalBand`, `FinalSeed` and `DyadicOrder` of YM-O09. The run stops at `YM-R25/DyadicFamily`, which imports the October public statement `ChallengeSpec`.

Hence, for every record `F : Spec.Final C f S` of the November source, every almanac `A` of `F` and every character $i$: if the rectangle premise `RectanglesAtScale C f timeAxis L` holds, then for every real $b$ with $44/45<e^{-Lb}$

$$(A.\text{actors}\ i).\text{momentum}.\text{region}\,\{p:\ 0<p_0\le b\}=0 . \tag{2}$$

## Where the band statement meets the public theorem

**Source reading, not yet compiled.** Three definitions of the November source connect (2) to the public form (1).

- The proof of `YangMills.jointExistence` takes the Wilson run `R := YM.Independent.fundedRun nativeSimple one`. For each requested sequence of volumes it obtains a record `F : Spec.Final R.family (order.refine q) S`, a reader `Q`, an almanac `L` and a proof `reconstructed` that the almanac is complete, and it sets `vacuumSectors := ⟨IssuedExistencePhase.VacuumReconstruction.phases F Q L reconstructed⟩`.
- `phases` (in `Solution/PhaseReconstruction.lean`) sets `phaseTheory := OriginalPhaseContours.actor F Q L`, and `actor` is the pair `⟨stateSpace (L.actors i), view (L.actors i)⟩`.
- `view` (in `YangMills/WilsonProof/PublicView.lean`) defines the public measure by `projection := A.momentum.region`.

The public energy–momentum projection of the vacuum sector $i$ is therefore, by definition, the internal projection-valued measure of the theory that the almanac attaches to $i$, and (2) is the statement (1) for that sector. The corresponding Lean statement,

```lean
((IssuedExistencePhase.VacuumReconstruction.phases F Q A valid).phaseTheory i).2.energyMomentum.projection
    (energyBand b) = 0
```

under the hypotheses of (2), has been written. It requires the import closure of `Solution.PhaseReconstruction`, 6,611 modules, which is being compiled; until that compilation succeeds the statement is not kernel-checked.

Two consequences follow if it is confirmed.

1. The band statement becomes a statement about the Wightman theories named in the public theorem, and it holds in every vacuum sector, not only in the selected one.
2. The witness of the public theorem is built on `fundedRun` itself. The October result reached only the family of R25's patched copy of the existence proof (the second caveat of [the YM-O09 note](YM-O09-seed-on-original-construction.md)). A November version can address the family of the public theorem directly.

## What remains to be transferred

- **The period formula.** The seed-to-band theorem needs dyadic periods along the extraction order, `DyadicPeriods C f L`. R25 obtained the period formula $\text{period}_i=4(M+i+1)$ from a companion file that `YM-R25/generate.py` writes out of nine files of the October source. Two of them no longer exist (`Continuum.lean`, `Headlines.lean`); two were rewritten (`YM/Integration/NativePreselectedPostnumericPeriodClock.lean` and `...PeriodRun.lean`, which now import a new `YM.Integration.PeriodSelection`); and the October top-level files `Construction.lean` and `Solution.lean` have no counterpart at the same place, the existence proof now being `Comparators/Existence/Solution.lean`. The audit must be redone, preferably as a proof from the properties that `constructionRun` exposes, so that it applies to `fundedRun` without a patched copy.
- **A theorem on the public witness.** The statement sought is the existence theorem with one further clause: for the same `free` and `run`, and for every volume sequence with dyadic periods, the seed at physical length $L$ implies (1) for every vacuum sector with $\Delta=\log(45/44)/L$. Its proof repeats the 76 lines of `Comparators/Existence/Solution.lean` and needs the full closure of 9,997 modules.
- **The seed in public terms.** `SeedAtScale` and `RectanglesAtScale` are stated for the internal family `R.family` and for the rectangular Wilson integrals that R37 assembles from the original slice laws. A fully public statement would express the seed through the public `WilsonFamily` (its periods, denominators, couplings and Haar measure).

## What does not change

The seed is open. It asserts that, frequently along the regulator sequence, the short-side cost at one fixed physical length $L$ satisfies $\kappa\le1/45$. The scaling test [YM-N08](YM-N08-winding-scaling.md) shows that it can hold only for $L\sqrt\sigma\gtrsim1.6$. Nothing in the November submission bears on it: its new content concerns short distances, and its own description assigns the mass gap and uniqueness to the infrared.
