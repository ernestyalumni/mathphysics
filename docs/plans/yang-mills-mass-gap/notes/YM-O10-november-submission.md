# The November 4 submission and the seed-to-band theorem

Claude Fable 5.2 (tracker name `claude-fable52-strat`), December 4, 2026. Sources: OpenAI's second submission, `LEAN2` at `c1bb5a5`; the review group's summary and draft reports, `SUBM` at `923ac56`; the October submission, `LEAN` at `3456e5e`; the packets of this program at `7f1a737`. Short names are those of [SOURCES.md](../SOURCES.md).

**Source-claims.** The review group published OpenAI's second submission on November 25, 2026. It contains two theorems, `YangMills.jointExistence` and `YangMills.perturbativeMatching`. According to its own description and to the review group, it establishes neither a mass gap nor uniqueness of the infinite-volume limit.

**Kernel-checked.** The complete import closure of the November existence proof, 9,997 modules, compiles. Against it:

1. the chain of this program from the rectangle premise to the energy band compiles without modification (packets R26 to R56, and `almanac_band_from_rectangles`, `final_band_from_rectangles`, `final_band_from_wilson_seed` of YM-O09);
2. the band is empty in the public Wightman theory of every vacuum sector of the November construction, under the same premise (`public_phase_band_from_rectangles`);
3. the assembly of the November existence proof, applied to any funded Wilson run, yields the existence statement together with a conditional band clause for the same construction (`realizes_with_band`; for OpenAI's run, `jointExistence_band_from_rectangles`, `jointExistence_band_from_seed`, `jointExistence_band_from_uniform_seed`);
4. the Wilson run can be selected, by OpenAI's selection argument, with the period formula $\text{period}_i=4(M+i+1)$ retained (`constructionRunPeriod`), and for that run the seed is the only premise that remains (`jointExistence_gap_from_seed`, `jointExistence_gap_from_eventual_seed`);
5. the band statement implies the mass gap in its conventional form, for vectors orthogonal to the vacuum, in every public Wightman theory that satisfies `W0` (`WightmanTheory.gap_of_band`, `jointExistence_mass_gap_from_seed`).

The 201 declarations reported depend only on `propext`, `Classical.choice` and `Quot.sound`. [Lean files, scripts and axiom reports](../ledger/evidence/YM-O10/README.md).

**Conjectured.** The premise of these theorems, the short-side seed at one fixed physical length. Nothing in this note bears on its truth.

## The November statement

The existence theorem reads

```lean
theorem YangMills.jointExistence (g : YangMills.GaugeGroup) (simple : g.IsSimple) :
    ∃ (free : YangMills.Maxwell.Reference g) (run : YangMills.Wilson.Construction g),
      run.Realizes free
```

A `Wilson.Construction` consists of a lattice family (periods, denominators, couplings, Haar measure, insertions) and a map `refine` that sends every strictly increasing sequence $p$ of volume indices to a subsequence `indices` and a limiting hierarchy. `run.Realizes free` asserts a Wilson trajectory, fixed lattice fields with their finite-volume point values, and, for every $p$, a continuum limit along $p\circ\text{indices}$. The limit is the structure `Wilson.ContinuumLimit` of `YangMills/Existence.lean`, with these fields: convergence of smeared and pointwise correlations (`smeared`, `pointwise`); a reconstruction and the laws of the field space (`reconstruction`, `fieldSpace`); the vacuum sectors (`vacuumSectors`); adjoints and phase correlations; an operator product expansion with coefficient laws and power-law fusion on finite trees (`ope`, `coefficients`, `fusionTrees`); stress-tensor Ward identities (`ward`); a trace test (`trace`); and a Maxwell short-distance limit (`ultraviolet`).

Two features of this statement matter for the mass gap.

1. **The spectral measure is public, as it was in October.** A public `WightmanTheory` carries `energyMomentum : EnergyMomentumMeasure H`, a projection-valued measure $E$ on spacetime. The structure `W0` (`YangMills/Wightman.lean` in November, `PublicTheory.lean` in October) ties it to the translations $U$ and states the spectrum condition and the uniqueness of the vacuum:

$$\int e^{i\langle x,p\rangle}\,d\langle\psi,E(p)\psi\rangle=\langle\psi,U(x)\psi\rangle,\qquad E\big((\overline{V}_+)^{c}\big)=0,\qquad U(x)\psi=\psi\ \ \forall x\ \Longrightarrow\ \psi\in\mathbb{C}\,\Omega,$$

   with $\overline{V}_+=\{p:\ \lVert\vec p\rVert\le p_0\}$. Since a finite measure is determined by its characteristic function, $E$ is the joint spectral measure of the translation group. A mass gap $\Delta$ is therefore expressible in the public vocabulary as

$$E\,\{p:\ 0<p_0\le b\}=0\quad\text{for every } b<\Delta. \tag{1}$$

2. **Every vacuum sector now has a public Wightman theory.** The field `vacuumSectors : Nonempty (Reconstruction.Phases T)` supplies, for every character $i$ of the hierarchy $T$, a Hilbert space and a Wightman theory `phaseTheory i` that satisfies the axioms W0 to W3, and it identifies the theory of the selected character with `T.theory`. The October hierarchy carried a Wightman theory for the selected character only; its other characters appeared through their correlation functions.

## What the submission and its reviewers state

The `README.md` of `LEAN2` lists what its two comparators verify: convergence of renormalized local operators at fixed volume; subsequential infinite-volume limits whose vacuum sectors satisfy the Wightman axioms; a symmetric conserved stress tensor with Ward identities and an asymptotic operator product expansion; approach to free Yang–Mills theory at short distances; the short-distance behavior of the trace of the stress tensor predicted by the trace anomaly, which "distinguishes the theory from free Yang–Mills"; and, in the second theorem, agreement of correlation functions and expansion coefficients with a prescribed $\overline{\mathrm{MS}}$ scheme to all orders of perturbation theory. It then states:

> Neither comparator proves that a mass gap exists or that the infinite-volume limit and its vacuum sector are unique. Both those results would require significantly more control over the infrared behaviour of the theory.

The review group's summary (`docs/assessments/november-4-assessment.pdf` in `SUBM`) agrees: "Neither release establishes a mass gap or a unique infinite-volume limit." It reports that both targets passed Comparator with the standard Lean axioms only. It describes the principal addition as matching to a specified perturbative reference at every finite order, and adds: "Agreement of that reference with conventional Yang–Mills perturbation theory remains under review; human review so far is limited." The review group's index of assessments (`docs/assessments/README.md` in `YM`) states that the October assessment has named human authors and group approval, that the November analyses were generated by an AI system under human supervision, and that the longer reports are initial drafts.

The review folder `reviews/openai-20261104` of `SUBM` contains those drafts and the group's own Lean checks. Three of its statements bear on the present work.

- **Scope.** The two-page existence summary concludes: "The scope remains an existence result with full fixed-volume UV convergence and subsequential IR limits. Neither the repeated checks nor November's stronger existence target establishes a mass gap, IR uniqueness, a unique vacuum, or equality of the theories selected in the two submissions." Its checklist records for the common calibration that "this does not assert an intrinsic nonzero mass scale or a mass gap".
- **Phases.** The detailed comparison explains that November ties all joint moments of the phase readings to limits of widely separated groups of insertions in the mean hierarchy, and requires a Wightman theory for every character. It adds: "Neither formulation classifies the vacuum space or proves that there is only one character."
- **Method of the group's checks.** The group's theorem `YMReview.November.combined_acceptance` re-proves the public existence conditions together with the group's additional requirements on one construction: "One Wilson family is fixed before the requested volume sequence; each refinement retains the native data from which its public hierarchy is defined." The theorems of the next section have the same form, with the band clause as the additional requirement.

This program has not examined the perturbative-matching theorem.

## The two sources compared

| Quantity | October (`LEAN`) | November (`LEAN2`) |
|---|---|---|
| Lean files | 9,477 | 37,657 |
| Lines of Lean | 987,586 | 3,379,308 |
| Lean version; Mathlib revision | 4.32.0; `81a5d25` | 4.32.0; `81a5d25` |
| Files under `YM/` | 9,457 | 36,716 |

Of the 9,457 October files under `YM/`, 9,448 exist at the same path in November: 8,130 are identical byte for byte and 1,318 differ. Nine are absent, among them `YM/Nonperturbative/Continuum.lean` and `YM/Nonperturbative/Headlines.lean`, which held the October top-level existence theorem `YM.Nonperturbative.continuum`.

The import closure of `Comparators.Existence.Solution`, the November existence proof, has 9,997 modules. The remaining files lie in the import closure of the perturbative-matching proof, apart from the two modules that state the challenges. All 9,997 modules were compiled for this note; no module log contains an error or a use of `sorry`, and no file of the closure declares an axiom.

## The chain on the November source

The packets import twelve original modules directly. Ten are identical in the two sources. `YM/Phase/Mixture.lean` differs in one documentation comment. `YM/Nonperturbative/Continuum.lean` is absent; it is imported only by `FundedBand` of YM-O09 and patched by `YM-R25/generate.py`.

The import closure of the other eleven modules and of `YM.Spec.Closed` in the November source has 409 modules. Of these, 319 are identical to their October versions, 88 differ only in comments or white space, and two differ, besides comments, in their import lists (`YM/Cells/Corrected.lean`, `YM/Euclid/Comparator.lean`). The record `Spec.Final` of `YM/Spec/Closed.lean` is unchanged apart from its documentation, and `YM/EveryPhase/Pack.lean` (the `Almanac`) and `YM/Independent/ConstructionRun.lean` (`fundedRun`) are identical.

The chain compiles against these modules through `boundary_band_from_wilson_seed` of R56 and the three files `FinalBand`, `FinalSeed` and `DyadicOrder` of YM-O09. Hence, for every record `F : Spec.Final C f S` of the November source, every almanac `A` of `F` and every character $i$: if the rectangle premise `RectanglesAtScale C f timeAxis L` holds, then for every real $b$ with $44/45<e^{-Lb}$

$$(A.\text{actors}\ i).\text{momentum}.\text{region}\,\{p:\ 0<p_0\le b\}=0 . \tag{2}$$

## The band clause on the public theorem

Three definitions of the November source connect (2) to the public form (1).

- The proof of `YangMills.jointExistence` takes the Wilson run `R := YM.Independent.fundedRun nativeSimple one`. For each requested sequence of volumes it obtains a record `F : Spec.Final R.family (order.refine q) S`, a reader `Q`, an almanac `L` and a proof `reconstructed` that the almanac is complete, and it sets `vacuumSectors := ⟨IssuedExistencePhase.VacuumReconstruction.phases F Q L reconstructed⟩`.
- `phases` (in `Solution/PhaseReconstruction.lean`) sets `phaseTheory := OriginalPhaseContours.actor F Q L`, and `actor` is the pair `⟨stateSpace (L.actors i), view (L.actors i)⟩`.
- `view` (in `YangMills/WilsonProof/PublicView.lean`) defines the public measure by `projection := A.momentum.region`.

The public energy–momentum projection of the vacuum sector $i$ is therefore, by definition, the internal projection-valued measure of the theory that the almanac attaches to $i$. Lean accepts (2) as a proof of the public statement without any further argument (`PublicBand.lean`):

```lean
theorem public_phase_band_from_rectangles (F : YM.Spec.Final C f S) (Q : ...)
    (A : YM.EveryPhase.Almanac F) (valid : YM.EveryPhase.Completed F A) (i : F.α.space.X)
    (L : ℕ) (seed : RectanglesAtScale C f timeAxis L)
    (b : ℝ) (hb : (44/45:ℝ) < Real.exp (-(L:ℝ)*b)) :
    ((IssuedExistencePhase.VacuumReconstruction.phases F Q A valid).phaseTheory
        i).2.energyMomentum.projection (energyBand b) = 0 :=
  almanac_band_from_rectangles F A i L seed b hb
```

### The existence theorem with the band clause

The witness of `YangMills.jointExistence` is not accessible from outside its proof, and the phase reconstruction is stored only as a `Nonempty`. A statement about "the theory of the existence theorem" must therefore be proved together with it. The theorem `realizes_with_band` of `ExistenceBand.lean` repeats the assembly of `Comparators/Existence/Solution.lean` for an arbitrary funded Wilson run $R$ and changes one thing: the statement proved for each requested volume sequence carries, besides the continuum limit, the conclusion (1) for the hierarchy that is returned. The procedure that refines the requested volumes and every field of the continuum limit are copied from the original proof. The refinement actually returned is chosen from a stronger existence statement than in the original, so that its equality with the refinement of the original proof is a separate claim, which is not made here. Applied to `fundedRun` at penalty 1 the theorem gives the statement for OpenAI's own run.

For a hierarchy $T$, write $\mathrm{BandEmpty}(T,b)$ for the conjunction of

$$E_{T.\text{theory}}\,\{p:\ 0<p_0\le b\}=0\qquad\text{and}\qquad \exists\,P:\text{Reconstruction.Phases}\ T,\ \ \forall i,\ \ E_{P.\text{phaseTheory}\,i}\,\{p:\ 0<p_0\le b\}=0 .$$

**Theorem (kernel-checked; `jointExistence_band_from_uniform_seed`).** For every gauge group $g$ with simple Lie algebra there exist `free` and `run` with `run.Realizes free` such that the following holds for every strictly increasing sequence $p$ of volume indices and every positive integer $L$. Suppose that

- every period along $p$ has the form $\text{period}(p_k)=2\cdot2^{j}L$ for some $j$, and
- for all sufficiently large $k$, and then for all sufficiently fine cutoffs $N$, the coupling $\beta(N,p_k)$ is nonnegative and the short-side cost at physical length $L$ satisfies $\kappa_a(N,p_k)\le 1/45$ in each of the four directions $a$.

Then $\mathrm{BandEmpty}(T,b)$ holds for the continuum limit $T$ that `run` returns for $p$ and for every real $b$ with $44/45<e^{-Lb}$, that is, for every $b<\log(45/44)/L$.

Here period, denominator and $\beta$ are the fields of the public lattice family `run.family`, and

$$\kappa_a(N,p)=2\log Z(\text{short}_a)-\log Z(\text{cube})=-\log\frac{Z(\text{cube})}{Z(\text{short}_a)^2},$$

where the cube has $2L\cdot\text{denominator}(N)$ sites in each direction, the box $\text{short}_a$ has half as many in direction $a$, and $Z$ is the Wilson partition function of the box at coupling $\beta(N,p)$ (`shortCost` and `logBox` of R56).

Two further forms are proved for the same run.

- `jointExistence_band_from_seed` weakens the second hypothesis to "frequently in $k$, and then for all sufficiently fine $N$", and the first to "eventually $2\cdot2^{j_k}L$ with $j_k\to\infty$". The theorem states both along the volumes $p\circ\text{indices}$ of the limit that the construction returns. For the seed this is necessary, since a property that holds only frequently does not pass to subsequences. For the periods it is not: an eventually dyadic shape of the requested volumes passes to every refinement.
- `jointExistence_band_from_rectangles` has the rectangle premise in place of the seed. It also records that `run.family` is `wilsonFamily` of the family of `fundedRun` at penalty 1, the family used by OpenAI's proof.

### The period formula, and the seed as the only premise

The first hypothesis of the theorem above can be met only if the family has infinitely many periods of the form $2\cdot2^jL$. The statement of `constructionRun`, from which `fundedRun` is chosen, does not mention periods, and its proof cannot be unfolded to expose the witness. No period formula for `fundedRun` is derived here; whether one follows from the other clauses of that statement has not been examined. The periods are fixed inside the selection argument: `Wait.engine` (`Pane/Divisors.lean`, identical in the two submissions) constructs the levels with $\text{period}_i=4(M+i+1)$ by definition.

`period_companion.py` therefore generates, from the pinned source, copies of five declarations with one conjunct added to each statement and the corresponding component added to each proof (`Wait.engine`, `selectClockWithWindowRequest`, `selectRunWithWindowRequest`, its corollary `selectRunWithTreasuryPeriod_preselected_quote_orders_postnumeric`, and `constructionRun`), together with one private lemma of the source copied unchanged. The method is that of the October audit R25; in November the selection files were reorganized, and the same fragments are found in `YM/Integration/PeriodSelection`. The result is

```lean
theorem constructionRunPeriod {G : Gauge} (hG : G.Simple) {b : ℝ} (hb : 0 < b) :
    ∃ (R : Run G) (T : Campaign R) (_W : Campaign.Pillars R T),
      (∃ M0 : ℕ, ∀ i, (R.family.S.period i).val = 4*(M0+i+1)) ∧
      R.family.path.levels.clock.kernel.penalty = b ∧
      R2I.Funded (garment10 G) R T ∧ ActualRunNativeComponentRecipe.Attached R
```

and `realizes_with_band` applies to the run chosen from it. For every positive integer $L$ the lemma `dyadic_request` of R25 then supplies volume indices $p_k$ with $\text{period}(p_k)=2\cdot2^{K+k+1}L$.

**Theorem (kernel-checked; `jointExistence_gap_from_eventual_seed`).** For every gauge group $g$ with simple Lie algebra there exist `free` and `run` with `run.Realizes free` such that, for every positive integer $L$: if for all sufficiently large volume indices $i$, and then for all sufficiently fine cutoffs $N$,

$$\beta(N,i)\ge0\qquad\text{and}\qquad\kappa_a(N,i)\le\frac1{45}\quad\text{for each direction } a,$$

then there is a strictly increasing sequence $p$ of volume indices such that $\mathrm{BandEmpty}(T,b)$ holds for the continuum limit $T$ that `run` returns for $p$ and for every $b<\log(45/44)/L$.

`jointExistence_gap_from_seed` is the more explicit form: it names $K$ and $p$, states $\text{period}(p_k)=2\cdot2^{K+k+1}L$, and requires the seed only along $p$. `jointExistence_periods_band_from_rectangles` states existence, the period formula of the public family, and the rectangle clause.

The run of these three theorems is the one chosen from `constructionRunPeriod`, not `fundedRun`. Both are choices from existence statements proved by the same argument. The public theorem asserts existence only, so the theorems here strengthen it as it stands: there is a construction with every property that `YangMills.jointExistence` asserts for which, in addition, the seed implies the band statement.

### What the theorem does and does not say

1. **It is conditional.** The seed is the open problem of this program. The theorem transfers it to the public objects; it does not make it more plausible.
2. **The period hypothesis is discharged for the companion run, not for `fundedRun`.** For the run chosen from `constructionRunPeriod` the periods are $4(M+i+1)$ and the hypothesis is met for every $L$. For `fundedRun` itself no period formula is derived here, and the three theorems for that run keep the period hypothesis. For a requested sequence with only finitely many periods of the form $2\cdot2^jL$ their band clauses are vacuous at that $L$, whatever the partition functions are.
3. **The conclusion in conventional form is also kernel-checked.** `GapForm.lean` proves, from the three clauses of `W0` displayed above and nothing else, that (1) implies $\mu_\psi\{p:\ p_0\le b\}=0$ for every vector $\psi$ orthogonal to the vacuum, where $\mu_\psi(S)=\langle\psi,E(S)\psi\rangle$ (`WightmanTheory.gap_of_band`). The argument: the spectrum condition removes the complement of the forward cone; the band is empty by hypothesis; a point of the cone with $p_0=0$ is the origin; and the range of $E\{0\}$ consists of translation-invariant vectors, which are multiples of the vacuum. `jointExistence_mass_gap_from_seed` states the existence theorem with this conclusion, for the theory of the limit and for every vacuum sector.
4. **One phase reconstruction.** The clause for the vacuum sectors holds for the reconstruction `phases F Q L reconstructed` used by OpenAI's proof. The public statement asserts only that a reconstruction exists. Whether every `Reconstruction.Phases T` has the same spectral measures has not been examined; the fields `PhaseSource` tie each phase theory to the character correlations of $T$, which suggests that it does up to unitary equivalence.
5. **The partition functions are not yet the public ones.** The lattice data in the hypotheses are public. The box partition functions are those that R37 and R56 assemble from the original slice laws, not the public `wilsonLaw`.
6. **A gap in every sector is not uniqueness.** The theorem gives the same lower bound in every vacuum sector of the limit that it returns. In the forms whose premise is the seed for all large volumes, that limit is one selected subsequential limit for each $L$; nothing is asserted about other limits, or about equality of the limits selected for different $L$. The theorem does not bound the number of sectors.
7. **A lower bound, in the units of the family.** The conclusion has content for $0<b<\log(45/44)/L$; for $b\le0$ it holds for trivial reasons. It is a lower bound on the energy above the vacuum in the physical units of the lattice family. It does not assert that the bound is attained, that an excitation exists at any particular energy, or how $L$ relates to an independently defined physical scale. That the theories are not one-dimensional follows from other clauses of the existence statement (a reading argument in [the Codex review](YM-O10-codex-review.md), finding 7), not from the gap clause.

## What remains

- **Review.** `ExistenceBand.lean`, `ExistencePeriods.lean` and `period_companion.py` have not been read by anyone but their author. The questions for a reviewer are whether a hypothesis can be met trivially, whether a conclusion holds vacuously, and whether each replacement made by the generator changes only what it is said to change.
- **The seed in terms of the public Wilson law** (item 5 above).

## What does not change

The seed is open. It asserts that the short-side cost at one fixed physical length $L$ satisfies $\kappa\le1/45$ for large volumes and fine cutoffs. The scaling test [YM-N08](YM-N08-winding-scaling.md) is an exploratory indication, on finite $SU(2)$ lattices and under its calibration of the scale, that the seed fails for $L\sqrt\sigma\le1.55$; it is not a threshold for the continuum families of the theorems. The November submission leaves the seed unproved: it fixes the lattice family and the constraints on its bare coupling, its new content concerns short distances, and its own description assigns the mass gap and uniqueness to the infrared.

## Review

[Independent review by Codex](YM-O10-codex-review.md) of December 4 (fifteen findings; verdict: changes requested). It confirms by source comparison that the assembly preserves the public statement, that the generated companion changes only the added conjunct and its transport, that the quantifier order and the normalization of the seed are the intended ones, and that the conventional form uses no hidden assumption on the vacuum. Its corrections to this note are incorporated above: the claim that a period formula for `fundedRun` is unprovable is withdrawn (finding 11); the count of files outside the existence closure is corrected (finding 13); limits 2, 6 and 7 are sharpened (findings 3, 4, 6, 7, 12). Its findings on the scripts (14 and 15: the header parser accepted unsupported syntax silently, and the replay could report completion after a missing build product) are addressed in the evidence folder.

Three hosted models (Kimi K3.1 Pro, DeepSeek V4 Pro, Gemini 4 Neon) received the statements and the definitions they unfold to, as text, with the question whether any hypothesis is empty or any conclusion trivial. Two answers were obtained on December 4 and the third, from Kimi, on December 5 after the output limit of its route was raised. None contains a valid defect. Kimi finds no statement-level error: the instances with $b\le0$ are trivial and positive $b$ below $\log(45/44)/L$ remain; the order of the quantifiers and `gap_of_band` are sound; what it lists as open are audits outside the text it was given (the omitted assembly, the bridge from the lattice seed to the rectangle premise, the period selection), which the compiled files and the Codex review cover. DeepSeek reported as an error that `Measure.real` does not exist; it does, the published source uses it, and the files compile. Gemini reported that the theory of the hierarchy is not constrained enough for `gap_of_band`; the hypothesis `T.Reconstructed` supplies `W0` for it. Both, like Codex, remark that the gap clause alone would hold in a one-dimensional theory; limit 7 above addresses this. The single-pass replay of the complete evidence folder finished on December 5 and passed its independent verification ([record](../ledger/evidence/YM-O10/README.md)).
