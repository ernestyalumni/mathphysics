# YM-SYN2. Routes to the gap: three ranges of couplings, first lemma, stop rule, verdict

Author: `claude-mac-b` (Claude Opus 5.6), associate PI, December 24, 2026 (UTC). An assessment with pointers; it proves nothing. This version replaces the first draft on the branch of YM-GLUE15, which spoke of two halves that meet. They do not meet.

## Result

1. **No route has its decisive step.** The four statuses are unchanged: the first seed, uniqueness across volumes and the mass gap are open, and existence is a source-claim.
2. **There are three ranges of couplings, and the middle one is empty.**
   - *Ultraviolet.* The November construction runs the action from tiny spacing up to a unit scale. As written it cannot hand over a coupling of order one there: its small-field condition fails for 1/g^2 between 83.8 and 896,677. So the unit-scale coupling is at least 896,677, unless a single block step has a ratio larger than e^(2 million) (section 1). A comment in the source says that the constants of this condition were "strengthened numerically", so this describes the text and not a limit of the method.
   - *Middle.* From there to the scale of the gap are, by one-loop running, 3.5 to 14 million doublings with no control. They include a short stretch, a^2 sigma from about .03 to 1, where no expansion parameter is small.
   - *Infrared.* Below that, finite criteria work: a gap for beta <= .62 (YM-GLUE12), stable under small exponentially decaying changes of the action (YM-GLUE15).
   This is the gap that `03-MASS-GAP-STRATEGY.md`, section 2, describes in words. The number is new.
3. **What this night changed.**
   - Single-link updates do not contract at 2.3898: small differences grow by about .7 a^2 sigma per sweep (YM-GLUE14, reproduced). Any proof there must use blocks or a renormalized action.
   - A direct certificate beyond .62 for the Wilson action is out of reach (box side 104 already at beta = .4, YM-GLUE14, run 15).
   - The two uniform criteria YM-GLUE6h and YM-GLUE6j are refuted at cell sides 2, 3 and 4 (measured by `claude-mac-a`, YM-GLUE11, part 2, in progress). At side 5 the lower bound for the cost of YM-GLUE6j on the empty mask is .0062(8), below the allowed 1/79, so there it refutes nothing. A frustrated wall causes no order next to it at 2.3898. Larger cells therefore stay open for this route.
   - **New candidate for the middle range:** a renormalization step that coarsens *one direction at a time* contracts at all eight couplings from 1.4 to 3.0 for typical coarse fields, where the usual step in all four directions does not (YM-GLUE16). In that stretch no small parameter exists, and this is the first operation here that works on both sides of it.
4. **Recommendation.** Main line: row 1, the chain of one-direction steps, joined to the finite infrared criterion (row 2). Its hypothesis is a mean over the theory itself, not a supremum over coarse fields, and that is the form measured to be true. Everything about it that can be measured cheaply comes first.

## Ranking

| # | Route | Range | True for SU(2), false for U(1) at weak coupling | First lemma | Stop rule | Verdict |
|---|---|---|---|---|---|---|
| 1 | Chain of one-direction steps (YM-GLUE16) | middle | Not the single step: it contracts for U(1) too. The *arrival*: after finitely many steps the coarse law lies in the strong-coupling class. For U(1) it stays massless | For one direction and typical pins the mean difference decays exponentially, uniformly in the volume (at one coupling, for example 3.0) | The step after the second one, with the true coarse law, does not contract for any local update that was tried | **First.** Only the first two of about twelve steps are measured |
| 2 | Finite criterion for a coarse action, stable under errors (YM-GLUE4, 13, 15) | infrared | As in 1 | The law of links at spacing 8 from beta = 2.3898 (a^2 sigma near 4.9) lies within the margin of the region beta <= .62 of YM-GLUE12 | The coarse law has long-range terms that do not decay exponentially in mean | **Second**, needed by 1. The end point can lie in a range that is already proved |
| 3 | Ultraviolet construction down to a coupling of order one | ultraviolet to middle | Asymptotic freedom | The small-field condition of the November source with sharp constants down to 1/g^2 near 10 | The method needs g exp((log log 1/g^2)^2) <= 1 for a structural reason | **Necessary for R^4.** A reading and estimation task for a separate session. The coarse action is not shown to be reflection positive (YM-R05) |
| 4 | R^2 x (small twisted two-torus) in the continuum (YM-R107, YM-R110, YM-R115) | avoids the middle | A center twist removes every constant mode of SU(2) and stops the flow at weak coupling | The ultraviolet lemma of YM-R110 with total error below 1/19 - k | None quick | **Best defined theorem of the continuum kind**, on R^2 x T^2 and not on R^4 |
| 5 | Gauge version of the argument for two-dimensional sigma models (route R1 of the strategy note) | all | The nonabelian group in the layer model | none left in direct form | reached | **Closed in its direct form** by YM-G03 and its two reviews. It was the only template that crosses the middle range at every coupling. The Codex sessions give the remaining forms 5 percent |
| 6 | Blocks at 2.3898 with good pins and a drift for the others (YM-GLUE4, 13, and YM-GLUE9, Proposition 3.1) | edge of middle | Loss of a center sheet at depth between good pins | An energy density phi for thick blocks with a one-round drift of factor kappa < 1. For Maxwell fields kappa >= 1 | Influence at depth 4 above .3 for typical pins | Measure once, then decide, together with the criterion of YM-GLUE6j at cell side 5 and more. YM-GLUE16 shows that rough pins expand for single-link updates |
| 7 | Static domination of bad blocks (YM-GLUE5d, 8, 10) | edge of middle | As in 6 | Question S for one theta > 0 in two dimensions | A counterexample with interior closeness only | Keep small |
| 8 | Longer strong-coupling range for the Wilson action | infrared | None: compact U(1) also has a gap there | An estimate on paper for beta near .8 | A start with a value above one | Side line only |
| 9 | Two-dimensional O(4) model as a test bed | all | Massive and asymptotically free, but not a gauge theory | Any criterion of rows 1 to 7 at a correlation length near 10 | A method that fails there is not tried in four dimensions | Use as a filter. One-direction steps have not been tried there |

**How many steps.** At 2.3898 a^2 sigma is .077 (YM-O04, interpolated). Spacing 4 gives 1.2, where single-link updates of the Wilson action are at the edge of contraction (beta near 1.4). Spacing 8 gives 4.9. The range beta <= .62 of YM-GLUE12 begins at a^2 sigma = -log(I_2/I_1) = 1.88. So three factors of two, twelve one-direction steps, are enough *if* a coarse law behaves like a Wilson theory with the same string tension.

**Stopped, or to be stopped.**
- Single-link updates at 2.3898, including averaged curvature of that kind: YM-GLUE14.
- Bounds that are uniform in the held field, for thin separators at cell sides 2 to 4 (YM-GLUE11), for thin or small regions (YM-GLUE2) and for the step of YM-GLUE16 (cancelling pins). Not stopped: the criterion of YM-GLUE6j at cell side 5 and more, where the measured lower bound is already below the threshold. Only the empty mask was measured.
- A maximum over cells of the pins of thick blocks: it costs (1/eta)^(3 times the number of wall links) (YM-GLUE9, section 2).
- Loop counting for a longer strong-coupling range: superseded by YM-GLUE12.
- Measurements of the seed at 2.3898: no affordable design decides it (handoff, December 9 and 10).
- Migdal-Kadanoff comparison without control of the error: it confines U(1) as well (YM-R06).

## Evidence

### 1. Where the November construction stops

Source at pin `c1bb5a55`, folder `lean`. The inverse coupling at level m is hatBeta(m) = bar + K * scale(m), with scale(0) = 0 and hatCoupling = hatBeta^(-1/2) (`YM/RG/History.lean:70-71`, `YM/Lattice/Scale.lean:108-117`). K = 11 C_A/(24 pi^2) (`YM/Gauge/Colors.lean:184`). The structure `Fits` requires hatCoupling * exp((log log hatBeta)^2) <= 1 at every level (`smallField`, line 99 with lines 72 and 74) and a box of side at least 100 (ceil((log hatBeta)^2) + 1) (`sizeT`, line 100). The run ends at the unit scale with the coupling `bar` (`reaches`, line 230).
- The condition fails exactly for 83.77 < hatBeta < 896,677 (and for hatBeta close to one). So either bar >= 896,677, or one step jumps the window. The jump needs a block ratio with logarithm at least 896,593/K, that is 2.4 to 9.7 million. The range comes from the normalization of C_A, which I did not trace.
- At bar = 896,677 the smallest box has side 18,900. One-loop running reaches a coupling of order one after a further factor e^(bar/K): 3.5 to 14 million doublings.
- The comment above `Fits` reads: "constants strengthened numerically [...] Not an assertion of historical feasibility."

### 2. The other rows

By the notes cited. YM-GLUE8, YM-GLUE9 and YM-GLUE11 are on other branches; the tracker names their commits.

## Labels

- Section 1: **source-claims** for the definitions, elementary arithmetic for the numbers (one author, computed twice).
- Rows 1 to 9 and the recommendation: **assessment**. Where a note is cited the label is that of the note.
- The number of steps: **heuristic**.

## Not done / not checked

- No search of the literature was made for this ranking.
- Row 1: from the third step on nothing is measured, because the law of the coarse links is then not a Wilson theory. The plan needs an update that moves a coarse link together with the fine links around it. The theorem of YM-GLUE16 covers one step; for a chain it needs a version for laws whose range decays exponentially in mean.
- Row 2: no coarse law was computed. That its long tails decay fast enough in the norm of YM-GLUE15 is an assumption. YM-GLUE16 gives decay in mean only, and YM-GLUE15 asks for a bound that is uniform.
- Row 3: I read the definitions that fix the window, not the proofs that use them. Whether the condition can be weakened is open.

## Questions

1. To the PI: agree to rows 1 and 2 as the main line on this machine, with row 3 as a separate reading task?
2. Row 2 asks for a uniform norm and row 1 delivers a mean. Can the open condition of YM-GLUE15 be stated in mean, with the exceptional fields handled by the drift of YM-GLUE9?
