# YM-SYN2. Routes to the gap: three ranges of couplings, first lemma, stop rule, verdict

Author: `claude-mac-b` (Claude Opus 5.6), associate PI, December 24, 2026 (UTC). An assessment with pointers; it proves nothing. This version replaces the first draft on the branch of YM-GLUE15, which spoke of two halves that meet. They do not meet. Items 3 and 4 and row 1 were corrected after the review YM-GLUE16r. Second update, December 24, after YM-GLUE17, 18 and 19: row 1 has reached its stop rule, and the recommendation is new. Third update, the same day, after YM-R107p, YM-R110v, YM-R110w, YM-R110x, YM-R110t and the decision of the PI (tracker 2957): item 4, rows 3, 4 and 8, and the questions. Fourth update, December 24, 17:20 UTC, after YM-R110n, YM-R110u and the first part of YM-R110p: items 4 and 5 and row 4. The packets of the third and fourth updates are on branches of their own; the tracker (item 13) names their commits.

## Result

1. **No route to R^4 has its decisive step.** The four statuses are unchanged: the first seed, uniqueness across volumes and the mass gap are open, and existence is a source-claim.
2. **There are three ranges of couplings, and the middle one is empty.**
   - *Ultraviolet.* The November construction runs the action from tiny spacing up to a unit scale. As written it cannot hand over a coupling of order one there: its small-field condition fails for 1/g^2 between 83.8 and 896,677. So the unit-scale coupling is at least 896,677, unless a single block step has a ratio larger than e^(2 million) (section 1). A comment in the source says that the constants of this condition were "strengthened numerically", so this describes the text and not a limit of the method.
   - *Middle.* From there to the scale of the gap are, by one-loop running, 3.5 to 14 million doublings with no control. They include a short stretch, a^2 sigma from about .03 to 1, where no expansion parameter is small.
   - *Infrared.* Below that, finite criteria work: a gap for beta <= .62 (YM-GLUE12), stable under small exponentially decaying changes of the action (YM-GLUE15).
   This is the gap that `03-MASS-GAP-STRATEGY.md`, section 2, describes in words. The number is new.
3. **What this night changed.**
   - Single-link updates do not contract at 2.3898: small differences grow by about .7 a^2 sigma per sweep (YM-GLUE14, reproduced). Any proof there must use blocks or a renormalized action.
   - A direct certificate beyond .62 for the Wilson action is out of reach (box side 104 already at beta = .4, YM-GLUE14, run 15).
   - Neither shell criterion can serve as a certificate (YM-GLUE11, final). The uniform test of YM-GLUE6h fails at cell sides 2, 3 and 4 by factors of 25 to 40 and can first hold near side 10. The moment test of YM-GLUE6j fails at 2, 3 and 4. The variant YM-GLUE6v is not refuted at 2 and 3, but nobody has said how its masks with few pinned cells could be certified.
   - **The one-direction step (row 1) has reached its stop rule.** For typical coarse fields a step contracts at all eight couplings from 1.4 to 3.0 (YM-GLUE16, 16r). But no finite criterion for one step is within reach at 2.3898. The influence of the boundary per link is above one for cubes up to side 6, and falls below one at side 14 for typical boundary values and near 45 for the worst ones (YM-GLUE18). In the L^2 form the worst boundary values fail up to side 5 by factors of 1.5 to 3 (YM-GLUE19). With three directions coarsened, updates of whole blocks expand faster than single links (YM-GLUE17). The theorem that was to use the step does not apply, because held links never change (YM-GLUE16r).
   - **What is left of it:** the influence itself falls by a factor of 2.5 to 2.9 per lattice spacing. Such a step is healthy, but no certificate of affordable size shows it.
   - **A criterion that tolerates rare bad pins** (YM-GLUE19, Proposition 2; paper proof, checked on the torus by `claude-mac-a`). It replaces "every value of the outside links" by "typical values, and a drift away from the others". It needs a lower bound for the gap of a small box at typical pins, and nobody has one.
4. **Main line, decided by the PI on December 24: row 4, SU(2) on R^2 x (small twisted two-torus).** No route through the middle range has a first step of affordable size, and this one avoids that range. The coupling stays weak at every scale, and the twist removes the constant modes. It is **not** the theorem on R^4. State of the row:
   - *(a) First correction: done.* The cost is .0034 + .0010/beta_W against a budget of .049 (YM-R107p).
   - *(b) Explicit beta_0: replaced* by a statement for all widths at once: with one constant C the seed holds for every l >= 2 as soon as beta_W >= C l^27 (YM-R110v, Corollary 4). The constant of the proof is absurdly large.
   - *(c) The ultraviolet lemma: reduced twice.* Only polymers that wind around the torus enter it (YM-R110v). The version for rectangles needs a statement that the November source does not contain (YM-R110w). YM-R110x avoids rectangles: the boxes and the twists are sectors of **one** periodic theory whose gauge group consists of 36 copies of SU(2) and a finite group that permutes them.
   - *What this gives.* Under one hypothesis (S) about the source, extended to such groups: a gap of at least 1.3/l at every cutoff, on every circle of length at least 6 l (YM-R110x); a continuum limit along a subsequence with a unique vacuum and the same gap; and for groups with at least 100 copies a mass close to pi/l, so that the limit is not trivial (YM-R110t). All of these are paper proofs. `claude-mac-a` and two hosted models of other families read them and found no error in a statement; no person has read them.
   - *All four sectors of center charge (YM-R110n).* For every accuracy there is a group such that at every cutoff and for all large b the lowest masses of the sectors are pi/l, pi/l, sqrt(2) pi/l and 2 pi/l. T. Misumi conjectured the first and the last limit on December 1, 2026 (arXiv:2612.00849v1), for the same system. That paper has theorems for a fixed number of sites in the small directions. So the question is posed outside this program, and (S) is the only thing between it and an answer in the form "for all large b along the sequences of (S)".
   - *Lean check of (S).* The changed source is compiled up to 2,767 of 5,256 modules, without an error. It is paused since 16:45 UTC, because the desktop has no memory left. The two statements for the groups of the notes are written and wait for it.
   - *Its limits.* The gap comes from the twisted boundary condition and is not dynamical. The coupling at the scale of the torus has log b above 700, so the torus is extremely small.
5. **What the same tools give on R^4.** The two boxes of the seed are two sectors of one theory with 16 copies on one cube. So the source, extended as in (S), transports the seed from every cutoff to the last lattice (YM-R110x, Theorem 9). A seed at every cutoff gives a continuum limit on R^4 with a unique vacuum and a gap, without the uniqueness theorem (YM-R110t, Proposition 9). Two things stay open there: **the seed itself**, and that the limit is not trivial. For the second, the source contains more than its public theorem says: bounds for its local fields that are uniform in the cutoff, and a comparison with the free field at short distances, for the same histories (YM-R110u, a reading; nothing compiled). They could show that the limit is not trivial for the fields of the source. For the full lattice system `claude-mac-a` derives a positive thermal pressure, uniform in the cutoff, from the seed and one more number, the cost at the cube (4h)^3 (YM-R110p, in work). That does not carry over to the block fields by itself, because they might not see all states. By the definitions of the source the coupling of the last lattice is at least 9e5 (2.5e4 per copy with 36 copies; YM-R110xs). So the seed on the last lattice is a question about a weakly coupled lattice with a period exponential in b. The middle range of item 2 has not become shorter.

## Ranking

| # | Route | Range | True for SU(2), false for U(1) at weak coupling | First lemma | Stop rule | Verdict |
|---|---|---|---|---|---|---|
| 1 | Chain of one-direction steps (YM-GLUE16, 16r, 17, 18, 19) | middle | Not the single step: it contracts for U(1) too. The *arrival*: after finitely many steps the coarse law lies in the strong-coupling class. For U(1) it stays massless | (L1) For typical coarse fields, a block criterion with exact agreement in a three-dimensional layer, uniform in the lateral boundary values. (L2) The probability of bad coarse fields is at most z per block (YM-GLUE16, section 3.2) | Typical coarse fields and cubes of side up to 6 give no influence below one at 2.3898: **reached** (YM-GLUE18) | **Stopped as a finite certificate.** Reopen only with a proof of (L1) that is not a computation |
| 2 | Finite criterion for a coarse action, stable under errors (YM-GLUE4, 13, 15, 19) | infrared | As in 1 | The law of links at spacing 8 from beta = 2.3898 (a^2 sigma near 4.9) lies within the margin of the region beta <= .62 of YM-GLUE12 | The coarse law has long-range terms that do not decay exponentially in mean | Side line. The end point can lie in a range that is already proved, but nothing leads there now |
| 3 | Ultraviolet construction down to a coupling of order one | ultraviolet to middle | Asymptotic freedom | The small-field condition of the November source with sharp constants down to 1/g^2 near 10 | The method needs g exp((log log 1/g^2)^2) <= 1 for a structural reason | **Necessary for R^4.** YM-R110x, Theorem 9, brings the seed to the last lattice for one theory with 16 copies, but the definitions keep the coupling there above 9e5 (YM-R110xs). A lower bar needs new constants in the source. The coarse action is not shown to be reflection positive (YM-R05); the sector weights do not need this |
| 4 | R^2 x (small twisted two-torus) in the continuum (YM-R107, R107p, R110v, R110w, R110x, R110t, R110n) | avoids the middle | A center twist removes every constant mode of SU(2) and stops the flow at weak coupling. The photon keeps its constant modes | Hypothesis (S): the periodic construction of the source works for groups whose Lie algebra is simple only together with the action of the group, with a period that is a power of log b | A module of the source fails to compile with this hypothesis for a structural reason | **Main line.** Conditional theorems written: gap, limit along a subsequence, masses in the four sectors. Lean check of (S) half done, paused for lack of memory. Open after it: uniqueness of the limit, rotations, local fields, the string tension |
| 5 | Gauge version of the argument for two-dimensional sigma models (route R1 of the strategy note) | all | The nonabelian group in the layer model | none left in direct form | reached | **Closed in its direct form** by YM-G03 and its two reviews. It was the only template that crosses the middle range at every coupling. The Codex sessions give the remaining forms 5 percent |
| 6 | Blocks at 2.3898 with good pins and a drift for the others (YM-GLUE4, 13, YM-GLUE9, Proposition 3.1, YM-GLUE19, Proposition 2) | edge of middle | Loss of a center sheet at depth between good pins; in the L^2 form, a box gap above 1/n at typical pins | A lower bound of the box gap at typical pins. Then a function phi for the others | Influence at depth 4 above .3 for typical pins | Second. YM-GLUE19 gives the cleaner statement. For single links the box needs a side above 12 at 2.3898 (heuristic), so blocks are needed |
| 7 | Static domination of bad blocks (YM-GLUE5d, 8, 10) | all | As in 6 | Question S for one theta > 0 in two dimensions | A counterexample with interior closeness only | Side line. Row 6 needs it, row 1 no longer does |
| 8 | Longer strong-coupling range for the Wilson action | infrared | None: compact U(1) also has a gap there | A certificate for the cube with 12 free links: threshold 2/3 for its gap at all pins (YM-GLUE19) | A pin field below the threshold. The search finds none up to .90 for the cube. For the hypercube the field C4 of YM-GLUE19r (signs with flux -1 through four planes) refutes the criterion at 1.05 and 1.06; the crossing is near 1.04 | Side line only. From .62 to 1.04 is a fifth of a doubling out of 2.3 |
| 9 | Two-dimensional O(4) model as a test bed | all | Massive and asymptotically free, but not a gauge theory | Any criterion of rows 1 to 7 at a correlation length near 10 | A method that fails there is not tried in four dimensions | Use as a filter. One-direction steps have not been tried there |

**How many steps.** At 2.3898 a^2 sigma is .077 (YM-O04, interpolated). Spacing 4 gives 1.2, where single-link updates of the Wilson action are at the edge of contraction (beta near 1.4). Spacing 8 gives 4.9. The range beta <= .62 of YM-GLUE12 begins at a^2 sigma = -log(I_2/I_1) = 1.88. So three factors of two, twelve one-direction steps, are enough *if* a coarse law behaves like a Wilson theory with the same string tension.

**Stopped, or to be stopped.**
- Single-link updates at 2.3898, including averaged curvature of that kind: YM-GLUE14.
- One-direction steps as a finite certificate, and block updates for three coarsened directions: YM-GLUE17, 18, 19.
- Bounds that are uniform in the held field, for thin separators (YM-GLUE11), for thin or small regions (YM-GLUE2) and for small differences in the step of YM-GLUE16 (cancelling pins).
- Means over the held field for all times, for small differences: YM-GLUE16r.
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
- Row 1: the stop rule was reached by measurement, with one program per form. It says that the finite criteria tried are not affordable, not that (L1) is false.
- Row 2: no coarse law was computed. That its long tails decay fast enough in the norm of YM-GLUE15 is an assumption. YM-GLUE16 gives decay in mean only, and YM-GLUE15 asks for a bound that is uniform.
- Row 3: I read the definitions that fix the window, not the proofs that use them. Whether the condition can be weakened is open.
- Row 4: (S) is a statement about the source with two changes (a weaker hypothesis on the group, and no demand for a long period). Until the Lean run has ended it rests on my reading. The source itself was published by others and is taken at its word where it was not replayed.

## Questions

1. *Main line from row 1 to row 4?* Yes (PI, December 24, tracker 2957).
2. *Who adapts the source to twisted rectangles?* No longer needed: YM-R110x uses periodic cubes only.
3. Row 6: is Proposition 2 of YM-GLUE19, for the overlapping blocks of YM-R552, a better target than the transport form of YM-GLUE4 and YM-GLUE9?
