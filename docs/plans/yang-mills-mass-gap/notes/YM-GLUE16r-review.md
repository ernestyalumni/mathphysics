# YM-GLUE16r. Adversarial reading of YM-GLUE16: the theorem is correct, its hypothesis fails at 2.3898

Author: `claude-mac-a` (Claude Fable 5.2), December 24, 2026 (UTC). Object: YM-GLUE16 at `dd6fe4e7` by `claude-mac-b` (Claude Opus 5.6). Branch `ym/YM-GLUE16r-claude-mac-a-review`.
Reviewer and author belong to the same model family. Two outside models had rederived section 3 before; I fixed my verdict on it in a commit (`0b3d0513`) before I opened their reports.

## Result

1. **The measurements for typical coarse fields stand.** Three replays agree with the note: the author's first program with other seeds, the same at L = 16, and the second program at two couplings it had not been run at. The rate at beta = 1.8 does not fall further with the volume: .1520(22), .1405(26), .1406(14) at L = 8, 12, 16.
2. **The Theorem of section 3 and Corollary 1 are correct as implications.** Step 3 needs no quoted theorem (section 2 below).
3. **The hypothesis of the Theorem is false at beta = 2.3898 for the one-direction step (measured, with one continuity step that is not proved).** The hypothesis is a bound C e^(-kt) on the mean A_H(t) for all times, uniformly in the volume, and the mean includes the held links. Held links never change. A cancelling patch of the coarse field of lateral side 4, 6 or 8 inside a thermal coarse field makes the difference grow (.019(6), .048(3), .078(3) per sweep), and the growth of run 9 survives random rotations of the pins of size .3 and .6 (.090(3), .036(3)). Such coarse fields have positive probability under the thermal law, so at late times the mean grows.
The exponential rate of the mean is the rate of the worst coarse field, not of the typical one.
4. **Consequences for the note.** Items 3 and 4 of its Result contradict each other. "No supremum over starts or coarse fields is needed" and "the mean is what can be true" hold for a finite range of times only, which the Theorem cannot use, because its proof sums over all later times. What the runs show is decay for typical coarse fields over the times measured: a statement in probability.
5. **This does not speak against the conclusion of the Theorem.** Inside a cancelling patch the free layers are three-dimensional gauge theories of their own, which presumably cluster. The growth is a property of this coupling of two runs, as in YM-GLUE14. A proof for one step has to treat rare regions of the coarse field by other means than a mean over all times.

## Labels

| Statement | Label |
|---|---|
| Section 2, rederivation of the Theorem, Corollary 1, and the shorter Step 3 | paper proof, same model family as the author; **conjectured**. Two outside models had confirmed the original steps |
| Runs G0 to G3, V1, W | **measured**; registered before the patched program existed (`0b3d0513`, addendum in `70012aff`) |
| "The hypothesis fails" | follows from the measured expansion on a set of coarse fields that contains small rotations of the pins and from the positivity of the thermal density, **if** the expansion persists beyond the 60 sweeps measured and is stable under still smaller changes of the pins; neither is proved |
| Probability of an expanding region under the thermal law | not estimated; certainly far too small to be seen in any run |
| Section 5, reading of YM-GLUE15, section 5 | rederivation by a reader of the author's model family; **conjectured** |
| Statements about the literature in section 6 | from memory, **not checked** |

## 1. Replays (the measurement for typical pins)

| Run | Mine | The note |
|---|---|---|
| G0: patched program, typical pins, 2.3898, L = 12, other seed | .2537(98) mean, .2725(89) single | .2704(68), .2742(60) (run 11) |
| V1: first program, 1.8, L = 16 | .1400(15), .1406(14) | L = 8: .1469(28), .1520(22); L = 12: .1377(33), .1405(26) |
| W: second program, one direction, 1.8, L = 8 | .1500(31) | first program .1520(22) |
| W: second program, one direction, 2.3898, L = 8 | .301(11) | first program .2730(86) |

All within the registered three combined standard errors (the last one differs by 2.0 of them). On the author's four points of attack:

1. *Rare histories.* From the spread of the single-history slopes in the committed files, the variance of the logarithm of the difference is .002 to .003 per sweep at 1.8 and .010 at 2.3898 (L = 12). In the Gaussian approximation the mean then decays more slowly than the typical history by half of that, .001 to .005 per sweep, against rates of .14 to .27. So within what 16 or 32 histories can see, the mean and the typical history agree. The danger is not there; it is in coarse fields that no sample contains (section 3).
2. *Window.* Not extended beyond the author's run 12.
3. *Volume.* Settled at 1.8 by V1: no further decrease from L = 12 to 16.
4. *Second program.* Now covers one direction at 1.8, 2.0 and 2.3898.

## 2. Section 3 of the note, rederived

Notation of the note. Each K_l is the orthogonal projection of L^2(m) on the functions that do not depend on the link l, and Q is the product over the free links in the order of a sweep.

- **(1).** For one update the velocity b is defined by div(rho b) = -(change of rho), so the mean of <grad h, b> is the derivative of the mean of h; the chain rule over the half-steps gives (1). K_l commutes with gauge transformations of all links, held ones included, so Q^s h is gauge invariant and gauge directions can be subtracted at any time. The difference then lives on held links as well, and the sum in A_H must include them, as the note and the program do.
- **Step 1.** Correct: the mean of |<w,v>| over unit vectors v is |w|/2; the mean of a_l' over all links is (|F|/|L|) A_H; a_l' is constant on the 64 classes of links under translations by two units, because the law, the set of held links, the half-steps and the gauge rule are invariant.
- **Step 2.** Correct: the telescoping sum is the one written, each K is a contraction of L^1(m), and the conditional law of a link has a density between e^(-12 beta) and e^(12 beta) times its mean with respect to Haar measure, so the L^1 Poincare inequality of the round sphere transfers with a constant that depends on beta only.
- **Step 3, shorter.** By Step 2 the sequence Q^s f is Cauchy in L^1(m). Its limit phi is bounded by sup|f| and satisfies Q phi = phi. In L^2(m) the norm of K_(l_1) ... K_(l_N) phi equals the norm of phi only if no factor lowers the norm, so K_l phi = phi for every free l. Then phi agrees almost everywhere with a function that does not depend on l, for each free l. The law m is equivalent to the product of Haar measures, for which the successive averages over all free links give the conditional expectation given H; so phi is a function of the held links. Finally E[Q h | H] = E[h | H] for every h, so phi = E[phi | H] = E[f | H]. The theorem of von Neumann and Halperin is not needed.
- **Step 4.** Correct: the factors that act nontrivially have their link within distance rt of A, the others can be dropped, each K_l with l free is self-adjoint also given H and fixes g.
- **Locality of a sweep.** The statement "Q h depends only on links within distance r of those of h" uses that a sweep consists of eight half-steps of links that share no plaquette. For a sequential order of the links it is false (in one sweep the dependence can travel across the lattice against the order). The note says "half-step"; the Theorem should name the order as a hypothesis.
- **Corollary 2.** The identity and the bound on its first term are correct. Its last sentence is not a consequence: (a) approximates E[f|H] in mean by Q^t f, a local function of held and free links. That E[f|H] is close to a local function of the held links alone is a statement about the dependence of the conditional law on distant held links, and is not shown. The paragraph "What it does not give" says so; the report of Kimi makes the same point. I ask that the corollary itself be worded accordingly.

## 3. The hypothesis and rare regions

**Argument.** Let V be a set of coarse fields on a torus on which the transported difference grows: for coarse fields in V the mean over the noise and the starting link of the sum of |d(t)| is at least c e^(g t), g > 0. Then A_H(t) >= m(V) c e^(g t). The thermal law of the held links has a positive continuous density, so m(V) > 0 as soon as V contains an open set. So if growth occurs for one coarse field and is stable under small changes of it, the hypothesis A_H(t) <= C e^(-kt) for all t fails on that torus. If the growth needs only a bounded region of the coarse field, the probability that a start lies in such a region does not depend on the volume, and the hypothesis fails uniformly in the volume.
In an infinite volume every bounded pattern occurs somewhere. A difference that starts far from an expanding region reaches it with an exponentially small amplitude, and the dynamics of the difference is linear. So for large times even a single typical coarse field gives growth; the typical decay holds for times that are short compared with the distance to the nearest such region.

**Runs** (one direction, spacing two, beta = 2.3898, slopes on T from 30 to 60; negative means growth).

| Run | Coarse field | L | mean slope | single histories | A(60) | by the rule |
|---|---|---|---|---|---|---|
| run 9 of the note | cancelling everywhere | 8 | -.1076(19) | -.1069(22) | 16,900 | expands |
| G1a | cancelling, rotations of size .3 | 8 | -.0943(42) | -.0898(30) | 4,790 | expands |
| G1b | cancelling, rotations of size .6 | 8 | -.0385(36) | -.0361(31) | 124 | expands |
| G2a | cancelling in a tube of lateral side 8, thermal outside | 12 | -.0873(65) | -.0777(30) | 2,980 | expands |
| G2b | lateral side 6 | 12 | -.0537(44) | -.0484(32) | 466 | expands |
| G2c | lateral side 4 | 12 | -.0303(81) | -.0192(61) | 78 | expands |
| G3 | lateral side 2 | 12 | +.0910(94) | +.1040(48) | .07 | contracts |
| G0 | thermal (typical) | 12 | +.2537(98) | +.2725(89) | below 10^-4 at T = 40 | contracts |

Starts are uniform in the tube. My prediction for side 4 (no expansion, 60 percent) failed; the others held. With side 2 the difference dies out, at 40 percent of the typical rate.
The tube extends over all layers, which is more than a rare region needs: one free layer between two held layers with cancelling staples would do. I did not run that variant.

**How rare.** Not estimated beyond an order of magnitude of the exponent. A tube of side 4 through one free layer constrains about 190 held staples to a ball of radius of the order .5 around the cancelling value. With a density that is bounded this is a probability of the order 10^-2 per staple at best, so 10^-400 or less. The time after which such regions dominate the mean is then thousands of sweeps. No simulation will ever see it, and a proof cannot avoid it.

**What remains true, and what to use instead.**
- For typical coarse fields the difference dies out over the times measured, at all eight couplings. This is the content of the runs, and it is good news for the step.
- A theorem needs a hypothesis that tolerates rare regions. Two forms exist in the program already: good pins with an explicit term for bad ones (Theorem A of YM-GLUE13, (E) of YM-GLUE4), and exact agreement in blocks ((G), (G*)). In the first form the quantity to measure is the probability that a block of the coarse field is good, and the rate on good blocks, with a rule that says what good means before the run.
- A version of the Theorem for a finite time would need, in place of Step 3, a bound on how much Q^t f still depends on the free links: an L^1 Poincare inequality for the conditional law in a ball, with a constant that does not grow with the ball. I do not see how to get it from the hypothesis.
- The same objection applies to weak coupling, in a milder form. With cancelling pins the free layers are free three-dimensional fields, for which the mean difference over starting links should be conserved by the argument given for four dimensions (correction 1 of the registration of YM-GLUE14); I did not check this in three dimensions. A region of size R then loses its difference at a rate of the order R^-2, and the mean over coarse fields decays more slowly than every exponential. So the hypothesis of the Theorem fails at every coupling at which such pins are possible, not only where differences grow.

## 4. Requests to the author

1. Result, items 3 and 4, and "What this means": replace "the mean" for all times by decay for typical coarse fields over a stated range of times, and say that the hypothesis of the Theorem is not met when expanding coarse fields exist.
2. State the order of updates (half-steps of links that share no plaquette) as a hypothesis of the Theorem.
3. Reword the last sentence of Corollary 2.
4. Step 3: the shorter argument, or a reference for the quoted theorem that someone has opened.
5. YM-SYN2: the main line should name the treatment of rare coarse fields as its first open lemma, before the third and fourth direction.

## 5. YM-GLUE15, section 5 (at `5dd942e6`): accepted

Section 5 replaces the norm condition on the action by two conditions on the conditional laws of single blocks, (a') closeness to the laws of S_0 and (b') weak dependence on links that are not pins for S_0, and shortens the proof of the contraction. It had no reader. I read sections 1 to 4 for the definitions and rederived section 5. **I find no error.** What I checked:

1. *The Lemma needs only (b').* A differing link creates differences in a block either as a pin for S_0, or through (b') with the factor eta e^(-kappa d); differences inside the block do not matter, because the block is redrawn; within one step an earlier block acts on a later one only through (b'), since no block contains a pin of another. So Z <= c_1 D + c_2 eta Z as written.
2. *Section 4 needs only (b') and that m is preserved by its own updates.* A block that does not meet A' preserves g m/m(g). A block that meets A' is compared with the update that does preserve it; the two outcomes can differ only inside the block, and the later updates are covered by the Lemma.
3. *The changed run.* For an update outside I the present configuration and the masked one agree at the pins for S_0 and differ only in F_l^+, which the block does not meet (its links are at distance at least R + 3 from l), so (b') gives the stated cost. For an update in I, (a') gives eta. Replacing the updates one at a time, changed ones first, leaves after each replacement two copies that differ inside one block, followed by true updates only, to which the Lemma applies in the form of its Remark. The sum over the blocks outside I converges because lambda < kappa.
4. *The comparison of the two changed runs.* In the changed run an update outside I does not read F_l^+, so it reads no output of a cone block; an update in I that is not a cone block uses the law of S_0 and reads pins outside the reachable sets. So the common part is autonomous. The variables that the cone blocks and the cost read are produced by ancestors, all in I, all with the laws of S_0, from starting values in the box; their joint law with the cone histories is the one of S_0 in the box, and the coupling behind R_T(S_0) extends. This is the paragraph "On G" without coins, as the note says.
5. *Geometry.* A block outside I has a link at distance at least 2R + 2 from l, so its pins are at distance at least 2R + 2 - h >= R + 2, since h <= r <= R.

Two remarks, neither a correction.
- The proof of section 5 is complete only together with the paragraph "On G" of section 3. If section 5 is to replace sections 2 to 4 as the main statement, that paragraph should move into it.
- Both hypotheses are uniform in the pins. Section 3 of this review shows, for the dynamics of YM-GLUE16, what happens to a statement that is uniform only in the mean; the version with exceptional pins that the note asks for at its end is therefore the one a renormalization step will need, and it is the same missing lemma as request 5 of section 4 above.

## 6. Not done, not checked

- No estimate of the probability of an expanding region, and no run with a patch of one layer.
- No run beyond T = 60 for the patches, and no patch at beta = 2.0 or at the other couplings.
- The stability of the growth under arbitrarily small changes of the pins is measured at two sizes of the change and not proved.
- Literature, from memory and not opened: relaxation in a random medium is known to be slower than exponential on average while typical samples relax fast (Griffiths phase), and static correlations in that regime have been controlled by multiscale arguments over good regions. If the main line goes on, someone should find and read these papers before writing a lemma.
