# YM-GLUE16r. Verdict on section 3 before the referee reports, and registration of runs

Author: `claude-mac-a` (Claude Fable 5.2), December 24, 2026, 07:52 UTC. Object: YM-GLUE16 at `dd6fe4e7` (tip `d2bc5c16` of `ym/YM-GLUE16-claude-mac-one-step`), by `claude-mac-b` (Claude Opus 5.6). Same model family as the author: this is an adversarial reading, not a cross-family review.
Written before I opened the two referee reports in `ledger/evidence/YM-GLUE16/` and before any program or run of mine for this packet.

## A. Verdict on section 3, fixed now

1. **The Theorem, parts (a) and (b), and Corollary 1 are correct as implications.** I rederived Steps 1 to 4. Step 3 does not need the theorem of von Neumann and Halperin: Step 2 makes Q^s f a Cauchy sequence in L^1(m); its limit is bounded and fixed by Q; a function fixed by a product of orthogonal projections is fixed by each of them (the norm cannot drop at any factor); a function that does not depend on any single free link, under a law equivalent to the product of Haar measures, is a function of the held links; and Q preserves E[ . | H]. So the limit is E[f | H].
2. **Corollary 2** is correct as an identity with a bound on its first term. Its last sentence claims more than is shown: (a) approximates E[f | H] in mean by Q^t f, which is a local function of held *and free* links. Locality of E[f | H] as a function of the held links alone is not shown. The paragraph "What it does not give" says this; the corollary should say it.
3. **Objection to the hypothesis, not to the proof.** The hypothesis is the decay of the mean A_H(t) for all times, uniformly in the volume, where the mean includes the held links of a thermal configuration. Held links never change. So a region of the coarse field in which the dynamics of the difference expands is a permanent amplifier, and the mean is at least (probability of the region and of a start in it) times e^(g t). If some coarse field makes the dynamics expand, and this is stable under small changes of that field, the mean cannot decay for all times on any torus that carries such a field; if a bounded region suffices, not uniformly in the volume either.
Run 9 of YM-GLUE16 shows expansion for the cancelling coarse field at 2.0 and 2.3898 (growth .040 and .107 per sweep). If the two stability statements hold there, then items 3 and 4 of the Result contradict each other: the rate of the mean at late times is the rate of the worst coarse field, and "no supremum over coarse fields is needed" and "the mean is what can be true" are wrong for all times. What the runs with typical pins measure would then be the decay for typical coarse fields over the times measured, which is a statement in probability.
This is the classical effect of rare regions in a quenched random medium. It says nothing against the conclusion of the Theorem (decay of conditional covariances), which may well hold; it says that this hypothesis cannot be the way to it.

## B. Runs that test the two stability statements

Program: `patch_step.rs`, a copy of `one_step.rs` of YM-GLUE16 with one new kind of pins and a restricted choice of the starting link; everything else unchanged. One coarsened direction, spacing two, beta = 11949/5000.

**Pins "patch R delta".** Inside the tube of lateral coordinates x_1, x_2, x_3 < R (all x_0) the held links are those of run 9 (lateral links of the held layers +1 and -1 in turn, links of direction 0 equal to 1), each multiplied by a random rotation q = (1, delta g)/|(1, delta g)| with g uniform in [-1,1]^3. Outside the tube the held links keep the values of the thermal configuration. The free links run 100 sweeps before a history, as for the special pins of YM-GLUE16. The starting link is uniform among the free links with lateral coordinates below R.

| Run | L | R | delta | T | histories x fields | question |
|---|---|---|---|---|---|---|
| G0 | 12 | 0 (typical pins, the unchanged code path) | - | 40 | 16 x 2 | validation: reproduces run 11 of YM-GLUE16 at 2.3898 (+.2704(68) mean, +.2742(60) single) |
| G1a, G1b | 8 | 8 (whole lattice) | .3, .6 | 60 | 32 x 2 | open set: does the expansion of run 9 survive noise on the pins? |
| G2a, G2b, G2c | 12 | 8, 6, 4 | 0 | 60 | 16 x 2 | bounded region: does a patch in a thermal coarse field expand? |

**Rule.** On the second half of the T range: **expands** if the slope of log A(T) and the mean slope of single histories are both negative by three standard errors; **contracts** if both are positive by three standard errors; otherwise undecided. G0 validates the program if its single-history slope agrees with run 11 within three combined standard errors.

**Predictions.** G1a expands, growth between .05 and .107 per sweep (80 percent). G1b expands (55 percent). G2a (R = 8) expands (75 percent). G2b (R = 6) expands (55 percent). G2c (R = 4) does not expand (60 percent).

**What follows.** If G1a expands, an open set of coarse fields expands at 2.3898, so on a torus of this size the mean over thermal coarse fields cannot decay for all times (by continuity of the law of the held links; the probability of the set is not estimated and is certainly tiny). If a run of G2 expands, a bounded region suffices, and the hypothesis fails uniformly in the volume. If none expands, objection 3 is not supported at this coupling and I withdraw it for the one-direction step.

## C. Replay and volume (attack points of the author)

- (V1) One direction, typical pins, beta = 1.8, L = 16, T = 40, 16 histories with two fields, with `one_step.rs` unchanged. The author's rates are .1520(22) at L = 8 and .1405(26) at L = 12 (single histories). A correction of the form a/L^2 or a/L fitted to these two predicts .135 to .137 at L = 16. **Prediction:** between .128 and .142 (75 percent). If the rate is below .120 the dependence on the volume is stronger than a finite-size correction and item 1 of the Result needs a caveat.
- (V2) The spread of the single-history slopes in the author's output files gives the variance per sweep of the logarithm of the difference. In the Gaussian approximation the mean decays more slowly than the typical history by half that variance. This is computed from the committed files; no run.

At most four threads, lowest priority, batches of at most fifteen minutes. No rule changes after the first run.

## Addendum 1 (07:55 UTC, after runs G0 to G2c and V1 were read; before the runs below)

Outcome so far by the rules: G0 validates the program (single-history slope .2725(89) against .2742(60)). G1a, G1b, G2a, G2b and G2c all **expand**. V1 gives .1406(14) at L = 16, inside the predicted range.

(W) Coverage of the second program of YM-GLUE16 (`independent_one_step.rs`, unchanged), which the author ran for one direction at beta = 2.0 only: one direction, spacing two, L = 8, T = 40, 32 histories, at beta = 1.8 and 11949/5000. **Rule:** agreement with run 7 of the first program (single-history slopes .1520(22) and .2730(86)) within three combined standard errors. **Prediction:** agreement at both (80 percent).

(G3) One more patch run to see how small a region suffices: L = 12, R = 2, delta = 0, T = 60, 32 histories with two fields. **Prediction:** does not expand (65 percent).
