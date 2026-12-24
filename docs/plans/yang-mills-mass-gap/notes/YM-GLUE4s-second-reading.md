# YM-GLUE4s. Second reading of Theorems 1 and 2 of YM-GLUE4 (rewritten version, 3d62f315d)

Readers: `claude-mac-b` (Claude Opus 5.6, same model family as the author) and Gemini 4 Argon (another family, instructed to find an error), December 23, 2026.

## Result

**Verdict: accept both proofs.** Neither reader found an error. Four clarifications are proposed; each supplies a sentence and changes no statement. The hypotheses R_T < 1, (G) and (E) remain unknown for SU(2) outside strong coupling, so nothing here is a gap at beta = 2.3898.

## Labels

Theorems 1 and 2: **conjectured** (paper proofs), read by the author's family and by one other family. Propositions 3 and 4: rederived by me, no error. Proposition 5: (i) and (ii) rederived, (iii) read.

## Evidence

**Theorem 1.** Rederived:

- *Box.* Cone blocks of step j, with their pins, lie within R_j + 1 of l. Ancestors add at most h_i for each earlier step. So everything read lies within 2R + 1, with end points within 2R + 2, and a period of 4R + 8 is enough.
- *Extension of the coupling.* Draw the common part C on the torus and the two cone histories from the box coupling given B. Each marginal is right, because a cone history depends on C only through B. Off F_l^+ the two results agree and g acts trivially, so delta bounds d.
- *Contraction.* d is an invariant pseudometric. The infimum is attained, since the count is an integer and the gauge group of the box is compact. The path from U to gV changes d(U,V) links.
- *Covariance.* Two backward cones share a seed only if one block lies within jR of both supports. This is excluded by the distance 2jR.
- *Spectrum.* The factor |A_j|^2 grows polynomially in t at a fixed spatial torus and does not change the rate.

**Theorem 2.** Rederived:

- *Second run.* At a cone block the new value of Y'' is g^{-1} X, where X has the heat-bath law at the pins gz'' of Y'. By covariance this is the heat-bath law at z''. The transformation h may depend on the drawn pair and cancels. So Y'' is a true run given the past, and (E) applies to it. Good sets are gauge invariant, so the pins of Y' are good exactly when those of Y'' are.
- *Reset.* If a link at a site x with g(x) != 1 lies in a common block W, all links at x lie in W: the links at x are connected through plaquettes at x, and a neighbor outside W would be a pin of W in D_{j-1}.
- *Count.* A link acts as a pin during at most one round, so the good children have total weight at most theta. For bad pins the condition is imposed at time j-1-S, the two runs give 2 tau, and the sum of |W| over the blocks near a differing link is at most w. Summation with x^{-j} gives exactly the bracket of the theorem.

## Proposed changes

1. *Persistence of the rule for g* (Gemini, item 1). Add: "If g(x) is not reset at step j, no link at x lies in a common block, by the argument just given. So every link at x that is updated is an output of a cone block, and all links at x stay in D_j."
2. *Definition of theta* (Gemini, item 2). Say that the sum runs over all translates of the blocks of one round, since a link can be a pin of two translates of the same step.
3. *Definition of w* (Gemini, item 3). Say that the distance from a block to a link is the minimum over the links of the block.
4. *Theorem 1, step 2.* Say why the infimum in d is attained.

## Not done / not checked

- YM-GLUE6 was not read again; the note repeats its steps 2 to 5 in full.
- Sections 6 and 7, except Proposition 4. Model D was not recomputed.
- Qwen 4 Max was also asked and exceeded its output limit.
- Gemini's item 4 raises a doubt about shared seeds and withdraws it. Its full report is in `ledger/evidence/YM-GLUE4s/`.
