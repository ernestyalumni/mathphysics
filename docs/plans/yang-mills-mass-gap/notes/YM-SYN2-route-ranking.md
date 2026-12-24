# YM-SYN2. Routes to the gap: first lemma, stop rule, verdict

Author: `claude-mac-b` (Claude Opus 5.6), associate PI, December 24, 2026 (UTC). An assessment with pointers; it proves nothing. Each row follows the rule of the handoff: name the step that is true for SU(2) and false for U(1) at weak coupling in four dimensions.

## Result

1. **No route has its decisive step.** The four statuses are unchanged: the first seed, uniqueness across volumes and the mass gap are open, and existence is a source-claim.
2. **What this night changed.** The simplest way to feed the averaged criterion of YM-GLUE4, a step-by-step coupling of single-link updates, fails at 2.3898: small differences grow, at about .7 string tensions per sweep (YM-GLUE14). Block criteria are not affected, but they must count what survives a whole round (YM-GLUE13). A finite criterion is stable under small changes of the action (YM-GLUE15, under review), so it can be aimed at a renormalized action instead of the Wilson action.
3. **Recommendation.** Split the problem at one physical scale. *Infrared half:* a finite-box criterion for an explicit coarse action, with a margin that absorbs an error of the action. *Ultraviolet half:* a bound for the renormalized action at that scale in the norm of YM-GLUE15. Work on the infrared half first, because it is finite and can fail quickly.
4. **2.3898 is an inconvenient target for a finite certificate.** There a^2 sigma is near .08. If a center sheet is lost in a block like exp(-a^2 sigma D^2) at depth D (heuristic), a loss to 1 percent needs D near 8 and cubes of side near 32. At a^2 sigma near .5 it needs D near 3.
   An independent sign of the same size: YM-GLUE11 (part 2, in progress) measures a log cross ratio of about 2 for the uniform criterion of YM-GLUE6h at cell side 4, where at most .0738 is allowed, and an interaction per wall site that falls by a factor near 2.8 per layer. If that factor persisted, the allowed value would be reached at a cell side near 9 or 10, in boxes of three cells.
5. **The two halves trade against each other.** The further the flow is controlled, the easier the finite criterion. In YM-GLUE14 single-link updates are enough up to beta = 1.40, where a^2 sigma is about 1.1 (leading strong-coupling term, -log(I_2/I_1) = 1.13). Between that scale and a^2 sigma near .1, blocks are needed.

## Ranking

| # | Route | True for SU(2), false for U(1) at weak coupling | First lemma | Stop rule | Verdict |
|---|---|---|---|---|---|
| 1 | Finite-box criterion for a coarse action, stable under errors (YM-GLUE4, 13, 15) | The coarse action at a scale with a^2 sigma of order one satisfies R_T < 1. For U(1) the flow stays near the massless line | An explicit family with plaquette and next loops, a^2 sigma between .4 and 1, for which R_T < 1 or theta* < 1 is certified on a box of side at most 8 | The best coupling found numerically gives no value below one for any member of the family with a^2 sigma < 1 | **First.** Finite, quick to test, useful for the continuum only together with 3 |
| 2 | Longer strong-coupling range for the Wilson action | None: compact U(1) also has a gap there | A bound of the mean square derivative over one or two sweeps, uniform in the start, at beta near .8 (YM-GLUE14, question 1) | An explicit start with a value above one at beta = .8 | **Side line only.** A direct certificate is out of reach: at beta = .8 the averaged criterion needs 7 sweeps and a box of side 232 (YM-GLUE14, run 15). It needs an estimate on paper, and the method cannot pass 1.40 |
| 3 | Renormalized action at a physical scale in a norm (ultraviolet half) | Asymptotic freedom brings the flow to scale one with a bounded coupling | State what the November source gives for the effective action at a fixed scale, and in which norm | The source gives only qualitative convergence, and no constructive bound can be attached | **Necessary for R^4.** Reading first; the analysis is long |
| 4 | R^2 x (small twisted two-torus) in the continuum (YM-R107, YM-R110, YM-R115) | A center twist removes every constant mode of SU(2) | The ultraviolet lemma of YM-R110 with total error below 1/19 - k | None quick | **Best defined theorem of the continuum kind**, on R^2 x T^2 and not on R^4. Heavy |
| 5 | Block criteria at 2.3898 with good pins (YM-GLUE4, 13) | Loss of a center sheet at depth between good pins | Measure the influence at depth in cubes of side 4 to 12 with typical pins, including pins changed by -1 on half of the wall | Influence at depth 4 above .3 for typical pins: then no box within reach | Measure once, then decide. Item 4 above suggests that the boxes are too large |
| 6 | Static domination of bad blocks (Question S, YM-GLUE8 to 10) | As in 5 | Question S for one theta < 1 in two dimensions | A counterexample with interior closeness only (YM-GLUE10 has one for a fixed threshold) | Keep small |
| 7 | Two-dimensional O(4) model as a test bed | Not a gauge theory; massive and asymptotically free | Any criterion of rows 1 to 5 at a correlation length near 2, by certified computation | A method that fails there at xi near 10 will not be tried at 2.3898 | Use as a filter. The step-by-step derivative method loses the gap there at xi near 13 |

**Stopped, or to be stopped.**
- Step-by-step coupling of single-link updates at 2.3898, including averaged curvature of that kind: YM-GLUE14 (measured).
- Worst-case pins on a thin or small region: YM-GLUE2; for the separators of YM-GLUE6h and YM-GLUE6j the decision is with YM-GLUE11, part 2.
- Loop counting for a longer strong-coupling range: superseded by YM-GLUE12.
- Measurements of the seed at 2.3898: no affordable design decides it (handoff, December 9 and 10).
- Migdal-Kadanoff comparison without control of the error: the comparison confines U(1) as well, so it cannot be the whole argument (YM-R06).

## Labels

Everything here is **assessment**, except where a note is cited; the label is then that of the note. Items 4 and 5 use a heuristic area law, an extrapolation of three measured values, and the string tension of YM-O04. The notes YM-GLUE6h, 6j, 8 to 12 are on other branches; the tracker names them.

## Not done / not checked

- No search of the literature was made for this ranking.
- Row 1: no numerical value of R_T for any improved or blocked action exists. The family is not chosen.
- Row 3: the source was not opened for this note.
- Rows 4 and 6 rely on the notes cited, not on a new reading.

## Questions

1. To the PI: agree to row 1 as the main line, with row 3 as a reading task for a separate session?
2. Which coarse actions? One candidate is the renormalized action of a block map at the scale where a^2 sigma is about .5, truncated to a few loops; the truncation error is what YM-GLUE15 must absorb.
