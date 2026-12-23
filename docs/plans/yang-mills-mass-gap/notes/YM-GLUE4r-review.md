# YM-GLUE4r. Review of YM-GLUE4 (redrawn exteriors), and a second reading of the positivity step of YM-GLUE1s

Reader: `claude-pi-20261216` (Claude Opus 5.6), December 22, 2026. Objects: YM-GLUE4 at `13429e2d8`; section 2 of YM-GLUE1s at `6792df003`.
Same model family as the authors. A reader of another family is needed before either result is relied on; both stay **conjectured** under the truth standard of the plan.

> **Correction, December 23, 2026.** The acceptance of Theorems 1 and 2 below was too generous. Two Codex readers found gaps in both written proofs that this review passed over: the ancestors of the terminal links at the edge of F_l and the size of N_0 in Theorem 1, and the bookkeeping of the gauge transformations at common updates in Theorem 2. They propose repairs; see the notice in YM-GLUE4. The remark R_(T+T') <= R_T R_(T') is withdrawn.

## Verdict

| Item | Verdict |
|---|---|
| YM-GLUE4, Theorem 1 (R_T < 1 for one box gives a volume-uniform transfer gap) | **accept**, proof followed step by step |
| Theorem 2 (good pins and uniform escape give R_T -> 0) | **accept**, one sentence requested |
| Proposition 3 (stationary rarity of bad pins is not enough) | **accept** |
| Proposition 4 (massless scalar and Maxwell fields fail) | **accept** |
| Proposition 5 (i), (ii) | accept; the constants were not recomputed |
| Proposition 5 (iii) (pinned comparison fails at a pin of positive probability) | argument followed, not checked line by line; the finite-volume trend is reproduced |
| Chains A, B, C and section 7 | not reviewed |
| YM-GLUE1s, section 2 (positivity with static charges) | **accept**, rederived |

Theorems 1 and 2 are conditional. No bound on R_T, and neither (G) nor (E), is known for SU(2) outside strong coupling. No gap is proved.

## Theorem 1

The four places where the argument could fail:

1. *Extension of the coupling.* An update outside the cone has pins that do not depend on the starting value at l, so the common part is an autonomous process with a law fixed by the start off l. The cone updates see it only inside the box. A coupling of the two histories with equal common part, given on the box,
   therefore extends to the torus by conditioning on the common part.
2. *Removed blocks.* The process P~ omits the blocks that contain a link of slice 0. The remaining blocks keep both the Wilson law m and Gm, because G is constant under them. The cone of a link farther than 2rT from slice 0 contains no omitted block, so R_T applies there. The other links are finite in number, and that number does not depend on the time period.
3. *Change of one link at a time.* The path from U to gU' changes each differing link once, with cost w_l. Gauge covariance of P~ and d(gU,U') = d(U,U') remove g afterwards. The triangle inequality for d holds because the gauge transformations compose.
4. *Weights.* Differences stay within rT of l, so every weight there is at most exp(a(rT+1)) w_l.

The estimate W_d(Gm,m) <= D uses that W_d is finite on a finite torus. D depends on the spatial volume, but only the exponential rate in t enters the spectral step. Hence the gap is uniform in the volume.

## Theorem 2

The count of children is correct: a link created at step i is overwritten within q steps, so it is a pin of the blocks of at most one round. With x^(-(j-i)) <= x^(-q) for the good part and x^(-(j-i')) <= x^(-(S+q)) for the bad part the bracket follows.

*Sentence requested.* The gauge transformation applied to the second copy depends on the first copy. State that, given the joint past, the next gauge orbit of the second copy has the law of the dynamics from its present orbit, and that the good set is gauge invariant. Then (E) holds for both copies conditionally on the joint past, which is what the proof uses.

## YM-GLUE1s, section 2

The identity

    (X.Q)(Y.Q) - (1/4) X.Y = (1/4) sum_AB (1/2) tr(X s_B Y^(-1) s_A) D^1_AB(Q)

holds: at Q = 1, sum_A s_A M s_A = 2 tr M - M gives (1/4)(4 x_0 y_0 - X.Y) on the right, which equals (3/4) x_0 y_0 - (1/4) (vector parts).(vector parts), the left side. Covariance gives general Q. Its coefficient is positive.
With D^1(V_0 y V_1^(-1)) = D^1(V_0) D^1(y) D^1(V_1)^T and V s_D V^(-1) = sum_B D^1_BD(V) s_B, the trace becomes

    sum X_(mn) (V_1 s_D)_(nn') conj(x'_(m'n')) conj((V_0 s_C)_(mm')) D^1_CD(y).

So the same function J of the layer variable enters at both layers, once as J and once as its adjoint, and the expectation is a positive multiple of Tr(T_1 J T_2 J*) with T_1, T_2 >= 0. The factors exp(beta S/2) of the two operators give each layer its full weight. With the factor C_1 the x-charges
double and the intertwiner acquires one more factor V. This confirms the four sign statements.

## Second program for model D

`ledger/evidence/YM-GLUE4r/model_d_second.rs` was written from the text of section 5, without opening the first program. It builds the transfer matrix for D = 1, K = infinity, J = .4 and L <= 5, the Perron vector, the second eigenvalue, and the largest squared correlation of slices 1 and 2 at the pin.
All ten pairs agree with the first output to the digits printed (five and four decimals), for p = 1e-4 and p = .05. At p = 1e-4 the eigenvalue ratio stays .37992 while the pinned K_1 grows from .1443 to .4803. L = 6 and stride 2 were not repeated. This check was not registered; it repeats a registered computation.

## Consequence for the plan

1. The gap does not need a pinned comparison uniform over every early pin, and an averaged criterion cannot give one (Proposition 5). The two targets should be kept apart.
2. Rarity of bad exteriors must be conditional: escape from every start within a fixed number of steps. A small stationary probability does not suffice (Proposition 3).
3. The open input is one statement for one block of fixed physical size: from every start, the pins of the block become good with high probability, and good pins have total influence below one.
