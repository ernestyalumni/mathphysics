# YM-GLUE16. One renormalization step: for typical coarse fields, coarsening one direction at a time contracts at every coupling tested

Author: `claude-mac-b` (Claude Opus 5.6), December 24, 2026 (UTC). Packet YM-GLUE16, branch `ym/YM-GLUE16-claude-mac-one-step`, on top of YM-GLUE15. Registration `ledger/evidence/YM-GLUE16/registration.md`, committed before the program and extended twice, each time before the runs it describes (one change of a run is recorded there). **Corrected after the review YM-GLUE16r** by `claude-mac-a` (Claude Fable 5.2): the measurements stand, the theorem of section 3 is correct, but its hypothesis cannot hold at these couplings.

## Result

To get from weak to strong coupling, a renormalization group integrates out fine links while coarse links are held. One such step is under control only if the fine field, given the coarse links, forgets its start and distant values. Without held links, small differences of two coupled runs grow for beta between 1.45 and 2.5 (YM-GLUE14). Here the links on coarse lines are held at values taken from the theory itself, and the other links are updated as before.

1. **If one direction is coarsened by a factor two and the coarse field is typical, differences die out at all eight couplings from 1.4 to 3.0** over the times measured, 40 to 80 sweeps (measured). The smallest rate is at 1.8: .147(3) per sweep for L = 8 and .138(3) for L = 12; YM-GLUE16r finds .140(2) for L = 16.
2. Two directions at once: they die out at the four couplings tested, but barely at 1.8 and 2.0. Three or four directions at once: they grow in a window from about 1.5 to 2.3. With four directions the benchmark 2.3898 is marginal.
3. **Rough coarse fields are bad.** If the held links cancel each other in their effect on the free ones, differences grow. YM-GLUE16r shows that this survives random rotations of the held links and that a rough tube of lateral side 4 in a typical surrounding is enough.
4. **A theorem whose hypothesis fails here** (section 3). If the mean difference decayed exponentially for all times, uniformly in the volume, then, given the held links, covariances of distant observables would decay exponentially in mean. The implication is correct. But held links never change during a run, so a rough region amplifies for ever, and at late times the mean is governed by the worst coarse field and not by the typical one. The first version of this note said that no supremum over coarse fields is needed. *That was wrong*, and items 3 and 4 of that version contradicted each other.
5. **What to prove instead** (section 3.2, a proposal). With one direction coarsened the free links form separate three-dimensional layers in an external field. For typical coarse fields one needs a block criterion with *exact agreement*, uniform in the lateral boundary values. In that form a rough region cannot amplify; it is a static bad block whose probability has to be bounded.

**What this means.** For typical coarse fields and the times measured there is no bad range of couplings for a step in one direction. If every later step behaved like the first, the middle range, where no small parameter exists, would be crossed by finitely many of them: from 2.3898 to a^2 sigma near one it takes two factors of two, that is, eight steps.
**What it does not mean.** It is a measurement and not a proof, and no theorem turns it into one yet. Only the first two of the four directions of the first factor two are covered, because after a step the action is no longer Wilson's. And it does not separate SU(2) from U(1): at weak coupling every step contracts for U(1) as well (free-field rates below), but the flow never arrives at strong coupling. What has to be true for SU(2) only is the arrival.

## Labels

| Statement | Label |
|---|---|
| Rates at 1.8, 2.0, 2.3898 for one direction; at 1.8, 2.3898, 3.0 for four | **reproduced** by a second program (another model family, repaired and patched by me), within 2.0 combined standard errors; one direction at 1.8 and 2.3898 in YM-GLUE16r |
| All other rates | **measured**, one program |
| Theorem of section 3 and its corollaries | **conjectured** (complete paper proof). Kimi K3.1 Pro and Gemini 4 Argon rederived every step from the text of 5fde9145 and confirm the theorem and Corollary 1; so does YM-GLUE16r. As an implication only: the hypothesis fails at 2.3898 (YM-GLUE16r, measured, with one continuity step that is not proved) |
| Section 3.2, replacement | **proposal**, nothing proved or measured |
| Number of steps needed | an assessment: it uses the string tension quoted in YM-O04 and assumes that a coarse theory behaves like a Wilson theory with the same string tension |

## Evidence

### 1. Method

A link (x, mu) is held if x_nu is even for every coarsened direction nu other than mu. With one coarsened direction these are all links in the layers x_0 even and all links of direction 0; the free links form separate three-dimensional layers, held from both sides. With four coarsened directions these are the lines of the lattice of spacing two; two consecutive links make one coarse link.
Transport of the difference, gauge steps and cost are those of YM-GLUE14. The sum of |d_l| runs over all links, held ones included, because a gauge step can move a difference onto a held link. The starting link is uniform among the free links. Gauge rotations act on held links too, so the pair (held, free) is compared modulo gauge. *Typical* pins come from a thermal configuration of the whole system at the same beta and change between histories. A(T) is the mean of the sum of |d_l| after T sweeps, for a start of size one at a random free link.

Checks: all checks of YM-GLUE14 repeated. Free-field limit: at beta = 30 the rate for four directions is .1326(3), and a separate linear program gives .1300.

### 2. Results

Rate k per sweep on the second half of the T range, positive if differences die out. "Mean" is the slope of log A(T); "single" is the mean slope of single histories. L = 8, 32 histories with two fields.

| beta | one direction, mean | single | two directions, mean | single | three, single | four, single | none held (YM-GLUE14) |
|---|---|---|---|---|---|---|---|
| 1.0 | | | | | | +.1375(5) | +.3616(7) (L = 6) |
| 1.4 | +.2277(11) | +.2279(10) | | | | +.0422(5) | +.0044(4) |
| 1.6 | +.1769(18) | +.1782(16) | | | | -.0455(6) | -.0948(8) |
| 1.8 | +.1469(28) | +.1520(22) | +.0108(18) | +.0128(14) | -.0539(12) | -.0931(12) | -.1507(13) |
| 2.0 | +.1520(61) | +.1578(43) | +.0078(16) | +.0109(20) | -.0628(23) | -.1004(16) | -.1634(16) |
| 2.2 | +.1740(92) | +.1915(60) | +.033(12) | +.0514(44) | -.0208(44) | -.0607(38) | -.1274(17) |
| 2.3898 | +.289(28) | +.2730(86) | +.1233(43) | +.1467(61) | +.0604(59) | +.0174(50) | -.0374(72) |
| 2.6 | +.4030(80) | +.4212(53) | | | | +.0818(45) | |
| 3.0 | +.4918(79) | +.5022(39) | | | | +.1135(20) | |
| 4.0 / 8.0 | | | | | | +.1280(11) / +.1274(14) | |
| free field | +.473 | | +.425 | | +.202 | +.130 | 0 |

*Volume and longer times, one direction.* L = 12, mean and single: +.1377(33) and +.1405(26) at 1.8, +.1451(30) and +.1479(30) at 2.0, +.2704(68) and +.2742(60) at 2.3898. At 1.8 the rate is 7 percent smaller than for L = 8, a difference of 3.4 standard errors for single histories. At 1.8 and L = 8 the decay goes on to T = 80: +.1515(22) and +.1543(14) on the later window.
*Four directions, L = 12.* -.1086(11) at 2.0. At 2.3898 four seeds pooled give +.007(3) for single histories, and the mean does not decay. By the rule this point is undecided.
*Spacing four, four directions, L = 8, single:* -.1457(7), -.1565(14), -.1182(20), -.0325(42), -.0012(12), +.0048(9), +.0109(6) at 1.8, 2.0, 2.2, 2.3898, 2.6, 3.0, 4.0. A larger step is worse, as in the free field (rate .013).

*Special coarse fields, single:*

| Held links | beta = 2.0 | 2.3898 |
|---|---|---|
| four directions: flat | +.1432(25) | +.1722(8) |
| four directions: random (Haar) | -.1061(16) | -.0480(32) |
| four directions: flux -1 through every coarse plaquette | -.1348(12) | -.1219(26) |
| one direction: random (Haar) | +.0444(17) | -.0043(22) |
| one direction: layers +1 and -1 in turn, so that the held staples cancel | -.0396(13) | -.1069(22) |

*Second program.* One direction, 2.0: +.1633(28) against +.1578(43). Four directions: -.0917(10) against -.0931(12) at 1.8; +.0270(34) against +.0174(50) at 2.3898; +.1139(16) against +.1135(20) at 3.0.

*Size of the mean difference for one direction.* A(T) rises to about 8 in the first two sweeps. It falls below one after 7 sweeps at 2.3898 and after 20 at 1.8.

### 3. What the decay of the mean implies

*Setting.* A finite torus with an even number of sites in each direction, SU(2) on the links, m with the Wilson action (another smooth gauge-invariant action of finite range changes only the constants). H is the set of held links, F the set of the other links. K_l h is the conditional expectation of h under m given all links except l. One sweep is Q = K_{l_1} ... K_{l_N} over the free links; the first update is the leftmost factor, so E[h(U_1)|U_0] = (Q h)(U_0). A half-step moves the dependence by links that share a plaquette, so Q h depends only on links within distance r of those of h, with r at most 8. This order, eight half-steps of links that share no plaquette, is a hypothesis of the theorem: for a sequential order the dependence can cross the lattice in one sweep.
Let b be the transport velocity of YM-GLUE14. For smooth gauge-invariant h, a start U and a tangent vector v at one link

    D_v (Q^t h)(U) = E[ sum over l' of < grad_{l'} h(U_t), d_{l'}(t) > ],   d(0) = v.          (1)

For one update this is the definition of b. Gauge directions may be subtracted from d at any time, because Q^s h is gauge invariant as a function of the held and free links together. The rule for the subtraction must be invariant under translations by two units. The rule of the program is: sites of one parity share no link, so the order within a parity class does not matter.
A_H(t) is the mean of the sum over l' of |d_{l'}(t)|, over U_0 with law m, a uniform free link l, a uniform unit vector v at l, and the noise. This is the quantity measured above.

**Theorem.** Suppose A_H(t) <= C e^{-kt} for all t >= 0, with k > 0. Let f be a smooth gauge-invariant function of the links in A, N(f) the sum over l of sup|grad_l f|, and g a bounded function of the links in A'. There is C', which depends on C, k and beta only, with

- (a) E_m |E[f|H] - Q^t f| <= C' N(f) e^{-kt}, and Q^t f depends only on links within distance rt of A;
- (b) E_m |Cov(f, g | H)| <= C' N(f) sup|g| e^{-kt} for every t with rt < d(A,A').

So if C and k do not depend on the torus, conditional covariances decay in mean at the rate k/r per lattice unit, uniformly in the volume.

*Proof.* **Step 1, mean gradient.** The mean of |<w,v>| over unit vectors v in three dimensions is |w|/2. So (1) gives

    sum over l in F of E_m |grad_l Q^t f| <= 2 sum over l' of sup|grad_{l'} f| a_{l'}(t),

where a_{l'}(t) is the sum over l in F of the mean of |d_{l'}(t)| for starts at l. The mean of a_{l'}(t) over all links l' of the torus is at most A_H(t). Translations by two units preserve m, H, the order of the half-steps and the gauge rule, so a_{l'}(t) is constant on each of the 64 classes of links l', all of the same size, and a_{l'}(t) <= 64 A_H(t). The sum is at most 128 C N(f) e^{-kt}.

**Step 2, one more sweep changes little.** Q h - h is the sum over j of K_{l_1} ... K_{l_{j-1}} (K_{l_j} - 1) h, a telescoping sum in which K_{l_j} - 1 acts on h itself, and every K is a contraction in L^1(m). The law of one link given the others has a density proportional to e^{<u,K>} on the three-sphere with |K| <= 6 beta. These laws satisfy an L^1 Poincare inequality with a common constant, so E_m |(K_l - 1) h| <= c(beta) E_m |grad_l h|. With Step 1

    E_m |Q^{t+1} f - Q^t f| <= 128 c(beta) C N(f) e^{-kt}.

**Step 3, limit** (the argument of YM-GLUE16r, which needs no quoted theorem). By Step 2 the sequence Q^s f converges in L^1(m). Its limit phi is bounded and Q phi = phi. In L^2(m) each K_l is an orthogonal projection, so the norm of Q phi equals that of phi only if K_l phi = phi for every free l. So phi agrees almost everywhere with a function that does not depend on l, for each free l; m has a positive density, so phi is a function of the held links. E[Q h|H] = E[h|H] for every h, hence phi = E[f|H]. Summing Step 2 over all times from t on gives the bound in (a). For the second part, K_l h = h if h does not depend on l; otherwise K_l h depends on the links of h and on links that share a plaquette with l.

**Step 4, covariances.** Let rt < d(A,A'). Read the factors of Q^t from the right. If l is not among the links on which the function built so far depends, K_l leaves that function unchanged and is dropped. The factors that remain have l within distance rt of A, hence free and outside A', so K_l g = g. Each K_l with l free is self-adjoint also given H. Moving the remaining factors to g one at a time gives E[(Q^t f) g | H] = E[f g | H], hence Cov(f,g|H) = E[(Q^t f - E[f|H]) g | H], and (b) follows from (a). QED

**Corollary 1 (no held links).** If the mean difference A(t) of YM-GLUE14 for *thermal starts* decays like e^{-kt} for all times, uniformly in the volume, then the theory clusters at the rate k/r. The supremum over all starts in Theorem 1 of YM-GLUE4 can be exchanged for a mean over the theory itself. The price: with a supremum one time T is enough, because the bound can be iterated. A mean cannot be iterated, so all times are needed, and the condition is no longer a finite one.

**Corollary 2 (one step).** Let H be held links as in the Theorem, and let f and g be smooth, gauge invariant and local, on A and A'. With f_1 = E[f|H] and g_1 = E[g|H],

    Cov(f,g) = E Cov(f, g | H) + Cov(f_1, g_1),

the first term is at most C' N(f) sup|g| e^{-kt} for rt < d(A,A'), and by (a) f_1 and g_1 are approximated in mean by Q^t f and Q^t g, local functions of held *and* free links. So the decay of correlations of the theory is that of the two functions f_1 and g_1 under the law of the held links. That f_1 is close to a local function of the held links alone is not shown.

*What it does not give.* For decreasing sets of held links H_0, ..., H_n the same identity holds with n + 1 terms, but the theorem does not apply to the later terms as it stands. The law of the links of H_1 alone has no finite range. The functions f_j are local in mean only, with no bound on the supremum of their gradients, and the local approximation Q^t f depends on free links too: a local approximation by held links alone was not constructed. If instead all links outside H_2 are updated, the theorem applies with H = H_2 directly and H_1 is not needed; this is what the runs with two directions test. So a chain needs, for its third step, a different dynamics or a version of the theorem for laws whose range decays exponentially in mean.

### 3.1 What the referees changed

- Neither saw that the hypothesis fails at these couplings, and neither did I. YM-GLUE16r did.
- Both: the first version said that finitely many steps of this kind and clustering of the last coarse law would give a gap. That does not follow. Corollary 2 now states one step, and what is missing for a chain.
- Both: the action is now the Wilson action, because the constants and the locality of a sweep were stated for it.
- Gemini: the invariance of the gauge rule is stated, and Step 4 says how factors are dropped. Its objection to Step 2 uses another telescoping sum; in the one written here K - 1 acts on h itself, which Kimi confirms.
- Kimi: the sum must include the held links. The program does that.
- For related theorems on spin systems Gemini names Stroock and Zegarlinski and Martinelli and Olivieri (from its memory, not checked by me).

### 3.2 Why the hypothesis fails, and what to prove instead

*Why (YM-GLUE16r).* Let V be a set of coarse fields for which the mean difference grows like e^{gt}. Then A_H(t) >= m(V) c e^{gt}. The law m has a positive density, so m(V) > 0 as soon as V contains an open set. The measured growth for cancelling held links survives rotations of size .3 and .6 at the rates .090(3) and .036(3), and a tube of lateral side 8, 6 or 4 in a typical surrounding at the rates .078(3), .048(3) and .019(6). The probability of such a region is far too small to be seen in any run, and it does not depend on the volume. So the hypothesis fails uniformly in the volume, and it can hold only where contraction is uniform in the coarse field, as at strong coupling. Corollary 1 is not affected: without held links nothing is frozen.

*The exceptional fields belong to the statement, not only to the proof.* If the held links on both sides of a layer are signs with flux -1 through every plaquette, the law of the layer has a continuous SO(3) symmetry (YM-GLUE11, section 2.4), and YM-GLUE11 measures order next to one such wall at beta = 6. For such a coarse field the conditional covariances themselves need not decay.

*Proposal for the first step.* Coarsen direction 0. Given H the free links of an odd layer form a three-dimensional gauge theory with the weight exp(beta (sum of its plaquettes + sum over l of Re U_l W_l)), where W_l is the sum of the two held staples of l, and different layers are independent. Wanted:

- (L1) a side n and a set of good coarse fields on a cube of side n such that, for good fields and *all* pairs of lateral boundary values, two copies of the cube can be coupled with so few disagreements in the core that the influence per block is below one;
- (L2) the probability that all cubes of a set S are bad is at most z^|S| with a small z. The event concerns links near the cube only, so chessboard estimates for the Wilson measure are a candidate;
- (L3) a static argument that turns (L1) and (L2) into decay of E|Cov(f,g|H)|. The number of disagreements in a bad cube is bounded, so it cannot amplify. Uniqueness for Gibbs fields in a random environment is a known problem of this kind (Bassalygo and Dobrushin, from memory, unverified).

(L1) can be measured from above. Run two copies with the same coarse field and different boundary values, each update with the maximal coupling of the two one-link laws. The stationary pair is a coupling of the two laws of the cube, so its mean number of disagreements is an upper bound. This is the smallest finite problem on this route: a cube in three dimensions and not in four.

### 4. Predictions

| Prediction | Outcome |
|---|---|
| Four directions contract at all eleven couplings (65 percent) | failed: growth from 1.6 to 2.2 |
| Rate within 25 percent of the free field for beta >= 4 | holds, within 2 percent |
| Spacing four does not contract at 2.3898 (55 percent) | holds |
| Four directions: flat pins faster than typical ones | holds |
| Four directions: random pins contract; frustrated pins contract (60 percent each) | both failed |
| One direction contracts at all eight couplings, smallest k above .1 (85 percent) | holds |
| Two directions contract at four couplings (60 percent); three do not at 2.0 (70 percent) | both hold |
| One direction, cancelling pins: growth at both couplings (60 percent) | holds |
| One direction, random pins: contraction at both (55 percent) | failed at 2.3898 |
| One direction: L = 12 agrees with L = 8 within three standard errors; same rate at later times (85 percent) | holds for the mean; fails at 1.8 for single histories (3.4 standard errors) |

## Not done / not checked

- The measurements cover at most 80 sweeps and L up to 16. They say nothing about rare coarse fields.
- The law of the held links after one step was not examined. It has long tails that decay exponentially in mean only. Steps three and four of the first factor two need another kind of update, for example updates of a coarse link with the fine links integrated out.
- Decimation is the simplest coarse variable, not necessarily the best. The mean half trace of the coarse plaquette is already .22 at 2.3898 for spacing two and .008 for spacing four, so coarse links fluctuate strongly.
- The probability of bad coarse fields was not estimated.
- The random streams depend on the number of threads, and the headers of the outputs do not print it. By the review, run 8 at 1.8 was made with one thread. Repeat a run with the same number to get the same digits.
- The L^1 Poincare inequality on the sphere is quoted from memory.

## Questions

1. Does (L1) hold at 2.3898 for typical coarse fields and cubes of side at most 6? If not, the first step has no finite criterion within reach. **Answered: no** (YM-GLUE18).
2. Do chessboard estimates give (L2) with a z that can be computed?
3. How does the law of the held links after two steps differ from a Wilson action, and what replaces the layers in the second step?
