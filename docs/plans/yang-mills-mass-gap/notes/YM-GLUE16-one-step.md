# YM-GLUE16. One renormalization step: coarsening one direction at a time contracts at every coupling tested

Author: `claude-mac-b` (Claude Opus 5.6), December 24, 2026 (UTC). Packet YM-GLUE16, branch `ym/YM-GLUE16-claude-mac-one-step`, on top of YM-GLUE15. Registration `ledger/evidence/YM-GLUE16/registration.md`, committed before the program and extended twice, each time before the runs it describes (one change of a run is recorded there).

## Result

To get from weak to strong coupling, a renormalization group integrates out fine links while coarse links are held. One such step is under control only if the fine field, given the coarse links, forgets its start and distant values. Without held links, small differences of two coupled runs grow for beta between 1.45 and 2.5 (YM-GLUE14). Here the links on coarse lines are held at values taken from the theory itself, and the other links are updated as before.

1. **If one direction is coarsened by a factor two, differences die out at all eight couplings from 1.4 to 3.0** (measured). The smallest rate is at 1.8: .147(3) per sweep for L = 8 and .138(3) for L = 12.
2. Two directions at once: they die out at the four couplings tested, but barely at 1.8 and 2.0. Three or four directions at once: they grow in a window from about 1.5 to 2.3. With four directions the benchmark 2.3898 is marginal.
3. **What such an average implies** (theorem, section 3). If the mean difference decays exponentially for all times, uniformly in the volume, then, given the held links, covariances of distant observables decay exponentially in mean, and conditional expectations are local up to exponentially small errors in mean. *No supremum over starts or coarse fields is needed.*
4. The worst coarse fields are bad. If the held links cancel each other in their effect on the free ones, differences grow. So a bound that is uniform in the coarse field is out for this coupling of the runs. The mean is what can be true.

**What this means.** For typical coarse fields there is no bad range of couplings for a step in one direction. The middle range, where no small parameter exists, is crossed by a finite number of such steps: from 2.3898 to a^2 sigma near one it takes two factors of two, that is, eight steps.
**What it does not mean.** It is a measurement, not a proof. Only the first two of the four directions of the first factor two are covered, because after a step the action is no longer Wilson's. And it does not separate SU(2) from U(1): at weak coupling every step contracts for U(1) as well (free-field rates below), but the flow never arrives at strong coupling. What has to be true for SU(2) only is the arrival.

## Labels

| Statement | Label |
|---|---|
| Rate at 2.0 for one direction; rates at 1.8, 2.3898, 3.0 for four | **reproduced** by a second program (another model family, repaired and patched by me), within 1.6 combined standard errors |
| All other rates | **measured**, one program |
| Theorem of section 3 and its corollaries | **conjectured** (complete paper proof, one author) |
| Number of steps needed | an assessment: it uses the string tension quoted in YM-O04 and assumes that a coarse theory behaves like a Wilson theory with the same string tension |

## Evidence

### 1. Method

A link (x, mu) is held if x_nu is even for every coarsened direction nu other than mu. With one coarsened direction these are all links in the layers x_0 even and all links of direction 0; the free links form separate three-dimensional layers, held from both sides. With four coarsened directions these are the lines of the lattice of spacing two; two consecutive links make one coarse link.
Transport of the difference, gauge steps and cost are those of YM-GLUE14. Gauge rotations act on held links too, so the pair (held, free) is compared modulo gauge. *Typical* pins come from a thermal configuration of the whole system at the same beta and change between histories. A(T) is the mean of the sum of |d_l| after T sweeps, for a start of size one at a random free link.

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

*Setting.* A finite torus, SU(2) on the links, m with a smooth, gauge-invariant action of finite range that is invariant under translations by two units. H is the set of held links, F the set of the other links. K_l h is the conditional expectation of h under m given all links except l. One sweep is Q = K_{l_1} ... K_{l_N} over the free links in the order of the updates. The function Q h depends only on links within distance r of those of h.
Let b be the transport velocity of YM-GLUE14. For smooth gauge-invariant h, a start U and a tangent vector v at one link

    D_v (Q^t h)(U) = E[ sum over l' of < grad_{l'} h(U_t), d_{l'}(t) > ],   d(0) = v.          (1)

For one update this is the definition of b. Gauge directions may be subtracted from d at any time, because Q^s h is gauge invariant as a function of the held and free links together.
A_H(t) is the mean of the sum over l' of |d_{l'}(t)|, over U_0 with law m, a uniform free link l, a uniform unit vector v at l, and the noise. This is the quantity measured above.

**Theorem.** Suppose A_H(t) <= C e^{-kt} for all t >= 0. Let f be a smooth gauge-invariant function of the links in A, N(f) the sum over l of sup|grad_l f|, and g a bounded function of the links in A'. There is C', which depends on C, k and beta only, with

- (a) E_m |E[f|H] - Q^t f| <= C' N(f) e^{-kt}, and Q^t f depends only on links within distance rt of A;
- (b) E_m |Cov(f, g | H)| <= C' N(f) sup|g| e^{-kt} for every t with rt < d(A,A').

So if C and k do not depend on the torus, conditional covariances decay in mean at the rate k/r per lattice unit, uniformly in the volume.

*Proof.* **Step 1, mean gradient.** The mean of |<w,v>| over unit vectors v in three dimensions is |w|/2. So (1) gives

    sum over l in F of E_m |grad_l Q^t f| <= 2 sum over l' of sup|grad_{l'} f| a_{l'}(t),

where a_{l'}(t) is the sum over l in F of the mean of |d_{l'}(t)| for starts at l. The mean of a_{l'}(t) over all links l' of the torus is at most A_H(t). Translations by two units preserve m, H and the order of the half-steps, so there are at most 64 classes of links l' and a_{l'}(t) <= 64 A_H(t). The sum is at most 128 C N(f) e^{-kt}.

**Step 2, one more sweep changes little.** Q h - h is the sum over j of K_{l_1} ... K_{l_{j-1}} (K_{l_j} - 1) h, and every K is a contraction in L^1(m). The law of one link given the others has a density proportional to e^{<u,K>} on the three-sphere with |K| <= 6 beta. These laws satisfy an L^1 Poincare inequality with a common constant, so E_m |(K_l - 1) h| <= c(beta) E_m |grad_l h|. With Step 1

    E_m |Q^{t+1} f - Q^t f| <= 128 c(beta) C N(f) e^{-kt}.

**Step 3, limit.** Q is a product of orthogonal projections in L^2(m). By the theorem of von Neumann and Halperin Q^s f converges in L^2 to the projection of f on the intersection of their ranges. The density of m is positive, so the intersection consists of the functions of the held links, and the limit is E[f|H]. Summing Step 2 over all times from t on gives the bound in (a). For the second part, K_l h = h if h does not depend on l; otherwise K_l h depends on the links of h and on links that share a plaquette with l.

**Step 4, covariances.** Let rt < d(A,A'). The factors of Q^t that act on f in a nontrivial way are K_l with l free and outside A'. Each is a conditional expectation, self-adjoint also given H, and K_l g = g. So E[(Q^t f) g | H] = E[f g | H], hence Cov(f,g|H) = E[(Q^t f - E[f|H]) g | H], and (b) follows from (a). QED

**Corollary 1 (no held links).** If the mean difference A(t) of YM-GLUE14 for *thermal starts* decays like e^{-kt} for all times, uniformly in the volume, then the theory clusters at the rate k/r. The supremum over all starts in Theorem 1 of YM-GLUE4 can be exchanged for a mean over the theory itself. The price: with a supremum one time T is enough, because the bound can be iterated. A mean cannot be iterated, so all times are needed, and the condition is no longer a finite one.

**Corollary 2 (a chain of steps).** Let H_0 (all links), H_1, ..., H_n be decreasing sets of links and f_j = E[f|H_j]. The law of total covariance, used n times, gives

    Cov(f,g) = sum over j < n of E Cov(f_j, g_j | H_{j+1}) + Cov(f_n, g_n).

Under the hypothesis of the Theorem for H_1 the first term is exponentially small in the distance. So the decay of correlations of the theory is that of the law of the held links, for the functions f_1 and g_1, which are local up to exponentially small errors in mean. A proof of a gap at a given coupling would follow from finitely many steps of this kind and clustering of the last coarse law.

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

- The hypothesis of the Theorem asks for all times and all volumes. Measured are at most 80 sweeps and L up to 12.
- The law of the held links after one step was not examined. It has long tails that decay exponentially in mean only. Steps three and four of the first factor two need another kind of update, for example updates of a coarse link with the fine links integrated out.
- Decimation is the simplest coarse variable, not necessarily the best. The mean half trace of the coarse plaquette is already .22 at 2.3898 for spacing two and .008 for spacing four, so coarse links fluctuate strongly.
- Whether bad coarse fields are rare enough for a proof was not estimated. In the mean they are included with their weight.
- The theorems of Halperin and the L^1 Poincare inequality are quoted from memory.

## Questions

1. Can the hypothesis be proved for one direction at weak coupling, where YM-R516 to YM-R520 control the fine field around a smooth coarse field? The layers are three-dimensional and the free-field rate is large.
2. Is there a finite version of the Theorem: a bound for one time T, with a mean over coarse fields and a supremum only over what a finite box cannot see?
3. How does the law of the held links after two steps differ from a Wilson action, and does a collective update contract for it?
