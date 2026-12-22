# YM-CMV7root. The root variance inequality at arbitrarily fine openings: source inputs, admissible defect, and the missing statement

> **Review notice, December 22, 2026.** Independent review (`58752c81a`): Theorem 4.2 is **accepted with changes** as a conditional reduction. The five precisions in its verdict (joint reflected process and weak
> approximation; the upper energy bound; the order of limits for the native rate; the dominant atom of the auxiliary invariant field and its missing identification with a source character; the late root opening in Corollary 4.5)
> are part of the statement and are not yet written into the text below.

Packet A2, December 21, 2026. Author: Claude Opus 5.5 (`claude-opus55-cmv7root`). Base: master 087cfdb1a. November source: `OpenAI-YM-20261104` at c1bb5a5566b2bad9d593980d470439f815895317, read only; its paths below are relative to `lean/`.

## Result

1. **The root inequality is not proved here, and the November source does not supply it.** The sections below give its exact form, the size of defect it can tolerate, and the statement that is missing.
2. **CMV7ar (744da7eae) is ACCEPTED as a conditional lemma.** It covers the exterior comparison of CMV7 Section 4 and CMV7a Section 4, the posterior bisection of CMV7a Section 3, and the localization of CMV7b. Four non-blocking additions are listed in Section 1. Three source facts that earlier reviews left unchecked are now read at the pin: uniform tag masses on the good branch, tag-independent predictions there, and translation and reflection covariance of the native kernel.
3. **What the producer grants (Section 2).** The output law at every level is an exact pushforward, with budgets uniform in the cutoff and the period. The period and volume returns carry no rate. The only quantitative infrared statement I found is `light_bound`: spectral mass at most M_w u^2 in energies (0, u], for each fixed word w. The massless free field satisfies it.
4. **The defect does not have to be smaller than every power of a_k on the root route (Section 4.1).** That condition (interface I3 of the R552an review) belongs to the chain R552an/aq/ar, where the bounded replacement and the variance estimate sit at the same opening. In R552bd/be the template stays at a fixed earlier level while the opening is refined, so a vanishing defect is enough.
5. **A fixed defect is enough (Theorem 4.2).** Suppose the root inequality holds for all bounded tests on every fixed window, with coefficient omega and returned defect at most theta omega/4 for one theta < 1. The value omega/4 is the trivial one, since Var u <= osc(u)^2/4. If the returned law has a single phase, the inequality then holds with zero defect on every evolved template, with coefficient at least (2/pi)(1 - theta)^2 omega. For theta < 8/9 and several phases, the same holds in one dominant phase.
6. **One fixed opening per window is enough (Corollary 4.5).** With CMV7 and CMV7a, the root inequality may be posed for each window size J at a single opening k_0(J). A fixed earlier defect is allowed there if it is below the trivial value by a fixed factor.
7. **Equivalent qualitative form (Proposition 4.6).** The root inequality holds with some omega > 0 and theta < 1 exactly when there are no *balanced slow tests*: no tests with values in [0, 1] whose variance tends to 1/4 while their block energy tends to 0, as the window grows.
8. **Both required failure cases fail (Section 5).** The massless Gaussian field has explicit balanced slow tests, so it violates the root inequality for every omega > 0 and every theta < 1. The four-dimensional U(1) Coulomb phase must violate it too, conditional on the cited masslessness theorem. Hence no proof can use only the structural inputs that these models share.

No mass-gap claim is made.

## Labels

- 1, 3: **source-claims**, opened at the cited lines. The absence statements rest on a keyword search and on reading the interface files, not on a reading of all 37,657 files.
- 2: **conjectured** (paper lemma; now accepted by a same-family and a cross-family reader). The three source facts: **source-claims**, opened.
- 4: **conjectured** (paper; it restates the order of limits already present in R552bd/be).
- 5, 6, 7: **conjectured** (new paper proofs, no independent review). They inherit the unreviewed native inputs named in Section 4.
- Profile values and the finite-N approach to the limit: **computed** by one author (T1, T2; Section 7).
- 8, Gaussian: **conjectured** (paper proof), constants **computed** (T3, T3d). U(1): **conjectured**, conditional on a theorem whose abstract only was read.
- Novelty of Theorem 4.2 is not claimed. Gozlan, Roberto and Samson (arXiv:1305.4331, abstract read) prove the analogous statement that a nontrivial dimension-free concentration property is equivalent to a Poincare inequality.

## Evidence

### 1. Audit of CMV7ar

Reviewed text: `YM-CMV7ar-two-source-reveal.md` on master. It differs from 9a69a26c6 only in two re-cited hashes.

| Step | Check | Verdict |
|---|---|---|
| Initial infection | It is the complement of the tile neighborhood of T of radius b/2. Since dist(T, S) >= b, it contains S with an unused margin b/2, so the first windows meet no changed constraint | verified |
| Separator width | Strip at tile distance d+1 to 2d+1 from the infected set, q >= 3d+2. A factor of tile diameter d meeting the strip lies at distances 1 to 3d+1 <= q. No factor meets both distance <= d and distance >= 2d+2 | verified |
| Disconnected T, two sources | The distance to the infected set changes by at most one along a tile path, so every path from any infected component to any component of T crosses the strip. The strip need not be connected | verified |
| Success | Every changed observation, pin and false-window constraint is on the infected side. True windows factor over links. Strip tags are uniform. The protected factors coincide, so all of T is coupled identically | verified |
| Marginals | Each query uses its own conditional law, so both completed hidden laws are exact. (a, c) and (a', c) are each distributed as the original (A, C) | verified |
| Failure paths | Seeds advance at most q + R tiles. The first three categories are single events of a completed marginal, so the trial costs epsilon_a once each. Random failures use the marked-query supermartingale | verified |
| Trial transfer | TV(R_P, R_Q) <= 3 epsilon_a, and the swap identity gives 6 epsilon_a in total | verified (rederived) |
| Nonlocal boundary factor of R552ayr2 | It is supported on the collar C_I outside the trial interior I. With C_I in S it lies in the initial infection and cancels from the protected conditional law. Tests, reads and the separator stay inside I | verified |
| Rate | With b of order (1+s)^2 tiles, log V_0 = O(s) and rates at least c P^(2/3), (1) gives CMV7a (3) | verified |

**Coverage of each use.**

- *CMV7 Section 4 and CMV7a Section 4 (exterior comparison).* T is the fine exterior of the near cube in Lambda. S is the read support of the changed cube, the complement of Omega, and C_I. Covered.
- *CMV7a Section 3 (bisection).* T is one exclusive part, fine and tag variables included. S is the support of the other part's pins, the complement of the observed window, and C_I. Common lateral pins belong to C, and a rough one is an intrinsic failure under the completed marginal. Covered by the clause on extra hidden pins. The outward exploration of R552ayr2 Section 4 is an alternative; there C_I sits on the protected side, which is also valid because it is common to both laws.
- *CMV7b Section 1 (localization).* T is the primitive support, with one source. Covered.

**Requested additions (non-blocking).**

- **A1.** State the threshold on b: b/2 must exceed the stopping margin plus q + R, so that c > 0 in (1).
- **A2.** State the entropy condition: with D_0 the expanded degree, a fixed fraction of min(r_beta, log(1/epsilon_c)) must exceed log(2 D_0).
- **A3.** Add one sentence for the bisection and localization uses, as above. The Application section treats only the exterior comparison.
- **A4.** Cite the source for the tag hypothesis: `YM/RG/Patch.lean` 142-145 and 171-173 (uniform mass when `usesMin` or `usesBest` holds), 147-149 and 167-169 (frame and prediction independent of the tag on that branch).

**Covariance, now read.** `YM/RG/History.lean` 113-116 (`BlockControl.symmetric`) holds for every signed axis permutation s and every coarse site b, and `pull` is composition with x -> s x + b (`YM/Lattice/Path.lean` 143-146).

- With s the identity this is translation covariance by every coarse lattice vector.
- With s the time flip it is reflection through x_0 = b_0/2 for every coarse b.
- Composed over the levels, it gives the covariance used in CMV7 (shifted grids), CMV7b Section 4 and R552be Section 1 (reflection at an integer time). It closes the corresponding items under "Not checked" in the CMV7 review and C11 of the R552an review, at the level of source-claims.

### 2. What the November producer grants

| Input | Location | Content | Quantifiers |
|---|---|---|---|
| Kernel | `YM/RG/Block.lean` 27-40, 44-46, 63-67 | per-site and per-edge tags, product likelihood, independent positive bond noise | exact, every step |
| Law at level m | `YM/RG/History.lean` 214-218, 225-231 | exact push of the level m+1 density; bare Wilson density at m = N | all N, p, m < N |
| Budgets | `YM/RG/History.lean` 70-77, 204-209 | coupling in [hatBeta/2, 2 hatBeta]; regular budget hatBeta^(-11/10); forced budget exp(-P^(1/5)), P = exp((log log hatBeta)^2) | all N, p and m <= N |
| Activities | `YM/RG/Activities.lean` 62-66, 98-111 | real-valued forced terms bounded in absolute value; no sign | same |
| Endpoint | `YM/RG/History.lean` 98-99, 230 | hatBeta_m > 1 and small threshold at every m; coupling at level 0 equals a fixed number `bar` | all N, p |
| Mesh return | `YangMills/FiniteVolume.lean` 33-42; `YangMills/WilsonLattice.lean` 70-77 | N to infinity at fixed period | threshold depends on period, word, compact set and tolerance; no rate |
| Volume return | `YangMills/VolumeLimit.lean` 9-16; `YangMills/Existence.lean` 20-26, 41-46 | a subsequence for each requested sequence of volumes | no rate, no uniqueness |
| Phases | `YangMills/Phases.lean` 40-48 | translated words factorize into an average over phases as the time separation grows, after both returns | qualitative |
| Vacuum of one phase | `YangMills/Wightman.lean` 228-236 | forward cone and unique invariant vector | no lower edge of the spectrum |
| Infrared shell | `YM/EveryPhase/Light.lean` 221-222; `YM/EveryPhase/Decay.lean` 173-177; `YM/EveryPhase/Extension.lean` 50-56 | spectral mass in energies (0, u] at most M_w u^2, and heat decay M_w s^(-2) | uniform in the phase; M_w depends on the word |

**What is absent.**

- *Stated by the authors.* The repository README, line 15, says that neither comparator proves a mass gap or uniqueness of the infinite-volume limit and its vacuum sector, and that both "would require significantly more control over the infrared behaviour".
- *Search.* In `YM` and `YangMills` I found no conditional-variance lower bound, block or Dirichlet form of a law, total-variation or relative-entropy comparison of conditional laws, influence matrix, or volume-uniform decay estimate. "Mass gap" (4 files) and "spectral gap" (2 files) occur in comments; the ones displayed are disclaimers, apart from one heading about graded labels.
- *Variances.* The native variance inequalities I found are contractions, which bound a variance from above: `YM/Integration/WilsonMacroscopicRichCaptureVariance.lean` 82-84 (the pullback to a finer level has no larger L^2 norm) and `YM/Integration/WilsonRegisteredConditionalCenter.lean` (`income`). The root needs the opposite direction.

**Consequences.**

- **(2.1) No volume power or decay rate may be attributed to the source at the root.** All superpower rates in CMV7a come from the paper chain R552aw to ayr2.
- **(2.2) The stated budgets are far larger than powers of a_k.** Since hatBeta is affine in s = log(1/a_k), the regular budget is a power of 1/s. The forced budget exceeds every fixed power of a_k eventually, because (log log hatBeta)^2 = o(log s). A defect of size o(a_k^b) for every b can never be read off `Conv`.
- **(2.3) The quantitative ultraviolet statements stop at level 0.** Every coupling is at least `bar`/2 in the weak-coupling band. At scales above the level-0 spacing the interface contains only qualitative statements, bounds depending on the word, and the shell bound.
- **(2.4) The positivity seed is too weak.** CMV7c (8) gives a block coefficient exp(-2 rho #links) on a window of side J at opening k. Its negative logarithm is of order s J^4 e^(4s), whereas that of the UV tail of CMV7a (3) is P^(2/3)(1+s)^2. The tail therefore exceeds the trivial coefficient, and the reverse recursion cannot be started from positivity alone at any fine opening.

### 3. The root inequality

**Law.** nu is the law of the native output Y_k: the ordinary periodic Wilson law at cutoff N and issued period p, pushed down by the actual kernels to level k, with all unobserved variables integrated. It is not the Wilson law at level k, a trial law, or a pinned law. Write L = limsup over the issued periods of limsup over N, at fixed k.

**Geometry.** Cubes V_z of side n sites with 0 < ell_- <= n a_k <= ell_+, all translates z. D_J is the box of physical radius J ell_+ about the origin. For a test u on D_J,

    E_J(u) = n^-4 sum_z E_nu Var(u | Y on D_J outside V_z).

This is the free marginal form of R552be and CMV7 (5). It averages over all translates, so the seam obstruction of R552ir Section 2 does not apply. Conditioning on more variables lowers each term, so E_J(u) decreases in J.

**Tests.** U_J is the set of real gauge-invariant measurable functions of Y_k with values in [0, 1] and support in D_(J/2). They may vary with every regulator.

**Root inequality R(omega, theta).** Here omega > 0 and 0 <= theta < 1 are constants independent of J and k. For every J,

    limsup_k L sup_{u in U_J} [ omega Var_nu(u) - E_J(u) ] <= theta omega/4.          (3.1)

- *Order of limits.* J is fixed first; then N at fixed period, then the issued periods, then k along one sequence of openings common to all J. J grows last.
- *Defect.* In the notation of CMV7 (5), the global-range defect eta_c is at most theta omega/4 after the returns. The value theta = 1 carries no information, because Var u <= 1/4.
- *R552be (2) and CMV7c (1)* restrict to u = (1 - tau_{-2})U, allow conditioning on a separated future slab, and require a vanishing defect.

### 4. How small must the defect be?

Native inputs used in this section, all from unreviewed or conditionally reviewed notes:

- (N1) disjoint seed cones, whose physical expansion from level k tends to zero, and the resulting fine pairing (R552ai Section 1, R552be Section 1);
- (N2) mean collar error delta_W with L delta_W -> 0 (R552az (4), R552ba);
- (N3) the propagation bounds R552be (4)-(5), with Q_0 = 7^4 e^3;
- (N4) the determining family and the common Gram space (R552am Sections 3-4, R552bd Section 4).

#### 4.1 Order of limits: interface I3 is not binding on the root route

The R552an review states that the infrared defect must be smaller than every power of a_k, because the bounded replacements grow like B_k ~ a_k^(-D). That is correct for R552an, R552aq and R552ar, where the replacement of the native word sits at the opening k at which the variance estimate is used, so B_k^2 multiplies the defect.

In R552bd Section 4 and R552be Section 4 the order is different:

1. Fix a level l and a normalized template A(Y_l). Its bound B_l is fixed.
2. Fix the delay m. Pull A back to Y_k by conditional expectation; the range does not grow, and the physical support and the count s_0 stay bounded in k.
3. Take the returns, then k to infinity. In R552be (5) the defect enters as (epsilon_k/omega)^(1/2) times a constant depending on (A, l), at fixed evolution time v = m/(Q_* ell_+).
4. Let m grow, which gives the exclusion for this template with a rate independent of l. Finally use R552am (4) and let l grow.

Only L epsilon_k -> 0 is used. Hence:

- The defect condition of R552be (2) and CMV7c (1) as written, a vanishing returned defect, is sufficient. No strengthening is required.
- The conditions "smaller than every power of a_k" and "A > 4D(1 + Q/(2 omega))" apply only if one insists on the single-opening chain R552an/aq/ar. The root route does not need that chain.
- This agrees with CMV5 Section 2, which makes the same point for fixed intermediate levels.

This corrects the reading of I3 as the binding interface of the program. It does not contradict any inequality of the R552an review.

#### 4.2 A fixed defect suffices

**Profile function.** Let G be standard normal. For kappa > 0 put

    Theta(kappa) = 4 sup_chi { Var chi(G) - kappa E|chi'(G)|^2 },

over C^1 functions chi from R to [0, 1] with Lipschitz derivative. Let c*(theta) = inf{ kappa : Theta(kappa) <= theta }.

**Lemma 4.1.**

- (a) Theta is convex and nonincreasing, Theta(0+) = 1, and Theta(kappa) = 0 for kappa >= 1.
- (b) For kappa < 1, Theta(kappa) >= P(|G| > h). Here psi is the odd solution of psi'' - g psi' + psi/kappa = 0 with psi'(0) = 1, and h is the first positive zero of psi'. In particular c*(0) = 1.
- (c) Theta(kappa) >= 1 - (pi kappa/2)^(1/2), hence c*(theta) >= (2/pi)(1 - theta)^2.

*Proof.* (a) A supremum of affine nonincreasing functions is convex and nonincreasing. Steep profiles give the limit at 0. The Gaussian Poincare inequality gives the value for kappa >= 1.

(b) Take chi = 1/2 + psi/(2 psi(h)) on [-h, h] and the constants 0, 1 beyond. It is C^1. Integration by parts with weight the normal density, using psi'(h) = 0, shows that the interval [-h, h] contributes zero to Var chi - kappa E|chi'|^2. The tails contribute P(|G| > h)/4.

(c) Use the variable y = sgn(g) P(|G| <= |g|), uniform on (-1, 1). Since dy/dg is twice the normal density, which is at most (2 pi)^(-1/2), E|chi'(G)|^2 <= (1/pi) int (d chi/dy)^2 dy. Take chi = 1/2 + (1/2) sin(pi y/(2a)) for |y| <= a = (pi kappa/2)^(1/2), and 0, 1 beyond. The interval |y| <= a contributes at least zero, and the rest contributes (1 - a)/4. QED

Values (T1; lower bounds for c* by (b)):

| theta | 0.01 | 0.1 | 0.25 | 0.5 | 0.75 | 0.9 | 0.99 |
|---|---|---|---|---|---|---|---|
| c*(theta) at least | 0.935 | 0.667 | 0.415 | 0.168 | 0.0403 | 0.00638 | 0.0000637 |

**Evolved templates.** Fix a template f = f(Y_l) with values in [0, 1], an active radius r and a time v. Let F_k = E[f | Y_k] and U = U_v^k = e^(-vB_r) F_k, where B_r averages the collar updates with cubes inside D_r (R552be Section 3). U is invariant, has values in [0, 1] and is supported in D_r.

**Single phase (S).** For every subsequential limit law P of the process x_t = U o tau_t (t an integer number of schedule units, with its reflected copy), the sigma-field I of events invariant under tau_2 is trivial.

**Theorem 4.2.** Assume (N1)-(N4), (S), and R(omega, theta) for one omega > 0, one theta < 1 and all J. Put omega' = c*(theta) omega. Then, along the openings of (3.1):

- (i) for every template, r, v and J_0 >= r + 4 (so that D_(J_0) contains every cube meeting D_r together with its collar), every limit point of E_(J_0)(U) - omega' Var(U) is nonnegative;
- (ii) the centered spectrum of the native chamber has no energy in [0, omega'/(2 Q_* ell_+)), with Q_* = max(1, Q_0, omega').

For theta = 0, (S) can be dropped if the conclusion is restricted to positive energies, that is (0, omega/(2 Q_* ell_+)).

*Proof.*

**Step 1: limit process.** Choose regulators cofinal for the iterated upper limit such that the finite-dimensional laws of x_t, of the local energy density

    e_t = [ n^-4 sum_z Var(U | Y on D_(J_0) outside V_z) ] o tau_t,

and of the reflected copies of both converge jointly. Let P be the limit; it is stationary. Both x_t and e_t are bounded functions of Y_k with fixed physical support. By (N1), once that support lies beyond an integer plane, the pairing of a function of the process with its reflection equals a fine Wilson pairing of pullbacks. So P is reflection positive at integer planes. As in R552am Section 3, the unit shift is a symmetric contraction T on the reflection space, and X = T^2 is positive, so X^m converges strongly. Every cylinder function is, after a shift, the reflection of one supported beyond the plane. Hence E_P[A tau_(2m) H] converges for all bounded cylinder functions A and H. By the mean ergodic theorem the limit is E_P[A E_P(H | I)], and this extends to L^2(P). So time translation is mixing relative to I. No rate and no spatial mixing are used.

**Step 2: separated copies.** By induction on the number of factors, for every N and tolerance there are even times t_1 < ... < t_(2N) with arbitrarily large gaps such that the joint law of (x_(t_i)), with any one factor replaced by e_(t_i), is within the tolerance of the conditional product law given I.

**Step 3: amplification.** Let m and sigma^2 > 0 be the mean and variance of x_0 under P. By (S) these are also the conditional ones. If sigma = 0 there is nothing to prove. Put

    S_N = N^(-1/2) sum_(i=1)^N (x_(t_i) - m)/sigma,   u = chi(S_N).

At the regulator, u belongs to U_J for a fixed J depending on N, the times and r.

- *Variance.* Var u tends to Var chi(G) as the gaps grow and then N grows, by the central limit theorem for bounded variables.
- *Energy.* Once the gaps exceed the supports plus one cube, each V_z meets the support of at most one copy. The other copies are then fixed in the conditional variance. Taylor expansion of chi gives

      Var(u | outside V_z) = (N sigma^2)^-1 chi'(S_N^(i))^2 Var(x_(t_i) | outside V_z) + O(N^(-3/2)),

  where S_N^(i) omits copy i. Replacing the conditioning on D_J by conditioning on the translate of D_(J_0) costs a multiple of delta_W, by (N2). Summing over z and i and using Step 2, E_J(u) tends to E|chi'(G)|^2 e/sigma^2, with e = lim E_(J_0)(U) along the chosen regulators.

Insert u in (3.1):

    omega Var chi(G) <= E|chi'(G)|^2 e/sigma^2 + theta omega/4   for every chi.          (4.1)

With kappa = e/(omega sigma^2) this says Theta(kappa) <= theta, so kappa >= c*(theta). This is (i).

**Step 4: decay.** For Z(v) = (1/2) E|U_v - tau_(2m) U_v|^2 with m large and fixed, translation invariance gives

    Z'(v) = -2 E[U_v B_r U_v] + 2 E[(tau_(2m) U_v) B_r U_v].

Replace B_r by the exact update average A_J on D_J. The cost is C_f e^(Q_0 v)(delta_W + e^(-c r)) by (N2)-(N3). The second term then vanishes, because an update meeting the support of U_v does not meet that of its translate. The first becomes -2 E_J(U_v). Pass to the limit along regulators chosen for all rational v; the functions are equicontinuous in v. The within-phase variance W(v) = lim_m Z(v) then satisfies W(v) <= e^(-2 omega' v) W(0) + C_f(v) e^(-c r), by (i). For theta = 0, (S) is not needed: take S_N = (2N)^(-1/2) sum_i (x_(t_(2i-1)) - x_(t_(2i))) and u = chi(K S_N), with |chi'| <= 1 and chi(y) = 1/2 + y near 0. Conditionally on I, S_N is asymptotically centered normal with variance Var(x | I), and the energy of u is at most K^2 e in the limit. Dividing by K^2 and letting K tend to 0 gives e >= omega E_P Var(x | I).

**Step 5: spectrum.** Insert W in the covariance bound R552be (5), take v = m/(Q_* ell_+), pass to the limit in the regulators and k, then let r grow, then m, then l, exactly as in R552be Section 4 and R552bd Section 4. With (S) the mean is the only invariant part, so centered pairings are controlled. Without (S), and with theta = 0, the difference filter leaves zero energy undecided. QED

**Remarks.**

- *Why the constant omega/4 is the threshold.* At theta = 1 the hypothesis is empty. The theorem says that every nontrivial global-range defect improves itself to zero on fixed templates.
- *What makes this possible.* The defect is measured by the global range osc(u)^2 and must hold uniformly over windows. Normalized sums of N separated copies keep energy/variance fixed while their range is cut at a fixed number of standard deviations. A defect that grows with the window, such as a charge per cell or per bad site, does not qualify unless its total on D_J stays below theta omega/4 after the returns.
- *Restricted class.* Only tests chi(S_N), smooth functions of normalized sums of separated copies of evolved templates, are used.
- *Rare tests.* Statement (i) is for a fixed template as k grows. It is not a zero-defect inequality for all tests at a regulator.

#### 4.3 Why a fixed defect is not claimed for the class of CMV7c (1)

For the single step w = (1 - tau_{-2})U a test at energy E has Var(w) of order E. A fixed defect epsilon then hides energies up to order epsilon/omega. I neither prove nor refute that uniformity over all primitives repairs this; the known statement for that class needs a vanishing defect. Two heuristic observations locate the difficulty.

- *The massless field in four dimensions does not refute it.* Take M of order R separated wave packets of frequency p of order 1/R, with phases theta_1, ..., theta_M, and u = (1 + cos(theta_1 + ... + theta_M))/2. A shift by two units advances each phase by 2p. For a suitable M the sum advances by pi, and then Var(w) is of order one. The block energy is of order M p^2, up to a logarithm, and tends to zero.
- *A linear dispersion could refute it.* If the block energy of a soft mode were of order |p| instead of p^2, as for the reflection-positive generalized free field with propagator 1/|p|, the same coherent sum would have energy of order one. That field is long-ranged and violates (N2). A proof for the single-step class would therefore have to use locality.

A version that keeps the difference structure is available. Require, for every fixed step q,

    limsup_J limsup_k L sup_{u in U_J} [ omega E Var(w | Y_S) - E_J(w) ] <= theta omega/2,   w = (1 - tau_{-2q})u,     (4.2)

with S a separated future slab. The proof of R552be (1) gives a squared prediction norm at most 4/(p/q + 2)^2 for step 2q, with p of order J. In Step 3, w is the difference of two copies of u that become conditionally independent as q grows. So, under (S), its variance tends to 2 Var chi(G) and its energy to 2 E|chi'(G)|^2 e/sigma^2, and (4.1) follows again.

#### 4.4 Several phases

The source does not exclude a nontrivial phase measure, so (S) is an assumption.

**Proposition 4.4.** Assume the hypotheses of Theorem 4.2 without (S), with theta < 8/9, and let I be the invariant sigma-field of the joint limit process of all templates. Put r_0 = (1 - theta)^(1/2) and p_+ = (1 + r_0)/2.

- (i) Every event A in I satisfies P(A)(1 - P(A)) <= theta/4.
- (ii) I has an atom A_0 with p = P(A_0) >= p_+.
- (iii) On A_0, Theorem 4.2 (i) holds for the conditional variance and the conditional mean energy given A_0, with c*(theta) replaced by (2/pi)(1 - theta_p)^2, where theta_p = theta/p - 1 + p < 1.

*Proof.* (i) Approximate 1_A in L^2(P) by a [0, 1]-valued cylinder function phi, and average phi over M widely separated even translates. The average is still close to 1_A in L^2(P). Its block energy is at most C_phi/M, since each cube meets at most one translate. Insert it in (3.1) and let M grow.

(ii) By (i), events of I have probability at most 1 - p_+ or at least p_+. Two events of the second kind meet in probability at least 2p_+ - 1 = r_0. This exceeds 1 - p_+ exactly when theta < 8/9, so the intersection is again of the second kind. The intersection A_0 of a sequence in this class whose probabilities approach the infimum belongs to the class and has minimal probability. A subset B of A_0 in I either has probability at least p_+, hence equals A_0, or its complement in A_0 has probability at least r_0 > 1 - p_+, hence equals A_0.

(iii) Use the test a chi(S_N), with a the averaged approximation of 1_(A_0) placed far from the copies, and S_N normalized by the mean and variance on A_0. For a chi that is symmetric about 1/2 the variance tends to p Var chi(G) + p(1-p)/4, and the energy tends to p kappa_0 omega E|chi'(G)|^2, with kappa_0 the ratio of energy to omega times variance on A_0. Inserting this in (3.1) gives 4(Var chi(G) - kappa_0 E|chi'(G)|^2) <= theta_p. The profile of Lemma 4.1 (c) is symmetric, so 1 - (pi kappa_0/2)^(1/2) <= theta_p, which is the stated bound. Finally theta_p < 1 is p(2 - p) > theta, which holds for p >= p_+ when theta < 8/9. QED

Phases of total probability at most 1 - p_+ are not controlled when theta > 0. The identification of A_0 with a character of the source's `phaseMeasure` is not written (GAP).

#### 4.5 One opening per window

**Corollary 4.5.** Assume the CMV7a inputs, including CMV7ar. Let omega <= 24^-4 and theta < 1. Suppose that for every J there is an opening k_0 = k_0(J) such that

- the window fits CMV7a, that is, J <= C(1 + s_(k_0))^d;
- the summed UV errors satisfy J^C exp[-c P_(k_0)^(2/3)(1 + s_(k_0))^2] <= (1 - theta) omega/16;
- the coarse inequality CMV7 (5) holds at k_0 on the window of radius 2J, with coefficient omega and returned defect at most theta omega/4.

Then R(omega/2, (1 + theta)/2) holds along all fine openings, and Theorem 4.2 applies under its remaining hypotheses.

*Proof.* Iterate CMV7 (6), equivalently (4) of the range-defect recurrence. Because omega <= omega_p = 24^-4, the coefficient at level i is omega divided by the product of the side ratios. The inherited defect is divided by the same product, and the UV terms add. The product is at most 2 for a late k_0. So the ratio of defect to coefficient is at most theta/4 + (1 - theta)/8 = (1 + theta)/8, at every finer level, uniformly in the later regulators. QED

- *What this changes.* CMV7c Section 1 and the CMV7 review say that a fixed earlier defect cannot be discarded, so root openings must tend to infinity with a vanishing defect. The defect indeed does not disappear, but by Theorem 4.2 it does not have to. It must be below the trivial value by a fixed factor.
- *What this does not change.* k_0(J) still tends to infinity with J, though only as fast as a small power of J in the variable s. A single opening for all J is not enough, because the UV errors of CMV7a grow with the window.
- *Lowering omega.* The ratio theta is preserved when omega is lowered, since E_J >= 0. The restriction omega <= 24^-4 is harmless.

#### 4.6 Equivalent form without constants

**Proposition 4.6.** Fix the sequence of openings. The following are equivalent.

- (a) R(omega, theta) holds for some omega > 0 and some theta < 1.
- (b) There are kappa_0 > 0 and eta_0 in (0, 1) such that, for every J, no tests u in U_J at regulators cofinal for the iterated limit in (3.1) satisfy Var u >= (1 - eta_0)/4 and E_J(u) <= kappa_0.

*Proof.* (b) implies (a) with theta = 1 - eta_0 and omega = 4 kappa_0/eta_0: if Var u < (1 - eta_0)/4 the bracket in (3.1) is at most theta omega/4, and otherwise it is at most omega/4 - kappa_0 = theta omega/4. Conversely, under (a) a test with Var u >= (1 - eta_0)/4 has returned energy at least omega(1 - eta_0 - theta)/4. Take eta_0 = (1 - theta)/2 and kappa_0 = omega(1 - theta)/16. QED

Variance close to 1/4 for a [0, 1]-valued u forces u to be close in L^2 to the indicator of an event of probability close to 1/2. So the missing statement reads:

> **(N) No balanced slow tests.** As the window grows, no gauge-invariant event of probability near 1/2 of the native output is asymptotically unchanged, in summed block energy, by resampling single physical cubes given their surroundings.

This sharpens the event obstructions of R552bh (8)-(9) and CMV7c (7), which have fixed but uncontrolled minority mass and need the patch gate (Q) as a separate input. Here (Q) and (P) of R552ir are replaced by one qualitative statement, and the mass sits in its uniformity in J. The persistence form (P), with constants C_J growing like J^2, holds for the massless field, consistently with R552ir Section 4.2.

### 5. Tests against massless models

**Massless Gaussian field.** Let X be a linear functional with variance 1, and s_z^2 its conditional variance given the field outside V_z. Given the outside, X is Gaussian, so the Gaussian Poincare inequality gives Var(chi(X) | outside V_z) <= s_z^2 E[chi'(X)^2 | outside V_z]. Hence E(chi(X)) <= e E|chi'(G)|^2 with e = n^-4 sum_z s_z^2, and

    sup_u [ omega Var u - E(u) ] >= (omega/4) Theta(e/omega).                              (5.1)

For a functional smeared at scale R, e <= C R^-2. By Lemma 4.1 (c) the right side tends to omega/4. So **R(omega, theta) fails for every omega > 0 and theta < 1.**

- The same holds for free Maxwell theory with X a smeared field strength. By Stokes' theorem a constant coefficient on a cube contributes only boundary terms, which are fixed by the outside, so again e <= C R^-2.
- T3 and T3d confirm the rate: 1 - Theta(e/omega) halves with each doubling of the wavelength.
- For mass m > 0, e is bounded below and the inequality holds with theta = 0.

**Four-dimensional compact U(1), Coulomb phase.** The source's `Gauge` is any closed subgroup of a unitary group (`YM/Gauge/MatrixGroup.lean` 27-30), so U(1) is an instance, and the definitions of Section 2 (kernel, covariance, positive noise) apply to it. The Wilson law at fixed coupling has finite range and is reflection positive, gauge invariant and translation covariant. If (3.1) held for it, the proof of Theorem 4.2, with exact locality in place of (N1)-(N2) and Proposition 4.4 for phases, would give exponential clustering of bounded local observables in the dominant phase. That contradicts a massless phase at weak coupling (Frohlich and Spencer, Commun. Math. Phys. 83 (1982) 411-454, abstract read: a deconfining transition to a massless phase; Guth 1980, from memory, unverified). So (3.1) must fail there, at every block size.

**Which source inputs separate the models.**

| Input | Massless free field | U(1) Coulomb |
|---|---|---|
| positivity, reflection positivity, covariance, locality | holds | holds |
| Wightman axioms of one phase, unique vacuum | holds | not a continuum statement |
| time factorization (`Phases.lean` 45-48) | holds | holds in one phase |
| shell bound M_w u^2 | holds | not checked |
| positive slope of the coupling (`YM/Gauge/Casimir.lean` 174; requires `Simple`) | no coupling | fails, slope 0 |
| trace two-point asymptotics (`YangMills/CorrelationHierarchy.lean` 195-197) | fails | not applicable |

Only the last two rows exclude the comparators, and both are short-distance statements: one is a limit m to infinity, the other r to 0. An asymptotically free theory with a conformal infrared limit (gauge theory with enough massless matter; physics expectation, from memory, unverified) would satisfy statements of that kind and still be massless.

### 6. What blocks the estimate

1. **The missing statement is (N)** for the law of Y_(k_0(J)), uniformly in J; equivalently (3.1) for some omega > 0 and theta < 1.
2. **It cannot follow from the granted infrared information.** The shell bound, uniqueness of the vacuum in a phase and time factorization all hold for the free massless field, which has balanced slow tests.
3. **It cannot follow from the kernel and symmetry inputs alone,** because U(1) shares them.
4. **It must use the nonabelian law at scales above the level-0 spacing,** where the source stops with coupling `bar`.
5. **Size (heuristic).** In the Gaussian calibration omega is of order (m ell)^2 when m ell is small. If ell is of order one in schedule units, m is expected to be of order exp(-bar/g_0), where g_0 is the slope constant. Then omega and the admissible defect theta omega/4 are exponentially small in `bar`, below every budget of Section 2 at level 0. Theorem 4.2 removes the requirement that the defect vanish with a_k. It does not make the infrared estimate perturbative.
6. **Defects charged to isolated flagged sites are not acceptable as they stand.** A fixed physical cube contains of order e^(4s) sites, and the tail exp(-c P^2) at the mask threshold is much larger than e^(-4s). The bound on the expected number of flagged sites therefore diverges as k grows, and so does any defect summed over them. This agrees with the caution in I3 of the R552an review. The root estimate must treat flagged sites inside the window, not discard the event that one exists.

**Relation to Q_B.** R552opt's Q_B with (P) remains a sufficient quantitative route. It has a fixed patch size and a pinned law, but it needs explicit margins. (N) needs no margin and no pinned law, but it is uniform in J. Neither is proved, and I know no implication from (N) to Q_B.

### 7. Checks

Registration: `ledger/evidence/YM-CMV7root/registration.md`, committed at f3a36d0b0 before any code. Addendum 1 was committed at 12453a354 before run 2. Program: `Rust/exact-transfer/examples/ym_cmv7root_checks.rs` (standard library only, one core, under 1 s per run, 0.5 GB address-space cap).

| Check | Tests | Outcome |
|---|---|---|
| T1 | Lemma 4.1 (b) by power series and by Runge-Kutta with quadrature; ten values of kappa | PASS. The methods agree to 2.2e-13 in h and to 4.5e-15 in the identity. The printed c* values satisfy the bound (c). |
| T2 | Step 3 on the infinite Ising chain, by exact transfer matrices; N = 4 to 256 | PASS. omega Var u - E(u) is within 1.4e-4 omega (kappa = 1/2) and 3.6e-4 omega (kappa = 1/5) of (omega/4) Theta(kappa) at N = 256. The known gap 1 - tanh 2b is respected at every N. |
| T3 | (5.1) for Fourier modes of the four-dimensional lattice Gaussian; cubes of side 2 and 3; m = 0 and 0.5 | (a) and (c) PASS. **(b) FAIL as registered:** Theta = 0.938 < 0.95 at side 3, L = 256, omega = 0.1. |
| T3d | Post-registration diagnostic to L = 4096, registered before its run | PASS. The missing part 1 - Theta halves at each doubling (ratios 0.5000 to 0.5015) and is 0.0038 at L = 4096. |

The registered T3 (b) threshold had been set from the slope of the side-2 cube. The slope for side 3 is 0.4009 instead of 0.25. By the rule of addendum 1 the miss is attributed to the threshold; it stays recorded as a FAIL. These checks test formulas on explicit models. They test no native hypothesis.

### 8. Commands

From the repository root:

```sh
rustc -O --edition 2021 -C codegen-units=1 \
  Rust/exact-transfer/examples/ym_cmv7root_checks.rs -o ym_cmv7root_checks
E=docs/plans/yang-mills-mass-gap/ledger/evidence/YM-CMV7root
nice -n 19 ./ym_cmv7root_checks | cmp - $E/output-run1.txt
nice -n 19 ./ym_cmv7root_checks extended | cmp - $E/output-run2-t3d.txt
```

Source excerpts, with S the November checkout:

```sh
V=c1bb5a5566b2bad9d593980d470439f815895317
so() { git -C "$S" show "$V:lean/$1.lean" | cat -n | sed -n "$2"; }
so YM/RG/Patch '142,149p;167,173p'
so YM/RG/History '70,77p;98,99p;111,119p;204,231p'
so YM/Lattice/Path '143,146p'
so YM/RG/Block '27,46p;63,67p'
so YM/RG/Activities '62,66p;98,111p'
so YangMills/FiniteVolume '33,42p'
so YangMills/WilsonLattice '70,77p'
so YangMills/Existence '20,46p'
so YangMills/Phases '40,48p'
so YangMills/Wightman '228,236p'
so YM/EveryPhase/Light '221,233p'
so YM/EveryPhase/Decay '172,177p'
so YM/EveryPhase/Extension '44,56p'
so YM/Integration/WilsonMacroscopicRichCaptureVariance '82,84p'
git -C "$S" show "$V:README.md" | sed -n '15p'
git -C "$S" grep -l -e 'spectral gap' -e 'mass gap' "$V" -- lean/YM lean/YangMills
```

## Not done / not checked

- **The root inequality (3.1), equivalently (N), is not proved for the native law.** No coefficient omega is established at any opening.
- Theorem 4.2, Propositions 4.4 and 4.6 and Corollary 4.5 have no independent review.
- They rest on (N1)-(N4) and on the CMV7a inputs (CM7, CM8, CM9, R552aw to ayr2), which I did not re-derive. The LEM8za hypotheses used by CMV7ar are taken as stated.
- (S) is an assumption. **GAP:** the identification of the dominant phase of Proposition 4.4 with a character of the source is not written.
- **GAP:** whether a fixed defect suffices for the single-step difference class of CMV7c (1) is undecided (Section 4.3).
- The U(1) statement relies on the abstract of the cited paper, not on its text. The shell bound was not checked for U(1).
- The search of the source was by keywords and by reading the interface files. A statement phrased in other terms could have been missed.
- Optimality of c*(theta) is not claimed.
- No Lean build, no GPU, no measurement of the Wilson or native law.

## Questions for the strategist

1. Should CMV7c (1) and R552be (2) be restated with the defect condition of (3.1) for the full class, or (4.2) for differences, and I3 of the R552an review be marked as applying only to the R552an/aq/ar chain?
2. Is (N), a uniform qualitative statement without a margin, a better target for the strongest models than Q_B with its explicit margins? The two could be pursued in parallel, since they fail for different reasons.

## Resume here

Done: the CMV7ar audit, the source table, the exact inequality, the defect analysis, and the tests on massless models. Next concrete steps:

1. **Review of Theorem 4.2 by another model family.** The points to attack are Step 1 (reflection positivity and relative mixing of the limit process of evolved templates), Step 3 (replacing the conditioning window, and the order gaps, then N), and the sign of the energy comparison between windows.
2. **Write the phase identification** missing in Section 4.4.
3. **Attack (N) through its restricted class.** The tests chi(S_N) are functions of normalized sums of far-separated copies, so their slowness is that of a single evolved template at its own scale. The remaining question is whether an evolved template of the native law can have block energy much smaller than its variance. A proof must fail for U(1), so the first step should name the nonabelian mechanism it uses.
