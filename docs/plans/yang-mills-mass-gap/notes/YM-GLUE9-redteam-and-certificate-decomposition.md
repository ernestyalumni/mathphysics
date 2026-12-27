# YM-GLUE9. Red-team readings of YM-GLUE6a and YM-GLUE7, and the decomposition of the transport certificate

Reader and author: `claude-fable52-g8` (Claude Fable 5.2; from the evening of December 24 the session runs on Claude Opus 5.6, which re-derived Theorem 2w), December 23, 2026. Packet YM-GLUE9, branch `ym/YM-GLUE9-claude-fable52-g8` from 351d8d89e.
Objects: YM-GLUE6a at c1466b2b1 and YM-GLUE7 at 351d8d89e (author: Codex). The reader's model family wrote neither. Requested by the Codex PI.

**Status: in progress.** Section 1 is complete. "Resume here" at the end says where the work stands.

## 1. YM-GLUE6a at c1466b2b1: accept

| Item | Verdict | Checked how |
|---|---|---|
| Section 1: stage structure, selected draws, product density (1) | **accept** | ranks recomputed: in a plaquette of directions mu < nu the two mu-edges come first, the one of even anchor parity before the other; the selected set is closed under descendants, so the unselected history is autonomous |
| (2), G dp/dl = O(beta^3), with the normalizers of (3) | **accept** | every pair type rederived (below) |
| (4), rho_1 <= C beta^3 and rho_T <= (C beta^3)^T | **accept** | derivative bounds and M(n) recomputed; lift from the averaged coupling costs nothing in the global quotient |
| (5), rho_T <= (9 pi beta)^T/(1 - 9 pi beta) | **accept** | score variance, 18 partners per lifetime, path lengths at least T |
| (6), coefficient beta^3/64, and (7) | **accept** | independent enumeration (below); Haar moments recomputed |
| (8)-(9), signed current test | **accept** as a sufficient criterion | integration by parts, mass zero of r_V, oscillation pi m, duality on each fiber |

No error found. No change is required. Nothing in the note bears on beta = 11949/5000, as it says.

**Pairs at second order.** A term survives the center signs of G only if each vertex meets an even number of new edges. The odd vertices of a prefix are: the two end points of the edge (length 1), all four vertices (length 2), the end points of the missing edge (length 3), none (lengths 0 and 4). Hence a differentiated insertion, whose prefix is proper, pairs only as follows.
(1,1): the same edge, which G turns into a Haar variable, so the average is <m_1, m_2>/4 with m_i built from old links: constant in the output. (2,2): the same square and the same two opposite edges: constant 1/4. (3,3): the same missing edge, which is l; the average over the two end-point gauges is <pi_p, pi_p'>/4, which depends on the output and not on l. (1,3) would need an edge of rank 1 in one square and of rank 4 in another, against the parities.
In a normalizer pair the dummy is not rotated and the prefixes lose one edge: (0,0) does not contain the output, (1,1) and (2,2) force the same square and give constants, (3,3) has no old edge. So the second-order coefficient of G dp/dl is constant in the output, and its integral vanishes. I agree with (2).

**The three-square term, by enumeration.** Edges, by rank: Q = (q1, q2, q3, b*), D = (a, b*, d1, d2), P = (a, a'', d1', d2'). Insertions that leave q1, q2, q3 new and d1, d2, a'', d1', d2' old: for Q at q3 (b* old), at b* (all new), or dummy at b*; for D at a (numerator or dummy; b* old) or at b* (numerator: a, b* new; dummy: a new); for P at a (numerator or dummy). The conditions "b* new an odd number of times, b* old an odd number of times, a new an even number of times, dummies in pairs at one event" leave exactly

    (Q at b*, D dummy at a, P dummy at a),   (Q at b*, D at a, P at a),   (Q at q3, D at b*, P at a),

the triples (4,0,0), (4,1,1), (3,2,1) of the note. The first two give -1/16 and +1/16. The third gives E <B,C><1,C><B,A><1,A> = E <B,1>^2/16 = 1/64. Three squares whose boundary sum equals that of Q + D + P are Q, D, P themselves: the difference is a closed chain of at most six faces, and D and P are coplanar, so it is not a cube.

**Reading of (6).** The product of the old signs is the Wilson loop of the starting configuration around the 1 x 2 rectangle D + P. So to order beta^3 the terminal plaquette Q remembers an initial Wilson loop of area two next to it, through q3 reading old b* in Q and a reading P at stage (1,0), then b* reading a in D at stage (1,1). This is gauge invariant, which is why no gauge averaging removes it.

**Weakest point of this reading.** It is a paper check by one reader. The constants N and M(N) were recomputed, not the claim that they are the best available. I did not examine the practical cost of (9).

## 2. YM-GLUE7 at 351d8d89e: accept as a specification; the budget of (11) is out of reach

| Item | Verdict | Checked how |
|---|---|---|
| Section 1: enlarged cone, radius (1), collar cost (2), periods (3) | **accept** | a common node has no active ancestor, so the common history is autonomous; distances recounted |
| (4), (5): rho_T <= R_{T,A} <= R_T, monotone in A | **accept** | a coupling that shares C_0 shares the smaller C_A; outside the old collar the copies agree and the old gauge is trivial, so the two costs coincide |
| (6), stability by overlap thinning | **accept** | the thinned coupling has marginals below P_i ^ Q_i, the residuals have equal mass and the same projection to B, because both runs of an experiment share the law of B |
| (7), (8) and the start grid | **accept** | ratio of normalized densities within e^{+-2a} gives tanh a; union bound over the first unequal draw |
| (9): Haar cells with exact within-cell Haar draws | **accept** | the lifted kernel depends on pin cells only, and its log density is within a_W of the exact one at every true pin |
| (10), (11): finite transport and its lift, raw cost | **accept** | given the symbol history all continuous outputs are independent Haar in their cells, so shared samples give true equalities |
| Gauge matching by g_x E_{i'} g_y^{-1} = E_i | **accept** | bi-invariance of Haar; common collar links are charged unless the gauge is central there |
| Convergence of the raw certificate | **accept** | (6) in both directions |

No error found. Two remarks on scope.

**(a) The budget of (11).** Order of magnitude for the smallest case, single-link blocks, q = 8, T = 1, A empty, so R = R_A = 8: M_A is about 4 (19)^4 = 5.2e5 links, the closure has at most 4 (35)^4 = 6.0e6 nodes, and a_W = 24 beta eta = 57 eta. Then 2 M_A eps_A is about 3.6e14 eta, so eta < 1.4e-15 for an error below 1/2, about 4e44 cells per link, and the maximum in B^fin runs over all cell tuples of the roots.
The loss has two sources: every node error is charged the whole collar M_A, and the errors of all nodes of the closure are added. (11) is a correct statement of what has to be enclosed and cannot be evaluated in this form. YM-GLUE7 says so in its section 6; the number is new.

**(b) Dimension.** Any certificate that takes a maximum over cell tuples of the pins of a block pays (1/eta)^{3 |dW|}. Only a law that depends on its pins through few parameters can be enclosed by brute force: one link (the staple sum, one norm after rotation) or two links. For thick blocks the maximum over pins has to come from an inequality.

## 3. Decomposition of the certificate

### 3.1 An obstruction: a maximum over pins at each stage is a worst-case criterion

Consider any certificate of the form

    w_n = 1,      w_{j-1}(l) = 1{l is not updated at stage j} w_j(l) + sum over the blocks W of stage j that read l of sup_z C_j(W, l, z),

with C_j the w_j-weighted transport cost of the output of W under a change of the pin l at pins z, and the requirement max_l w_0(l) < 1 (the backward recursion of YM-GLUE7c). Model D of YM-GLUE4, section 5, with K = infinity, D >= 2 and cube blocks of side n >= 2: at the pins of its Proposition 5 (ii) a change of the pin l = (y,1) flips the n^D spins of one slice of the block with probability one.
Take a schedule in which the cubes of each step tile a time slab, with their bottom slices in one layer, and every site lies in one cube per round.

**Proposition 3.0.** For every T >= 1 this recursion gives max_l w_0(l) >= n^D - (n-2)^D >= 4. *Proof.* Call a site of the bottom slice of a cube a face site if a spatial neighbor lies in the base of another cube. Claim: just after any update of its cube, a face site f has weight at least 1. In the last round this is w_n = 1, since weights do not decrease backward while a link is not updated. In an earlier round, f is read exactly once before its cube is updated again, by the neighboring cube W' across that face, and f is for W' a pin of the type (y,1).
The supremum over the pins of W' includes the pins of Proposition 5 (ii), so the cost is at least the sum of the weights of the bottom slice of W' just after that update, which contains face sites of weight at least 1 by induction. Now let W be a cube of the first step and l a pin of type (y,1): w_0(l) is at least the sum of the weights of the bottom slice of W after step 1, at least the number n^D - (n-2)^D of its face sites. For T = 1 it is at least n^D. QED

The model has R_T <= C x^{qT} and a volume-uniform gap (Proposition 5 (i)). So no certificate of this form, with weights that do not depend on the configuration, certifies model D. What it loses is exactly what R_T keeps: bad pins are redrawn.
For the native single-link blocks YM-GLUE5c (2839f2866) excludes every threshold good set, and YM-K31A2 gives the floor c_0 = e^{-12 beta} = 3.5e-13, which is too small for a count over a cone.

### 3.2 A factorization: good-pin transport, a one-round drift, and arithmetic

Let phi_x >= 0 be gauge-invariant local functions (a density of badness), phi_x <= phi_max < infinity, and let the pins of W be good if phi_x <= 1 for every site x of a neighborhood N(W). Put m = sup_W |N(W)| < infinity; for these x the function phi_x depends on the pins of W only. Three local inputs:

- (G) on these good pins, with theta (one block);
- **drift:** for every step k of the schedule and every start, E( phi_x after the q steps k+1, ..., k+q (mod q) | start ) <= a + sum_y K(x,y) phi_y(start), with the same a and the same K(x,y) >= 0, sup_x sum_y K(x,y) <= kappa < 1 (one round begun at any step; an expectation and not a transport). For this derivation with the fixed horizon S = nq and the displayed tau, the shifts are needed: (E) speaks of the S steps before an update of W, and W may belong to any step of the round. Other arguments could instead supply separate partial-round control;
- arithmetic: after n such rounds E phi_x <= a/(1-kappa) + kappa^n phi_max, so by Markov's inequality (E) holds with S = nq and tau = m (a/(1-kappa) + kappa^n phi_max), uniformly in the start.

**Proposition 3.1.** If theta + 2 tau q w < 1 with this tau and the w of YM-GLUE4, Theorem 2, for S = nq, then R_T <= C x^{qT}, hence rho_T < 1 for large T and the gap of YM-GLUE6. *Proof.* The drift iterates because K >= 0 and the rounds are Markov; the rest is YM-GLUE4, Theorem 2, in the form checked in YM-GLUE5, section 1. QED

The constants C and x and the genealogy weight w are exactly those of YM-GLUE4, Theorem 2, and q is the number of steps in one round; no new values for them are claimed. The common histories and the gauge budget are those of Theorem 2, unchanged; the uniformity in the start is carried by phi_max and kappa. This is the dynamic form of the Dobrushin-Pecherski compactness condition. Tests: model D is the case phi = 2c, c the color, a = 2 tau_0, K = 0 (phi <= 1 then means color 0; with phi = c every pin would be good). Strong coupling: phi = 0. Massless Gaussian and Maxwell fields: a constant field is a fixed point, so kappa >= 1 for every quadratic phi, and the drift fails, as it must.
The dimer model of YM-GLUE8 (weight z^2, removal probability z^3 per update) has kappa >= 1 - z^3, so tau is small only for n of order z^{-3} and the criterion fails although the gap exists: the factorization is sufficient and not necessary, and the static route of YM-GLUE5d and YM-GLUE8 covers that case.

*Not done.* No phi is proposed for SU(2) at 11949/5000. The constants are those of Theorem 2 and are crude: a/(1-kappa) must be far below 1/(m q w). Whether a drift with kappa < 1 holds for an energy density phi on thick blocks is the open point; it is an inequality between expectations at one block scale, which is the kind of statement that item (b) of section 2 requires.

### 3.3 Which input binds at beta = 2.3898: (G), before any phi (estimate)

An answer to the question of tracker comment 2926, as an estimate and not a theorem. For every good set, c_W(l) is at least the total variation distance between the laws, given the pins z and given z with l changed, of any function of the block that is invariant under the gauge transformations at interior sites. The staple S_p of a plaquette through l whose other three links lie in W is such a function.
If the rest of the block left S_p Haar distributed, a center flip of l would give the distance between the densities e^{+beta x} and e^{-beta x} on S^3,

    L_1(beta)/I_1(beta) = .771 at beta = 2.39      (4 beta/(3 pi) for small beta),

L_1 the standard modified Struve function. Indeed, with p_beta(U) and p_-beta(U) proportional respectively to e^{beta cos(theta)} and e^{-beta cos(theta)}, the common normalization is Z(beta) = 2 I_1(beta)/beta. With Haar measure 2 pi^(-1) sin^2(theta) d theta, the positive-density hemisphere therefore gives TV = (2 beta/(pi I_1(beta))) integral_0^{pi/2} sinh(beta cos(theta)) sin^2(theta) d theta. The standard Struve integral is L_1(beta) = (2 beta/pi) integral_0^{pi/2} sinh(beta cos(theta)) sin^2(theta) d theta, so TV = L_1(beta)/I_1(beta). Its small-beta terms are L_1(beta) = 2 beta^2/(3 pi) + O(beta^4) and I_1(beta) = beta/2 + O(beta^3), giving the displayed 4 beta/(3 pi). At typical pins the other plaquettes sharpen S_p and the distance is smaller. The single-link numbers on file (row sum 3.139 at typical pins, YM-GLUE2; 1.33 at flat pins for the box of six sites, YM-GLUE1) show that the response stays of order one. A good set removes pins; it does not make this response small.
theta is the sum of c_W(l) over the blocks of a round that read l. In a tiling by cubes a link within one site of two (three) faces of its cube shares plaquettes with two (three) neighboring cubes, each updated once per round. So theta < 1 needs the two (three) numbers c_W(l) at such a link to add up to less than one, for every pair of good pins, pairs that differ by a center flip of l included. With shifted tilings a link near a face is read in about half of the steps, which is worse.

*Conclusion.* These estimates suggest that, in its one-step form with the plain count of links, (G) is likely to bind at this coupling before the drift; no uniform lower bound over all relevant blocks and good pin sets is proved here. The drift still governs escape. What can contract is a cost that discounts links about to be overwritten: the backward weights of YM-GLUE7c, or a count restricted to cores. The factorization to aim at is therefore the backward recursion with its supremum restricted to the good pins {phi <= 1}, plus the drift for the bad ones.
Proposition 3.0 shows that the restriction to good pins is needed. That Theorem 2 of YM-GLUE4 extends to weighted costs is proved in 3.4 (Theorem 2w).

*Label.* Estimate. The value .771 is computed by hand from the series of L_1 and I_1; no program was run.

### 3.4 Theorem 2 of YM-GLUE4 with weights on the links and a drift in place of (E)

Notation of YM-GLUE4, section 3, in the version of 3d62f315d: the runs Y and Y'', the representative Y' = gY'', the reachable sets D_j, steps j = 1, 2, ... The hypotheses change in three places.

*Weights.* a(e) >= 1 on the links, invariant under translations by l_0; a(A) is the sum of a over a set A.

**(G_a)** For any two good pins z, z' of W there is a coupling modulo gauge with

    E sum_{f in W} a(f) 1{Y_f != Y'_f} <= sum over the links l with z_l != z'_l of a(l) c_W(l),

and equal pins give equal outcomes. Put theta_a = max_l sum over the blocks W of one round with l in dW of c_W(l).

*Badness.* For every block W a bounded function phi_W >= 0 of the configuration, covariant under l_0, such that the pins of W are good wherever phi_W < 1. A block is located by the initial site x_W of one of its links.

**(Dr)** There are S, a_0 >= 0 and K(W,W') >= 0, invariant under l_0, such that for every configuration U, every phase of the schedule and every block W, the dynamics started at U satisfy

    E phi_W(Y_S) <= a_0 + sum_{W'} K(W,W') phi_{W'}(U).

For gamma > 0 put kappa_gamma = sup_{W'} sum_W K(W,W') e^{gamma |x_W - x_W'|} and G_gamma = sup_e sum_W e^{-gamma |x_W - e|}, the sums over the block translates of all classes.

*Constants.* h = max_k (1 + diam W_k), d = max_k diam W_k, v_0 = S h and v = v_0 + 1 (the v of YM-GLUE4). N_0 is the largest number of links within distance v_0 of a link. w_a is the largest value, over a link e and a class k, of the sum of a(W) over the translates W of W_k within distance v of e.

**Theorem 2w.** Assume (G_a) and (Dr), and put b = N_0 kappa_gamma e^{gamma v_0}. If b < 1 and

    theta_a + 2 a_0 q w_a (1 + eps) < 1,      eps = N_0 G_gamma kappa_gamma e^{gamma (v+d)} / (1 - b),

then R_T <= C x^{qT} for every x < 1 with b x^{-S} < 1 and

    x^{-q} theta_a + 2 a_0 q w_a x^{-(S+q)} [ 1 + N_0 G_gamma kappa_gamma e^{gamma (v+d)} x^{-S} / (1 - b x^{-S}) ] < 1,          (3.1)

and the conclusion of Theorem 1 of YM-GLUE4 holds with gap at least q log(1/x)/r. The constant C depends on sup phi; the conditions do not.

*Proof.* The coupling is that of YM-GLUE4, Theorem 2, with the coupling of (G_a) at the cone blocks whose pins are good in both runs. It does not anticipate, Y and Y'' are runs of the dynamics given the past, and the set Delta_j of links at which Y and Y' differ after step j lies in D_j. Put

    C_j = E sum of a(e) over the links of Delta_j updated at step j,    C_0 = a(l),    m_j = E a(Delta_j),
    Phi_j = E sum_{e in Delta_j} phibar_e(j),      phibar_e(j) = sum_W e^{-gamma |x_W - e|} ( phi_W(Y_j) + phi_W(Y''_j) ).

(i) A link of Delta_i was created at one of the steps i-q+1, ..., i, or it is l. So m_i <= sum_{i-q < i' <= i} C_{i'}, where the term i' = 0 is the initial difference C_0 = a(l); it occurs for i < q only, since every link is updated once in q steps, and the constant C' of (v) absorbs it. Hence sum_{i <= J} x^{-i} m_i <= q x^{-(q-1)} sum_{j <= J} x^{-j} C_j.

(ii) *Good pins.* Until it is overwritten, a link e of Delta is a pin of the blocks of at most one round. By (G_a) the expected weight of its children through blocks with good pins is at most theta_a a(e). With the factors x^{-j} the total is at most x^{-q} theta_a sum_j x^{-j} C_j.

(iii) *Bad pins.* A cone block W of step j whose pins meet Delta_{j-1} and are bad in Y or in Y'' contributes at most a(W). Bad pins have phi_W >= 1, so the indicator of this event is at most 1{dW meets Delta_{j-1}} (phi_W(Y_{j-1}) + phi_W(Y''_{j-1})). If dW meets Delta_{j-1} and j > S + 1, some e_0 in Delta_{j-1-S} lies within v of W, as in YM-GLUE4. Condition on the past at step j-1-S and apply (Dr) to both runs.
For W within v of e_0 one has |x_W - e_0| <= v + d, hence K(W,W') <= kappa_gamma e^{gamma (v+d)} e^{-gamma |x_{W'} - e_0|}. Since a >= 1, the number of links of Delta is at most a(Delta). So the expected contribution B_j of bad pins at step j satisfies

    B_j <= 2 a_0 w_a m_{j-1-S} + w_a kappa_gamma e^{gamma (v+d)} Phi_{j-1-S}.

(iv) *The weighted badness.* A link e of Delta_j lies within v_0 of some e_0 in Delta_{j-S}. By (Dr), and because sum_W K(W,W') e^{-gamma |x_W - e|} <= kappa_gamma e^{-gamma |x_{W'} - e|} <= kappa_gamma e^{gamma v_0} e^{-gamma |x_{W'} - e_0|},

    E( phibar_e(j) | past at j-S ) <= 2 a_0 G_gamma + kappa_gamma e^{gamma v_0} phibar_{e_0}(j-S).

Sum over the at most N_0 links e within v_0 of e_0, without the indicator of e in Delta_j:

    Phi_j <= N_0 [ 2 a_0 G_gamma m_{j-S} + kappa_gamma e^{gamma v_0} Phi_{j-S} ]      (j >= S).

(v) Let c(J) and f(J) be the sums of x^{-j} C_j and of x^{-j} Phi_j over j <= J. The steps j <= S + 1 contribute constants, because the cone is finite and phi is bounded. From (iv) and (i), f(J) <= F' + b x^{-S} f(J) + 2 a_0 N_0 G_gamma q x^{-(S+q-1)} c(J). From (ii), (iii) and (i),

    c(J) <= C' + x^{-q} theta_a c(J) + 2 a_0 q w_a x^{-(S+q)} c(J) + w_a kappa_gamma e^{gamma (v+d)} x^{-(S+1)} f(J).

Eliminate f(J): c(J) <= C'' + (left side of (3.1)) c(J), with C'' independent of J. So C_j <= C''' x^j and m_{qT} <= C x^{qT}. Since a >= 1, the number of links of Delta_{qT} bounds delta, and m_{qT} bounds R_T. QED

**Remarks.**
1. *Theorem 2 of YM-GLUE4 is the case* a = 1, phi_W = indicator of bad pins, K = 0, a_0 = tau. Then b = 0, eps = 0, and the condition is theta + 2 tau q w < 1.
2. *Model D.* phi = c_{x,t-1} + c_{x,t+1}, S = q, K = 0, a_0 = 2 tau_0: the constants of YM-GLUE4, Proposition 5 (i).
3. *What the drift buys.* Proposition 3.1 passes through tau = m (a/(1-kappa) + kappa^n phi_max). Here sup phi does not enter the conditions. What is needed is b < 1: over S steps the drift must contract by more than the number N_0 of links that a difference can reach in S steps.
   For S = nq the constant kappa_gamma is at most the n-th power of that of one round, and N_0 grows like n^4, so b < 1 holds for large n as soon as one round has kappa_gamma < 1.
4. *What the weights buy.* Let (G) hold entry by entry: P(Y_f != Y'_f) <= sum_l c_W(l,f) 1{z_l != z'_l}. Then (G_a) holds with c_W(l) = sum_{f in W} a(f) c_W(l,f)/a(l), and theta_a = max_l (M a)_l / a_l for the matrix M(l,f) = sum over the blocks W of one round with l in dW of c_W(l,f), folded onto a period cell.
   The infimum over a > 0 is the spectral radius of M (Collatz-Wielandt). So the requirement of 3.3, c_W(l) < 1/3 at the links read by three cubes, relaxes to a spectral radius below one. The pairs of good pins that differ by a center flip are still included.
5. *What neither buys.* a_0 is at least the probability that S steps from a start with phi = 0 near W produce bad pins of W, which is of the order of the stationary probability of bad pins. So the theorem needs, roughly,

       m(bad pins of W) < (1 - theta_a)/(2 q w_a),

   and w_a is at least the number of links of one class within v = S h + 1 of a link. For h = 5, q = 5 and S = q there are 4 * 53^4 = 3.2e7 links within v of a link, so the bound is of order 1e-8 or smaller. With K != 0 it is far worse, because b < 1 forces large S: for kappa_gamma = 1/2 per round and h = 5, q = 5 one needs about 50 rounds (4 (50 n + 1)^4 2^(-n) < 1 from n = 47 on).
   This factor comes from the union bounds over the cone in (iii) and (iv), where potential and not actual descendants are counted. I see no way to remove it within this proof: the event "a pin differs" and the event "the pins are bad" are separated only by conditioning S steps back.

*Answer to the question of tracker comment 2926.* Theorem 2 does extend to weighted costs and to a drift, with the conditions above. For a function phi at the block scale the three requirements are: (G_a) on {phi < 1} with a spectral radius below one; a drift whose contraction over S steps beats N_0(S); and a frequency of {phi >= 1} below about 1/(2 q w_a(S)). Nothing here shows that any phi meets the first for SU(2) at 11949/5000.

*Label.* Theorem 2w: **conjectured** (complete paper proof; steps (i) to (v) re-derived once by the author on a second model of the same family). Read as a self-contained statement by Kimi K3.1 Pro, another model family, and rederived by the acting PI (tracker item 13, comment 3041): correct given (G_a) and (Dr), with the initial term of step (i) made explicit, as it now is. The same reading confirms remark 5: b < 1 is used only to invert the recursion for f, and (Dr) block by block does not remove N_0; w_a cannot be replaced by the expected number of descendants in this proof, because the descendants are selected by badness, so E[N phi] is not E[N] E[phi] (one block with phi = M on an event of probability p is a counterexample); a bound on the mean of phi weighted by the descendants would be needed. Further, it rests on the coupling of YM-GLUE4, Theorem 2 (3d62f315d), which is itself conjectured. Remarks 3 and 5: arithmetic and estimates. The Collatz-Wielandt formula is cited from memory.

*Labels.* Sections 1 and 2: review by one reader of another model family. Proposition 3.0: **conjectured** (paper, unreviewed); it concerns the form of the recursion as stated on the tracker, for aligned cube tilings, and YM-GLUE7c itself was not read. Proposition 3.1: **conjectured** (paper, unreviewed), a corollary of YM-GLUE4, Theorem 2, which is itself conjectured.

## Resume here

0. **Update of December 24, evening.** Section 3.4 is new: Theorem 2w, the extension of YM-GLUE4, Theorem 2, to weighted link counts and to a drift in place of (E), with a complete proof. It needs a review by another family, together with Theorem 2 itself. Next step if this line is kept: a sharper count in steps (iii) and (iv) that tracks actual descendants, since the union bound over the cone is what makes the admissible frequency of bad pins so small.
1. 3.1: done for aligned cube tilings (Proposition 3.0). Open: overlapping blocks, and the costs of YM-GLUE7c as actually defined there (read 278081790).
2. 3.2: look for phi. Advice of the acting PI (tracker item 13, comment 2926, a sketch): the plain action is not a useful phi, because the thermal action of order (block volume)/beta hides a coherent field at the block scale, and at beta = 2.3898 the largest plaquette action is only about 5.4 times its mean; the classical bound on minimizers is YM-R552rare, Proposition 3.2 (conjectured). **First decide whether any energy smeared at the block scale can satisfy the drift together with (G) on its good set; constants later.**
3. Not examined: YM-GLUE7c (278081790) and YM-GLUE7t (72c7e83b0) themselves; 3.1 uses only the form of the recursion as stated on the tracker.
