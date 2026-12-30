# YM-GLUE8. An L^2 form of the transport criterion, and Question S in space dimension d >= 1

Author: `claude-fable52-g8` (Claude Fable 5.2; from the evening of December 24 the session runs on Claude Opus 5.6, which re-derived section 3 before the commit), December 23, 2026. Packet YM-GLUE8, branch `ym/YM-GLUE8-claude-fable52-g8` from b77e63558.
Objects: YM-GLUE6 at 059dc7848 (criterion), YM-GLUE5 at b77e63558 (Question S, section 4), YM-GLUE4 at fe40ec36d (definitions of (G), (E), (D)).
Notation as there: schedule W_1, ..., W_q, round P, Q = P^T, R = rT, Wilson law m on a torus.

**Status: in progress.** Sections are added one at a time; "Resume here" at the end says where the work stands. Labels follow at the end of each section.

## 1. Job 1: the L^2 form of YM-GLUE6

### 1.1 Statement

Let H be the space of gauge-invariant functions in L^2(m) and H_0 its subspace of mean zero. Step k of the schedule acts on functions by

    Pi_k f = E_m( f | links outside the blocks of step k ),

because the blocks of one step share no plaquette, so their conditional expectations commute and their product is the conditional expectation on the complement of their union. Pi_k is an orthogonal projection of L^2(m), it maps H to H, and

    P = Pi_1 Pi_2 ... Pi_q   (on functions),      Q = P^T.

**Proposition 1.1.** Let gamma_j be the norm of Q^j on H_0. For f, g in H whose supports have anchors separated by more than 2jR on both arcs of every direction,

    |Cov_m(f,g)| <= gamma_j^2 sd_m(f) sd_m(g).                                   (1.1)

If gamma_{j_0} <= gamma < 1 on all compatible tori beyond a minimal size, the transfer matrix in any lattice direction has, uniformly in the volume,

    gap >= log(1/gamma) / (j_0 R).                                              (1.2)

*Proof.* Given the start, Q^j f and Q^j g are expectations of functions of disjoint sets of independent block seeds (YM-GLUE6, section 3), so Q^j(fg) = (Q^j f)(Q^j g) m-almost everywhere; for f, g in L^2 the product is in L^1 and the identity holds there. Invariance of m for fg, f and g gives Cov_m(f,g) = Cov_m(Q^j f, Q^j g). The Cauchy-Schwarz inequality and Q^j(f - m f) = Q^j f - m f give (1.1).
For (1.2) let f be a bounded gauge-invariant function of the links anchored in one time slice, tau_t its translate by t, and the time period p >= 2t. With j = j_0 floor((t-1)/(2 j_0 R)) both arcs exceed 2jR, and (1.1) reads

    |Cov_{m_p}(f, tau_t f)| <= gamma^{2 floor((t-1)/(2 j_0 R))} Var_{m_p}(f).

As p -> infinity at fixed spatial torus the left side tends to <f Omega, T^t f Omega> - <Omega, f Omega>^2 and the variance to ||f Omega - <f> Omega||^2, with T the normalized positive transfer matrix and Omega > 0 its vacuum. The vectors f Omega are dense, so the spectral measure of T off the vacuum lies in [0, gamma^{1/(j_0 R)}]. QED

*Differences from YM-GLUE6 (4)-(6).* No Lipschitz class, no volume factor |A_j(S)|, and no supremum over starting configurations: the start is distributed by m. Bound (1.1) holds for all square-integrable invariant tests. For slice averages f_t it gives Var((1/p) sum_t f_t) <= C Var(f_0)/p with C = C(gamma, j_0 R), so a uniform gamma < 1 is incompatible with order on thin tori, as rho < 1 is.

### 1.2 What the hypothesis is, and its relatives

Let E_W f = E_m(f | links outside W), and let A = sum_W (1 - E_W) over all blocks of one round; <f, A f> = sum_W m(Var_W f) is the Dirichlet form of the block heat-bath dynamics.

**Proposition 1.2.** (i) If ||P|| <= gamma < 1 on H_0, then Var_m(f) <= q (1-gamma)^{-2} sum_W m(Var_W f) for f in H. (ii) If Var_m(f) <= eps^{-1} sum_W m(Var_W f) for f in H, then ||P||^2 <= 1/(1 + eps/g^2) on H_0, with g the largest number of blocks of a round that share a plaquette with, or meet, a given block.

*Proof.* (i) f - P f = sum_k Pi_1 ... Pi_{k-1} (1 - Pi_k) f, so (1-gamma) ||f|| <= sum_k ||(1 - Pi_k) f|| for f in H_0, and ||(1-Pi_k) f||^2 = m(Var(f | complement of step k)) <= sum over the blocks W of step k of m(Var_W f), because the blocks of a step are conditionally independent (tensorization of the variance). If only ||P^M|| <= gamma < 1 is known, as for Q^{j_0} with M = T j_0, write f - P^M f = sum_{i<M} P^i (1 - P) f; the same proof gives (i) with M^2 q in place of q. (ii) is the detectability lemma for the frustration-free operator A, whose terms are projections and each fail to commute with at most g others; P is the product of all 1 - (1 - E_W) in the order of the schedule, and the lemma holds for every order. QED

So **gamma < 1 uniformly in the volume is the same as a Poincare inequality for the block heat-bath dynamics on gauge-invariant functions, uniform in the volume.** Relatives:

- *Glauber dynamics.* A spectral gap of a finite-range dynamics that is uniform in the volume gives exponential decay of covariances in the invariant law (Holley; Aizenman and Holley; Stroock and Zegarlinski; Martinelli's lecture notes). In continuous time the proof needs a bound on the speed of propagation. Here the schedule gives exact cones and the identity Cov(f,g) = Cov(Q^j f, Q^j g).
- *Detectability lemma* (Aharonov, Arad, Landau, Vazirani; simple proof by Anshu, Arad and Vidick, Phys. Rev. B 93, 205142; converse by Gao). (ii) is that lemma, and (1.1) is its use for clustering in frustration-free ground states: the constant vector 1 in L^2(m) lies in the kernel of A.
- *YM-R552star.* Its target (Q*), ||A u||^2 >= lambda <u, A u> - defect, for all u in H_0 and with zero defect, says A >= lambda on H_0, which is (ii) with eps = lambda for the block family used there. The gates of YM-R552opt and YM-R552star are finite-size criteria for this gap. Proposition 1.1 turns such a gap into a transfer gap with the rate (1.2) and no further input.
- *YM-GLUE6.* For a palindromic round (steps 1, ..., q, ..., 1) the operator P is self-adjoint and nonnegative on L^2(m). If (1) of YM-GLUE6 holds for it with rho, then by (3) there ||Q^j f - m f|| <= C_f j^4 rho^j for a dense set of f in H, so ||Q|| <= rho on H_0. For the plain round P' = Pi_1 ... Pi_q one has ||P'||^2 = ||P' P'^*|| <= rho^{1/T}, T the number of rounds in Q. **The L^2 hypothesis is implied by the transport hypothesis and is weaker.**

### 1.3 Does it help? What is still missing

*Two stationary copies.* For independent U, V with law m and any coupling (X, Y) of the dynamics started from them,

    Var_m(Q^j f) = (1/2) E (Q^j f(U) - Q^j f(V))^2 <= (1/2) osc(f)^2 P( X_{jT} != Y_{jT} on the support of f, modulo gauge ).   (1.3)

With (1.1), a gap follows from **local coalescence of two independent stationary copies** at a rate x^j, uniform in the volume: the rate of (1.2) becomes log(1/x)/(2R). At every auxiliary time each copy has the law m exactly, so (D) holds for each copy at each time, with no reweighting. This is attempt 1 of YM-GLUE5, section 3, now without the density G.

*Missing.* In the count of YM-GLUE4, Theorem 2, the term to bound is P(W has bad pins in one copy and a differing pin). Stationarity gives min(2z, P(differing pin)). A proof needs

    P(bad pins and a differing pin) <= eps P(differing pin) + (a term that decays in j),   eps small,

that is, a difference must not make bad pins likely. (D) bounds bad boxes at one auxiliary time; the genealogy of a difference meets bad boxes at different auxiliary times. So the L^2 form removes the supremum over starts and the gauge-local restrictions, and it leaves the obstruction of YM-GLUE5, section 3, unchanged. It does give a clean target that is static: by Propositions 1.1 and 1.2, a sufficient route to Question S is to ask whether (G) and (D) imply a block Poincare inequality for m. The displayed propositions do not prove the converse implication from a transfer gap to this particular block Poincare inequality.

*Labels.* Propositions 1.1 and 1.2 (i): **conjectured** (paper proofs, unreviewed). 1.2 (ii) and the constants of the detectability lemma: cited from memory. (1.3): elementary.

## 2. Question S with theta = 0, in every dimension: the answer is yes

### 2.1 Setting and the structure of the law

Sites of a torus in Z^D with even periods, D = d + 1 >= 1, K = 2D neighbors, single-site blocks, no gauge group (the setting of YM-GLUE5, section 4). The single-site conditional law given the pins eta = (eta_v), v over the 2D unit vectors, is

    pi(da | eta) = psi_0(da) prod_v psi_v(a, eta_v) / c(eta),      psi_v > 0,   psi_{-v}(b,a) = psi_v(a,b),

a nearest-neighbor pair specification with strictly positive factors on a standard Borel alphabet S; m is its Gibbs law on the torus. Let G be the good set of pins, theta = 0 (pi( . | eta) = gamma^0 for eta in G), and (D) with constant z. By YM-GLUE5, Corollary 4.3, delta := (gamma^0)^{x K}(complement of G) <= z/(1 - Kz).

**Lemma 2.1.** For a direction v let g_v(b) be the gamma^0-product probability, over the other K - 1 pins zeta, that (b, zeta) is good, and A_v = {g_v > 1/2}. Then gamma^0(S \ A_v) <= 2 delta, and for b, b' in A_v the ratio psi_v(a,b)/psi_v(a,b') does not depend on a (for gamma^0-almost every a).

*Proof.* The mean of 1 - g_v is delta, so {g_v <= 1/2} has mass at most 2 delta. For b, b' in A_v the two sets of zeta have masses above 1/2 and intersect in a set of positive mass. For zeta in it, gamma^0(da) = psi_0(da) psi_v(a,b) F_zeta(a)/c(b,zeta) and the same with b', where F_zeta = prod_{w != v} psi_w( . , zeta_w) > 0. Divide. QED

**Theorem 2.2 (structure).** Let delta < 1/(2K+1). Put B_v = S \ A_v and B = union of the B_v, so p := gamma^0(B) <= 2K delta. There are pair factors psi~_v, differing from psi_v by factors of the form F(a) H(b) and by a change on a set of pairs of gamma^0 x gamma^0-measure zero, such that

    m(dx) = Z^{-1} prod_u gamma^0(dx_u) prod_{bonds (u,u+v)} psi~_v(x_u, x_{u+v}),      psi~_v(a,b) = 1 unless a in B_{-v} and b in B_v.      (2.1)

*Proof.* "Almost every" refers to gamma^0 and its products; for a countable alphabet read "every". Bonds are counted once, in the D positive directions v, and psi~_{-v}(b,a) = psi~_v(a,b).
*Step 1.* For b, b' in A_v let k_v(b,b') be the constant of Lemma 2.1. It is measurable: k_v = tan of the gamma^0-mean of arctan(psi_v(a,b)/psi_v(a,b')). The set of (a,b,b') in S x A_v x A_v with psi_v(a,b) != k_v(b,b') psi_v(a,b') is measurable and its section at each (b,b') is null. By Fubini there is b_v in A_v such that

    psi_v(a,b) = Phi_v(a) H_v(b) for almost every (a,b) in S x A_v,      Phi_v(a) = psi_v(a,b_v),   H_v(b) = k_v(b,b_v).

*Step 2.* The same for the direction -v and the same bond gives a_v in A_{-v} with psi_v(a,b) = F_v(a) Psi_v(b) for almost every (a,b) in A_{-v} x S, where Psi_v(b) = psi_v(a_v,b).
*Step 3.* On A_{-v} x A_v, which has positive mass, Phi_v(a)/F_v(a) = Psi_v(b)/H_v(b) almost everywhere. A function of a that equals a function of b almost everywhere on a product is almost everywhere a constant, q_v > 0. Extend F_v by Phi_v/q_v off A_{-v} and H_v by Psi_v/q_v off A_v, and put psi~_v(a,b) = psi_v(a,b)/(q_v F_v(a) H_v(b)). By step 1 and Phi_v = q_v F_v, psi~_v = 1 almost everywhere on S x A_v; by step 2 and Psi_v = q_v H_v, the same on A_{-v} x S.
*Step 4.* Set psi~_v = 1 on the null subset of these two sets where it is not 1. This changes the density of m with respect to a product measure on a null set, so m is unchanged, and m has the form (2.1) with lambda(da) = psi_0(da) prod_v F_v(a) H_v(a) in place of gamma^0.
*Step 5.* The good pins with eta_v in A_v for every v have gamma^0-mass at least 1 - (2K+1) delta > 0. For almost every one of them the conditional law pi( . | eta) is proportional to lambda(da) prod_v psi~_v(a, eta_v) = lambda(da), and it equals gamma^0. So lambda is proportional to gamma^0. QED

Lemma 2.3 and Theorem 2.4 below use only the form (2.1) of m and YM-GLUE5, Corollary 4.2, which refers to the original specification and the original good set. So a version of the pair density suffices.

**Consequences.** Call a site *exceptional* if x_u is in B, and let E(x) be the set of exceptional sites. (a) Only bonds with two exceptional end points carry an interaction. (b) Given E, the values off E are independent with law gamma^0( . | S \ B), and the values on different connected components of E are independent. (c) The law of E is a gas of clusters with a hard core and positive weights: P(E) = Z^{-1} (1-p)^{|complement of E|} prod_C W(C), W(C) = integral_{x_u in B for every u in C} prod_{u in C} gamma^0(dx_u) prod_{bonds in C} psi~.
So the classes of YM-GLUE5, Proposition 4.4, are labeled by local clusters, for every delta < 1/(2K+1), and the class function is prod_{bonds in E} psi~. The hard-core lattice gas is the case B = {1}, psi~(1,1) = 0 (as a limit); there delta < 1/(2K+1) fails at large activity, as it must.

*Label.* Lemma 2.1 and Theorem 2.2: **conjectured**. A reader of another model family accepted them with one required change (tracker item 13, comment 2908): the reference points of the first proof of Theorem 2.2 were null sets for a continuous alphabet. Steps 1-5 above make that change; the new text is unreviewed.

### 2.2 Domination of the exceptional sites, and decay

**Lemma 2.3.** Under the hypotheses of Theorem 2.2, for every finite set A of sites,

    P(E contains A) <= z_1^{|A|},      z_1 = (4 max(z, p))^{1/4}.

*Proof.* Let A' be the sites of A of one parity, |A'| >= |A|/2; they are pairwise non-adjacent. Decompose by the set N of sites of A' whose pins are bad, and let J = A' \ N. The event is contained in {all sites of N are bad}, of probability at most z^{|N|} by (D). It is also contained in {all sites of J have good pins, and X_u in B for u in J}, of probability at most p^{|J|}, because on the first of these events X_J is i.i.d. gamma^0 and independent of the other variables (YM-GLUE5, Corollary 4.2).
Summing min(z^{|N|}, p^{|J|}) <= max(z,p)^{|A'|/2} over the 2^{|A'|} sets N gives (4 max(z,p))^{|A'|/2}. QED

**Theorem 2.4 (decay).** Under the hypotheses of Theorem 2.2, for bounded f, g that depend on the sites of Lambda_1 and Lambda_2,

    |Cov_m(f,g)| <= (1/2) osc(f) osc(g) |boundary of Lambda_1| (2D)^{-1} (4D z_1)^n,      n = dist(Lambda_1, Lambda_2) - 1 >= 1,

in the graph distance, uniformly in the torus. Adjacent or overlapping supports (n <= 0) are not covered. *Proof.* Let X, X' be independent with law m, so that Cov(f,g) = (1/2) E (f(X) - f(X'))(g(X) - g(X')). Let E* = E(X) union E(X'), and let Gamma be the union of the connected components of Lambda_1 union E* that meet Lambda_1. The sites adjacent to Gamma are exceptional in neither copy.
The event {Gamma = gamma} depends on E* within gamma and its neighbors only. On it, a bond with two exceptional end points of one copy lies inside gamma or has no end point in gamma, so by (2.1) the density of the pair is F(X_gamma) F'(X outside gamma) F(X'_gamma) F'(X' outside gamma). Exchanging X and X' on gamma therefore preserves the law of the pair on this event, and it preserves the event, since E* is unchanged.
If gamma does not meet Lambda_2 the exchange changes the sign of f(X) - f(X') and leaves g(X) - g(X'), so the event contributes zero. Otherwise Lambda_1 union E* contains a path from Lambda_1 to Lambda_2, hence E* contains a self-avoiding path of n sites that starts next to Lambda_1. For a given path pi, P(pi in E*) <= sum over N in pi of P(N in E(X)) P(pi \ N in E(X')) <= (2 z_1)^n, and there are at most |boundary of Lambda_1| (2D)^{n-1} paths. QED

**Corollary 2.5 (Question S, theta = 0).** Let the specification be as in 2.1, with theta = 0 and (D), and

    4D z_1 < 1,      for which z < 1/(4500 D^5) suffices.

Then every self-adjoint transfer matrix of m, in any lattice direction and at every spatial volume, has all its spectrum off the vacuum in the disk of radius 4D z_1. The gap is at least log(1/(4D z_1)) >= (1/4) log(1/z) - log(8 D^{5/4}) - (small). The constants depend on z and D only, not on the alphabet, on psi or on the volume.

*Proof.* For slice functions f and g at time distance t the theorem gives |<f Omega, T^t g Omega> - <f><g>| <= C V_s (4D z_1)^{t-1}, for all t, with V_s the number of sites in a spatial slice; the functions f Omega are dense. With p <= 2K delta <= 4Dz/(1 - 2Dz) one has 4 max(z,p) <= 16.1 D z for z < 1/(4500 D^5), and (4D)^4 16.1 D z < 1. QED

*Labels.* Lemma 2.3, Theorem 2.4, Corollary 2.5: **conjectured** (paper proofs, unreviewed; no computation). Scope: single-site blocks, nearest-neighbor pair factors, strictly positive, no gauge group, theta = 0 exactly. Nothing here concerns SU(2).

### 2.3 After review (YM-GLUE8r, d3467a30e), and priority

*Priority.* YM-GLUE5d (Codex, e185ed0a7, 17:01 UTC on December 23) proves the theta = 0 case, and a range of small positive influence, on graphs of bounded degree with general positive clique weights. It precedes sections 2.1-2.2, which were written without knowledge of it and use the same exchange of two copies. What section 2 adds is the normal form (2.1): interaction only between exceptional values.

*Sharper Lemma 2.3 (found by the reviewer).* The event {all sites of N are bad} depends on sites of the other parity only, so on E_J it is independent of X_J, and P(E contains A', bad set = N) <= z^{|N|} p^{|J|}. Summing over N gives P(E contains A) <= (z + p)^{|A|/2}, that is z_1 = (z + p)^{1/2}. Corollary 2.5 then holds for z < 1/(96 D^3), with gap at least (1/2) log(1/z) - const. Label: **conjectured**, rederived by me; the statements of 2.2 with z_1 = (4 max(z,p))^{1/4} remain valid and weaker.

*Review.* YM-GLUE8r accepts Lemma 2.1, Theorem 2.2, Lemma 2.3, Theorem 2.4 and Corollary 2.5 (same model family as the author). A cross-family reader (Kimi K3.1 Pro, reported in comment 2908) accepts Lemma 2.1, Lemma 2.3, Theorem 2.4 for n >= 1 and the bound z < 1/(4500 D^5) at 242a663e5, and required the change now made in Theorem 2.2. Winding clusters and period 2 were checked there and are harmless.

### 2.4 Weakly interacting vacuum values (supremum norm)

Setting: m(dx) = Z^{-1} prod_u lambda(dx_u) prod_{bonds} psi_v(x_u, x_{u+v}) on a torus, psi_v > 0, B a measurable set of exceptional values, E(x) = {u : x_u in B}. Hypotheses:
(W) 1 - eps <= psi_v(a,b) <= 1 + eps whenever a or b is not in B; (D_E) P(E contains A) <= z_1^{|A|} for every finite A. Assume 0 <= eps < 1, so that 1 - eps is a positive bond weight. Here (D_E) is a hypothesis; for eps = 0 it follows from (D) by Lemma 2.3.

**Proposition 2.6.** Let eps_1 = 2 eps/(1 + eps) and zeta = z_1 + 2D eps_1^{1/2}. For f, g as in Theorem 2.4 and n >= 1,

    |Cov_m(f,g)| <= (1/2) osc(f) osc(g) |boundary of Lambda_1| (2D)^{-1} (4D zeta)^n.

*Proof.* On a bond with an end point outside B write psi = (1 - eps) + r, 0 <= r <= 2 eps, and attach a variable n_b in {0,1} with weight 1 - eps for n_b = 0 and r for n_b = 1 (open). A bond with two exceptional end points keeps the weight psi and counts as open. The marginal on x is m, and given x the other bonds are open independently, each with probability r/psi <= eps_1.
Call a site active if it is exceptional or an end point of an open bond. For two independent copies let Gamma be the union of the components of (Lambda_1 with the active sites of either copy) that meet Lambda_1. The sites adjacent to Gamma are vacuum in both copies and all their bonds are closed. So each bond between gamma and its neighbors has the constant weight 1 - eps in both copies, the joint weight factorizes, and the exchange of the copies on the sites and inner bonds of gamma preserves the law of the pair and the event {Gamma = gamma}, as in Theorem 2.4.
A set N of sites is active in one copy with probability at most sum over N' in N of z_1^{|N'|} (2D)^{|N \ N'|} eps_1^{|N \ N'|/2} = zeta^{|N|}: each site of N \ N' chooses an open bond that is not between two exceptional sites, two sites share a bond at most, and given x these bonds are independent. The path count is that of Theorem 2.4. QED

*Remarks.* (i) For eps > 0 the normal form (2.1) is false (Ising chain; comment 2908). Only the exchange survives. (ii) (W) gives rows over vacuum pins of diameter at most tanh(2D log((1+eps)/(1-eps))) in total variation, so this case is within YM-GLUE5d, which needs neither pair factors nor a product form of the good set; Proposition 2.6 is a short proof of a special case, with the crude condition 4D zeta < 1, that is eps below about 1/(128 D^4).
(iii) The interaction between exceptional values is arbitrary; (D_E) replaces every bound on it. *Label:* **conjectured** (paper, unreviewed).

## 3. Question S with theta > 0 in every dimension: decay to a floor of order z, and what stands in the way

> **Superseded on December 25, 2026.** Question S is answered yes for every theta < 1 in every dimension in YM-GLUE8s (`notes/YM-GLUE8s-static-domination-suffices.md`, Theorem 1; paper proof, accepted by an audit of another model family, YM-K31H). The proof is not a uniform conditional bound, in agreement with 3.2 below: places where bad pins are likely are tested, and a fixed fraction of the tests must find bad pins.
> This section is kept as written on December 24: Proposition 3.1 and the example of 3.2 remain valid, and 3.3 explains why the earlier proof for a frozen bad set does not extend. The expectation of 3.4 turned out right, with constants far worse than the count there suggests.

**Result of this section (state of December 24).** Question S is not settled for theta > 0 in space dimension d >= 1. Proved: correlations decay exponentially down to a floor of order z (Proposition 3.1), from (G) and the bound (D) for single blocks. Shown by an example: the conditional probability that a redraw at good pins produces bad pins is not controlled by (G) and (D); it can equal theta/(2D) however small z is (3.2).
So a proof cannot go through a uniform conditional bound, and the static argument for a frozen bad set (YM-GLUE8q, Theorem 4) does not extend as it stands (3.3). I expect a positive answer for z below some z_0(theta) (3.4, heuristic).

### 3.1 A floor

*Setting.* A finite torus V with a distance; m has a strictly positive density of finite range, so all conditional laws are defined. The blocks are the translates of W_1, ..., W_q, one round; each lies in at least one block of the round. dB is the set of vertices outside B that interact with B, and n_* the largest distance between a vertex of a block B and a vertex of B or dB. No gauge symmetry is assumed: for a gauge theory the count modulo gauge of YM-GLUE4 would have to be carried along, which is not done here.

- **(G)** For any two good pins xi, xi' of B there is a coupling of the two block laws with E #{x in B : x_x != x'_x} <= sum over y in dB with xi_y != xi'_y of c_B(y); theta = max_y sum over the blocks B of the round with y in dB of c_B(y) < 1.
- **(D_1)** m(the pins of B are bad) <= z for every block B.

**Proposition 3.1.** Let 0 < eps < log(1/theta)/n_* and c_0 = 1 - theta e^{eps n_*}. Let f depend on the variables in A and g on those in A', at distance n > n_*. Then

    |Cov_m(f,g)| <= ( osc(f) osc(g) |A| / (2 c_0) ) [ theta |A'_+| e^{-eps (n - 2 n_*)} + 2 z b G_eps ],

where A'_+ is the set of vertices within n_* of A', b the largest size of a block, and G_eps = sup_x sum_B e^{-eps dist(x,B)} over the blocks of one round.

*Proof.* Fix values xi, xi' on A', let Lambda = V minus A', and let P minimize the expected number of disagreements over the couplings of m( . | xi) and m( . | xi'); rho(x) is the probability that the copies differ at x (YM-GLUE8q, Lemma 2, for the existence). For a block B in Lambda redraw B in both copies: by the coupling of (G) if both pins are good, equal if the pins agree, independently otherwise. Minimality gives

    E #{disagreements in B} <= sum_{y in dB} c_B(y) rho(y) + |B| ( beta_B(xi) + beta_B(xi') ),      beta_B(xi) = m(the pins of B are bad | xi).

Multiply by the largest value on B of w(x) = e^{-eps |x - x_0|}, x_0 in A, and sum over the blocks of the round inside Lambda. A vertex of Lambda lies in such a block unless all its blocks meet A'; these vertices and A' form a subset of A'_+. So

    c_0 rho(x_0) <= theta e^{eps n_*} sum_{y in A'_+} w(y) + sum_B e^{-eps dist(x_0,B)} |B| ( beta_B(xi) + beta_B(xi') ).

Now Cov(f,g) = (1/2) E[(g(xi) - g(xi'))(F(xi) - F(xi'))] for independent xi, xi' with the law of m on A', F(xi) = E(f | xi), and |F(xi) - F(xi')| <= osc(f) sum_{x_0 in A} rho(x_0). The mean of beta_B(xi) is m(the pins of B are bad) <= z. QED

*Reading.* Beyond the distance (1/eps) log(1/z) no covariance exceeds a constant times z osc(f) osc(g) |A|. This sharpens YM-GLUE5, Proposition 4.6 (no order parameter above 2 zeta M/(1 - theta)): the approach to the floor is exponential, with the rate of the good pins. Only (D_1) is used.

### 3.2 Why this argument stops at the floor: bad pins that are created at good pins

In the redraw of B the term that has no decay is P(the pins of B are bad in one copy, and a pin differs), bounded above by P(bad). Decay needs this term to be small compared with P(a pin differs), far from A'. One way would be a conditional bound: from good pins, a redraw produces bad pins with small probability, uniformly. (G) and (D) do not give it.

*What (G) gives.* For good pins xi, xi' of B and any event F of the block variables, |pi_B(F | xi) - pi_B(F | xi')| <= min(1, sum over the differing y of c_B(y)). So the conditional probability of F varies over the good pins by at most the row sum r_B = sum_{y in dB} c_B(y), and no less in general:

*Example.* Single-site blocks on a torus in Z^D, values 0, 1, 2. The weight of a configuration is p^(number of ones) A^(number of twos) if every site with value 2 has all its 2D neighbors equal to 1, and zero otherwise (a limit of strictly positive pair weights). The pins of a site are good if no neighbor has the value 2. At good pins the law of a site is (1, p, A 1{all neighbors are 1})/norm. So two good pins give laws at distance at most

    phi = A/(1 + p + A),

(G) holds with c = phi and theta = 2D phi, and phi can be any number below 1/(2D). At the good pins "all neighbors equal 1" a redraw produces a 2, hence bad pins at all 2D neighbors, with probability phi = theta/(2D). These pins have probability of order p^(2D), so twos are rare: m(x = 2) is of order A p^(2D), as small as one likes at fixed theta.
The law is a dilute gas of rigid crosses (a 2 with its 2D ones) among independent ones, so it has exponentially decaying correlations for small p. I did not write the estimate (D) for sets of blocks, nor the expansion; both are routine for a hard-core gas at small activity.

*Consequence.* In this example the law restricted to good configurations (no 2 anywhere) has the single-site laws (1, p)/(1 + p), while the unrestricted law at the pins "all ones" gives 2 with probability phi. A proof that first freezes the bad set and then treats the rest as a field with good pins everywhere changes the block laws by phi, which is of the order of theta, not of z.
The same happens one level up: pins from which a redraw produces bad pins with probability above a threshold t are themselves rare (probability at most z/t), and one may call them bad too; but then the pins from which those are produced must be controlled, and each level multiplies the bound by 1/t. The hierarchy does not close.

### 3.3 The frozen case, and why its proof does not carry over

If badness is a property of a frozen environment, YM-GLUE8q, Theorem 4, gives decay with one coupling and one weight, given collars. Two things fail for a field whose own values decide what is bad.

- The bad sets of the two copies differ, and a block that is bad in one copy only is a disagreement. The probability that given blocks are bad, some in one copy and some in the other, is bounded by (D) only through the copy with more of them: z^(k/2) for k blocks.
- The proof of Theorem 4 uses the block inequalities for the whole coupling. Here one needs them restricted to events such as "block B_1 is bad". A coupling that minimizes the expected number of disagreements need not satisfy them: given both copies outside a block, the law of one copy inside it need not be the block law, so the coupling inside is not an optimal coupling of the two block laws for each outside pair, only on average.
  I tried to derive an expansion over chains of bad blocks in this way and withdraw it for this reason. An ordered expansion of that kind would in any case produce k! terms for k bad blocks.

### 3.4 What I expect (heuristic)

A positive answer for every theta < 1, with z_0(theta) -> 0 as theta -> 1. Count: a difference that crosses k bad blocks on a path with good steps of total factor theta^s has probability at most min(theta^s, z^(k/2)), each bad block multiplies the number of differences by at most the number K of links of its blocks, and the minimum is at most a geometric mean. This suggests decay as soon as, for some t in (0,1),

    theta^(1-t) (1 + K z^(t/2)) C < 1,

C a count of paths. The Ising calibration of the earlier resume note (z_0(theta) at most of order (1 - theta)^(1/(2D))) is consistent with it. What a proof needs, and what is on file:

| Rarity of bad pins | Contraction at good pins | Status |
|---|---|---|
| conditional, uniform in the surroundings | theta < 1 | proved: YM-GLUE4, Theorem 2; YM-GLUE9, Theorem 2w; the static form is the criterion of Dobrushin and Pecherski |
| frozen environment, dominated | sum per link below 1 | YM-GLUE8q, Theorem 4, up to the geometry of the bad set |
| unconditional (D) | theta = 0 | proved: YM-GLUE5d; section 2 |
| unconditional (D) | small row diameter, or small sup-norm interaction | proved: YM-GLUE5d; section 2.4 |
| unconditional (D), chains | theta < 1 | proved: YM-GLUE5e |
| unconditional (D), d >= 1 | theta < 1 | open on December 24; **proved since: YM-GLUE8s, Theorem 1**, for z below a very small z_0(theta) |

*Labels.* Proposition 3.1: **conjectured** (complete paper proof, unreviewed). The example of 3.2: computed by hand; that it satisfies (D) for sets and has a gap is asserted, not written. 3.3: a reasoned negative remark on one method, no theorem. 3.4: heuristic.

## Resume here

*Update, December 30.* Question S is settled in YM-GLUE8s; nothing in this note needs to be done for it. The frozen case (L3) is Theorem 4 there, without the multiscale step of YM-GLUE8q. The changes C8 and C9 asked in YM-GLUE8r are made in this note (C8: steps 1 to 5 of Theorem 2.2; C9: section 2.3).

*Update, December 24, evening.* Section 3 is written: Question S for theta > 0 stays open; Proposition 3.1 (floor of order z), the example of 3.2 and the table of 3.4 say where it stands. The lemma (L3) of YM-GLUE16 is in a note of its own, YM-GLUE8q (frozen bad set: Theorems 1 and 4 there). To do next for Question S: either prove the estimate of 3.2 in mean (P(bad pins and a differing pin) small against P(a differing pin)) by a method that is not a uniform conditional bound, or find a law with (G), (D) and no gap; the example of 3.2 is the first test for any proposed proof.

*Update, December 24.* Section 2.4 is written, so item 2 below is done. Open: the remarks of item 1 as statements, item 3 (theta > 0 in total variation, d >= 1), Job 3.

State on December 23, 2026, 4:55 pm PT. Written and committed: section 1 (Job 1, complete) and sections 2.1-2.2 (Question S for theta = 0 in every dimension: positive answer, Corollary 2.5). Planned next, in this order:

1. Section 2.3: remarks and tests. (a) The slow columns of YM-GLUE4, Proposition 3, are in the class (B = {1}); the rate (1/4) log(1/z) - const is below the true gap a >= log(1/z). (b) The hard-core gas at small activity is in the class; at large activity delta < 1/(2K+1) fails. (c) **Escape (E) is not necessary:** take S = {0, a, b}, gamma^0 = (1-2p, p, p), psi~(a,b) = M on bonds of one direction and 1 otherwise, p = z^5, M = z^{-8}. A dimer ab has weight z^2, (D) holds with a constant of order z, and Corollary 2.5 applies.
   The single-site heat bath removes a dimer with probability about z^3 per update, so (E) needs S of order z^{-3}, and Theorem 2 of YM-GLUE4 does not apply. The block dynamics has a gap of order z^3 at most; the transfer gap is of order log(1/z).
2. Section 2.4: the same exchange argument when vacuum values interact weakly in the supremum norm. Hypotheses: a set B of exceptional values with P(E contains A) <= z_1^{|A|} (now a hypothesis), and 1 - eps <= psi_v(a,b) <= 1 + eps whenever a or b is not in B. Write psi = (1 - eps) + r on those bonds, r in [0, 2 eps], with bond variables n_b; a bond is open with conditional probability at most eps_1 = 2 eps/(1 + eps), independently given x.
   Let E* be the sites that are exceptional or touch an open bond in either copy. The sites adjacent to Gamma are then vacuum with all their bonds closed, the weights factorize, and the exchange applies. Expected result: decay at rate log(1/(4D(z_1 + 2D eps_1^{1/2}))). To be written and checked.
3. Section 2.5: theta > 0 in total variation is open. Calibration: the Ising model with good = all pins equal has theta = tanh(2DJ) < 1 at every J and z >= e^{-2J}, so 1 - theta is about 2 z^{2D}; a theorem needs z_0(theta) <= C (1 - theta)^{1/(2D)}. For a mean-field good set {|pin magnetization| >= m_0} the smallest admissible theta is tanh(beta m_0)/m_0, which equals 1 at the self-consistent magnetization.
   What the total-variation case lacks is exact screening by vacuum values; the classical substitute is a conditional bound of Dobrushin-Pecherski type, which is not static.
