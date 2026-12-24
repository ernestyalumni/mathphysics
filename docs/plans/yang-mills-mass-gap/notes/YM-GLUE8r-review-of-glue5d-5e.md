# YM-GLUE8r. Review of YM-GLUE5d and YM-GLUE5e, with a check of YM-GLUE8, section 2

Reviewer: `claude-fable52-g8r` (Claude Fable 5.2), December 23, 2026. Cross-family paper review; the two notes are by Codex. No computation.
Objects: YM-GLUE5d at 684d24389, YM-GLUE5e at 816a97fe7, YM-GLUE8, section 2, at b6ca165eb. Background: YM-GLUE5 at ab02cabe1, YM-GLUE4 at fe40ec36d.

**Outcome.** Every statement listed below was rederived before its verdict. I found no error in any of the three texts. The requested changes concern the wording of the hypotheses, the scope, and one constant (C9, an improvement of YM-GLUE8, Lemma 2.3).

Notation. G is a graph of degree at most D, gamma_x( . | u) the one-site conditional law given the pins u = (neighbors of x), G_x the set of good pins,

    delta = sup_x sup_{u,v in G_x} TV(gamma_x( . | u), gamma_x( . | v)),      epsilon = 2 delta - delta^2,

and (D) is P(all sites of A are bad) <= z^|A|. B_r(x) is the ball of radius r, D_7 the largest number of sites at distance 1, ..., 7 of a site.

## 1. Verdicts

| Statement | Verdict | How checked |
|---|---|---|
| 5d, section 2, (3)-(5): law of the exchange signs, even sets inside cliques, flip of open components, abs(Cov(f,g)) <= (1/2) osc f osc g P(S <-> T) | accept | rederived. Exact case: two Ising spins with coupling J give P(open) = tanh(J)/2, and the bound equals Cov(s_1, s_2) = tanh J |
| 5d, section 3: the pair kernel preserves mu x mu, rejection probability TV(P,Q) <= epsilon, (6), the witness lemma (B)/(R)/(L) | accept | rederived. The sequence of attempts is fixed in advance, and "x is strong" is a function of the unordered pairs on B_1(x), which no exchange changes |
| 5d, section 4, (7) and (8) | accept, change C1 | rederived; section 2 below |
| 5d, section 5, (9), count of paths, (2) | accept | rederived |
| 5d, section 5, transfer gap | accept, change C2 | standard argument, not rederived in detail |
| 5d, section 7, (10)-(13) | accept | each inequality rederived; the count (e D_7)^(m-1) of connected sets is standard |
| 5d, section 8.1, (14)-(17) | accept | rederived: phi(abs(log(P/Q))) = 2h/(1+h) and Jensen; 2 sum_A abs(J_A) <= (1/2) sum_s abs(l_x(s)); the counts 4N'-2, N'-1, N' |
| 5d, section 8.2, (18) and (19) | accept | both cases C <= 1 and C > 1 rederived |
| 5d, main statement: (12) with (14) | accept, changes C3, C4 | the condition e D_7 2^(D-1) (4z + 6 delta) < 1 suffices; it is linear in (delta, z) |
| 5e, (1): comparison of core laws for two good boundaries | accept | rederived: d' <= (-I + C) d + a + r in the column-sum norm; the marginals are stationary, so r is constant in time |
| 5e, (2): P(all b_Omega_i > eta) <= prod (abs(Omega_i) z / eta) | accept | E prod b_Omega_i = E prod B_Omega_i is exact (the interiors are conditionally independent given the common exterior) |
| 5e, section 3, (3) and (4): the chain theorem | accept, change C5 | rederived: delta_c <= (2 theta^L + 2 eta)/(1 - theta), z_c = ((2L-1) z/eta)^(1/2) for every set of retained sites, b_c <= 0.1984 |
| 5e, section 4, hidden Ising collar | accept as an obstruction to exact finite range only (C6) | det W = (2 sinh 2K_0)^2 (2 sinh 2J)^(n-1) > 0 |
| 5e, section 4, independent columns | accept | the two Bernoulli parameters differ by 2 rho^L/(1 + rho^(2L)); the one-site sum is 2 rho/(1 + rho^2) |
| 5e, section 5, (5)-(7) | accept, change C7 | rederived from (1), (2) with abs(Omega) = (2L-1) M |
| YM-GLUE8, Lemma 2.1 and Theorem 2.2 | accept, change C8 | rederived; checked on the dimer model: B_(+e) = {b}, B_(-e) = {a} |
| YM-GLUE8, Lemma 2.3 | accept; improvable (C9) | rederived |
| YM-GLUE8, Theorem 2.4 and Corollary 2.5 | accept | rederived; (4D)^4 (16.1 D z) < 1 for z < 1/(4500 D^5) |

**Hypotheses used.** *5d, (12) with (14):* a finite graph; standard Borel site spaces; a density w > 0 with respect to a product probability, log w a sum of functions of cliques; measurable sets G_x of pins, of any form (no product structure) and depending on x; delta as defined above; (D) under mu. Invariance refers to mu x mu under the auxiliary pair kernels; no dynamics of mu enters.
Not used: translation invariance, reflection positivity, pair interactions, signs of the couplings. *5e, section 3:* a strictly positive nearest-neighbor chain (line, or ring of period a multiple of 2L); the comparison TV(gamma_x( . | u), gamma_x( . | v)) <= sum_{y : u_y != v_y} c_xy for good u, v; the **outgoing** sum theta = max_y sum_x c_xy < 1; (D);
a positive self-adjoint transfer operator for (4). *YM-GLUE8, section 2:* a torus with even periods; the same strictly positive pair factors psi_v, the same G and gamma^0 at every site; theta = 0 exactly; (D) for single sites and for sets of pairwise non-adjacent sites.

## 2. Gaps and requested changes

**The conditioning trap does not occur.** In 5d, sections 4 and 8.1, all selected tests are evaluated in one configuration, the pair after the selected prefixes, whose law is exactly mu x mu. Let T be the set of test sites of the centers of type R or L. T lies in the union of the B_1(x_i) and d(x_i, x_j) >= 4, so T is an independent set of G, and given the pair off T the pair variables on T are independent with laws p_t x q_t.
The indicators "both pins of t are good" and all indicators of type B are functions of the pair off T, because N(v_i) lies in B_2(x_i), which does not meet B_1(x_j). With beta_t the uniform conditional bound of the test at t (epsilon, epsilon coth(a/2), or 2 epsilon/(1 + epsilon)),

    P(selected witnesses) <= E[ 1_B prod_{t in T} 1{both pins of t good} beta_t ] <= P_{mu x mu}(B) prod_t beta_t <= z^b prod_t beta_t.

The indicator of good pins is bounded by 1 and is never conditioned on; (D) is applied to the unconditioned law mu in each copy. In 5e the same holds for (2). This is what attempt 3 of YM-GLUE5, section 3, lacked: the exploration of neighbors is replaced by exchanges that preserve mu x mu.

- **C1 (5d, section 4).** State as a lemma the three facts on which (7) rests: (i) the witness W_i(c) is a function of the pair on B_2(x_i) after tau_i transitions at the center i, and of one fresh uniform variable; (ii) transitions at a center j change N(x_j) only, which is disjoint from B_2(x_i); (iii) the display above. Add that (D) is used only for sets with one site in each B_1(x_i), hence of pairwise distance at least 2.
- **C2 (5d, section 5; 5e, section 3).** List the hypotheses of the spectral step: a positive self-adjoint transfer operator with simple vacuum, and a constant proportional to abs(S), which is the spatial volume.
- **C3 (which theta).** The hypothesis of 5d is delta, the diameter of the whole raw row over G_x. It is not the theta of (G). For single-site blocks without gauge group, delta <= max_x sum_y c_xy <= D theta, where theta = max_y sum_x c_xy is the outgoing sum of (G) and of 5e. A good set with two distant members has delta close to 1 while every c_xy vanishes (test (a)). The statement should say "raw one-site rows of diameter delta", and sections 1-7 should be marked as superseded by (12) with (14).
- **C4 (gauge fields).** For a gauge-invariant good set the row of a link with staple sum S is carried by the gauge transformations at its end points to the row with staple sum g S g'. For U(1) this gives delta >= L_0(kappa)/I_0(kappa) = 2 kappa/pi + O(kappa^3), kappa = beta sup_G abs(S). So small delta forces beta abs(S) small on G: for link variables without gauge fixing, 5d is a strong-coupling statement. The note says that closeness modulo gauge does not give raw closeness; this sharper form should be recorded.
- **C5 (5e, section 3).** State the threshold: with L = ceil(log(400/(1-theta))/log(1/theta)) and eta = (1-theta)/400 the condition is z <= 2.5 10^(-7) (1-theta)/(2L-1), of order (1-theta)^2/log(1/(1-theta)), and the rate (log 5)/(4L) is of order (1-theta)/log(1/(1-theta)).
- **C6 (5e, hidden collar).** The conditional dependence of the two end points is of order (tanh J)^(n-1). The example excludes an exact finite range after decimation. It does not exclude a version of 5d with summable many-body couplings J_A, for which w_x = 1 - exp(-2 sum_{A containing x} abs(J_A)) still makes sense. The section explains why the reduction is not inherited verbatim; it is not a no-go theorem, and should say so.
- **C7 (5e, section 5).** Condition (6) reads (2L-1) M z <= 2.5 10^(-7) (1-theta): fewer than 10^(-6) expected bad sites in a slab of 2L-1 slices, with L >= log(400 M/(1-theta))/log(1/theta). Since z >= P(x bad), (6) forces (2L-1) M P(x bad) <= 2.5 10^(-7): it can hold only up to a finite M when bad sites exist. The criterion is one of fixed volume, and (7) is of order 1/log M. The note says this; the abstract of section 5 should say it first.
- **C8 (YM-GLUE8, 2.1-2.2).** For an uncountable alphabet the null set of a in Lemma 2.1 depends on (b, b', zeta). Write psi_v = F_1(a) H_1(b) almost everywhere on S x A_v and F_2(a) H_2(b) on A_(-v) x S by Fubini, then choose a_v, b_v outside the null sets.
- **C9 (YM-GLUE8, Lemma 2.3: a better constant).** N and J = A' \ N have the same parity, so 1{N bad} 1{E_J} is a function of the variables off J. By YM-GLUE5, Corollary 4.2,

      P(N bad, E_J, X_J in B^J) = P(N bad, E_J) p^abs(J) <= z^abs(N) p^abs(J),      hence      P(E contains A) <= (z + p)^(abs(A)/2).

  The minimum in the proof becomes a product, z_1 = (z + p)^(1/2) replaces (4 max(z,p))^(1/4), and Corollary 2.5 holds for z < 1/(96 D^3) with rate (1/2) log(1/z) - log(9.1 D^(3/2)). (Check: p <= 4.09 D z there, so 16 D^2 (z + p) <= 81.4 D^3 z < 1.) This is the reviewer's own derivation and is unreviewed.

## 3. Tests on models with a known answer

**(a) Ising model on Z^d, G = {all 2d pins equal}.** delta = tanh(2dJ), every c_xy vanishes (no two good pins differ at one site), the theta of (G) is tanh(2dJ) < 1, and z >= e^(-2J). *5d:* for d = 2 (D = 4, D_7 = 112) the condition is 4z + epsilon + 2 epsilon/(1+epsilon) < 1/(8 e 112) = 4.1 10^(-4), that is J < 1.7 10^(-5). At J_c = 0.4407: delta = 0.943, b = 15.96, k = e D_7 b = 4.9 10^3. The model is excluded by delta, not by z.
No other good set helps at large J: a set with delta small contains pins of one sign of the pin sum only, and then P(all sites of A bad) is about 1/2 for every A under the symmetric state, so z is close to 1. *5e, d = 1, same G:* theta = tanh 2J, the condition is z <= 2.5 10^(-7) (1 - theta) <= 5 10^(-7) e^(-4J), and z >= P(x bad) = 1/(2 cosh^2 J): excluded by z at every J.
With every pin good (z = 0, theta = tanh 2J) 5e applies: at J = 1/2, L = 28 and the rate is 0.0144; the true gap is log coth(1/2) = 0.772.

**(b) Independent slow columns** (YM-GLUE4, Proposition 3; gap a, delta = 0, z >= e^(-a)). *5d,* (14) with D = 2, D_7 = 14: k = 304 z, rate (1/7) log(1/(304 z)) <= (a - 5.7)/7 < a. *5e* with L = 1: z <= 2.5 10^(-7), rate (log 5)/4 = 0.40 < 15.2 <= a. *YM-GLUE8:* (1/4) log(1/z) - log 8 < a. No rate exceeds a.

**(c) Hard-core lattice gas.** The weights vanish, so the model is outside 5d as stated. At large activity, P(all sites of A bad) is about 1/2 for A in one sublattice under the symmetric state: z is close to 1, and (D) fails with small z. YM-GLUE5, Corollary 4.3, gives it directly: z >= delta_0/(1 + K delta_0) with delta_0 = 1 - (1 + lambda)^(-K).

**(d) Dimer model** ({0, a, b}, gamma^0 = (1-2p, p, p), factor M on ab bonds of one direction, p = z^5, M = z^(-8)). G = {left pin != a and right pin != b}, delta = 0. A bad site needs its own exceptional neighbor, and a dimer of weight p^2 M = z^2 makes exactly its two sites bad, so (D) holds with z_D = O(z) (counted, not proved). *5d,* (13): k = 6 e D D_7 z_D < 1 for small z, rate (1/7) log(1/z) - O(1). *YM-GLUE8:* B = {a, b}, rate (1/4) log(1/z) - O(1).
*Truth:* the transfer matrix of a line, 1 gamma^T + (M-1) p e_a e_b^T, has rank 2 with lambda_1 + lambda_2 = 1 and lambda_1 lambda_2 = -(M-1) p^2, about -z^2: the gap is 2 log(1/z). Both theorems apply and are consistent. A single-site heat bath removes a dimer with probability about z^3, so (E) fails while the static hypotheses hold.

**(e) Massless fields.** *Gaussian, d = 3:* gamma_x( . | u) = N(u-bar, sigma^2), sigma^2 = 1/6, and u-bar has standard deviation s = (G(0) - 1/6)^(1/2) = 0.293 (G(0) = 0.2527). A good set of diameter delta confines u-bar to an interval of length (2 pi)^(1/2) sigma delta, so P(G_x) <= (sigma/s) delta = 1.39 delta and z >= 1 - 1.39 delta: the hypotheses fail (in d <= 2, s diverges with the volume).
*U(1):* C4; a good set that is not gauge invariant confines the phase of S to an arc of length O(delta/kappa), of probability O(delta/kappa) under the invariant law. No massless model passes.

## 4. Comparison of 5d at theta = 0 with YM-GLUE8, section 2

Both proofs are correct, and they use the same mechanism: two independent copies are exchanged inside a random cluster that contains S and is determined by exchange-invariant data. In YM-GLUE8 the cluster is a component of Lambda_1 united with the exceptional sites of both copies; in 5d it is a union of open components of the sign model.

- *Hypotheses.* 5d is strictly more general: any graph of bounded degree, many-body clique potentials, good sets and rows that depend on the site, and delta > 0. YM-GLUE8 needs the same pair factors at every site of a bipartite torus and theta = 0 exactly. In return it gives the normal form (2.1), in which only pairs of exceptional values interact, and the polymer gas of exceptional clusters; 5d gives no structure.
- *Thresholds on z* (theta = 0, pair factors):

| Lattice | YM-GLUE8, Cor. 2.5 | 5d, (13) at a = 0 | 5d, (14) | YM-GLUE8 with C9 |
|---|---|---|---|---|
| Z^1 | 2.2 10^(-4) | 2.2 10^(-3) | 3.3 10^(-3) | 1.0 10^(-2) |
| Z^2 | 6.9 10^(-6) | 1.4 10^(-4) | 1.0 10^(-4) | 1.3 10^(-3) |
| Z^4 | 2.2 10^(-7) | 3.4 10^(-6) | 3.2 10^(-7) | 1.6 10^(-4) |
| rate / log(1/z) | 1/4 | 1/7 | 1/7 | 1/2 |

  (D_7 = 14, 112, 2240.) The thresholds agree within a factor of about 20 as written. The loss 1/7 and the factor D_7 in 5d come from the separation of the centers, which YM-GLUE8 does not need because (2.1) confines the interaction to exceptional pairs. For chains, YM-GLUE5, Theorem 4.5, has z < 1/16 and rate 1/3. The truth in tests (b) and (d) is of order log(1/z) with coefficient 1 and 2.
- *Reading.* The two notes are independent confirmations of the positive answer at theta = 0. 5d alone covers small delta > 0 and site-dependent data. Neither reaches theta < 1 at large in dimension above one, where test (a) shows that any threshold z_0(theta) must vanish as theta tends to 1.

## 5. Weakest point of this review

1. It is a paper review by one reader, without machine check. The step I regard as carrying the most weight, C1 (i)-(iii), was verified by tracking which coordinates each operation reads and writes; I did not write the measure-theoretic version for continuous alphabets (versions of conditional densities, measurable choice of representatives of the unordered pairs).
2. The constants of (D) in tests (a) and (d) (z of order e^(-J) to e^(-2J); z_D = O(z)) are counts, not proofs, and the values of D_7 were computed by hand.
3. The spectral steps (5d, section 5; 5e, sections 3 and 5) were accepted as standard and not reconstructed.
4. C9 and the bound of C4 are my own and unreviewed. The literature attribution in 5d was not checked (no source was consulted).
5. I checked only the statements listed; sections 6 of 5d and the scope paragraphs were read, not audited.
