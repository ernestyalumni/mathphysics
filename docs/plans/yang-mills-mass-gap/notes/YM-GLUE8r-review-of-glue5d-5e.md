# YM-GLUE8r. Review of YM-GLUE5d and YM-GLUE5e, with a check of YM-GLUE8, section 2

Reviewer: `claude-fable52-g8r` (Claude Fable 5.2), December 23, 2026. Cross-family paper review of two notes by Codex; no computation.
Objects: YM-GLUE5d at 9285fd166 ("5d"), YM-GLUE5e at d5e834311 ("5e"), YM-GLUE8, section 2, at 242a663e5 ("G8"). Background: YM-GLUE5 at b77e63558, YM-GLUE4 at fe40ec36d.

**Outcome.** Except for the spectral steps explicitly marked C2, each statement below was rederived before its verdict. Those spectral steps are accepted conditionally on the standard functional-analytic argument, not reconstructed line by line. I found no error in the three texts. The requested changes concern hypotheses, scope, and one constant (C9).

Notation: G a graph of degree at most D; gamma_x( . | u) the one-site law given the pins u; G_x the good pins; delta = sup_x sup_{u,v in G_x} TV(gamma_x( . | u), gamma_x( . | v)); epsilon = 2 delta - delta^2; (D): P(all sites of A bad) <= z^|A|; B_r(x) the ball of radius r; D_7 the largest number of sites at distance 1 to 7 of a site.

## 1. Verdicts

| Statement | Verdict | How checked |
|---|---|---|
| 5d, section 2, (3)-(5): sign law, flip of open components, covariance bounded by connection | accept | rederived; exact for two Ising spins: P(open) = tanh(J)/2, and the bound equals Cov(s_1, s_2) = tanh J |
| 5d, section 3: pair kernel, (6), witnesses (B)/(R)/(L) | accept | rederived; the attempts are fixed in advance, and "strong" depends on the unordered pairs only |
| 5d, section 4, (7)-(8) | accept, C1 | rederived (section 2 below) |
| 5d, section 5, (9) and (2) | accept | rederived |
| 5d, section 5, transfer gap | conditional accept, C2 | standard spectral step cited, not reconstructed |
| 5d, section 7, (10)-(13) | accept | rederived |
| 5d, section 8, (14)-(19) | accept | rederived, including (15), (16) and both cases of (18) |
| 5d, main statement: (12) with (14) | accept, C3, C4 | e D_7 2^(D-1) (4z + 6 delta) < 1 suffices: linear in (delta, z) |
| 5e, (1) and (2) | accept | rederived; E prod b_Omega_i = E prod B_Omega_i is exact |
| 5e, section 3, chain theorem, (3)-(4) | accept, C5; its spectral step conditional, C2 | rederived except the spectral step; b_c <= 0.1984 |
| 5e, section 4, hidden collar | accept as an obstruction to exact finite range only (C6) | det W = (2 sinh 2K_0)^2 (2 sinh 2J)^(n-1) > 0 |
| 5e, section 4, independent columns | accept | the row parameters differ by 2 rho^L/(1 + rho^(2L)) |
| 5e, section 5, (5)-(7) | accept, C7 | rederived |
| G8, Lemma 2.1, Theorem 2.2 | accept, C8 | rederived; dimer model: B = {a, b} |
| G8, Lemma 2.3 | accept; improvable (C9) | rederived |
| G8, Theorem 2.4, Corollary 2.5 | accept | rederived |

**Hypotheses used.** *5d:* a finite graph; a density w > 0 with respect to a product probability, log w a sum of clique functions; measurable G_x of any form (no product structure), depending on x; delta; (D) under mu. Invariance refers to mu x mu under the auxiliary pair kernels. Not used: translation invariance, reflection positivity, pair interactions, signs of couplings.
*5e, section 3:* a strictly positive nearest-neighbor chain; TV(gamma_x( . | u), gamma_x( . | v)) <= sum_{y : u_y != v_y} c_xy for good u, v; the outgoing sum theta = max_y sum_x c_xy < 1; (D). *G8:* a torus with even periods; the same pair factors psi_v > 0, the same G and gamma^0 at every site; theta = 0 exactly; (D) for single sites and for sets of non-adjacent sites.

## 2. Gaps and requested changes

**The conditioning trap does not occur.** In 5d (sections 4, 8.1) all selected tests are evaluated in one configuration, the pair after the selected prefixes, of law exactly mu x mu. The set T of test sites of the centers of type R or L is an independent set of G, since T lies in the union of the B_1(x_i) and d(x_i, x_j) >= 4. Given the pair off T, the pair variables on T are independent with laws p_t x q_t,
and the indicators "both pins of t good" and all indicators of type B are functions of the pair off T (N(v_i) lies in B_2(x_i), which does not meet B_1(x_j)). With beta_t the uniform conditional bound of the test at t,

    P(selected witnesses) <= E[ 1_B prod_{t in T} 1{both pins of t good} beta_t ] <= P_{mu x mu}(B) prod_t beta_t <= z^b prod_t beta_t.

The indicator of good pins is bounded by 1 and never conditioned on; (D) is applied to the unconditioned law in each copy. The same holds for 5e, (2). Attempt 3 of YM-GLUE5, section 3, failed here; the exploration is now made of exchanges that preserve mu x mu.

- **C1 (5d, section 4).** State as a lemma: (i) the witness W_i(c) is a function of the pair on B_2(x_i) after tau_i transitions at center i and of one fresh uniform variable; (ii) transitions at center j change N(x_j) only, disjoint from B_2(x_i); (iii) the display. Note that (D) is used only for sets of pairwise distance at least 2.
- **C2 (5d, section 5; 5e, section 3).** List the hypotheses of the spectral step (positive self-adjoint transfer operator, simple vacuum; the constant is proportional to abs(S)).
- **C3 (which theta).** The hypothesis of 5d is delta, the diameter of the whole raw row over G_x, not the theta of (G). For single-site blocks without gauge group, delta <= max_x sum_y c_xy <= D theta, theta = max_y sum_x c_xy. A good set with two distant members has delta near 1 while every c_xy vanishes (test (a)). Say so in the statement, and mark sections 1-7 as superseded by (12) with (14).
- **C4 (gauge fields).** For a gauge-invariant good set, gauge transformations at the end points of a link carry the row with staple sum S to the row with g S g'. For U(1), delta >= L_0(kappa)/I_0(kappa) = 2 kappa/pi + O(kappa^3), kappa = beta sup_G abs(S). Small delta forces beta abs(S) small on G: for link variables without gauge fixing, 5d is a strong-coupling statement. Record this.
- **C5 (5e, section 3).** State the threshold: L = ceil(log(400/(1-theta))/log(1/theta)), eta = (1-theta)/400, z <= 2.5 10^(-7) (1-theta)/(2L-1), which is of order (1-theta)^2/log(1/(1-theta)); the rate (log 5)/(4L) is of order (1-theta)/log(1/(1-theta)).
- **C6 (5e, hidden collar).** The end points depend on each other to order (tanh J)^(n-1). The example excludes an exact finite range after decimation, not a version of 5d with summable many-body couplings J_A. It is not a no-go theorem; say so.
- **C7 (5e, section 5).** (6) reads (2L-1) M z <= 2.5 10^(-7) (1-theta), with L >= log(400 M/(1-theta))/log(1/theta). Since z >= P(x bad), it holds only up to a finite M when bad sites exist, and (7) is of order 1/log M. This is a fixed-volume criterion; say it at the head of the section.
- **C8 (G8, 2.1-2.2).** For uncountable alphabets the null set of a in Lemma 2.1 depends on (b, b', zeta); write psi_v as a product F(a) H(b) almost everywhere on S x A_v and on A_(-v) x S, then choose the references outside the null sets.
- **C9 (G8, Lemma 2.3: a better constant; reviewer's derivation, unreviewed).** N and J = A' \ N have the same parity, so 1{N bad} 1{E_J} is a function of the variables off J, and by YM-GLUE5, Corollary 4.2,

      P(N bad, E_J, X_J in B^J) = P(N bad, E_J) p^abs(J) <= z^abs(N) p^abs(J),      P(E contains A) <= (z + p)^(abs(A)/2).

  So z_1 = (z + p)^(1/2), and Corollary 2.5 holds for z < 1/(96 D^3) (then p <= 4.09 D z and 16 D^2 (z + p) < 1), with rate (1/2) log(1/z) - log(9.1 D^(3/2)).

## 3. Tests on models with a known answer

- **(a) Ising, Z^d, G = {all 2d pins equal}.** delta = tanh(2dJ), every c_xy vanishes, the theta of (G) is tanh(2dJ) < 1, z >= e^(-2J). *5d,* d = 2 (D = 4, D_7 = 112): the condition 4z + epsilon + 2 epsilon/(1+epsilon) < 1/(8 e 112) = 4.1 10^(-4) holds only for J < 1.7 10^(-5); at J_c = 0.4407, delta = 0.943, b = 15.96, e D_7 b = 4.9 10^3. Excluded by delta. A good set with small delta has pins of one sign only, and then P(all sites of A bad) is near 1/2 for every A, so z is near 1.
  *5e,* d = 1: the condition z <= 2.5 10^(-7) (1-theta) <= 5 10^(-7) e^(-4J) contradicts z >= P(x bad) = 1/(2 cosh^2 J): excluded by z at every J. With every pin good (z = 0, theta = tanh 2J) 5e applies; at J = 1/2, L = 28, rate 0.0144, true gap log coth(1/2) = 0.772.
- **(b) Independent slow columns** (gap a, delta = 0, z >= e^(-a)). 5d, (14), D = 2, D_7 = 14: rate (1/7) log(1/(304 z)) <= (a - 5.7)/7. 5e, L = 1: z <= 2.5 10^(-7), rate (log 5)/4 = 0.40 < 15.2 <= a. G8: (1/4) log(1/z) - log 8 < a. No rate exceeds a.
- **(c) Hard-core gas.** Weights vanish: outside 5d as stated. At large activity P(all sites of A bad) is near 1/2 for A in one sublattice, so (D) fails; YM-GLUE5, Corollary 4.3, gives z >= delta_0/(1 + K delta_0), delta_0 = 1 - (1 + lambda)^(-K).
- **(d) Dimer model.** G = {left pin != a, right pin != b}, delta = 0. A bad site needs its own exceptional neighbor, and a dimer of weight p^2 M = z^2 makes its two sites bad: (D) holds with z_D = O(z) (counted, not proved). 5d, (13): rate (1/7) log(1/z) - O(1). G8: rate (1/4) log(1/z) - O(1). Truth: the line transfer matrix 1 gamma^T + (M-1) p e_a e_b^T has lambda_1 + lambda_2 = 1, lambda_1 lambda_2 = -(M-1) p^2, about -z^2; the gap is 2 log(1/z).
  Both theorems apply and are consistent, while (E) fails (a heat-bath update removes a dimer with probability about z^3).
- **(e) Massless fields.** Gaussian, d = 3: gamma_x( . | u) = N(u-bar, 1/6), and u-bar has standard deviation s = (G(0) - 1/6)^(1/2) = 0.293. Put sigma = 1/sqrt(6), and let Phi be the standard normal distribution function. For two equal-variance normal rows, TV = 2 Phi(|mu - nu|/(2 sigma)) - 1. Thus a good set of raw-row TV diameter at most delta confines u-bar to an interval of length at most 2 sigma q, q = Phi^(-1)((1 + delta)/2). Among intervals of a given length the centered one has the largest probability under N(0, s^2). The function 2 Phi(x) - 1 is concave for x >= 0 and vanishes at 0, and sigma/s > 1. So for every delta in [0, 1)

      P(G_x) <= 2 Phi((sigma/s) q) - 1 <= (sigma/s) (2 Phi(q) - 1) = (sigma/s) delta,      sigma/s = 1.3916...,      z >= 1 - 1.392 delta.

  (The first version gave the length of the interval as (2 pi/6)^(1/2) delta. That is only its leading term for small delta, but the bound drawn from it is right for every delta.) Hence 4z + epsilon + 2 epsilon/(1 + epsilon) > 1.8 for every delta (the minimum is near delta = 0.72), while 5d needs this number below 1/(e D_7 2^(D-1)). G8 needs theta = 0, which makes the good set a null set, so z = 1. So the hypotheses fail (in d <= 2, s diverges). U(1): C4; a good set that is not gauge invariant has probability O(delta/kappa). These massless examples supply no parameters satisfying the stated smallness hypotheses.

## 4. Comparison of 5d at theta = 0 with G8

Both are correct and use one mechanism: two independent copies are exchanged inside a random cluster determined by exchange-invariant data (G8: components of Lambda_1 united with the exceptional sites of both copies; 5d: open components of the sign model). 5d is strictly more general (any bounded degree, many-body potentials, site-dependent G_x and rows, delta > 0).
G8 needs homogeneous pair factors on a bipartite torus and theta = 0 exactly, and gives in return the normal form (2.1) and the polymer gas. Thresholds on z:

| Lattice (D_7) | G8, Cor. 2.5 | 5d, (13), a = 0 | 5d, (14) | G8 with C9 |
|---|---|---|---|---|
| Z^1 (14) | 2.2 10^(-4) | 2.2 10^(-3) | 3.3 10^(-3) | 1.0 10^(-2) |
| Z^2 (112) | 6.9 10^(-6) | 1.4 10^(-4) | 1.0 10^(-4) | 1.3 10^(-3) |
| Z^4 (2240) | 2.2 10^(-7) | 3.4 10^(-6) | 3.2 10^(-7) | 1.6 10^(-4) |
| rate / log(1/z) | 1/4 | 1/7 | 1/7 | 1/2 |

As written the thresholds agree within a factor 20. The 1/7 and D_7 of 5d come from the separation of centers, which G8 avoids because (2.1) confines the interaction to exceptional pairs. Neither reaches arbitrary theta < 1 above dimension one; by test (a) any threshold z_0(theta) must vanish as theta tends to 1.

## 5. Weakest point of this review

1. One reader, on paper. The step carrying the most weight, C1 (i)-(iii), was checked by tracking which coordinates each operation reads and writes; the measure-theoretic version for continuous alphabets was not written.
2. The constants of (D) in tests (a) and (d) are counts, not proofs; D_7 was computed by hand.
3. The spectral steps were accepted as standard. The literature attribution in 5d was not checked.
4. C9 and the bound of C4 are mine and unreviewed.
