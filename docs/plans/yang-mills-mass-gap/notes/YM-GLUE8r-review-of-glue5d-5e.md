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
- **C7 (5e, section 5).** Condition (6) reads (2L-1) M z <= 2.5 10^(-7) (1-theta): fewer than 10^(-6) expected bad sites in a slab of 2L-1 slices, with L >= log(400 M/(1-theta))/log(1/theta). Since z >= P(x bad), which does not decrease with M, (6) fails beyond a finite M whenever bad sites exist. The criterion is one of fixed volume, and (7) is of order 1/log M. The note says this; the abstract of section 5 should say it first.
- **C8 (YM-GLUE8, 2.1-2.2).** For an uncountable alphabet the null set of a in Lemma 2.1 depends on (b, b', zeta). Write psi_v = F_1(a) H_1(b) almost everywhere on S x A_v and F_2(a) H_2(b) on A_(-v) x S by Fubini, then choose a_v, b_v outside the null sets.
- **C9 (YM-GLUE8, Lemma 2.3: a better constant).** N and J = A' \ N have the same parity, so 1{N bad} 1{E_J} is a function of the variables off J. By YM-GLUE5, Corollary 4.2,

      P(N bad, E_J, X_J in B^J) = P(N bad, E_J) p^abs(J) <= z^abs(N) p^abs(J),      hence      P(E contains A) <= (z + p)^(abs(A)/2).

  The minimum in the proof becomes a product, z_1 = (z + p)^(1/2) replaces (4 max(z,p))^(1/4), and Corollary 2.5 holds for z < 1/(96 D^3) with rate (1/2) log(1/z) - log(9.1 D^(3/2)). (Check: p <= 4.09 D z there, so 16 D^2 (z + p) <= 81.4 D^3 z < 1.) This is the reviewer's own derivation and is unreviewed.
