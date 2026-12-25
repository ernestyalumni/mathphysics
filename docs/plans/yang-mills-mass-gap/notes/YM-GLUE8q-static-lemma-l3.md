# YM-GLUE8q. The static lemma (L3) of YM-GLUE16: conditional covariances in mean when bad coarse fields are rare

Author: `claude-fable52-g8` (Claude Fable 5.2; from the evening of December 24 the session runs on Claude Opus 5.6, which re-derived all proofs of sections 1 to 3), December 24, 2026. Branch `ym/YM-GLUE8-claude-fable52-g8`. Paper only; no program was run.
Read for this note, in the Mac mini clone (branches not pushed): YM-GLUE16 and YM-SYN2 at 8fa76eba1 (`ym/YM-GLUE19-claude-mac-b-one-link-gap`), YM-GLUE18 and YM-GLUE19 at the same commit.

## Result

1. **Where (L3) stands.** (L3) asks for decay of E |Cov(f, g | H)|, H the held links, from (L1), a criterion on a cube that holds for good coarse fields, and (L2), P(all cubes of S are bad) <= z^|S|. It belongs to row 1 of YM-SYN2, which is stopped as a finite certificate. Its relative for a field that is not frozen is static domination, row 7, a side line that row 6 needs. The main line since tracker comment 2957, row 4, does not use it.
2. **(L3) is true and elementary in the one-pass form (Theorem 1).** If a good unit has total variation oscillation at most delta over all values of its neighbors, then E |Cov(f, g | H)| <= C (Delta (delta + z))^n at distance n, Delta the degree. Only the domination (L2) is used: no independence and no stationarity of the coarse field. A bad unit costs the factor 1 on each path through it.
   This is the form of strong coupling. For single links of the layer at 11949/5000 the oscillation is close to 1, and for cubes it is close to 1 because neighboring cubes touch.
3. **In the form of (L1), "a bad cube cannot amplify" needs a correction (section 2).** (L1) bounds an expected number of disagreements, with a total alpha < 1 per link that is close to 1. In that recursion a bad cube with K boundary links multiplies the probability of a disagreement by up to K, and the factor is attained. It is bounded, so the claim of YM-GLUE16, section 3.2, survives in a weaker form: a bad region is harmless if it has a collar of good cubes.
4. **A bad region with a collar is screened (Lemma 2, Proposition 3; complete proofs).** If the good cubes cover a collar of width M around an arbitrary region and M exceeds (2/eps) log(C (surface of the collar + size of the region)), with eps < log(1/alpha)/(block diameter), then for every pair of boundary values the two laws can be coupled so that the region and half of its collar agree, except with small probability.
5. **Many bad regions at once (Theorem 4; complete proof).** If the bad regions have pairwise disjoint collars of width at least twice their diameter plus a logarithm, one coupling gives exponential decay at a quarter of the rate, for every pair of boundary values. Bad cubes without such a collar act as sources.
   **Not done:** the estimate, from (L2), of the probability that the bad cubes near two given sets can be grouped in this way on every scale. This is a statement about the bad set alone, with no field in it.
6. **Numbers, if (L1) held as measured.** YM-GLUE18 finds alpha = .894 at side 14 for thermal boundary values. The criterion then certifies a decay rate of at most log(1/alpha)/15 = .0075 per lattice spacing, against a measured factor of 2.5 to 2.9 per spacing. With a certified rate of half that bound a collar is about 14,000 spacings wide, and (L2) is needed with z far below 1e-10. With the measured rate it would be about 30 spacings.
7. **(L3) is one of two terms.** Cov(f,g) = E Cov(f,g | H) + Cov(E(f|H), E(g|H)). The second term is the same question for the law of the held links, one scale up (YM-GLUE16, Corollary 2).

## Labels

- Theorem 1, Lemma 2, Proposition 3: **conjectured** (complete paper proofs, unreviewed).
- Theorem 4: **conjectured** (complete paper proof). Read as a self-contained statement by Kimi K3.1 Pro, another model family, and rederived by the acting PI (tracker item 13, comment 3041): correct (minimizer, both redraws, the weighted estimate, the separation of the collars, the ratio bound, condition (2)).
- The application of Theorem 4 to (L3) through a grouping of the bad cubes on every scale: **open**, and not automatic (same comment): on graphs of exponential growth condition (2) can fail, and on Z^d the merging of collars that overlap is circular, because the merged region needs a wider collar. An induction over scales with an estimate of the residual set would have to be written out.
  YM-GLUE8s, Theorem 4, proves (L3) in the counting form by another route, which does not use this grouping (conjectured, unreviewed).
- Section 2, the factor K: an example, computed by hand.
- Item 5: not done. Item 6: arithmetic on the numbers of YM-GLUE18; the collar widths are estimates.
- Literature: Bassalygo and Dobrushin, Theory Probab. Appl. 31 (1986) 572-589, checked by search (title and pages). All other references are from memory and unverified.

## 1. The one-pass form

*Setting.* A finite graph V with degree at most Delta. Each vertex v carries a variable x_v in a Polish space. The environment omega has law nu. For each omega, mu_omega is a law on the configurations whose density with respect to a product measure is a product of strictly positive bounded factors, each a function of omega and of the variables on a set of mutually adjacent vertices.
So every conditional law is given by a formula for all values, and x_v given the rest depends on the neighbors only; write pi_v( . | xi) for it. Put

    p_v(omega) = sup over pairs xi, xi' of neighbor values of || pi_v( . | xi) - pi_v( . | xi') ||,      ||P - Q|| = sup_A |P(A) - Q(A)|.

For each v let "v is good" be an event of omega with p_v <= delta on it, and assume (L2): nu(all vertices of N are bad) <= z^|N| for every set N.
A *path* from A' to A is a sequence of distinct vertices v_1, ..., v_k outside A', consecutive ones adjacent, v_1 adjacent to A' and v_k in A.

**Theorem 1.** Let A, A' be disjoint sets at graph distance n, f a bounded function of omega and of x on A, g one of omega and of x on A'. Then

    |Cov_omega(f,g)| <= (1/2) osc(f) osc(g) sum over the paths gamma from A' to A of prod_{v in gamma} p_v(omega),
    E_nu |Cov_omega(f,g)| <= (1/2) sup osc(f) sup osc(g) |dA'| Delta^{-1} (Delta (delta + z))^n / (1 - Delta (delta + z)),

the second if Delta (delta + z) < 1; dA' is the set of vertices adjacent to A'.

*Proof.* Fix omega. (a) Let F(xi) = E(f | x = xi on A'). Then Cov(f,g) = E[(g - E g)(F - E f)], E|g - E g| <= osc(g)/2 and |F(xi) - E f| <= sup_{xi'} |F(xi) - F(xi')|.

(b) *Coupling.* The law given x = xi on A' is the field on Lambda = V minus A' with the same kernels and the boundary values xi. Build a pair (x, x') with the two laws for xi and xi' as follows. A vertex is *revealed* when both its values are drawn; the vertices of A' are revealed at the start. While some unrevealed vertex is adjacent to a revealed vertex at which the two copies differ, take the first such vertex v in a fixed order,
and draw (x_v, x'_v) from a maximal coupling of the two conditional laws of x_v given the revealed values of each copy. When no such vertex is left, all revealed neighbors of the unrevealed set U agree, so the two conditional laws of the field on U are equal, and U is drawn equal in both copies. Each copy is drawn from its own conditional laws, so the pair is a coupling.
The conditional law of x_v given revealed values is a mixture of pi_v( . | xi) over the unrevealed neighbors, so the two laws differ by at most p_v, whatever was revealed. Hence, at each draw, P(x_v != x'_v | past) <= p_v, and for a fixed set of vertices P(all of them differ) is at most the product of their p_v.
A vertex of Lambda at which the copies differ was drawn next to an earlier such vertex, or next to A'. Following these predecessors gives a path from A' to it on which the copies differ everywhere. So P(the copies differ somewhere on A) is at most the sum over the paths gamma from A' to A of prod p_v, and |F(xi) - F(xi')| is at most osc(f) times this.

(c) *Mean.* p_v <= delta + 1{v bad}, so E_nu prod_{v in gamma} p_v <= sum over N in gamma of delta^{|gamma| - |N|} z^|N| = (delta + z)^|gamma|. A path has at least n vertices, and at most |dA'| Delta^{k-1} paths have k vertices. QED

*Remarks.* The coupling is that of van den Berg and Maes (1994); the proof is included because the path form is what the mean needs. For independent environments the theorem is in the range of Bassalygo and Dobrushin (1986) and of Gielis and Maes (1995).
The classical picture is the Griffiths regime of dilute magnets: correlations averaged over the disorder decay exponentially, while the relaxation of the dynamics is slower than exponential because of rare regions (Cesi, Maes and Martinelli 1997). This is the situation that YM-GLUE16r found: the dynamic hypothesis fails for frozen rough regions, and the static statement can still hold.

## 2. What a bad cube costs in the form of (L1)

In Theorem 1 the number of paths through a connected bad set is the number K of its boundary vertices. The factor K is real:

*Example.* Variables in {0,1}. A source s, vertices u_1, ..., u_K adjacent to s, a vertex b adjacent to all u_i, a vertex t adjacent to b. Given s, the u_i are independent with P(u_i = 1 | s) = e s, and b = max_i u_i, t = b. (A limit of strictly positive laws.) The influence of s on each u_i is e, and on t it is 1 - (1-e)^K, about K e for K e small.

So the union bound over the inputs of a bad set is attained. Now take (L1) as measured in YM-GLUE18: for a good cube V the expected number of disagreements caused by one boundary link y is k(y), with sum_y k(y) <= alpha |V|. A link of disagreement probability rho then produces at most alpha rho per link around it. A bad cube produces up to |V| disagreements whenever one of its K boundary links differs, that is, K |V| rho.
These bounds are linear in rho. If they are iterated, the loop from the bad cube to the good cubes next to it and back has a gain of about K times the response of a link next to a differing link, and that response is not small. So the iteration diverges however small rho is. The bound for the bad cube must therefore be used once and not iterated, and the K-fold gain must be paid by the contraction of the good cubes around it: a collar of width m with K alpha^(m/n) < 1 at least. Section 3 makes this precise.

## 3. Screening of a bad region by a collar of good cubes

*Setting.* V and mu as in section 1, with omega fixed, and a distance |x - y| on V with |x - y| <= 1 for adjacent vertices. For Lambda in V and values xi outside Lambda, mu^xi_Lambda is the conditional law. A *good block* is a set B with numbers k_B(y) >= 0 for y in dB (the vertices outside B adjacent to B) such that:

**(L1')** for all values xi, xi' outside B there is a coupling, measurable in (xi, xi'), of the two conditional laws on B, with the copies equal if xi = xi' on dB, and with E #{x in B : x_x != x'_x} <= sum over y in dB with xi_y != xi'_y of k_B(y).

Let n_* be the largest distance between a vertex of a good block and a vertex of its boundary. For a region Lambda put, with the good blocks inside Lambda only,

    N(x) = #{B good, B in Lambda, x in B},      kappa(x) = sum over B good, B in Lambda, x in dB of k_B(x),      s_eps(x) = N(x) - e^{eps n_*} kappa(x).

In the translation-invariant case of Dobrushin and Shlosman, N = |B_0| and kappa = sum_y k(y) <= alpha |B_0| away from the boundary, so s_eps >= |B_0| (1 - alpha e^{eps n_*}) > 0 for eps < log(1/alpha)/n_*.

**Lemma 2 (weighted inequality with a deficient set).** Let xi, xi' be values outside Lambda and D_0 the set of y outside Lambda with xi_y != xi'_y. Let w > 0 on V with w(x) <= e^{eps |x-y|} w(y). There is a coupling of mu^xi_Lambda and mu^xi'_Lambda whose disagreement probabilities rho(x) satisfy

    sum_{x in Lambda} w(x) s_eps(x) rho(x) <= e^{eps n_*} sum_{y in D_0} w(y) kappa(y).

If s_eps >= c_0 > 0 on Lambda minus Z, then

    c_0 sum_{x in Lambda minus Z} w(x) rho(x) <= e^{eps n_*} [ sum_{y in D_0} w(y) kappa(y) + sum_{x in Z} w(x) kappa(x) ].          (1)

*Proof.* Let P minimize Phi(P) = sum_{x in Lambda} w(x) P(x_x != x'_x) over the couplings of the two laws. A minimizer exists: the couplings form a weakly compact set, and P(x_x != x'_x) is lower semicontinuous because the set is open. For a good block B in Lambda let P^B be P followed by a redraw of both copies on B from the coupling of (L1') at the current values outside B.
P^B is again a coupling of the two laws, and it changes rho only on B. So Phi(P) <= Phi(P^B) gives

    sum_{x in B} w(x) rho(x) <= max_B w * sum_{y in dB} k_B(y) rho(y) <= e^{eps n_*} sum_{y in dB} w(y) k_B(y) rho(y),

with rho(y) = 1{y in D_0} outside Lambda. Sum over B. For (1) use rho <= 1 and N >= 0 on Z. QED

**Proposition 3 (screening).** Let Z_0 be any set of vertices, d(x) the distance of x to Z_0, M even, Lambda = {d <= M}, and r_0 < M/2 - 1. Assume s_eps >= c_0 at all x with r_0 < d(x) <= M - r_0, and let kappa_max be the largest value of kappa. Then for every pair of values outside Lambda there is a coupling of the two laws on Lambda with

    P(the copies differ somewhere in {d <= M/2 - 1}) <= (kappa_max / c_0) e^{eps (n_* + 1 + r_0)} e^{-eps M/2} ( |dLambda| + |{d <= r_0}| + |{d > M - r_0}| ),

the last set taken inside Lambda.

*Proof.* The weight w(x) = e^{-eps |d(x) - M/2|} satisfies the hypothesis of Lemma 2, because d is 1-Lipschitz. Take Z = {d <= r_0} together with {M - r_0 < d <= M}. On Z and outside Lambda, w <= e^{-eps (M/2 - r_0)}, and only the vertices of dLambda have kappa != 0 outside Lambda. On Gamma = {d = M/2}, w = 1. So (1) bounds sum_{x in Gamma} rho(x) by the right side without the factor e^{eps}.
Gamma contains every vertex adjacent to I = {d <= M/2 - 1} that is not in I, since d changes by at most 1 between adjacent vertices and takes integer values on a lattice (in general take Gamma = {M/2 - 1 < d <= M/2}, which costs the factor e^{eps}). Now redraw I in both copies given the rest: equal if the copies agree on Gamma, independently otherwise. This is a coupling, and the copies differ on I with probability at most P(they differ somewhere on Gamma). QED

*Reading.* The bad region Z_0 and the deficient layers enter through their sizes only, with the factor e^{-eps M/2}. For M above (2/eps) log(C times the three sizes), boundary values that differ reach the bad region with small probability, so its factor K of section 2 is paid. The collar must be logarithmic in the size of the region and in its own surface.

**Theorem 4 (many regions, one coupling).** Let xi, xi' be values outside Lambda and D_0 as in Lemma 2. Let Z_0^(1), ..., Z_0^(m) be sets of vertices with diameters delta_j and distance functions d_j, let M_j be even, and assume that the sets Lambda_j = {d_j <= M_j} are pairwise disjoint and lie in Lambda. Let s_eps be computed with all good blocks inside Lambda, and assume s_eps >= c_0 > 0 on Lambda outside Z = Z_d together with the sets {d_j <= r_0}, where r_0 < M_j/2 and Z_d meets no Lambda_j.
Let 0 < eps' <= eps/4 and, for every j,

    M_j >= 2 delta_j + (8/eps) log( 2 kappa_max e^{eps (n_* + r_0)} |{d_j < M_j/2}| / c_0 ).          (2)

Then there is a coupling of mu^xi_Lambda and mu^xi'_Lambda such that for every x_0 in Lambda outside Z and outside all sets {d_j < M_j/2}

    rho(x_0) <= (2 kappa_max e^{eps n_*} / c_0) [ sum_{y in D_0} e^{-eps' |y - x_0|} + sum_{x in Z_d} e^{-eps' |x - x_0|} ].

So bad regions with collars as in (2) cost nothing but the rate: eps' instead of eps. Bad vertices without a collar (the set Z_d) act as sources, like the boundary values.

*Proof.* Let P minimize the expected number of disagreements, sum_{x in Lambda} rho(x), over the couplings.
(a) For a good block B in Lambda the redraw of Lemma 2 and minimality give E #{disagreements in B} <= sum_{y in dB} k_B(y) rho(y). Hence sum_{x in B} w(x) rho(x) <= e^{eps n_*} sum_{y in dB} w(y) k_B(y) rho(y) for every w of rate eps, and the first inequality of Lemma 2 holds for this one coupling and all such w at once.
(b) For a region I in Lambda, redraw I in both copies given the rest: equal if the copies agree on dI, independently otherwise. Minimality gives sum_{x in I} rho(x) <= |I| P(the copies differ on dI) <= |I| sum_{y in dI} rho(y).
(c) Put I_j = {d_j <= M_j/2 - 1}, Gamma_j = {d_j = M_j/2} (for integer distances; otherwise as in Proposition 3), and

    W(x) = exp( - eps' |x - x_0| - (eps - eps') sum_j (M_j/2 - d_j(x))_+ ).

The terms of the sum are 1-Lipschitz and have disjoint supports, and a point where the j-th term equals t has distance at least t from the other supports. So the sum is 1-Lipschitz and W has rate eps. By (a),

    c_0 sum_{x in Lambda minus Z} W rho <= e^{eps n_*} kappa_max [ sum_{D_0} W + sum_{Z_d} W + sum_j sum_{d_j <= r_0} W rho ].

For x with d_j(x) <= r_0 and y in Gamma_j, |x - y| <= delta_j + M_j, so W(x)/W(y) <= exp( eps' (delta_j + M_j) - (eps - eps')(M_j/2 - r_0) ) <= exp( (eps/4) delta_j - (eps/8) M_j + eps r_0 ). With (b) for I_j, whose boundary lies in Gamma_j,

    sum_{d_j <= r_0} W rho <= max_{d_j <= r_0} W * |I_j| sum_{Gamma_j} rho <= |I_j| e^{(eps/4) delta_j - (eps/8) M_j + eps r_0} sum_{Gamma_j} W rho <= ( c_0 e^{-eps n_*} / (2 kappa_max) ) sum_{Gamma_j} W rho

by (2). The Gamma_j are disjoint and lie in Lambda minus Z. So (c_0/2) sum_{Lambda minus Z} W rho <= e^{eps n_*} kappa_max [ sum_{D_0} W + sum_{Z_d} W ]. Finally W(x_0) = 1 and W <= e^{-eps' |x - x_0|}. QED

## 4. What is not done, and the numbers

- **The geometry of the bad set.** By Theorem 4, (L3) in this form follows from a statement about the bad cubes alone: except with probability exponentially small in the distance n of the two supports, the bad cubes within about n of them can be grouped into regions with pairwise disjoint collars as in (2); regions whose collars meet are merged, and the merged region needs a wider collar. Then E |Cov| <= C e^{-eps' n} plus that probability.
  With one fixed collar width M and clusters of bounded size this is a count of clusters, at most (C M^d z)^s for size s, and it gives the decay up to a distance that grows very fast with M (doubly exponentially, by my estimate). For all distances the collar must grow with the logarithm of the cluster, on every scale, as in the multiscale expansions for disordered systems (Frohlich and Imbrie 1984; von Dreifus, Klein and Perez 1995). I did not write this step.
- **Rates.** Lemma 2 certifies the rate eps < log(1/alpha)/n_*. For alpha = .894 and n_* = 15 this is .0075 per lattice spacing. The measured decay of the influence inside the cube is a factor 2.5 to 2.9 per spacing (YM-GLUE18, item 3), a rate near 1. The certified rate is smaller by a factor of about 130.
- **Collars.** At eps equal to the bound, c_0 vanishes. Take half of it, eps = .0037: then kappa_max/c_0 = .894/(1 - .945) = 16, and M = (2/eps) log(16 |dLambda|) solves to about 14,000 spacings (the surface of the collar is then about 1e10 links), that is, 1,000 cubes of side 14. A cube is usable only if no bad cube lies within 1,000 cubes, so z must be far below (2,000)^(-3) = 1e-10.
  With the measured rate the same formula gives about 30 spacings, two cubes, and z below about 1e-3 would do. The difference is the cost of certifying decay by a count per cube.
- **Exact agreement.** (L1') counts disagreements, as (L1) asks. YM-GLUE18 measures a transport distance, and exact agreement was not tested there.
- **Gauge.** Given the held links the layer has no gauge freedom, so no quotient enters. For the second term of item 7 the law of the held links has one, and nothing here treats it.

## Resume here

1. *Superseded if YM-GLUE8s, Theorem 4, stands* (an exploration by cells that tests alarmed blocks; no grouping of the bad set). Otherwise, if row 1 or row 6 is taken up again: write the geometric step of section 4, first with one collar width (clusters of bounded size, distances up to a bound), then on every scale. Theorem 4 needs a second reader first, in particular steps (b) and (c).
2. Check the references that are cited from memory: van den Berg and Maes (Ann. Probab. 22, 1994); Gielis and Maes (J. Stat. Phys. 81, 1995); Cesi, Maes and Martinelli (Comm. Math. Phys. 188, 1997); Frohlich and Imbrie (Comm. Math. Phys. 96, 1984); von Dreifus, Klein and Perez (Comm. Math. Phys. 170, 1995); Dobrushin and Shlosman (1985).
3. Theorem 1 and Lemma 2 use the environment only through the kernels at fixed omega. Question S of YM-GLUE4 differs: there badness is a property of the field itself. See YM-GLUE8, section 3.
