# YM-GLUE4. Averaged gluing: a one-box criterion in which bad exteriors are redrawn

> **Rewritten on December 23, 2026** by `claude-pi-20261216` after two Codex readings and YM-GLUE5, section 1. The first version had gaps in the proofs of Theorems 1 and 2.
> Theorem 1 is now deduced from the transport criterion of YM-GLUE6 (Codex); the cost, the box and the cone are defined as YM-GLUE5 asks; Theorem 2 has a coupling that keeps the second copy as a true run of the dynamics. Remark (i) after Theorem 1 (R_(T+T') <= R_T R_(T')) and what depended on it are removed.
> Sections 4 to 7 are changed only where they used these points. No bound R_T < 1, and neither (G) nor (E), is known for SU(2) outside strong coupling.

Author: `claude-opus56-g4` (Claude Opus 5.6), December 22, 2026. Packet YM-GLUE4, branch `ym/YM-GLUE4-claude-opus56-g4` from ffe1b2f7d.
SU(2) Wilson action on Z^4; the proofs use a compact gauge group, a finite-range action and, for the spectral step, a positive transfer matrix.

## Result

1. **Theorem 1 (one box, redrawn exteriors).** Run T rounds of a block heat bath from two configurations that differ at one link. Let R_T be the largest expected number of links, modulo gauge, at which
   they still differ, over all starting configurations of one box of side about 4rT (r is the range of a round). **If R_T < 1 for one T, the transfer matrix has a gap at least log(1/R_T)/(rT),
   uniformly in the volume.** Bad exteriors are allowed at the start. They count only with the probability that they survive T rounds.
2. **Theorem 2 (good pins and escape).** R_T tends to 0 exponentially if (G) the influence sum between *good* pins of one block is theta, (E) from *every* start the pins of a block are bad after S steps
   with probability at most tau, and theta + 2 tau q w < 1, with explicit geometric constants q and w.
3. **Which probability (Proposition 3).** The probability of a bad exterior under the stationary law is not enough, however small: a model with good pins of probability 1 - delta and zero influence between good pins can have any gap a > 0.
   The probability must be conditional and uniform in the surroundings some steps earlier. YM-GLUE2 does not exclude this: its exclusions concern one update with frozen exteriors.
4. **The pinned comparison is not needed and does not follow (Proposition 5).** Theorem 1 gives the gap directly. Model D satisfies Theorem 2, but its worst-case one-box sum is at least 4 for every
   cube, and at a pin of positive probability ||K_s|| -> 1 as the volume grows, for every stride s. So no criterion of this kind can give "K_s <= q for every early pin".
5. **Tests (section 6).** Every gapless model fails, as it must: massless Gaussian and Maxwell fields, U(1) at weak coupling, ordered slabs. The massive Gaussian field and chain A pass. Chain B fails with the plain distance and passes with a weighted one.
   Chain C has a gap and fails: the criterion is sufficient, not necessary.

**Not proved: that R_T < 1, or (G) and (E), hold for SU(2) at any coupling outside strong coupling.** That is now the whole question. The seed and the gap remain open, and nothing here concerns the continuum limit.

## Labels

| Statement | Label |
|---|---|
| Theorems 1, 2 | **conjectured** (complete paper proofs). The repaired arguments were accepted by Codex and by Claude (YM-GLUE5, section 1; YM-GLUE6s). Kimi K3.1 Pro refereed the gauge reset of Theorem 2 as a separate lemma and found it correct. The rest of the present wording has had no second reader |
| Propositions 3, 4, 5 | **conjectured** (complete paper proofs, no independent review) |
| Chain B, weighted form (section 6) | **conjectured** (paper proof at fixed mesh) |
| Chain C fails | sketch, for blocks of fixed physical length in the continuum chain |
| Model D at D = 1, L <= 6 | computed, double precision, one program, registered at 1cf7ac794; all four predictions held |
| Masslessness of U(1) at weak coupling | source-claims (Guth 1980; Frohlich and Spencer 1982; search extracts only) |
| Order of slabs | as in YM-GLUE1, Theorem 2 and section 7 |
| Section 7 | assessment, no proof |

**Earlier work.** The idea of Theorem 1 is classical. Dobrushin and Shlosman (1985) gave the constructive one-box condition. Maes and Shlosman, Comm. Math. Phys. 135 (1991) 233, estimate the dependence on the initial condition over
finite space-time volumes, and by their abstract this can succeed where the static condition fails. Close relatives are Aizenman and Holley (1987), Martinelli and Olivieri (1994), path coupling (Bubley and Dyer 1997), Dyer, Sinclair, Vigoda and Weitz (2004), and
disagreement percolation (van den Berg and Maes 1994). The weights in section 6 follow Harris, in the form of Hairer and Mattingly. Apart from search extracts these are cited from memory. Added here: the distance modulo gauge, the good-pin form and model D. The passage to the transfer matrix through disjoint sets of seeds is Codex's (YM-GLUE6). I claim no priority. The rare-mode model of Proposition 3 is that of YM-R552rareq, section 3.

## 1. Setting

*Schedule.* W_1, ..., W_q are finite sets of links and l_0 is a period, such that for each k the translates W_k + l_0 x are disjoint and no plaquette meets two of them, and every link lies in some translate. **Step k** resamples all translates of W_k,
each from its conditional Wilson law gamma_W( . | z), z the pins on dW (the links outside W that share a plaquette with W). A **round** P is the steps 1, ..., q. The steps continue periodically. Three facts:

- P preserves the Wilson law m. A law G m, with G a function of a set S_0 of links, is preserved by all blocks that do not meet S_0.
- P is gauge covariant: if U has the law P(U_0, .), then gU has the law P(gU_0, .).
- If two copies differ on a set Delta and blocks with equal pins get equal outcomes, then after step k they differ at most within distance 1 + diam W_k of Delta. Put r = sum_k (1 + diam W_k) (maximum norm).

*History and cone.* Write R = rT and h_j = 1 + diam of the blocks of step j, R_j = h_1 + ... + h_j. Links are located by their initial sites. The history of T rounds is the list of all outcomes. The **cone** of a link l is structural, that is, fixed by the schedule: start with D_0 = {l}; a block update belongs to the cone if its pins meet the
reachable set D_{j-1}; D_j consists of the outputs of the cone blocks of step j and of the links of D_{j-1} that are not updated. So D_j lies within R_j of l. The updates outside the cone do not depend on those inside. Their outcomes, the **common part**, have a law that does not depend on the starting value at l.

Let F_l be the links within R of l, V(F_l) their end points, and F_l^+ the links that touch V(F_l). All of F_l^+ lies within R + 1 of l. The backward ancestors of the cone blocks and of the links of F_l^+, with their whole blocks and pins, lie within 2R + 1 of l and have end points within 2R + 2. Call this box Q_l. It embeds in every torus with periods at least 4R + 8.

**Definition.** U^{l,u} is U with the value u at l. For configurations Y, Y' that agree off F_l let

    delta(Y,Y') = inf_g #{e in F_l^+ : Y_e != (gY')_e},   g over gauge transformations supported on V(F_l),

    R_T = max_l sup_{U,u} inf_pi E_pi delta(Y_T, Y'_T),

pi over the couplings of the two T-round histories, from U and from U^{l,u}, that have the same common part. The cost counts the collar F_l^+, so a mismatch that g creates next to F_l is charged.

R_T is a number attached to the one box Q_l. The exterior of the cone is not frozen: it is redrawn and enters through its law. T = 1 with a frozen exterior is the condition of Dobrushin-Shlosman type in YM-GLUE1.

## 2. Theorem 1

**Theorem 1.** Let R_T < 1 for some T. On all tori whose periods are multiples of l_0 and at least 4rT + 8, the transfer matrix in any lattice direction, on gauge-invariant functions, has a gap at least log(1/R_T)/(rT), uniformly in the volume. For R_T = 0 the transfer matrix vanishes off the vacuum.

*Proof.* Let Q be T rounds on the torus, d(U,V) = inf_g #{e : U_e != (gV)_e} with g over all gauge transformations, W_d its transport cost, and

    rho = sup W_d(Q(U,.), Q(U^{l,u},.)),   over U, l, u.

*Step 1: rho <= R_T.* The cone blocks and the cost delta read finitely many common variables B, all in Q_l. The common part C is autonomous, and its restriction to Q_l has the same law on the torus as in the box. Given C, the law of the cone histories depends on C only through B. So a coupling of the box is extended by drawing C on the torus and the two cone histories
from the box coupling conditioned on B. Its cost is unchanged. Off F_l the two results agree and g acts trivially off F_l^+, so delta is an upper bound of d. (All spaces are compact and metrizable and the kernels are continuous; conditional laws and nearly optimal couplings can be chosen measurably.)

*Step 2: contraction.* Q is covariant and d(U,gV) = d(U,V). Take g that is optimal for (U,V) and change U into gV one link at a time. The triangle inequality for W_d gives W_d(Q^j(U,.), Q^j(V,.)) <= rho^j d(U,V) for all U, V.

*Step 3: local functions.* Let f be bounded, gauge invariant and a function of the links of a set S. Q^j f depends only on the start in the set A_j(S) of links within jR of S. Given U and V, let V' be V on A_j(S) and U elsewhere, so Q^j f(V') = Q^j f(V) and d(U,V') <= |A_j(S)|. If f differs at two configurations their distance is at least one. Hence

    osc(Q^j f) <= osc(f) |A_j(S)| rho^j.

*Step 4: covariance.* Realize each block draw as a function of its pins and an independent seed. If S and S' are more than 2jR apart on both arcs of every direction, then for a given start f and g, evaluated after j applications of Q, depend on disjoint sets of seeds. So Q^j(fg) = Q^j f Q^j g. Since m is invariant under Q for f, g and fg,

    |Cov_m(f,g)| = |Cov_m(Q^j f, Q^j g)| <= (1/4) osc(f) osc(g) |A_j(S)| |A_j(S')| rho^{2j}.

*Step 5: spectrum.* Let f be a function of slice 0 and g its translate by t, with a time period of at least 2t and j = floor((t-1)/(2R)). At fixed spatial torus let the time period tend to infinity. The connected correlation in the vacuum is then at most C_f (1 + t)^c rho^{t/R}, with C_f and c depending on the spatial volume.
The transfer matrix is positive with a simple vacuum, and bounded gauge-invariant functions times the vacuum are dense. So its normalized spectrum off the vacuum lies in [0, rho^{1/R}], and rho^{1/R} does not depend on the volume. QED

Steps 2 to 5 are YM-GLUE6. No slice is frozen and no law is reweighted, in contrast to the first version.

**Remarks.** (i) *Several scales.* rho is submultiplicative in the number of rounds, rho_{T+T'} <= rho_T rho_{T'}, by step 2. For R_T this is not known: the gauge transformation that is optimal at the end can create differences outside a smaller cone.
(ii) *What is assumed.* If some coupling with common part satisfies P(link f differs after T rounds) <= C e^{-cT}, uniformly in the start, then R_T <= C |F_l^+| e^{-cT} -> 0. So uniform local forgetting of the start at an exponential rate implies R_T < 1 for some T. This forgetting is in general more than a transfer gap (chain C).
(iii) *Locality.* The conclusion includes functions of winding loops. So R_T >= 1 whenever a slab with an ordered Polyakov loop has a period that is a multiple of l_0 and at least 4rT + 8. The box must exceed 1/T_c, as in YM-GLUE1, and T must grow as beta grows.
(iv) The indicator may be replaced by a bounded distance rho on the group, with cost E sum rho / rho(U_l,u) and Lipschitz test functions.

## 3. Theorem 2: good pins and escape

For each block W let the good set be a gauge-invariant set of pin configurations on dW, translation covariant under l_0. A *coupling modulo gauge* of two pinned laws may apply to the second copy a gauge transformation supported at sites all of whose links lie in W.

**(G)** For any two good pins z, z' of W there is a coupling modulo gauge with E #{f in W : Y_f != Y'_f} <= sum over the links l with z_l != z'_l of c_W(l). Equal pins give equal outcomes. Put

    theta = max_l sum over the blocks W of one round with l in dW of c_W(l).

*Gauge-related pins.* (G) also covers z' = gz with g = -1 on part of the surroundings of W. The two laws then differ only by a sheet of links with flipped sign that crosses W. The bound forces a coupling that loses this sheet inside W, up to a number of links
proportional to the pins it meets. That requires Wilson lines across W to have small expectation. So theta < 1 contains an area-law statement at the block size, and it is not a perturbative statement. It is not empty: at small beta it follows from the one-link Dobrushin bound. Theorem 1 does not need it, since R_T uses starts that differ at one link and
counts modulo gauge.

**(E)** For every starting configuration and every block W, the dynamics run for the S steps before an update of W makes the pins of W bad with probability at most tau.

Let v = S max_k(1 + diam W_k) + 1, and let w be the largest value over a link e and a step k of the sum of |W| over the translates W of W_k within distance v of e.

**Theorem 2.** If theta + 2 tau q w < 1, then R_T <= C x^{qT} for every x < 1 with x^{-q} theta + 2 tau q w x^{-(S+q)} < 1. Hence the conclusion of Theorem 1 holds, with gap at least q log(1/x)/r.

*Proof.* The coupling is built step by step and does not anticipate. Three configurations are kept: the first run Y, a second run Y'' of the same dynamics from U^{l,u}, and the representative Y' = gY'' with an accumulated gauge transformation g. The rule for g is that it differs from the identity only at sites all of whose links lie in the reachable set D_j.

*Cone blocks.* At a cone block W draw a pair for the pins of Y and Y': as in (G) if both pins are good, equal if the pins agree, arbitrarily otherwise. In the case of (G) the second outcome carries a gauge transformation h supported at sites all of whose links lie in W; g becomes hg. Undoing the accumulated gauge gives the outcome of Y''.
By covariance its law, given the whole past, is the heat-bath law at the pins of Y''. So Y'' is a true run of the dynamics, and since good sets are gauge invariant, (E) applies to it given the past.

*Common blocks.* Let W be a block whose pins do not meet D_{j-1}. The pins of Y and Y'' agree: Y and Y' agree off D_{j-1}, and g is the identity at the end points of every pin, since a pin at a site with g not the identity would lie in D_{j-1}. Let g differ from the identity at an end point x of a link of W. All links at x lie in D_{j-1}, and at least one of them is in W. If one were outside W, then, since any two links at x are connected through links at x that share plaquettes, some link at x outside W would share a plaquette with a link of W. It would be a pin of W in D_{j-1}, a contradiction.
So all links at x lie in W. Draw the outcome of W equal for Y and Y'' and reset g to the identity at these sites. No link outside W changes. The common part therefore agrees exactly in Y and Y'', and the rule for g persists.

At the end Y and Y'' form an admissible coupling, and the number of links at which Y and Y' differ bounds delta. The links at which they differ always lie in D_j.

*Count.* Let C_j be the expected number of links that are updated at step j and at which Y and Y' differ afterwards, and C_0 = 1. A link that differs just before step j was created at its last update i, or is the initial one, and j - i <= q. Until it is overwritten it is a pin of the blocks of at most one round, so its
expected number of children through good pins is at most theta. If W has a bad pin configuration in one of the copies and a differing pin, it contributes at most |W|. In that case some link within distance v of W differed S steps earlier. Condition on that time. By (E)
the expected total contribution of bad pins at step j is at most 2 tau w m_{j-1-S}, with m_i the expected number of differing links after step i, and m_i <= sum_{i-q < i' <= i} C_{i'}. For the finitely many steps j <= S use the bound by the size of the cone. Therefore

    sum_{j<=J} x^{-j} C_j <= C' + [ x^{-q} theta + 2 tau q w x^{-(S+q)} ] sum_{j<=J} x^{-j} C_j ,

with C' independent of J. The bracket is below 1, so C_j <= C'' x^j and m_{qT} <= C x^{qT}. This bounds R_T. Theorem 1 with T -> infinity gives the rate. QED

With every pin good (tau = 0) this is a worst-case criterion. The bad pins cost 2 tau q w in place of a supremum.

## 4. Under which law must a bad exterior be rare?

**Proposition 3 (stationary probability is not enough).** For every box V, every delta > 0 and every a > 0 there is a reflection-positive nearest-neighbor field with these properties: the pins of V are good with probability at least 1 - delta, any two good pins have zero mutual influence (theta = 0), and the transfer gap is a.

*Proof.* At each spatial site run an independent stationary two-state chain in time with law Bernoulli(p) and transition e^{-a} 1{x=y} + (1 - e^{-a}) pi(y). Good means that all pins are 0. Then P(bad) <= p |dV| <= delta for small p. There is one good pin configuration, so the influence is zero.
The one-step operator has the positive eigenvalues 1 and e^{-a} at each site. QED

Hence no theorem "good exteriors contract, and bad ones have stationary probability at most delta" can give a gap bound that depends on V, delta and the contraction only. In the model (E) fails: a column that starts at 1 is still 1 after S steps with probability at least e^{-C S a}.

| Candidate | What is uniform in the exterior | Verdict |
|---|---|---|
| Stationary probability of bad pins | nothing | excluded (Proposition 3) |
| Conditional escape, as (E2) of R552rare | probability of bad pins after S steps, from every start | works with (G): Theorem 2. Not covered by YM-GLUE2, which freezes the exterior during one update |
| Dominated percolation of bad boxes, in space and update time | the same; (E) is the domination | the same theorem |
| Dominated percolation in space only (chessboard bound on the static law) | domination by a product law | Question S in section 8: yes in some cases, open in general |
| Bootstrap from one scale to a multiple | rho_T | holds for rho_T, not known for R_T: remark (i) |

For the single link (G) is not available at 2.3898: by YM-GLUE2 the row sum averaged over typical pins is 3.139 (numerical), so no good set of large probability gives theta < 1 in that metric. YM-GLUE1 finds a lower estimate 1.33 at flat pins for the box of six sites, in the geodesic metric. So (G) needs larger blocks or several rounds.

## 5. Model D: averaged, but neither worst-case nor pinned

Sites (x,t) in (Z/L)^D x Z, spins s = +-1 and colors c in {0,1}. The weight is the product of

- p^c (1-p)^(1-c) at each site;
- exp( J s_{x,t} s_{x,t+1} (1-c_{x,t})(1-c_{x,t+1}) ) on time bonds;
- exp( K (s_{x,t'} s_{y,t'} - 1) c_{x,t} c_{y,t} ) for spatial neighbors x, y and t' = t +- 1, with 0 < K <= infinity.

Two neighboring colored sites thus lock the spins of the same two columns one step earlier and later. The one-step kernel T is symmetric, so T^2 is a positive transfer matrix. All bounds below are uniform in K. K = infinity is the limit of finite K at fixed volume.

**Lemma.** For every value of the other variables, P(c_{x,t} = 1 | rest) <= tau_0 := p e^{2J}/(1-p). *Proof.* Color 1 multiplies the weight by p/(1-p) and factors at most 1, and it removes a factor that is at least e^{-2J}. QED

**Proposition 5.** (i) Take single-site blocks in q = 2^{D+1} classes (parities of the coordinates), pins of (x,t) good if c_{x,t-1} = c_{x,t+1} = 0, and S = q. Then Theorem 2 applies with

    theta = 2 tanh J + (6D+2) tau_0,     tau = 2 tau_0,

so for tanh J < 1/2 and p < p_0(J,D) the gap is bounded below uniformly in L and K. (ii) For K = infinity and D >= 2 the worst-case sum R_V = |V|^{-1} sum_l W_V(l) of the cube V with n sites per side is at least 2D n^{D-2} >= 4, for every n.
(iii) Let K = infinity, 0 < tanh J < 1/2, p < p_0, and b = (s = +, c = 1 on the whole slice 0). For the law pinned at X_0 = b, for every t > s >= 1, ||K_s|| -> 1 as L -> infinity, K_s between the slices t-s and t.

*Proof.* (i) At good pins no lock acts on s_{x,t}. The conditional law is a (s uniform, c = 1) + (1-a)(nu_h, c = 0), with a <= tau_0, h = s_{x,t-1} + s_{x,t+1} and nu_h proportional to exp(J h s). Changing one of the two time neighbors changes nu_h by at most tanh(2J)/2 <= tanh J in total variation.
Any other change acts through a only. So c_W(l) = tau_0 + tanh J 1{l a time neighbor}, and a site has 6D+2 neighbors. After q steps every color has been redrawn, so the lemma gives (E).

(ii) Let V = [1,n]^{D+1}, l = (y,1) with y a spatial neighbor outside the base [1,n]^D. Let the pins at t = 0 have color 1 at y and on the base, and let all other pins have color 0. Then all spins of V at t = 1 equal s_{y,1}. So W_V(l) >= n^D. There are 2D n^{D-1} such l, and |V| = n^{D+1}.

(iii) The pinned colors lock slice 1: s_{x,1} = S for all x. They also switch off the bonds between slices 0 and 1. So the law is invariant under the flip of all spins at times >= 1, and S is a fair sign. Condition on S = +. *Mean:* given all colors, the spins form a ferromagnet
with plus boundary, so by the Griffiths inequalities E s_{x,t} >= (tanh J)^{t-1} P(column x uncolored up to time t) >= c_t := ((1-tau_0) tanh J)^t > 0. *Variance:* the field at times >= 1 with s_{.,1} frozen satisfies (G) and (E) with the same constants, since all its colors are free. The argument of Theorem 1, with the site (y,t)
in place of slice 0, gives |Cov(s_{x,t}, s_{y,t})| <= C e^{-c|x-y|}, uniformly in L. So Y_t, the mean of s_{.,t} over the slice, has variance at most C L^{-D}, and sgn Y_t = S with probability tending to 1. The same holds at time t-s. Two functions that both equal the fair sign S up to vanishing probability have correlation tending to 1. QED

*Consequence.* A uniform gap, even with the uniform hypothesis (E), does not imply a pinned comparison at every early pin, at any stride. A frozen pin is never redrawn, and it can order the adjacent layer. The pinned route asks for more than the gap. Theorem 1' of YM-GLUE1 escapes only because its hypothesis covers blocks truncated at frozen slices.

*Computed* (D = 1, K = infinity, J = .4; theta + 2 tau q w <= .890 at p = 1e-4, with w <= 36):

| L | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---:|---:|---:|---:|---:|---:|
| second eigenvalue ratio of T, p = 1e-4 | .37992 | .37992 | .37992 | .37992 | .37992 | .37992 |
| pinned K_1 between slices 1 and 2, p = 1e-4 | .1443 | .2523 | .3416 | .4162 | .4803 | .5355 |
| the same between slices 2 and 4 (stride 2) | .0208 | .0238 | .0267 | .0296 | .0325 | .0353 |

At p = 1e-4 the values for slices 1 and 2 agree with independent columns to 1e-4. At p = .05 the ratio is .3645 and the trends are the same.

## 6. Tests on models with a known answer

| Model | Gap | Criterion | Reason |
|---|---|---|---|
| Massive Gaussian, any mass | yes | passes (distance \|phi - phi'\|) | differences evolve linearly; single sites have theta = 2d/(2d + m^2) < 1 |
| Massless Gaussian, Maxwell field | no | fails, every schedule and T | Proposition 4 |
| Chain A (superquadratic) | yes | passes at T = 1, long blocks | the midpoint of a block of length 2s is within eps_s -> 0 of the ground-state law, for all pins |
| Chain B (V = \|phi\|) | yes | fails with \|phi - phi'\|; **passes** with a weight | high starts are locally massless, but they drift down at a fixed rate |
| Chain C (wells) | yes | **fails** | a start in well k lasts a time e^{c sqrt k} |
| Rare modes (Proposition 3) | a -> 0 | fails as a -> 0 | no escape |
| Model D | yes | passes | Proposition 5 |
| Slab with ordered Polyakov loop | no | fails if the box embeds | Theorem 1, with the order of YM-GLUE1 |
| U(1), d = 4, weak coupling | no | fails, every schedule and T | Theorem 1, with the published massless phase |

For the last two rows the failure follows from the theorem; R_T was not evaluated. For the Maxwell field the direct proof is:

**Proposition 4.** For the massless scalar and Maxwell fields, with the cost sum_e |A_e - A'_e - (d lambda)_e|, R_T >= 1 for every schedule and every T.

*Proof.* The expected difference after T rounds is M e_l, with M the linear map of T rounds, defined modulo d lambda. Fix a direction mu and sum over the links parallel to mu. A compactly supported d lambda has sum zero, so the cost for l is at least s_l = sum_{e || mu} (M e_l)_e. M has period l_0.
So the sum of s_l over the links l || mu of one period cell equals the sum of (M 1_mu)_e over the links e || mu of the cell, 1_mu the constant field. A constant field is flat, so M 1_mu = 1_mu + d lambda with lambda periodic, and the sum is the number of links. So some s_l >= 1. For the scalar field replace 1_mu by the constant 1 and drop lambda. QED

**Chain A.** By R552rare, Proposition 2.1, the density of phi(s) in a bridge on [0,2s], relative to the ground-state law, lies in [c_s^2/C_{2s}, C_s^2/c_{2s}] for all pins, and tends to 1 exponentially in s. Use intervals of length 2s, then the same intervals shifted by s. The pins of the second class are midpoints of the first.
One changed site affects at most two midpoints, each with probability O(eps_s), and then O(s) sites. So R_1 -> 0 as s grows.

**Chain B, plain distance.** For starts above height M the law of T rounds tends to that of the massless bridge with constant drift as M grows (R552rare, Proposition 2.2). The drift cancels in differences, so R_T >= 1 by Proposition 4.

**Chain B, weighted, mesh a.** Update even sites, then odd sites, and follow the odd sublattice. The law of phi_i given m = (phi_{i-1} + phi_{i+1})/2 has density proportional to exp(-(phi-m)^2/a - a|phi|). In the monotone coupling 0 <= d phi_i/dm <= 1, because |phi| is convex, and
E d phi_i/dm = (2/a) Var(phi_i|m) < 1, uniformly on bounded sets of m. Let v = e^{alpha|phi|}, 0 < alpha < 2a. For large |m| the drift gives E v(phi_i) <= lambda v(m) with lambda < 1, so E v(phi_i) <= lambda (v(phi_{i-1}) + v(phi_{i+1}))/2 + b by convexity.
Put w_i = sum_{j odd} e^{-kappa|i-j|} v(phi_j) with lambda cosh^2 kappa < 1. The derivative D_i of phi_i(T) with respect to phi_l(0) is at most the walk probability h(i,l) of 2T steps, and sum_i h(i,l) E w_i(T) <= 4 (lambda cosh^2 kappa)^{2T} w_l(0) + b'. Fix T with 4 (lambda cosh^2 kappa)^{2T} <= 1/2.
With psi = 1 + eta w:

- if w_l > R := 4(b'+1): E sum_i psi_i(T) D_i <= 1 + eta (w_l/2 + b') <= (1 - eta s) psi_l(0) for small s and eta;
- if w_l <= R: the first half-step gives E sum_i D_i <= 1 - c_R, and the sum is at most 1 - c_R + eta(R/2 + b') <= 1 - eta s for small eta.

So the distance with line element sum_i psi_i |d phi_i| contracts by 1 - eta s < 1. Bad starts are paid by the drift of the weight. Every completed-square criterion fails in this chain (R552rare, Proposition 2.3). On a compact group at fixed coupling a continuous local weight is bounded,
so weights change the constants and the T needed, not the existence of T.

**Chain C.** Compare phi = k and phi = k+1 on a long ring. As k grows at fixed block length and T, both copies stay in their wells with probability tending to 1. The expected distance does not decrease, and telescoping gives R_T >= 1 - o(1). A weight does not help, since both copies are nearly stationary. (On a mesh a the barrier saturates for k above about a^{-2}.)

## 7. Where the non-Abelian structure must enter

(G) and (E) must hold together, on blocks of a size above 1/T_c. For the Abelian field they cannot. A constant field strength F is a fixed point of every block update, so a good set that is reached from every start contains all F of order one, and then theta >= 1 by Proposition 4.
For SU(2) the verification must show that these starts are destroyed after S steps, with probability 1 - tau, uniformly:

- a smooth Abelian background of any strength. The classical counterpart is R552rare, Proposition 3.2: strong boundary fields are screened in the interior, a consequence of pi_1(SU(2)) = 0. The bound there is C_*/g^2, not small at weak coupling, so a quantum estimate at the confinement scale is needed;
- half-instanton data (R552rare, section 3.1), where a block at fixed physical size crosses a barrier of order 1/g^2;
- a flat sheet of center flux. In an ordered slab a sheet displaced by one link stays displaced on average, which is how R_T >= 1 arises there. For the criterion to hold, the sheet must dissolve, both here and in (G) (section 3). This is where confinement enters;
- staples that nearly cancel (YM-GLUE2) and pins that order a surface layer. A redraw removes them if they are improbable at depth in a block, for all pins.

A reduction, not proved in detail: use five classes of blocks in d = 4 around cells, 3-faces, 2-faces, edges and vertices, so that the pins of the last class lie deep inside earlier blocks. Then (E) follows with S = 5 from one static estimate: *for every pin configuration, a box at distance rho from the bad pins is bad with probability at most tau'*.
This is a quantum form of interior screening, for one block of fixed physical size.

## 8. Weakest step, and what is not done

- **Weakest step of the program:** (E) with a good set for which theta < 1. No evidence for SU(2) is offered, and theta < 1 includes the loss of center sheets inside one block. The box has side about 4rT + 8, and neither exact contraction nor a Bernstein cover reaches it.
- Weakest step of the proofs: the extension of a coupling from Q_l to the torus through the common part (Theorem 1, step 1), and the reset of the gauge at common blocks (Theorem 2).
- No second reader of this wording, no second program for model D, no evaluation of R_T for SU(2). The constants of Theorem 2 are crude. Theorem 2 was not optimized for weights.

**Question S (open).** Let good pins satisfy (G) with theta < 1, and let the *static* law satisfy P(all boxes of A are bad) <= z^{|A|} for every finite set A of space-time boxes, with z small. For reflection-positive laws the chessboard estimate gives this with z from a partition-function ratio. Is there a uniform gap, with constants depending on theta, z and the geometry only?
Chain C does not satisfy the hypothesis (YM-GLUE5, section 4: at most one long-lived well can be good, and runs in a bad well are too likely), and Proposition 3 does not refute it (there z >= e^{-a}). The Z_2 gauge theory at weak coupling should not refute it either: flux is rare, but center sheets persist between flux-free pins, so theta < 1 should fail. The proof of Theorem 2 fails at one point: a cluster of bad boxes has probability z^{|A|}, but nothing bounds the number of steps for which it survives, because blocks at its edge have partly bad pins. A positive answer would replace (E), a statement about all starts,
by a bound on one constant.

*State of Question S on December 23, 2026* (other notes, all paper proofs). It is answered yes for theta = 0 in every dimension (YM-GLUE8, section 2), for conditional laws of all variables of a site or block that are close in total variation, with small constants (YM-GLUE5d), and for nearest-neighbor chains with any theta < 1 (YM-GLUE5e). It is open for theta < 1 in more dimensions.
For Wilson blocks closeness of all variables fails, because the links next to the boundary of a block follow the pins (YM-GLUE5h). A version that asks for closeness in the interior only must have a threshold that decreases with the ratio of block to interior, since a massless field passes it with a fixed one (YM-GLUE10).

## 9. Computation

Registration 1cf7ac794, before the program. Output `ledger/evidence/YM-GLUE4/output-model-d.txt`, 49 s, one thread.

```sh
rustc -O --edition 2021 -C target-cpu=native Rust/exact-transfer/examples/ym_glue4_model_d.rs -o model_d
nice -n 19 ./model_d | cmp - docs/plans/yang-mills-mass-gap/ledger/evidence/YM-GLUE4/output-model-d.txt
```

## Resume here

1. **Review** the wording of Theorems 1 and 2 (first the extension over the common part and the gauge reset), then Proposition 5 (iii).
2. **Question S** for blocks with closeness in the interior only: see the last paragraph of section 8.
3. **The static depth estimate of section 7 for SU(2)**, first at strong coupling, where it should follow from finite-range expansions. That would be a first non-empty check of (G) and (E) for the gauge theory, including the constants q, w, S.
4. Do not look for a pinned comparison uniform over all early pins as a consequence of an averaged criterion: Proposition 5 (iii) excludes the implication.
