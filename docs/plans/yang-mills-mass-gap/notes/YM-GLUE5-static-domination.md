# YM-GLUE5. The repair of YM-GLUE4, and Question S (static domination of bad boxes)

Author: `claude-fable52-g5` (Claude Fable 5.2), December 23, 2026. Packet YM-GLUE5, branch `ym/YM-GLUE5-claude-fable52-g5` from fe40ec36d.
Objects: YM-GLUE4 at fe40ec36d (Theorems 1 and 2, Question S), the review YM-GLUE4r at 72e68e84c, and the proof repair proposed by Codex (tracker item 13, comments 2669 and 2670; the full text is a local review file).
Notation of YM-GLUE4: schedule W_1, ..., W_q, round, cone, common part, R_T, (G), (E).

## Result

*This section is rewritten as the work proceeds. State of this commit: Job 1 complete; Job 2: first pass on the test models and four attempts, no theorem yet (section 3).*

1. **The repair of Theorems 1 and 2 is correct** (section 1). I found no error in any of its steps. Three statements must be changed in the text of YM-GLUE4, all on the side of the definition: the cost of R_T counts the links of the collar, the box is B_{2R+2}(l), and the cone is the structural one.
2. **The product remark R_{T+T'} <= R_T R_{T'}** is unproved for the printed cost and I have no counterexample. It is **true for two changed costs** (section 2): the cost R*_T whose terminal gauge is supported at vertices whose whole star lies in the reachable set, and the global Kantorovich cost rho_T. Since rho_T <= R_T <= R*_T, the consequence used in YM-GLUE4, rho_{nT} <= R_T^n, holds.

## Labels

| Statement | Label |
|---|---|
| Section 1 (verdicts on the repair) | review by one reader of another family than the repair; **conjectured** stays the label of Theorems 1 and 2 |
| Propositions 2.1, 2.2 (products) | **conjectured** (paper proofs, unreviewed) |

## 1. The repair, step by step

R_j = sum_{i<=j} (1 + diam W_i) in anchor distance, R = R_{qT} = rT, D_j(l) = the set of links reachable from l after stage j in the dependency graph (pins to outputs, links to their copies).

| Step | Verdict | Checked how |
|---|---|---|
| Ancestor closure | **correct** | A cone coordinate of stage j is within R_j of l, and its ancestors of stage a within 2R_j - R_a. A whole ancestor block adds diam W_a <= R_a - 1, its pins one more: 2R. The terminal collar (links that touch a vertex of F_l) has anchors within R + 1, because a link (x,mu) has the end points x and x + e_mu; its closure has anchors within 2R + 1 and end points within 2R + 2 |
| Period 4R + 8 | **correct**, not sharp | the closure spans 4R + 5 sites per direction; 4R + 6 suffices for an injective image with distinct pins |
| Disintegration over the local common coordinates B | **correct** | A block is common if and only if no pin of it lies in D_j. Given the common history C, the cone history is a product of block kernels whose common inputs are coordinates of B, so its law depends on C through B only. The law of B is fixed by the start in the box. A box coupling pi(dB, dH, dH') therefore extends: draw C on the torus, then (H, H') from pi( . | B). Both marginals are histories of the torus dynamics |
| Anticipating couplings | **correct** for Theorem 1 | only a coupling of the two laws after T rounds is used |
| Frozen slab | **correct** | A retained block contains no link of S_0, so it preserves m and Gm. If the anchor of l has time distance above 2R + 1 from slice 0, no link of S_0 lies in the closure. \|N_0\| <= 4 (4R + 3) V_s. In the slab the reachable set may live longer (links of omitted blocks are never overwritten) but it stays in B_R(l); the phrase "omission cannot enlarge the dependency graph" should say this |
| Weights and K' | **correct** | mismatches after a gauge on V(F_l) have anchors within R + 1 of l: factor exp(a(R+1)). In the slab, 4 (2R+1)^4 links of weight at most exp(a(3R+1)) |
| Stationarity and spectrum | **correct** | W(Gm,m) is finite on a finite torus, so W(Gm,m) <= \|N_0\| K'/(1 - alpha), independent of the time period. A gauge-invariant function of the spatial links of slice t differs only if a link of anchor time t differs, cost at least exp(at). Decay of <f, T^t f> for a dense set of f bounds the spectrum |
| Rate log(1/R_T)/(R+1) | **correct** | a is a rate per lattice time unit; alpha = exp(a(R+1)) R_T < 1 |
| Raw-history lift (Theorem 2) | **correct** | Keep U (first copy), U' (second, raw) and V = h U' with h supported at vertices whose star lies in D_j. Outside D_j: U = U' = V. Cone block: draw the provisional outcome from gamma_W( . \| V on dW), record h^{-1} of it as the raw outcome (law gamma_W( . \| U' on dW) by covariance), then apply h_W of (G). The coupling does not anticipate, so given the joint past each raw copy moves by the heat-bath kernel and (E) applies to both |
| Full-star reset | **correct** | Common block W: dW does not meet D_j. If the star of a vertex v of supp h meets W and is not inside W, plaquette connectedness of the star (d >= 2) gives a link of the star in dW, and that link is in D_j: contradiction. So the star is inside W; reset h(v) = 1 and give W equal raw outcomes. No link outside W changes |
| Simultaneous disjoint blocks | **correct** | no plaquette meets two blocks of one stage. Hence a star cannot have links in two of them, and a reset star (inside a common block) contains no pin of a cone block |
| Shrinking cone | **correct** | D_{j+1} = (D_j with the cone blocks) minus the common blocks. Vertices left in supp h have stars disjoint from the common blocks, and new ones have stars inside a cone block |
| Genealogy in adjusted coordinates | **correct** (not spelled out in the repair) | a link with U != V is created only by a block with a pin at which U != V: equal adjusted pins give equal outcomes and leave h unchanged, and h_W and the resets act on updated links only. So a differing pin at step j has an ancestor within v at step j - 1 - S, which the count 2 tau w m_{j-1-S} needs |
| Terminal bound | **correct** | the last h is supported at vertices with star in D_{qT}, a subset of F_l, so #{U != V} bounds delta, and the raw histories share the common part |

**Changes to the text of YM-GLUE4 that the repair needs.** (a) delta counts the mismatches on all links that touch a vertex of F_l, not only on F_l. (b) The box of R_T is B_{2R+2}(l) in end points. (c) "Cone" is the structural reachable set, fixed by the schedule; the realized set of differences is smaller.
(d) Theorem 2 uses a coupling that does not anticipate; Theorem 1 allows any coupling of the histories.

## 2. The product remark

*Why the printed argument fails.* After T rounds the best gauge g of delta is supported at vertices of F_l. Its star may contain links outside D_{qT}(l), where the raw copies agree. The pair (Y, gY') then differs at links e whose cone is not inside the cone of l, and the continuation changes blocks that are common for l. The concatenated coupling does not have equal common parts.

**Definition.** R*_T is R_T with the terminal gauge restricted to vertices whose whole star lies in D_{qT}(l). rho_T is the supremum over tori (periods as in Theorem 1) and over (U, u, l) of the Kantorovich distance between the laws of T rounds from U and from U^{l,u}, for d(Y,Y') = min_g #{e : Y_e != (gY')_e}, g over all gauge transformations. Then rho_T <= R_T <= R*_T: the first by the extension step of section 1, the second because the gauge class is smaller.

**Proposition 2.1.** rho_{T+T'} <= rho_T rho_{T'}. *Proof.* Couple the laws after T rounds optimally, let g be a best gauge, and pass from Y to gY' one link at a time: N = d(Y,Y') steps. Each step costs at most rho_{T'} after T' rounds. The triangle inequality for the transport cost of d, the invariance d(gY,Y') = d(Y,Y') and the covariance of the kernel give the claim. QED

**Proposition 2.2.** R*_{T+T'} <= R*_T R*_{T'}. *Proof.* Take a nearly optimal coupling for T rounds, with gauge g. The mismatches of (Y, gY') lie in D_{qT}(l), because g moves no link outside. Pass from Y to gY' through Y = Y_0, ..., Y_N = gY', one link e_i in D_{qT}(l) at a time. For each pair take a coupling of the T'-round histories H_i, H_{i+1} for R*_{T'}, with gauge g_i,
and glue them at the shared marginals. Reachability is transitive, so D_{qT'}(e_i) lies in D_{q(T+T')}(l), and a block that is common for l is common for every e_i. Hence H_0 and H_N agree on all blocks common for l. The run from gY' must be turned into a run from Y'. Put k = g at stage qT. At a cone block of l keep k. At a common block W' reset k at the vertices whose star meets W';
by the full-star argument of section 1 these stars lie in W'. Define the raw outcome on any block as k_new^{-1} of the outcome in H_N. Its law given the past is the heat-bath kernel at the raw pins: k_new^{-1} k acts trivially on dW' and covariance does the rest. On a common block the raw outcome equals that of H_N, hence that of H_0, since k_new moves no link of W'. So the raw history starts from Y' and shares the common part.
The terminal gauge g_0 ... g_{N-1} k has support at vertices with star in D_{q(T+T')}(l), and the mismatches add up to at most sum_i (mismatches of the pair i). Their expectation is at most E N R*_{T'} <= R*_T R*_{T'}. QED

**Consequence.** rho_{nT} <= rho_T^n <= R_T^n. This is what remark (i) of YM-GLUE4 is used for. It gives no better rate than Theorem 1: the weights of the composed coupling are bounded by exp(a n (R+1)). For the printed R_T I have neither a proof nor a counterexample; the statement should be made for R*_T or rho_T.

## 3. Question S: state of the work (working section, to be replaced by statements)

Hypotheses: (G) with theta < 1 between good pins, and (D): P(all boxes of A are bad) <= z^|A| under the static law m, for every finite set A of boxes of Z^(d+1). Both are statements about the static law and its specification. The auxiliary dynamics is a tool only.

**Outcomes on the test models, first pass (each to be written out).**

- *Independent slow columns* (YM-GLUE4, Proposition 3): P(n consecutive bad) = p e^(-a(n-1)), so (D) forces z >= e^(-a). The gap a is at least log(1/z). No counterexample; it shows that no theorem can give a rate above log(1/z).
- *Chain C*: contrary to the expectation in YM-GLUE4, section 8, **(D) fails for every block length**. A well k whose lifetime exceeds the block length is bad (the block copies its pins: c_W >= |W|/2), a run of n blocks in well k has probability about pi_k exp(-n s e^(-c sqrt k)), and the supremum over k of exp(-s e^(-c sqrt k)) is 1. This is the slow chain again, made possible by the unbounded field. Chain C is outside Question S, as it is outside Theorem 2.
- *Z_2 gauge theory at weak coupling, torus*: flux is dominated, so (D) holds for "bad = flux in the pins". (G) fails: for z' = gz with g = -1 on one side of a hyperplane, the two flat extensions differ, modulo interior gauge, on at least n^d links (a hypersurface in the block spanning a fixed curve on its boundary), and the pins differ on about n^(d-1) links. So theta >= c n. Consistent with Question S; to be written as a proposition.
- *Deconfined slab*: a block wider than the period does not embed; no test of Question S beyond Theorem 1.
- *U(1), d = 4, weak coupling*: a good set of positive probability contains pins of small field strength, and there the influence sum is at least 1 by the sum rule of YM-GLUE4, Proposition 4. (G) fails.
- *Model D*: colored sites are dominated by Bernoulli(tau_0) (the conditional bound of the Lemma), so (D) holds with z about (2 tau_0)^(1/2), and (G) holds. The gap exists. A positive instance.

**Attempts at a proof, and where each stops.**

1. *Theorem 2 with both copies stationary.* In the comparison step both laws, Gm and m, are invariant and have densities in [1/2, 3/2] with respect to m, so at every auxiliary step each copy satisfies (D) up to the factor 3/2. The count needs P(W has bad pins **and** a differing pin). Stationarity gives only min(3z, P(differing pin)), and the sum over W is of order z |V|. Differences survive where pins are bad, so the two events are positively correlated. Stops here.
2. *Genealogies in auxiliary time.* The bad events along a genealogy lie at different auxiliary times. (D) is an equal-time statement and bounds only one of them. Stops here.
3. *Static exploration (disagreement percolation), revealing for each explored block whether its pins are good.* With the indicator revealed, a path of n blocks with bad set B has probability at most min(eps^(n-|B|), 2^|B| z^(|B|/2)), which would give decay if K (eps^(1/2) + 2 z^(1/4)) < 1 (K the number of neighbor blocks, eps the coupling failure at good pins). **It fails at one point:** the indicator "the pins of y are good" is a function of a neighbor x not yet drawn, so the law of x given the revealed data is tilted by P(pins of y good | x), and (G) says nothing about tilted laws.
4. *One-dimensional chains, single-site blocks, theta = 0.* Here a proof exists (next section): after lumping states with equal rows, good pairs form the graph of a partial bijection, a run of three good sites is deterministic, and the chain regenerates there. One good site alone does not cut: the right pin may determine the left one.

**Common obstruction.** (G) is a statement conditional on the whole pin configuration. (D) is a statement about the unconditioned law. Every argument needs the law of a block given that neighboring blocks have good pins, or the probability of bad pins given a partial configuration. Neither follows.

## 4. The case theta = 0: exact structure, and a theorem for chains

Setting of this section: a nearest-neighbor field on a bipartite graph of degree K (for instance Z^(d+1)), single-site blocks, no gauge group. The pins of x are its neighbors, G_x is the event that they are good, and theta = 0 means gamma_x( . | z) = gamma^0 for every good z. (D) is used for single boxes and, in Theorem 4.5, for subsets of an interval.

**Lemma 4.1 (a site with good pins is fresh).** On G_x the variable X_x has law gamma^0 and is independent of all other variables: P(X_x in da, rest in dr) = gamma^0(da) P(rest in dr) for r in G_x.
*Proof.* G_x is a function of the rest, and the conditional law of X_x given the rest is gamma^0 there. QED

**Corollary 4.2.** Let J be a set of pairwise non-adjacent sites. On the event E_J that all of them have good pins, X_J is i.i.d. gamma^0 and independent of the other variables. *Proof.* E_J does not depend on X_J; apply Lemma 4.1 to the sites of J in turn. QED

**Corollary 4.3 (the vacuum is a product law).** gamma^0-product probability of bad pins: delta := (gamma^0)^K(bad) <= z/(1 - Kz). *Proof.* Let J be the neighbors of x. E_J has probability at least 1 - Kz, and on it the pins of x are i.i.d. gamma^0 and independent of E_J. So delta = P(x bad | E_J) <= z/(1 - Kz). QED

**Proposition 4.4 (structure).** For a finite alphabet, P(x) = kappa(x) prod_x gamma^0(x_x) on {gamma^0(x_x) > 0 for all x}, where kappa is unchanged by any change of x_x at a site whose pins are good. So kappa is a function of the classes of the relation generated by these moves.
If J is a cut set of pairwise non-adjacent sites (in Z^(d+1): a diagonal hyperplane sum_i x_i = c), then on E_J the law of the two sides has the form phi(x_<) psi(x_>) 1_(E_J)(x_<, x_>).
*Proof.* The first statement is Lemma 4.1. For the second, P(x_<, x_J, x_>) = prod gamma^0(x_J) P(x_<, x_>) on E_J, and the Markov property gives P(x_<, x_J, x_>) = P(x_J) P(x_< | x_J) P(x_> | x_J). Fix any x_J. QED

*Reading.* With theta = 0 the static law is a product law weighted by a class function, and by 4.3 the product law itself has rare bad sites. Two sides of a good cut are independent except through the event E_J itself, which couples them, and through kappa. Two examples show both channels. (a) The hard-core lattice gas is the case gamma^0 = Bernoulli(lambda/(1+lambda)), good = all neighbors empty, kappa = indicator of the hard-core class. It has theta = 0 and long-range order at large lambda. There half of the sites are bad, so (D) fails; by 4.3 it must.
(b) The strictly positive matrix with rows (1,2,4,2)/9, (2,1,2,4)/9, (3,1,2,4)/10, (1,3,4,2)/10 on the states {1,2,3,4} has theta = 0 for the good set {(1,3), (2,4)}: P(1,x) P(x,3) = P(2,x') P(x',4) for x' the image of x under the exchange of 1 with 2 and of 3 with 4, and P(1,x) P(x,3) is proportional to (4,4,8,8) x (1/810), which is invariant under the exchange. One good site transmits: the right pin determines the left one. (This matrix is not reversible and (D) was not examined; it only shows that a single good site does not cut.)

**Theorem 4.5 (chains).** Let X be a stationary reversible Markov chain on a finite set with a strictly positive transition matrix, single-site blocks, theta = 0, and (D) with z < 1/16 for all subsets of intervals. Then the second eigenvalue of the transition matrix is at most (16 z)^(1/3): the gap is at least (1/3) log(1/(16z)).

*Proof.* (i) If (a,b) and (a',b) are good, then P(a,x) P(x,b)/P^2(a,b) = gamma^0(x) = P(a',x) P(x,b)/P^2(a',b) for all x, so the rows of a and a' are proportional, hence equal. For each b the states a with (a,b) good lie in one class of equal rows.
(ii) On G_s the variable X_s is independent of X_(s+2) by Lemma 4.1, and G_(s+1) requires X_s to lie in the class fixed by X_(s+2). So some class A_0 has gamma^0(A_0) >= P(G_(s+1) | G_s) >= 1 - 2z.
(iii) Let N be the set of bad sites in [1,n]. If |N| = k, the good sites contain at least (n-k)/2 pairwise non-adjacent ones, and by Corollary 4.2 the probability that all of these avoid A_0 is at most (2z)^((n-k)/2). With (D), P(X_j not in A_0 for 1 <= j <= n) <= sum over N of min(z^|N|, (2z)^((n-|N|)/2)) <= 2^n (2z)^(n/3) = (16 z)^(n/3).
(iv) All states of A_0 have the same row, so T f is constant on A_0 for every f. On the functions that are constant on A_0, those vanishing on A_0 have codimension one, and the compression of T to them has spectral radius at most lim P(tau > n)^(1/n) <= (16z)^(1/3), tau the hitting time of A_0. Interlacing bounds the second eigenvalue. QED

For the slow two-state chain (good = both neighbors 0) the theorem gives a >= (1/3)(log(1/z) - log 16) and the truth is a >= log(1/z): the rate is of the right order. The proof uses regeneration at one site and has no analog on Z^(d+1) for d >= 1.

**Proposition 4.6 (all mostly good states are close; any theta < 1).** Let nu, nu' be invariant under the rounds, with P(pins of W bad) <= zeta for every block under both. Then some coupling of nu and nu' has at most 2 zeta M N/(1 - theta) differing links modulo gauge on average, N the number of links and M the number of blocks of one round that contain a given link.
*Proof.* Run the coupling of Theorem 2 from any coupling of nu and nu'. At every step both copies have their invariant law, so the blocks with bad pins add at most 2 zeta M N new differences per round, and the good ones at most theta times the present number. Take a Cesaro limit. QED

This is what attempt 1 of section 3 gives. It excludes an order parameter larger than 2 zeta M/(1 - theta) per link. It gives no decay: a difference that sits at a bad box is not charged again. Hence a counterexample to Question S must have two states that agree except at the rare bad boxes.

**Remark 4.7 (what a theorem must look like; heuristic).** Let a bad box turn A neighboring links into differences, and let each difference at a good pin produce theta children of which a fraction p are new bad boxes. The mean number of bad boxes in the next generation is R = A theta p/(1 - theta (1 - p)), with no reference to the density of bad boxes. If these descendants are spread over N_c boxes, (D) along a chain of descendants forces z >= R/N_c.
So (D) excludes R >= 1 only if z N_c < 1, where N_c is of the order A (1 - theta)^(-(d+1)/2). A theorem must therefore have a threshold z_0 that tends to 0 as theta tends to 1 and as the block grows. It also shows what a proof has to bound: the probability that a difference creates a bad box, which (D) controls only through simultaneous bad boxes.

## 5. The gauge test models

**Proposition 5.1 (Z_2, weak coupling; sketch).** Z_2 Wilson action on Z^(d+1), d + 1 >= 3. Let W be the links with at least one end point strictly inside a box of n sites per side, and let pins be good if the plaquettes formed by pin links are unfrustrated. Then for beta large (depending on n) every admissible family c_W in (G) has theta >= max_l c_W(l) >= c n/d.
*Sketch.* Take flat pins z and z' = gz with g = -1 on one side of a hyperplane through the box. For large beta both outcomes are flat extensions with probability near 1, and Y' = g~ Y for a site function g~ that equals g on the sites of the boundary of the box and is free inside. The number of links of W whose end points carry different signs is at least the number of edge-disjoint paths
through the interior from the plus part of the boundary to the minus part, (n-2)^d. The pins that differ are the pin links across the hyperplane, at most C d n^(d-1). So the sum of c_W over them is at least (n-2)^d - o(1).

So (G) fails for the weakly coupled Z_2 theory once n exceeds C d: the center sheet between two flux-free pins is not lost in the block. This is as it must be if Question S has a positive answer, because on tori the spatial winding loops are ordered and the splitting of the two center sectors vanishes with the volume. (D) for "bad = flux in the pins" is expected from the chessboard estimate and was not checked. The model does not decide Question S.

**U(1), d + 1 = 4, weak coupling (sketch).** A good set of large probability contains the pins whose plaquette angles are of order beta^(-1/2). There the block law is Gaussian up to corrections exp(-c beta), its mean is linear in the pins, and the sum rule of YM-GLUE4, Proposition 4 (a constant field is a fixed point) gives theta >= 1 in the metric sum |A_e - A'_e - (d lambda)_e|. In the discrete metric every pin moves every link. (G) fails.

**Deconfined slab.** A block that is wider than the period does not embed, and (G) for narrower blocks is the statement of YM-GLUE1, Corollary 4. Nothing new.

## 6. Job 3: the instance at strong coupling

Single-link blocks, q = 8 classes (direction, and the parity of the sum of the transverse coordinates; two parallel links in one plaquette differ by a transverse unit vector). A link has 18 pins and is a pin of 18 links. The one-link law has density proportional to exp(beta x.s) with s the sum of six staples. Changing one pin changes s by a vector of length at most 2, so the log densities differ by a function of oscillation at most 4 beta, and
two laws exp(h_1), exp(h_2) differ by at most tanh(osc(h_1 - h_2)/4) in total variation. Hence every pin is good with c_W(l) <= tanh beta:

    theta <= 18 tanh beta,   tau = 0,   gap >= (1/8) log( 1/(18 tanh beta) )   for beta < artanh(1/18) = .0556.

(Theorem 2 with r = q = 8.) This is an instance of (G) and (E), and it is the classical Dobrushin regime: no pin is bad, so nothing is tested about escape. *Static depth estimate, stated:* for a box B around a block W with dist(W, outside B) >= rho, and every configuration zeta outside B, P_B(pins of W bad | zeta) <= tau'. Then (E) holds with S equal to the number of classes of a schedule in which the pins of each block lie at depth rho in earlier blocks, and tau = tau'.
A non-trivial instance needs a good set that excludes some pins, for a beta above .0556 at which 18 tanh beta > 1. **Not done:** I did not find a good set for which a convergent expansion gives both theta < 1 and tau' small there. The natural candidate is "staple sum not small" for single links. YM-GLUE2 gives 3.139 for the typical row sum at 2.3898, so the candidate can work only at intermediate coupling, and no number is offered.

## Resume here

1. Question S for d >= 1 and for theta > 0 is open. Next step for theta = 0: show that the classes of Proposition 4.4 are labeled by local frozen clusters when delta is small, so that the law is a polymer gas, and bound the activities by (D). Next step for theta > 0: a bound on P(difference creates a bad box) from (D), or a model with R >= 1 in Remark 4.7 and small z.
2. Job 3: choose a good set for single links or plaquette stars at intermediate beta and compute theta and tau' by a registered run; nothing was computed in this packet.
