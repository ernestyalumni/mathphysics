# YM-GLUE7c — Core-orbit coupling, conditional collar lift and backward-weight gluing

## Result

A coupling of the complete deep-core gauge-orbit marginals of a block heat bath lifts to exact full-block conditional marginals, including the untouched collar correlations. The collar can be charged separately by future-dependent weights. For an overlapping deterministic heat-bath schedule, a backward weight recursion of certified one-pin weighted interior-quotient transport costs yields a bound on the final global Hamming quotient cost. The proof maintains an adaptive gauge alignment only in the coupling, while pulling the second chain back to its original gauge so both actual marginal histories remain correct. Uniform backward weight below one gives GLUE6 (1) and its conditional physical-sector clustering consequence. A strictly positive three-bit Gibbs example gives a strict bound 21/100 with full block-row TV diameter 9/10. A second exact control shows equal core and collar marginals do not suffice to redraw the collar independently of the core. No Wilson estimate is supplied.

## Labels

**Conjectured** paper derivation of the finite-law transport, backward-weight theorem, and analytic finite Gibbs controls, pending independent review. **Source-claims** for the conditional implication of GLUE6's global quotient contraction to clustering and the physical transfer gap. No numerical acquisition or hardware claim.

## Evidence and setting

Opened GLUE6 `e02174f77` §1–3 and GLUE7 `6cea52a44` §2, §5 on the present ancestry; GLUE7t `72c7e83b0` gives the rational finite-symbol transport certificate. As contextual obstruction sources opened sibling-branch GLUE5d `9285fd166`, GLUE5f `12f6c24c3`, GLUE5g `8cd071737`, and GLUE5h `6c316507b`, particularly GLUE5h §2 and §4 equation (7). These sibling pins are retained as exact source provenance pending integration. The proof below uses the deterministic Wilson-compatible heat-bath schedule of GLUE6 and avoids asserting a new static product quotient specification for overlapping blocks.

### 1. The deep-core orbit and the weight of its collar

Let E be a fixed finite set of links and let W be one updated block. The strict interior I(W) consists of sites whose entire incident star lies in W. Let G_W be the product of site gauge groups on I(W), extended by the identity at all other sites. Its action fixes every link outside W, including every exterior pin. Choose a core C contained in W whose links have both endpoints in I(W), and write H=W minus C for the collar. The restriction of G_W to C contains every site gauge action on the endpoints of C. Thus

\[
\pi_C(U_W)=[U_C]_{G_W}
\]

is the complete gauge-orbit coordinate of the core, and is invariant under any global gauge transformation of U restricted to C. Equality of two such coordinates means that some h in G_W aligns all their core links simultaneously. That same h may move collar links. We will charge those movements. This is why the larger block W must contain the gauge collar of C.

A list of selected gauge-invariant observables is not sufficient unless it separates the relevant core orbits. For example, two loop holonomies based at the same root can be (i,i) or (i,j) in quaternion notation. The two separate traces vanish in both cases, but the relative trace Tr(AB^{-1}) is two versus zero. A simultaneous conjugation cannot align them. The complete orbit coordinate retains this relative information.

For deterministic nonnegative link weights w on W define

\[
 d_{W,w}(Y,Z)=\min_{h\in G_W}\sum_{e\in W}w_e\,1\{Y_e\ne(hZ)_e\},\qquad w(S)=\sum_{e\in S}w_e.                  \tag{1}
\]

This is a bounded pseudometric. Symmetry follows by inverting h. The triangle inequality follows by composing two aligning gauges and using invariance of each link Hamming distance under common gauge action. Nonnegative weights, including zero weights, are permissible. For compact groups the minimum is attained by lower semicontinuity. In particular

\[
 \pi_C(Y)=\pi_C(Z)\quad\Longrightarrow\quad d_{W,w}(Y,Z)\le w(H),
\]

while every pair has cost at most w(W). The first inequality uses a gauge that aligns C and acts only inside W. It does not impose equality of the rest of the block orbit. This differs from the assumption of a small raw full-block quotient TV diameter in GLUE5h (where a crossing plaquette forces delta+z to be at least its mean). A truly deep core contains neither the crossing plaquette's exterior links nor its boundary gauge data.

### 2. Exact finite-law conditional lift, with optional collar optimization

Fix two exterior pin tuples u,v. Denote the actual full heat-bath rows on W by P,Q, and their core-orbit marginal laws by p,q. In the finite-law case, suppose gamma(z,z') is any coupling of p,q. On each positive entry choose an arbitrary coupling L_(z,z') of the two full output laws conditional on the indicated core values:

\[
 L_{z,z'}\in\Pi\bigl(P(\,\cdot\mid \pi_C=z),\ Q(\,\cdot\mid \pi_C=z')\bigr).
\]

Then

\[
 \Lambda=\sum_{z,z'}\gamma(z,z')L_{z,z'}                 \tag{2}
\]

has exactly the full P and Q marginals, and its projected core pair has law gamma. To verify the first marginal, sum over z' using sum_(z') gamma(z,z')=p(z), and then integrate the conditional P row. The second follows from the column sum. The positive core masses ensure the conditional denominators exist. No collar independence from the core was used. For a compact standard Borel block the same construction uses regular conditional probabilities and the integral of a measurable fiber coupling; independent product couplings of the conditional fibers always give one such lift.

In particular a maximal core coupling has equal core coordinates of probability 1-delta, where delta=TV(p,q). Regardless of how the conditional collars are coupled, (1) bounds the cost by w(H) on equality and w(W) on failure. Therefore the local transport cost satisfies the exact upper bound

\[
 W_{d_{W,w}}(P,Q)\le w(H)+\delta\,w(C).                  \tag{3}
\]

If u=v use identical full outputs and cost zero. Formula (3) is for a genuinely redrawn full collar; it charges the entire possible collar discrepancy when there is no sharper information.

For a finite law, (2) can improve this upper substantially. For each matching core fiber define d_match on pairs of full outputs of that fiber as the minimum weighted Hamming cost of the collar over h in G_W aligning C. Its value bounds d_(W,w). Solve a conditional transport on those full output fibers with cost d_match, and let a verified upper U_z bound its cost. Use matching mass min(p(z),q(z)) on each diagonal core pair. Couple the residual unmatched core mass by any feasible array and use cost w(W) there. This gives the stronger certificate

\[
 W_{d_{W,w}}(P,Q)\le \sum_z\min(p(z),q(z))U_z+\delta w(W),               \tag{4}
\]

where 0<=U_z<=w(H) can be enforced by choosing the cheaper bound. More generally assign an upper fiber cost to every pair z,z', and transport the two core marginals against that matrix. Lifting the resulting array by (2) preserves both actual full conditional rows. This nested optimization defines a sufficient upper, even when an unrestricted full-block coupling could do better by correlating the conditional output fibers with the other core symbol. No claim of joint optimality of the nested restriction is needed.

The same construction accommodates an exact common-history symbol c. Use the joint projected marginals P(c,z),Q(c,z') and an array gamma(c,z,z') with the equal common symbol and exact row/column sums. Choose each full conditional fiber as above, now also conditioned on c. Sum over c,z,z' to preserve the two full joint marginals. The full core-only objective can be solved as a finite terminal pushforward as in GLUE7t; if a collar objective is added, the relevant full output coordinates must also be retained in the cost. Exact finite rational certificates are simple primal coupling arrays with the same marginal constraints. Rational nonnegative weights can be cleared along with the mass denominators in a min-cost flow, or arbitrary certified rational upper cost entries can be used. The existing GLUE7t executable certifies unweighted raw Hamming, not this more general weighted/gauge cost matrix. Extending its objective from Hamming cost to a rational weight matrix is a separate implementation task.

For an approximate continuum cell-history law in GLUE7, matching the discrete core symbols by itself does not imply equality of actual core orbits. Exact equality follows only from a valid within-cell joint lift, such as sharing identically distributed Haar cell samples at each matched coordinate, or a certified fixed gauge mapping the corresponding cell product measures. With a coupled gauge, all actual collar changes must still be counted. Formula (2) holds directly for the true continuous core orbit or for a finite law with exact symbol maps. A later directed approximation must pay for the continuous-lifting conditions and its history-law error; those are outside this packet.

### 3. Backward weights for an overlapping deterministic schedule

Let stages j=1,...,n update disjoint blocks in each stage, with no plaquette meeting two updated blocks of a single stage. Blocks from different stages may overlap. Actual block draws are conditionally independent within each stage, each with its exact Wilson heat-bath row. Denote the family of stage-j blocks by B_j, the union of their updated links by E_j, and the exterior pin set of W by dW. For every W choose C,H and G_W as above. All link sets, weights and choices of core are deterministic given the schedule and volume.

Set terminal weights w_n(e)=1. Define them backward. For each stage j and each W in B_j, let b_(j,W,l) be any certified nonnegative upper on

\[
 W_{d_{W,w_j}}(\gamma_W(u),\gamma_W(v))
\]

for ALL admissible pin tuples u,v differing on the single pin link l in dW. These are unnormalized costs, where w_j is restricted to W. The upper can use (3) with a uniform one-pin core-TV coefficient delta_(j,W,l), namely

\[
 b_{j,W,l}= w_j(H)+\delta_{j,W,l}w_j(C)                 \tag{5}
\]

as a choice of certificate, or a smaller independently certified conditional collar cost from (4) or a direct weighted transport. The right side of (5) is a sufficient computable bound for the local optimum; one need not establish a full block quotient-TV ceiling. Equivalently choose b equal to that right side whenever the stated projected coefficient is available.

For arbitrary exterior pairs (not just adjacent tuples), change differing pins one by one and use the Wasserstein triangle inequality for the pseudometric (1). Every raw pin tuple is admissible for the positive Wilson product specification. This bounds the optimal local weighted cost by the sum of b_(j,W,l) over differing pins. If a certificate is instead available directly for arbitrary pin pairs, use it without telescoping. Bounds known only for adjacent good pin tuples cannot be extended through intermediate bad tuples without an additional argument.

The backward recursion is

\[
 w_{j-1}(l)=1_{\{l\notin E_j\}}w_j(l)
       +\sum_{\substack{W\in B_j\\ l\in dW}} b_{j,W,l}.    \tag{6}
\]

The first term charges a carried link. The second charges the influence of that input link on the weighted outputs of blocks reading it. These quantities are deterministic scalar coefficients. In particular if later blocks erase all relevant consequences of a collar, its future weights can be zero. A core-only contraction with a nonzero collar weight cannot simply omit the collar cost.

**Theorem.** For two initial configurations U_0,V_0 not necessarily at equilibrium, there is a coupling of the two complete actual heat-bath histories through stage n whose final global Hamming quotient expectation is at most

\[
 \sum_l w_0(l)1\{U_{0,l}\ne V_{0,l}\}.                  \tag{7}
\]

In particular for one-link initial replacements at l this is at most w_0(l). If the prescribed weights and bounds satisfy sup_l w_0(l)<=rho<1 uniformly over the schedule-compatible tori and starting pairs of GLUE6, then its global quotient contraction hypothesis (1) holds for this schedule. Its conditional conclusion gives a lattice transfer gap at least log(1/rho)/(rT) for the T-round schedule, with the rho=0 case as in GLUE6. There is no implication unless the finite local bounds and volume uniformity themselves are established.

**Proof of the theorem including history preservation.** Use a paired process of original states (U_j,V_j), and a bookkeeping gauge g_j for the second process. Start with g_0=identity. Condition on the entire paired past and its previously chosen gauge g_(j-1). The first block law is the true row at U_(j-1), the second in aligned coordinates is the row at g_(j-1)V_(j-1). By covariance, pulling a sample of this second row back by g_(j-1)^(-1) gives the true second conditional row. For each stage block W couple these two aligned rows by the weighted quotient plan just described, taking the independent product across the disjoint stage blocks. Keep the true second output obtained by pullback, and leave the unupdated true second coordinates untouched. The first and second full conditional stage marginals, given even the full paired past, are exactly their own actual heat-bath kernels with the prescribed within-stage product. By iteration both complete marginal histories have the true update laws. This is essential: replacing the physical second state by a data-dependent selected gauge without pullback would generally fail to preserve its conditional row/history law.

After the coupled draw choose a minimizing interior gauge h_W for each block's weighted cost (1), acting on the second aligned state. All these gauges act trivially outside their respective disjoint W, and their product h does not affect any unupdated link. Set g_j=h g_(j-1). This changes the alignment variable, not either true field. The exact weighted raw discrepancy in aligned coordinates is

\[
 D_j=\sum_l w_j(l)1\{U_{j,l}\ne(g_jV_j)_l\}.
\]

The unupdated contribution agrees with its former discrepancy. For updated blocks the conditional expected cost is at most the sum of b_(j,W,l) over their currently differing aligned pin links. Therefore (6) gives

\[
 \mathbb E[D_j\mid\text{paired past}]\le D_{j-1}.
\]

Iterate conditional expectation and use the terminal weights all one. The final global quotient cost is bounded by this raw discrepancy for the particular gauge g_n, giving (7). This coupling remains correct if different stages overlap because every new coupling is conditioned on the actual current fields and previous alignment, and every h_W is confined to the current updated links. The product may accumulate a gauge over a large region, which GLUE6's global quotient permits. No requirement of a product chart on an overlapping family, or equality of collared histories at intermediate times, enters the proof.

For finite group/state laws the minimizing couplings and gauges can be fixed in a deterministic order. In the compact Wilson setting, each finite block row depends continuously in total variation on its pin tuple, the feasible coupling family is weakly compact with closed graph, and the cost (1) is bounded lower semicontinuous (take a minimum over a compact gauge group). Thus the minimizing-value function is lower semicontinuous by subsequence compactness, and the minimizing-plan correspondence has a Borel graph with compact sections. Standard measurable selection supplies a Borel choice of coupled row and aligning interior gauge. This establishes the stipulated conditional constructions in the compact setting as well. If a supplied upper is realized only in a limit, use measurable nearly minimizing couplings with total additive error tending to zero, which suffices for the transport infimum. The finite exact case requires no such limiting step.

### 4. Positive finite Gibbs example and an exact collar obstruction

Take three Ising bits A,B,C with signs s_A,s_B,s_C in {-1,1}. Relative to the uniform product probability set

\[
 f(A,B,C)=(1+\theta s_A s_B s_C)(1+\eta s_B s_C),
 \qquad 0\le\eta<\theta<1.                               \tag{8}
\]

All weights are strictly positive, and the Haar/bit reference mean is one: both separate sign monomials and their product s_A have zero mean. Thus (8) defines a normalized finite Gibbs law, with no need for a hard constraint. Use the deterministic overlapping heat-bath schedule W_1={A,B}, then W_2={A,C}, with a trivial gauge group. Choose core B in W_1 and core C in W_2; their collars are both A. All bits are updated during the two stages.

For W_1 pinned at s_C=c, normalized conditional law of (s_A,s_B) is

\[
 p_c(a,b)=\tfrac14(1+\theta abc)(1+\eta bc).
\]

Summing over a gives the core row \(p_c(B=b)=(1+\eta bc)/2\). Its TV diameter across c=±1 is eta. The full-row difference is

\[
 p_+(a,b)-p_-(a,b)=\tfrac b2(\theta a+\eta).
\]

Summing absolute values over a,b and dividing by two gives full-row TV max(theta,eta)=theta. Interchanging B,C in the formula gives exactly same core TV eta and full-row TV theta for W_2 (pin B, core C). All calculations are finite and exact.

Apply (5)–(6). At stage 2, w_2=1, and b_(2,W_2,B)<=1+eta: the core output C costs at most eta, while the freely redrawn A costs at most one. The A and C input weights at time 1 are zero since they are overwritten by W_2 and do not pin it, while

\[
 w_1(B)\le 2+\eta,\qquad w_1(A)=w_1(C)=0.
\]

In W_1 only its core output B has nonzero future weight. Thus its sole pin C costs at most eta(2+eta), with no relevant weighted collar term. A and B are overwritten at stage 1. The initially carried C has zero time-1 weight. Consequently

\[
 \max_l w_0(l)\le\eta(2+\eta).                            \tag{9}
\]

At theta=9/10 and eta=1/10 the right side is 21/100, despite raw full block-row TV 9/10. The construction contracts the cores and uses no requirement that both halos be equal. It demonstrates that the weighted condition is nonvacuous for a positive finite Gibbs law even when full-row small diameter is very poor. The example is an algebraic control with trivial gauges, not a physical Wilson geometry or coupling estimate.

At eta=0 these same conditional rows have equal core marginals and equal halo marginals (both uniform) for opposite pin values. However, if the core B is coupled identically, conditional on B=b and C=± the halo A row is

\[
 (1+\theta a b c)/2.
\]

Its TV across the two opposite pins is exactly theta. Every coupling preserving equality of the core thus has halo mismatch probability at least theta, and this bound is achieved by the conditional maximal coupling. An unconditional independent redraw of A from its uniform marginal would make E(s_A s_B|s_C=c)=0, whereas the actual value is theta*c. Hence merely matching both individual marginals cannot make their joint law equal, and pretending that the collar is common or conditionally independent violates the row or the event of core equality. This is a concrete obstruction to an unweighted projected-only gluing step. In the schedule proof the zero future weight on A at the first stage is what allows the genuine collar redraw to be free in the *final* weighted estimate, rather than falsely identifying its values in the actual histories.

### 5. What the sufficient condition still requires

For native Wilson blocks, a uniform certificate of (5) for deep-core orbits might avoid GLUE5h's boundary-center test on the full interior quotient. The actual projected orbit law, its small TV (or sharper weighted criterion), and the cost incurred by the true conditional collar laws are not derived here. In particular no smallness estimate for delta at beta=11949/5000 follows from gauge invariance or from the mere depth of a core. Geometry can be used separately to select overlaps and calculate the deterministic backward weights by (6); the present theorem supplies the coupling semantics and exact finite-law criterion for any such schedule.

One may also seek good/bad exterior versions by using the exact same conditional lift on both-good pairs and bounding the whole weighted block on bad pairs. Such a proof must pay the probability of a bad exterior along the actual pair history and its dependence on the active disagreement events. A stationary bound on a singleton bad event alone does not bound that conditional probability; the disagreement event can be concentrated on the rare bad set. The uniform one-pin hypothesis in this theorem avoids this issue and does not borrow the static GLUE5d rare-set criterion.

## Not done / not checked

No finite physical Wilson row tables, cell approximation budget, valid schedule geometry with a strict backward weight at the benchmark, native core orbit TV estimate, or gauge-weighted optimizer was computed. No physical lattice measurement, numerical run, GPU, or continuum inference. The mathematical statement, compact selection argument, and positive bit control require independent paper review. GLUE7t's existing raw finite transport code is reusable for exact finite identity-gauge costs; a general weighted/gauge-certified variant is only a design here.

## Resume here

For a specified overlapping block schedule, a geometry reader can compute which collar weights vanish and identify the remaining positive weights. A separate row reader must produce verified projected core marginal TV or weighted conditional-lift costs for the actual exterior pin pairs. Combine the two through (6), preserving actual histories as in §3, and check a strict global bound before invoking GLUE6. No static full-orbit TV bound is assumed by this route.
