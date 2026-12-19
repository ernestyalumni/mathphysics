# YM-AM5m. Local pressure cocycles, derivative limits, and the infinite box interaction identity

## Proposed result

This note fills in the local-pressure limit and infinite relative-energy details of YM-AM5b Sections 4 and 6 flagged as followed only in outline by YM-AM5r. Under the uniform hereditary chart comparison and exponentially summable interaction hypotheses of AM5b (or the corresponding Wilson-plus-residual comparison of AM5i), relative pressure ratios for finitely changed coarse links are well-defined continuous cocycles on arbitrary coarse fields. Their first two perturbation derivatives and finite-period limits can be taken uniformly on the real parameter interval used in the nonlinear interaction proof. The resulting box interaction represents their local energy differences on all pairs of coarse configurations that differ on finitely many coordinates.

These are supporting details for the earlier small-coupling projected interaction representation. They do not change the physical scope of that result.

## Labels

- **conjectured**: the supporting limit, cocycle and uniform-tail arguments below, added in response to the independent AM5r review.
- **source-claims**: the exact local chart identity of Hexagon v7 Proposition 444 as previously opened; the remaining comparison and summability estimates are the named AM5b/AM5c arguments.
- No new computation, model call or formal verification was used.

## Evidence

### 1. Infinite chart specifications and their continuity

Fix the chart free variables $z$ (including active inside variables) on the full countable lattice of directional cells, with compact product Haar reference. Prescribe the entire coarse field $c$ and the real interaction multiplier $t\in[0,1]$. Write the chart action symbolically as $V_t(c,z)$, with its nearest-neighbor base Jacobian terms and local perturbation terms $t\phi_Q(c,z)$. Individual perturbation terms can be normalized by their value at some fixed coordinate configuration, so their sup norms are bounded by their oscillations. Constants have no effect on any relative specification. The weighted chart norm of AM5b (3) makes the sum of their sup bounds absolutely finite over all terms meeting any specified finite free-cell set, uniformly in $c,t$. The base Jacobian terms are positive continuous pair factors with bounded logarithms and finite range.

For a finite free-cell set $B$ and arbitrary fixed exterior, the conditional block density is thus the normalized exponential of a uniformly convergent sum of continuous terms meeting $B$, relative to its compact product reference. In particular consider a sequence $(c^{(n)},t_n)\to(c,t)$ in the product topology of the coarse field and the ordinary topology of the parameter. For every fixed $B$, the corresponding kernels converge in total variation uniformly in their exterior chart variables. To verify this, first truncate the perturbation sum to finitely many of its terms, with a tail uniformly small by the interaction norm; the retained finite-coordinate functions converge uniformly in the other variables by compactness and continuity. Include the finitely many base terms touching $B$. Uniform convergence of the normalized positive densities follows from uniform convergence of their bounded conditional potentials. This establishes the required specification continuity even when infinitely many distant coarse coordinates differ in the approximating fields.

Existence of an infinite chart Gibbs law for each prescribed $(c,t)$ follows by compactness of probability laws on the countable compact product and the limit of finite-domain conditional Gibbs laws with arbitrary fixed exterior. For a given finite update kernel, these finite laws obey its update identity once the update set is inside the free domain. Pass that identity to weak limit points using continuity of the kernel on bounded continuous cylinder tests; uniform tail summability gives its continuity with respect to the entire exterior. A monotone-class extension yields the conditional identity on bounded measurable functions. The hereditary comparison of AM5b (7), summing mismatches in the remote exterior, gives uniqueness of this chart Gibbs law, denoted $\nu_{c,t}$.

The same compactness argument proves continuity of $(c,t)\mapsto\nu_{c,t}$ in the local weak topology. For any convergent parameter sequence, a limit point of its laws satisfies the limiting specification by uniform local kernel convergence. Uniqueness identifies every limit point with $\nu_{c,t}$. For a fixed bounded continuous local test, convergence along $c^{(n)}\to c$ is uniform in $t\in[0,1]$: if uniformity failed, select a sequence of parameters witnessing the discrepancy, pass to a convergent subsequence in this compact interval, and apply the joint continuity just proved. The argument also works for local tests jointly continuous in $t,c,z$ with fixed finite supports. A uniform norm approximation by such tests extends it to the local insertions below.

### 2. Bounded coarse changes and the exact cocycle

Let $c,c'$ differ on a finite set $I$ of coarse-link coordinates. Define the bounded relative chart potential
$$
 D_t(c,c';z)=V_t(c',z)-V_t(c,z)
$$
as the sum of its base terms that change and all perturbation term differences that depend on those coarse coordinates. Only at most a bounded multiple of $|I|$ base factors can change. The residual term difference sum converges absolutely and uniformly in $z$, because its terms are bounded by their oscillations and every responsive term's support contains the base of a changed coordinate. The chart norm gives a total bound $C|I|p_a$. Truncating to finitely many terms gives uniform local approximations to $D_t$ and its $t$ derivative. These functions are also uniformly continuous in the sense needed for convergent pairs $(c^{(n)},c'^{(n)})$ where the same finite change set $I$ is used throughout.

Tilt $\nu_{c,t}$ by $e^{-D_t(c,c';z)}$ and normalize. This bounded positive density changes each finite-cell Gibbs specification by exactly the terms of the new chart action: conditional on the free-cell exterior, all relative action terms independent of those free coordinates cancel in the conditional density, and all responsive ones add their original differences. By uniqueness the resulting law is $\nu_{c',t}$. Define
$$
 h_t(c,c')=-\log \mathbb E_{\nu_{c,t}}e^{-D_t(c,c';z)} .
 \tag{1}
$$
For three fields with finite pairwise changes, uniform absolute convergence ensures addition of the relative potential differences. The density identity just proved then gives
$$
 h_t(c,c'')=h_t(c,c')+h_t(c',c'').
 \tag{2}
$$
This is the exact pressure-ratio cocycle. It has no dependence on ordering a sequence of single coarse-link changes.

Continuity of (1) for a fixed finite change set follows from continuity of the Gibbs expectations of local approximations in Section 1 and the uniform tail bound for the insertion. Its expectation is bounded below by a positive constant on that class of changes, because the total relative potential is uniformly bounded. Taking logarithms preserves the continuity, uniformly in $t$ on the real interval. Coarse Haar at $t=0$ has constant relative action (AM5a), so $h_0(c,c')=0$, also obtained from the uniform finite-period projected Haar density bound of AM4 or AM5c.

### 3. Derivative convergence with explicit uniform tail control

For clarity take one changed coarse coordinate first, and use the insertion notation of AM5b:
$$
 A_i(t)=e^{-D_i^0-tD_i^1},\qquad F_i(t)=\mathbb E_{\nu_{c,t}}A_i(t).
$$
Section 4 of AM5b decomposes $A_i,A_i',A_i''$ into local radius pieces. The weighted sums at exponent $\lambda_a$ converge uniformly in the coarse values and in $t$. The single and double perturbation covariance/cumulant sums of AM5b (10)–(11) have volume-independent absolute bounds with polynomial radius factors. We give here their uniform tail consequence, which justifies differentiating the infinite ratio.

First truncate the insertion decompositions at a large radius $R_0$. A typical omitted sum with factor $(1+R)^k$ is uniformly bounded by the weighted insertion sum times $\sup_{R>R_0}(1+R)^k e^{-\lambda_a R}$, which tends to zero. This applies to direct expectations as well as the covariance and cumulant terms in (14) of AM5b. The bound is uniform for derivatives through order two.

For each remaining fixed local support $U$, when summing a covariance against a perturbation on box $W=Q'$, its bound is a constant times
$$
 \operatorname{osc}\phi_Q\,e^{-\lambda d(U,W)}.
$$
Outside a diameter cutoff or distance cutoff use half of the respective exponential for summation and the other half for the tail. In detail, choose a nearest vertex of each box to $U$, sum the weighted oscillations by the chart norm at that vertex, and sum over shells by their polynomial fourth-power counts. Terms with $D(W)>T$ cost at most an extra factor $e^{-\lambda_a T/2}$ after absorbing any fixed polynomial and using the remaining half of the norm weight. Terms with $d(U,W)>T$ cost at most a factor $e^{-\lambda T/2}$, with the remaining decay summing the shells. This proves uniform absolute covariance-sum truncation by finitely many boxes near $U$ of bounded diameter.

For the double third-cumulant sum, first use AM5b (10) to sum one of the perturbation factors, leaving the bound for the other box $V$ proportional to
$$
 \operatorname{osc}\phi_{Q_V}(1+R_U+D(V)+d(U,V))^4e^{-\lambda d(U,V)}.
$$
Its diameter and distance tails are uniformly summable by the same split exponent argument, using the polynomial factor in the chart norm and shell counts. If the other perturbation index leaves the finite set, exchange the two perturbation arguments of the third cumulant and apply this bound to it instead. The union bound covers all omitted double-index terms. This gives the required uniform absolute truncation of the entire second-derivative cumulant sum, as well as the first covariance sums. There are only finitely many unwrapped boxes with the retained bounded diameters in a fixed bounded neighborhood; periodic multiplicities may be lifted and counted by the same bounds.

For any sequence of finite-domain conditional chart laws tending locally to the infinite specification, their finite insertion derivative formulas (AM5b (14)) thus converge uniformly in $t$ through order two. Indeed truncate each insertion and the perturbation-index sums as above, apply the local joint continuity of expectations to the finitely many retained bounded continuous functions, and then remove the truncations uniformly. A finite-dimensional exhaustion of the chart with fixed exterior has local convergence uniform over such exterior values as needed, by the weighted comparison and the uniqueness proof of Section 1. When a contribution depends on distant exterior variables, their fixed prescribed values are included in the uniformly summable finite-domain potential; terms meeting only frozen variables cancel from the finite specification.

For periodic approximations that match a fixed coarse field on expanding regions, the same local convergence and tail argument holds. One can repeat the lifting comparison of AM5c Section 2 first in a large fixed chart ball around the retained support: short terms matching there are compared at frozen lifted exterior, long terms have uniformly small total oscillation, and hereditary boundary comparison makes the local result uniformly independent of the exterior when the ball grows. Let the periodic side tend to infinity with the matching region, then enlarge the fixed ball. Product-topology convergence of the coarse field for a fixed ball is sufficient, by the uniform kernel continuity in Section 1. The normalized single- or finitely-many-edge insertion differences themselves converge by their uniform local approximation; on the largest truncated supports there is no wrapping for large enough tori.

The elementary uniform derivative-limit theorem on a compact parameter interval (integrate each finite-volume derivative and pass the uniform limit) now makes $F_i(t)$ twice continuously differentiable and identifies both derivatives by the absolutely convergent formulas (14). The uniform positive lower bound permits the logarithm and its derivatives as well. This gives the pressure-ratio derivative limits used in AM5b Sections 4–5 and AM5l. For finitely many changed coarse links telescope their single-coordinate ratios by (2); all derivatives then have the same interpretation, with bounds summed over the fixed change set. The finite periodic derivatives of the relative log pressure converge to those of (1).

In particular the first derivative at Haar is the sum of local conditional mean differences in AM5b (16). The direct sum is absolute: terms depending on a changed coarse coordinate are bounded by their oscillation; other terms respond by at most a constant times their oscillation times $e^{-\lambda d(i,W)}$ by the hereditary fixed-parameter comparison. The preceding norm and shell argument makes the distant terms uniformly summable. For any fixed retained term the infinite mean is the Haar conditional expectation $T\Phi_Q$ of AM5a. This identifies the linear interaction term exactly.

### 4. Relative remainder, box decomposition, and gauge covariance

Define the relative remainder between any finitely differing pair by
$$
 R(c,c')=h_1(c,c')-h_0(c,c')-\partial_t h_t(c,c')|_{t=0}.
$$
It is a continuous cocycle on these pairs, by (2), the continuity in Section 2 and the derivative continuity and uniform limits of Section 3. Multiplication of the pairwise cocycle by the fixed Taylor coefficients preserves the cocycle property. For fields of finite nonidentity support, set $R(c)=R(I,c)$ with identity reference.

For any finite vertex box $Q$, let $c^Q$ keep exactly the internal links of $Q$ and replace the rest by identity. Form the endpoint-difference potential of AM5b (22) from $R(I,c^Q)$. This is a continuous function of the internal links. Its oscillation bounds and absolute interaction norm follow from the mixed-difference estimates and two-face telescoping of AM5b (or the quantified version in AM5l). On every containing box $Q_0$ the finite telescoping identity reads
$$
 \sum_{Q\subset Q_0}\Psi_Q(c)=R(I,c^{Q_0}),
$$
using the zero convention for invalid boxes. For an arbitrary pair $c,c'$ that differs on a finite edge set $I_0$, take exhausting boxes $Q_0$ eventually containing every changed edge. Then the difference of the right sides equals $R(c^{Q_0},c'^{Q_0})$ by the cocycle. It tends to $R(c,c')$ by the just-established continuity on pairs with the same prescribed finite change set. The left side differences converge absolutely to their full sum: only boxes containing at least one changed internal edge can contribute, and their summed oscillations are bounded by a sum over its finitely many endpoint vertices using the box norm. Therefore
$$
 \sum_Q[\Psi_Q(c')-\Psi_Q(c)]=R(c,c')
 \tag{4}
$$
on all finitely differing coarse configurations.

For arbitrary coarse gauge data $(g_y)$, transform the inside variables by the corresponding block conjugations and the crossings by their left and right block endpoint matrices. The reconstructed root, coarse field and chart variables transform covariantly by the source inverse. The base Jacobian factors are invariant under these unitary left/right translations and the product Haar reference is invariant. Individually gauge-invariant fine potentials retain their values on the transformed chart. The infinite unique chart specifications therefore transport under the product of these coordinate maps. This gives $h_t(gc,gc')=h_t(c,c')$, including arbitrary infinite gauge data and finitely differing field pairs. The same invariance holds for $R$ and its linear derivative term.

Average each box potential independently over the coarse gauge transformations at its vertices. Its support, continuity and oscillation bound are preserved. Equation (4) remains valid because it holds for every gauge-transformed pair, its right side is invariant, and the local difference sum is absolutely bounded by the same interaction norm. Thus integration over the product gauge transformations and summation of local differences can be interchanged. Constant normalizations likewise do not affect (4). This proves the fully infinite interaction representation and gauge invariance needed by AM5c.

One can also identify the actual infinite conditional chart law if desired. The original gauge-invariant fine Gibbs law in the small neighborhood is unique by the original-link comparison of AM6. Its periodic local limit passes through the local continuous projected chart map. For local continuous functions of the chart and coarse fields, finite-volume conditional expectations converge to the unique chart expectations uniformly on the retained local coarse neighborhoods by the comparison of Section 3. Test this equality against coarse cylinder functions and take the local fine limit; bounded-measurable disintegration follows by density. This identifies the same chart law as the conditional law of the actual infinite fine field. The finite-period and induced relative-action proof of AM5c already provides the projected Gibbs representation.

## Scope

The arguments use the sufficient fixed small-interaction hypotheses of AM5b, or the separately bounded Wilson-plus-residual family of AM5i. They address the infinite-pressure and relative-action details of the projected strong-coupling construction. The entry of a physically tuned weak-coupling tower into this family remains open.

## Review targets

Check (i) continuity of finite chart specifications and passage of their update identities to weak limit points, (ii) the exact finite-change tilt and its normalization in (1)–(2), (iii) the two independent index-tail truncations of the summed third cumulant, and (iv) the finite-box-to-infinite relative difference identity (4), including the interchange under gauge averaging. In the periodic step use only local lifting and conditional comparison, as in AM5c, before inferring global estimates.
