# YM-LEM8ur — Adversarial same-family audit of the conditional local reset

## Result

Reviewed the paper candidate YM-LEM8u at 92312dc16. **Same-family paper verdict: accept the conditional reset and eligible-cluster statements**, with only the scope clarifications below. The global localized coercivity, finite reset, density comparison and sequential cluster bounds survive the audit. The conditional tail is for fixed coarse data and reset neighborhoods free of any externally prescribed independent chart cells. It neither conditions on an arbitrary fine-link pin inside those neighborhoods nor establishes all-function covariance control of the random failure pattern.

I derived explicit, conservative constants for the two local energy estimates directly from the source chart. The global witness bound can use $C_0=6000\pi^2$ with type-zero witness incidence at most five, and witness supports within one coarse cell of their bases. For the upper local reset cost, a constant $C_1=528$ with range enlarged to four works in the stated angle normalization. These constants are not optimized.

This is an independent mathematical check within the Codex model family, not the required cross-family review. The new result remains conjectured under the program truth standard.

## Evidence

### 1. Source identity and global type-zero/type-one witnesses

Opened Hexagon v7 main.tex:25091–25124 (Definition 328 and adjacent lemma), 32939–32978 (projected average), 33059–33090 (global inverse and path sensitivity), and 33354–33403 (Proposition 444). The source counts 17 active inside links and 32 crossing links at each block, four of the latter solved root links, leaving exactly 45 independent chart links. The projected inverse acts within a single directional pair and involves its two block inside columns and private crossings. The independent chart law at each prescribed coarse value is positive with the claimed product of inverse local Jacobians.

In the ordered tree, a path from the root to a site raises its nonzero coordinates in increasing direction order. For any active inside link in direction $\mu$, compare the tree path to its endpoint with the tree path to its starting point followed by that link. The appended $\mu$ step can be moved to its ordered position by at most three interchanges across higher-direction steps. Each interchange replaces a two-edge path by the other route in one elementary square wholly inside the original block. For actual SU(2) variables the ratio of these two path products is a conjugate of that plaquette holonomy. The angle triangle inequality gives the global bound, including large angles.

Put $E_0(y)=\sum_{p\text{ type zero in }y}\theta_p^2$ and $E_1(y,\mu)=\sum_{p\text{ type one crossing pair }(y,\mu)}\theta_p^2$. Every inside active link of $y$ has squared angle at most $3E_0(y)$ from the preceding at-most-three plaquette route. For an adjacent transverse crossing offset step in pair $(y,\mu)$, the type-one plaquette relates the two crossings after multiplication by their two transverse inside links, one in each block. Taking distances and telescoping at most three such steps from root offset zero gives
$$
 d(\ell_a,g)\le \sqrt{3E_1(y,\mu)}+3\sqrt{3E_0(y)}
                                 +3\sqrt{3E_0(y+e_\mu)} .
$$
Write $E_*=E_0(y)+E_0(y+e_\mu)+E_1(y,\mu)$. Cauchy-Schwarz then gives $d(\ell_a,g)^2\le81E_*$. This derivation uses neither a logarithmic linearization nor any smallness of the coarse link.

The projected exponent is the average over fourteen path terms with coefficient $1/16$. Projection of the SU(2) relative path to its imaginary quaternion part has norm at most that relative path's angle. Each path angle is at most $d(\ell_a,g)$ plus the corresponding inside angle. Thus another Cauchy-Schwarz bound gives
$$
 \begin{aligned}
 d(c,g)^2&\le |A|^2\\
 &\le\frac{28}{256}\sum_{a\ne0}
       \big[\theta(u_a)^2+\theta(w_a)^2+2d(\ell_a,g)^2\big]
 \le127E_*.
 \end{aligned}
$$
It follows that $d(\ell_a,c)^2\le416E_*$ for each non-root crossing. Summing the seven private crossing terms of each pair and the 17 inside terms of a cell gives the conservative bound
$$
 w_y\le12000\big[E_0(y)+\sum_\mu E_0(y+e_\mu)+\sum_\mu E_1(y,\mu)\big].
$$
In fact the coefficient of $E_0(y)$ is at most $51+4\cdot7\cdot416=11699$, and every neighbor and pair coefficient at most 2912. Use $\theta^2\le(\pi^2/2)(1-\cos\theta)$, valid on the full SU(2) angle range, to obtain (1) of the reviewed note with $C_0=6000\pi^2$.

All witnesses have supports in the relevant block for type zero, or the two blocks of their pair for type one, including root reconstruction. The incidence count is at most five for a type-zero witness (its own cell and the four predecessor cells), and one for a type-one witness. Thus this localized witness bound really does fit the reset geometry. It also demonstrates that there cannot be a nontrivial fine-chart failure with every type-zero and type-one plaquette flat.

### 2. Fixed-reference comparison and reset upper cost

At the reference $R(c)$ all inside links are identity and every crossing of a pair, including the reconstructed root, equals its coarse value. The type-zero and type-one reference holonomies are identity; a type-two fine plaquette is exactly the corresponding coarse plaquette, up to orientation and trace cyclicity. This includes periodic seams by using the fine positive link bases and their coarse blocks.

For the fixed-$c$ comparison to $R(c)$, Theorem 441(iii) bounds the root crossing distance by the sum of the seven private crossing deviations plus one half of each of up to fourteen inside deviations of the pair. The square is bounded, by weighted Cauchy-Schwarz, by $10.5$ times the sum of squared participating independent-link deviations. Summed over affected root crossings, every non-root independent crossing can occur in at most one such sum and every inside variable in at most two. Hence the sum of squared root deviations is bounded by $21\sum w_h$ over all participating cells. The other active-link deviations have total squared sum at most $\sum w_h$; tree links have zero deviation.

A plaquette's distance to its reference holonomy is bounded by the sum of its four link deviations. If its reference angle is at most $\delta$, then
$$
 S_p(z')\le\delta^2+4\sum_{e\in p}d(U_e(z'),U_e(R(c)))^2 .
$$
Each fine link is in at most six plaquettes. Each coarse block is the base block of at most 96 positively oriented fine plaquettes. The source chart support of a fine plaquette lies within two blocks of its base block, so any plaquette meeting a cell set $B$ has all participating chart coordinates within four blocks of $B$. Choose $R\ge4$ so $B^+$ also contains the relevant reference coarse plaquette bases. Then the bound just derived yields
$$
 \sum_{p\text{ touching }B}S_p(z')\le
 528\sum_{h\in B^+}w_h(z')+96\delta^2|B^+|,
$$
which is (2) of the reviewed note with $C_1=528$. This provides a direct uniform estimate using the actual compact source inverse, without any Hessian enlargement argument.

For the reset construction, the radius-$2jR$ witness supports are contained in the radius-$(2j+1)R$ reset cube $B_j$. Summing the preceding coercivity bounds with incidence five yields its old touched action at least $\gamma_1 M_j$, $\gamma_1=1/(5C_0)$. Witnesses with empty free support are identically flat here, so they contribute zero. The shell mass of the unchanged coordinates in $B_j^+\setminus B_j$ is bounded by $M_{j+1}-M_j$.

Choose $\eta>0$ with $C_1\eta\le\gamma_1/4$. The contradiction between geometric growth of $M_j$ from $b^2$ and its fixed cell-volume upper bound gives a $j<J$, with $J$ independent of volume, satisfying (3). The reset replacement changes precisely independent coordinates of $B_j$; root crossings can also change just outside but every corresponding changed action term is counted by the touching support. Choose the fixed reset Haar-ball radius and the fixed local coarse angle threshold to bound their combined squared-volume cost by $\gamma_1 b^2/4$, uniformly for this finite family of cubes. Then the new touched action is at most $\gamma_1 M_j/2$, proving the energy decrease (5). The prescribed fitting condition is more than enough for these radii. No step resets a prescribed variable, because the free chart region contains the full reset neighborhood.

### 3. Density comparison and conditional tail

Fix the entire coarse field $c$ and arbitrary chart exterior values of a region containing the reset cube and its neighborhood. By Proposition 444 the conditional law on $B_j$ after further fixing its entire exterior has density relative to probability Haar of its independent group coordinates proportional to the product of the Wilson exponential and positive inverse Jacobians. The latter have a bounded ratio between two assignments differing only in $B_j$, since each affected factor lies in a fixed enlargement and is uniformly positive and finite globally.

For the event $E_j$ (bad target and successful shell inequality), at each fixed exterior and for every point $z\in E_j$ and every reset-ball point $z'\in G_j$ the unnormalized density inequality is exactly the one asserted after (5). Integrating first over $z'$ gives a pointwise bound on the old density by $C_J e^{-\beta_W e_*}\operatorname{Haar}(G_j)^{-1}\int_{G_j} f$. Integrating over the conditional old event and using its Haar measure at most one, then dividing by the full denominator at least $\int_{G_j}f$, gives the claimed probability bound. This comparison uses the full conditional normalization, even when the old event depends on the coordinates to be reset. The replacement ball lies in the free product group space, independent of the exterior fine values. There are finitely many $j<J$, so summation proves (6) uniformly. A cell outside the individual radius-$b$ chart has $w_i\ge b^2$; its failure event is a subset of the energy-threshold event controlled there.

### 4. Packing, conditional cluster bound, and scope

At fixed $c$ eligibility is a deterministic coarse condition for each center. Pick a maximal set from any prescribed eligible set of $k$ sites with pairwise max-distance greater than $2R_*$. The maximality and the volume of the deleted neighborhood give at least $\lceil k/(4R_*+1)^4\rceil$ centers. Their reset neighborhoods and in particular their bad-cell center coordinates are disjoint. For each center the event that the other selected centers fail is measurable outside its own reset neighborhood. Conditional probability (6) and successive conditional expectations therefore give (7) without any independence. Shared exterior pins outside the chosen neighborhoods do not change this argument.

Any connected component of eligible bad cells containing the root and of size at least $k$ has a connected subset of exactly $k$ containing the root; it can be grown along a spanning tree. Each connected subset of size $k$ has a rooted depth-first traversal of length $2(k-1)$ with nearest-neighbor steps. The possible walks upper bound the number of sets, giving $8^{2(k-1)}$ in four dimensions. Union bound with (7) then proves (8), for the eligible region only. Choosing sufficiently large fixed $\beta_W$ absorbs the animal count and fixed prefactor into an exponent proportional to $\beta_W k$. The stated physical-box union bound follows when all tested neighborhoods fit and the number of roots is bounded by a constant times $a^{-4}$.

The conclusion is conditional on the full coarse field and excludes noneligible locations from the claimed bad-component probability. The estimate of noneligible coarse regions and the law of the random bad information remain additional tasks. In particular conditional single-cell tails and connected failure suppression alone cannot control normalized all-function correlations, since such functions may concentrate on rare events; a separate local mixing/counterexample note is the next packet.

## Not done / not checked

- Same-family audit only. The source and number estimates above were checked by hand; no new measurement or formal verification.
- The conditional tail under arbitrary pins inside the reset neighborhood is not a claim of LEM8u.
- No uniform compact-fiber gap, all-function screening along physical scales, or continuum implication was established by this audit.
