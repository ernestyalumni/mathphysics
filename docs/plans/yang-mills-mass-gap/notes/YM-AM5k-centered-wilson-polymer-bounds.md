# YM-AM5k. Centered plaquette polymers and sharper analytic convergence constants

## Proposed result

Refine the projected Haar polymer expansion of YM-AM5j in the uniform Wilson direction by centering each individual Boltzmann factor at its constant projected Haar expectation. Singleton polymer activities then vanish at every coupling in the analytic disk. Sharper geometry counts and tree sums give convergence on the larger explicit complex disk
$$
 |\beta|\le 4\cdot10^{-6}.
 \tag{1}
$$
The resulting induced interaction is analytic on the interior of that disk in the exponential box norm of weight $\gamma_*=1/128$ and has a direct bound $\|\Theta(\beta)\|_{\gamma_*}\le C|\beta|^2$ there and on its boundary. Its real local relative-action interpretation is the same as in AM5j.

## Labels

- **conjectured**: this refinement and the resulting explicit radius, conditional on the polymer identity and local action proof of AM5j.
- No measurement or formal verification was used. All new estimates below are arithmetic or combinatorial.

## Evidence

### 1. Exact centering

By AM5a every gauge-invariant observable supported on one fine cell has a constant conditional expectation given the coarse field at Haar. This applies to $\exp(\beta W_p)$ for any complex $\beta$, by its bounded continuous real and imaginary parts or directly by linearity. Averaging the conditional constant over the coarse Haar law shows that it equals
$$
 z_\beta=\mathbb E_\lambda e^{\beta W_p},
$$
independent of the position and orientation of the fine unit plaquette. As $\mathbb E_\lambda W_p=0$, $|z_\beta-1|\le r^2/(1-r)$ for $r=|\beta|<1$, by the exponential series estimate and $|W_p|\le1$. In particular $z_\beta$ is nonzero on the disk used here. Replace the insertion by
$$
 f_p=\frac{e^{\beta W_p}}{z_\beta}-1 .
$$
Its conditional mean vanishes exactly. The finite-support conditional partition ratio differs from that of AM5j by the scalar $z_\beta^{-|S_0|}$, which has no effect on the normalized projected interaction. For $r\le10^{-4}$,
$$
 |f_p|\le \frac{r(1+r)}{1-r-r^2}\le (1001/1000)r=:a.
 \tag{2}
$$
This uses $|e^{\beta W_p}-1|\le r/(1-r)$ and the bound on $z_\beta-1$ above.

A single fine plaquette marks at most one pair per directional line, so a singleton polymer has no line bridge. Its weight is the conditional expectation of $f_p$, identically zero. Omit these polymer types. The compatible-polymer identity, its bridge weights and the local action interpretation otherwise remain those of AM5j. Every nonzero polymer now contains at least two occupied fine plaquettes.

### 2. Geometry counts

A fixed marked pair of a directional line is marked by at most 72 fine plaquettes. Indeed, for any chosen transverse plaquette direction there are two choices of fine lower coordinate in the pair's direction, four choices in the remaining two directions, and three lower positions in the transverse direction whose two parallel fine links meet the coarse base block in that direction. Over the three transverse directions this gives
$$
 2\cdot4\cdot3\cdot3=72 .
$$
This count includes inside and crossing links, and allows tree-fixed links to create marks. A line node is the endpoint of two pairs and is marked by at most 144 fine plaquettes.

A fine plaquette marks at most four pairs and at most eight inside nodes as before. Overlap tree tags from one plaquette to another sum over the three pairs meeting a marked pair (itself and the pairs adjacent at either endpoint), with at most 72 plaquettes per choice. Thus the total neighbor count of this type is at most $4\cdot3\cdot72=864$.

For a selected unmarked gap bridge, its endpoint at a marked pair can depart only outward from the marked edge. If the bridge instead left along the marked pair it would not be an unmarked bridge. Similarly at the target endpoint it must meet a marked pair extending outwards away from that gap, with at most 72 target plaquettes per such pair. This gives at most one departure direction per each of the eight marked nodes of the source plaquette, and weight $2q_t^g$ for distance $g\ge1$ as in AM5j. With $q_t=qe^t$ and $r_t=q_t/(1-q_t)$ the sharpened sum of possible neighbor tree-tag weights is
$$
 C_t=864+1152 r_t .
 \tag{3}
$$
Dropping the consecutiveness and occupancy constraints on possible gap bridges only enlarges this upper bound. If a specified node is in the interior of a selected bridge, its two outward endpoints each have at most 72 marked plaquettes, so the total weighted endpoint-tag choices are at most
$$
 2\cdot72^2 r_t^2=10368 r_t^2 .
 \tag{4}
$$

There is also one fewer optional-bridge factor per occupied plaquette in the tree bound. To see this for a spanning tree of $n$ plaquettes with $r_0$ selected-bridge tree edges, orient the tree from its root and add its plaquettes in parent-before-child order. Each overlap tree edge makes at least one of the child's marked intervals merge with an already present marked interval. There are $n-1-r_0$ such overlap tree edges. Starting from the upper count of four intervals per plaquette, the number of connected marked intervals on all lines is thus at most $3n+1+r_0$. There is at least one occupied line, so the total number of gaps is at most $3n+r_0$; the $r_0$ forced tree bridges are distinct gaps. At most $3n$ optional gaps remain. Consequently the optional choice sum is bounded by $(1+2q_t)^{3n}$. Together with $|F|\le8n+\sum_b g_b$, the effective activity per occupied plaquette becomes
$$
 \bar a=a e^{8t}(1+2q_t)^3 .
 \tag{5}
$$
This upper counts possible extra bridges independently, which is permitted for the absolute estimate.

### 3. Labeled tree sums and footprint anchoring

Let $\rho=11/4>e$. A connected polymer with $n\ge2$ distinct occupied plaquettes admits a tagged spanning tree on them as before. When a prescribed occupied plaquette is chosen as root, label it by 1 and label the other $n-1$ distinct plaquettes. Each configuration is counted $ (n-1)!$ times by such labelings before summing spanning trees. Each rooted labeled tree contributes at most $C_t^{n-1}$ by the recursive neighbor assignment bound, allowing repeated assignments in the upper estimate. Cayley's tree count, obtained for example by the length-$n-2$ Prüfer leaf-removal code, gives
$$
 \frac{n^{n-2}}{(n-1)!}\le \rho^{n-1}.
$$
Indeed for $n\ge3$ the factorial lower bound $(n-1)!\ge((n-1)/e)^{n-1}$ gives an upper ratio $e^{n-1}e/n\le e^{n-1}$; for $n=2$ the ratio equals one. The tagged bridge choices and optional factors have already been included in (3), (5). Therefore with $x=\rho C_t\bar a<1$, the weighted sum through a prescribed occupied plaquette is at most
$$
 \sum_{n\ge2}\bar a^n(\rho C_t)^{n-1}
   =\frac{\bar a x}{1-x}.
 \tag{6}
$$
The missing $n=1$ term uses exact centering.

For an interior-bridge anchor, prescribe its two outward endpoint tags and force that bridge into the spanning tree as in AM5j. Root the labeled assignment at these two specific plaquettes, with labels 1 and 2, and label the remaining distinct plaquettes in $(n-2)!$ ways. Among the $n^{n-2}$ trees on $n$ labels, the number containing that specified edge is $2n^{n-3}$: symmetry assigns the same count to every possible edge and each tree contains $n-1$ edges. For $n=2$ this formula gives one. The ratio
$$
 2n^{n-3}/(n-2)!\le \rho^{n-1}
$$
follows for $n\ge6$ from the factorial lower bound and $(n/(n-2))^{n-2}\le e^2$, giving at most $e^{n-1}(2e/n)$. For $n=2,3,4,5$ the respective ratios are $1,2,4,50/6$, each less than $\rho^{n-1}$. Cutting the forced edge leaves two rooted trees at its endpoints, whose other neighbor-tag weights sum to at most $C_t^{n-2}$. Thus the remaining weighted sum for a fixed anchor bridge choice is bounded by
$$
 \sum_{n\ge2}\bar a^n\rho^{n-1} C_t^{n-2}
   =\frac{\rho\bar a^2}{1-x}.
$$
Combining both footprint cases with (4) and the 144 root plaquette bound gives
$$
 \boxed{
 \sup_o\sum_{\Gamma:o\in F(\Gamma)}\sup_c|w_\Gamma(c)|e^{t|F(\Gamma)|}
 \le S_t=144\frac{\bar a x}{1-x}
            +10368 r_t^2\frac{\rho\bar a^2}{1-x}.
 } \tag{7}
$$
These tree counts merely overcount descriptions of connected polymers. Each actual polymer has at least the required number of labeled tagged tree descriptions after rooting, so the factorial divisions are legitimate. Additional assignments violating consecutiveness, distinctness or compatibility only increase the sum.

### 4. The explicit analytic disk and quadratic norm

Use $t=1/16$ and $s=b=1/32$ in the split of the footprint tilt for the logarithmic cluster bound of AM5j. Recall $q=819/1331$. Since $e^{1/16}\le16/15$,
$$
 q_t\le13104/19965<657/1000,\quad
 r_t<191/100,\quad C_t<3065.
$$
Also $e^{1/2}<33/20$ (for instance sum the exponential series through order five and bound the rest geometrically) and
$$
 e^{8t}(1+2q_t)^3
 <(33/20)(1157/500)^3<41/2 .
$$
At the radius (1), (2) and (5) give $\bar a\le83\cdot10^{-6}$. Consequently
$$
 x\le(11/4)3065\cdot83\cdot10^{-6}<7/10,
 \qquad
 10368 r_t^2<38000.
$$
Using these conservative fractions in (7) yields
$$
 S_t\le 144(83\cdot10^{-6})\frac{7}{3}
       +38000\frac{(11/4)(83\cdot10^{-6})^2}{3/10}
 <1/32=s .
 \tag{8}
$$
The logarithmic cluster convergence and its anchored exponential bound follow exactly from AM5j (8)–(9) at these new $s,b$ values. Equation (7) also shows $S_t\le C_1 |\beta|^2$ uniformly throughout the disk: both its terms contain $\bar a^2$, and $1-x\ge3/10$.

Choose weight $\gamma_*=b/4=1/128$. The box assignment and norm summation of AM5j Section 5 yield
$$
 \|\Theta(\beta)\|_{\gamma_*}
 \le 2S_t\sum_o e^{-(b-2\gamma_*)d(o,0)/2}
 \le C_2 |\beta|^2 .
 \tag{9}
$$
The directional-node sum is finite on the infinite four-dimensional lattice. The same absolute cluster majorant gives analytic dependence in the interaction norm for the disk's interior and uniform convergence on its compact subdisks. Thus (9) gives direct quadratic norm control in this Wilson direction as well as all higher Taylor coefficients. For the local induced relative-action interpretation, the scalar normalization in Section 1 cancels in each finite-support density ratio, so the exhaustion and local-pressure limit of AM5j apply unchanged.

## Review targets and boundary

Independently verify the 72-count for a marked pair, the one-outward-endpoint constraint of selected bridges, the interval-merging argument that bounds optional gaps by $3n$, and the factorial normalization of both tagged spanning-tree sums. The analytic radius depends on exact centering of the full individual plaquette Boltzmann factor by AM5a, not on an asymptotic first derivative alone.

The estimate is for the uniform Wilson input direction near Haar. It supplies a constructive interaction series and quadratic norm control, while compatibility with the larger outer Wilson-plus-residual neighborhood and repeated physical blocking remains to be proved.
