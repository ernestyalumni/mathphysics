# YM-AM5h. Whole-line resampling gives an explicit larger one-step Wilson split interval

## Proposed result

For the ordinary SU(2) Wilson measure on the fine four-dimensional periodic lattice and the projected average of Hexagon v7, the one-step chart comparison and split of YM-AM3 hold for the explicit interval
$$
 0\le\beta_W\le\frac1{25000}.
 \tag{1}
$$
Use the hereditary pinning class of YM-AM5g: arbitrary prescribed coarse coordinates and arbitrary additional fixed whole chart cells. The comparison uses resampling the entire free part of a single directional line. Conditional on other lines, the Wilson action on that line is still a one-dimensional nearest-neighbor action with private pair variables. This permits integrating the private variables and coupling only the inside columns before propagating a local change of one exterior cell.

For this class of Wilson inputs and pinning patterns, an exponential weighted column ratio below $3/4$ holds at exponent $\lambda=1/64$. This supplies the same all-function conditional maximal correlation, large-cube fiber inequality, collar/layer estimates and summed residual estimates used to prove the split. The interval (1) is much larger than the earlier conservative whole-cube perturbation radius. It remains a small fixed strong-coupling interval, and it concerns one step on an ordinary Wilson input.

## Labels

- **conjectured**: all new comparison and radius claims below, depending on the integrated Haar pair estimate of YM-AM5g and the reviewed chart geometry.
- **source-claims**: the projected chart, ordered tree and reconstruction at the previously checked locations, in particular Prop. 444. The Wilson factors are local fine plaquette traces in this chart.
- No numerical test, formal verification or model call was used.

## Evidence

### 1. Conditional line geometry of the Wilson action

Use directional cells $X_{i}=(u_i,z_i,c_i)$ along one coarse line in direction $\mu$ with fixed transverse coarse coordinates. Fix all cells of the other directional lines. Some coarse coordinates of the updated line may be prescribed and any whole cells may also be prescribed.

In block tree gauge an invariant fine plaquette is evaluated as the trace of its four gauge-fixed links. A link in direction $\mu$ is a tree identity, an active inside link, a private crossing, or the reconstructed root crossing of its pair. The last case depends on $(u_i,z_i,c_i,u_{i+1})$ only. The gauge-fixed active variables and reconstruction of other directions use their own directional cells.

The two parallel $\mu$ links of any fine plaquette have the same fine lower coordinate in direction $\mu$. If they lie within blocks, each has cell base $i$ at the corresponding coarse $\mu$ coordinate and uses only inside variables of its own line. If they cross a block boundary, their pair bases have that same coordinate $i$, and root reconstruction can use $u_{i+1}$ of the corresponding line. Thus any fine Wilson factor depending on the updated line can be assigned to index $i$ where its only possible free arguments are $(u_i,z_i,c_i,u_{i+1})$. There are at most sixteen fine $\mu$ links based in the block of this line at coordinate $i$: eight inside links and eight outgoing crossings. Each fine link belongs to six unit plaquettes in four dimensions. Every factor assigned to $i$ has at least one of those sixteen links, so at most 96 plaquettes are assigned there, overcounting harmlessly when both parallel edges are in the same pair.

In the normalization $S_p=1-W_p\in[0,2]$, the conditional line density with respect to its product Haar chart reference is therefore proportional to
$$
 \prod_i J_i^{-1}(u_i,z_i,c_i,u_{i+1})
          \exp[-V_i(u_i,z_i,c_i,u_{i+1})],
 \qquad 0\le V_i\le192\beta_W .
 \tag{2}
$$
Factors independent of the updated line can be dropped. This identity keeps the one-pair private variables at $i$ and only the inside column at the following position. It holds with arbitrary values on the other lines and arbitrary prescribed coarse values.

Inside each free interval of the line, integrate the private $z_i$ and any free $c_i$. YM-AM5g gives the corresponding integrated Haar pair bounds $m=512/1331$, $M=41/10$. By (2) the modified pair factors obey
$$
 m e^{-192\beta_W}\le K_i^{\beta_W}(u_i,u_{i+1})\le M .
 \tag{3}
$$
The first boundary factor of an open free interval may be arbitrary positive, since the previous whole cell is fixed. The last pair may have a prescribed next inside column. These are the endpoint configurations already allowed in the line reveal argument.

### 2. Exponential endpoint coupling on a conditional line

Put $\theta=(m/M)e^{-192\beta_W}$. By (1), $192\beta_W<1/125$ and $\theta\ge(5120/54571)(124/125)>9/100$. Set $q=1-\theta<91/100$. Under (3) the reveal minorization of YM-AM5g holds for both directions even after prescribed endpoint conditions. When the first boundary cell changes, the inside column at distance $s\ge1$ from that endpoint has mismatch probability at most $q^{s-1}$. Couple private coordinates given the inside columns, independently pair by pair, identically when both neighboring inside columns agree. The probability of a whole-cell discrepancy at distance $s$ from a changed **left** endpoint is consequently bounded by $(1+q)q^{s-1}$ (and one), because its private variables use its own and following inside column. For a changed **right** endpoint use the reversed reveal; at $s=1$ the cell discrepancy is bounded by one, and at $s\ge2$ by $(1+q)q^{s-2}$. The latter indexing explicitly includes the effect of the following, possibly mismatching column.

Let $\lambda=1/64$. Consider a contiguous line segment $I$ of at most three positions, with prescribed values at its unfree coordinates, on which two conditional laws may have different marginals. Suppose their outside-$I$ line specifications coincide when the values on $I$ agree. Couple the free variables of $I$ maximally. On the event that they differ, one can couple the rest by the two endpoint estimates just given. Common prescribed full cells further partition the outside into free intervals. Only a free interval adjacent to the changed segment endpoint can respond. If the rest of a periodic line forms one interval with two changed boundaries, telescope the changes and use both endpoint estimates.

For a fixed exterior source cell $j$, assume the segment is within base distance one of $j$ in maximum norm, and the line's transverse coordinates are within one of those of $j$. Weight each free cell $k$ of the line by $e^{\lambda d(k,j)}$ with $d$ the torus maximum distance. On $I$ the total possible weighted cost is at most $3e^\lambda$. At arc distance $s\ge1$ from a segment endpoint, the base distance to $j$ is at most $s+1$. The left-end and right-end tail bounds sum to at most
$$
 \frac{(1+q)e^{2\lambda}}{1-qe^\lambda}
 +e^{2\lambda}+\frac{(1+q)e^{3\lambda}}{1-qe^\lambda}
 =\frac{e^{2\lambda}(2+q+e^\lambda)}{1-qe^\lambda}.
$$
The torus distance is no greater than the corresponding arc distance. Using $q+e^\lambda<2$, the total weighted discrepancy conditional on the segment-mismatch event is at most
$$
 H=3e^\lambda+\frac{4e^{2\lambda}}{1-qe^\lambda}<58.
 \tag{4}
$$
Indeed $e^{1/64}\le64/63$, so the right-hand upper bound obtained by replacing $q$ with $91/100$ is less than 58. This cost bound is uniform in the line length, all already fixed cells, and the prescribed coarse values. Measurable conditional couplings may be taken by the continuous-in-TV finite-parameter approximation of AM5b, and telescoping two boundary changes uses the triangle inequality for the weighted Hamming transport cost.

### 3. Response of a whole line to an exterior cell change

Consider two outside configurations differing at one free directional cell $j$, and a line $\mathcal L$ different from the line containing $j$. Let
$$
 D_{\mathcal L,j}=\sum_{p:\,j\in\operatorname{supp}(p),\
                    \mathcal L\cap\operatorname{supp}(p)\ne\varnothing}
                  \operatorname{osc}(\beta_W S_p).
$$
Supports here are chart-cell supports. A fine Wilson plaquette in the chart is supported within the projected vertex box of its four fine corners (AM6 Section 1). Thus the base diameter of its support is at most one. All affected cells of $\mathcal L$ lie within one base position of $j$, inside a line segment $I$ of length at most three. If no affected free cells are present, the line conditional laws agree.

The difference of conditional log potentials on the line depends only on the free variables of $I$ and has oscillation at most $2D_{\mathcal L,j}$. The conditional law of the rest given $I$ agrees for the two line specifications when the values on $I$ agree. The marginal TV distance on $I$ is at most $D_{\mathcal L,j}/2$. To verify this bound, interpolate between the two line laws by multiplying the first density by $e^{-tV}$ and normalizing, where $V$ is their potential difference. For any event $E$, the derivative of its probability is $-\operatorname{Cov}_t(\mathbf1_E,V)$. Its magnitude is at most $\operatorname{osc}(V)/4$ by the elementary variance bounds for a Bernoulli variable and a bounded real variable. Integrate from zero to one and take the supremum over events. This also bounds the marginal TV.

Couple $I$ maximally and propagate the discrepancy on its mismatch event using Section 2. The response of the line update to the exterior cell change therefore has weighted expected Hamming cost at most
$$
 C_\lambda(\mathcal L,j)\le \frac H2 D_{\mathcal L,j}.
 \tag{5}
$$

We now sum (5) over all updated lines except the one containing $j$. A directional chart cell at base $y$ can affect its eight fine inside links, eight current pair crossings and the one previous root crossing whose reconstruction uses its inside variables. This is at most seventeen fine links; some are tree-fixed or independent of the changed chart coordinates, which can only decrease the count. Each of these belongs to six fine plaquettes, hence at most 102 affected plaquettes. Each such plaquette has two parallel edges in each of its two orientations. Root reconstruction uses cells of the line containing that root crossing. Thus each plaquette can depend on at most four directional lines, one of which is the line containing $j$. Finally $\operatorname{osc}(\beta_W S_p)\le2\beta_W$. Consequently
$$
 \sum_{\mathcal L\ne\mathcal L_j}D_{\mathcal L,j}\le3\cdot102\cdot2\beta_W=612\beta_W .
$$
Using (1), (4) and (5) gives the uniform weighted column ratio
$$
 \boxed{
 \sup_j\sum_{\mathcal L\ne\mathcal L_j} C_\lambda(\mathcal L,j)
 \le306H\beta_W<17748/25000<3/4.}
 \tag{6}
$$
These estimates hold under all common pinning patterns in the stated class.

### 4. Hereditary comparison and the split

For a changed frozen coarse coordinate at $j$, its own line's changed Jacobian factor is supported on cell $j$ and its next inside column, in addition to the Wilson factors counted above. For a change of a prescribed whole cell at $j$, the Jacobian factors at it and immediately before it can change as well. In each case the affected free coordinates on its own line are within the three-position segment centered at $j$. Couple that segment with mismatch probability bounded by one and apply (4) outside. The own-line weighted source cost is at most $H$; the other-line source cost is bounded by the column ratio (6). Thus total weighted injection for a single changed fixed parameter is at most 59, independently of the torus and the frozen pattern. This also treats prescribed coarse coordinates whose remaining cell coordinates are free.

The weighted minimal-coupling argument of AM3 Section 4 now uses the resampling blocks consisting of the free cells of each directional line. Each free cell belongs to exactly one such update block. For target set $T$ take weights $w_i=e^{-\lambda d(i,T)}$. In replacing one block's coupling, each exterior free discrepancy at $j$ can be paid by its response cost using $w_i/w_j\le e^{\lambda d(i,j)}$, already bounded in (6). Summing over line blocks gives
$$
 \mathbb E\sum_i w_i\mathbf1_{X_i\ne X_i'}
 \le (3/4)\mathbb E\sum_i w_i\mathbf1_{X_i\ne X_i'}
       +59w_s
$$
for two specifications differing at the one fixed parameter $s$. The usual minimization and conditional replacement construction is legitimate for the compact finite chart law with continuous positive conditional densities. The weighted mismatch on $T$ is bounded by the total weighted mismatch, proving
$$
 \mathbb E\#\{i\in T:X_i\ne X_i'\}\le236 e^{-d(s,T)/64}.
 \tag{7}
$$
Multiple fixed discrepancies follow by telescoping, including conditioning on all exterior cells of an arbitrary cube or on any specified full-cell supports. The argument with weight exponent zero is included by dropping the weights in the same column and source estimates.

The rest of AM3 uses only this hereditary comparison, local chart structure, and the geometric and algebraic split steps:

- The alternating conditional expectation argument gives all-function conditional maximal correlation at most $\min(1,236e^{-d/64})$ under the stated pinning class.
- For a cube update of side $u$, a discrepant exterior cell can affect its conditional law only within base distance one, by (2) and the projected fine support diameter bound. The expected response is at most 236 by (7) with the whole cube as target. There are at most $(u+2)^4-u^4\le80u^3$ adjacent translates. The large-cube resampling gap argument gives a block Poincare factor $1-18880/u$ for sufficiently large fitting $u$. Nested conditioning yields the fiber inequality (F) with constant tending to one.
- The fine exterior localization and coarse touched-layer separation give (S) and (L) by (7) and the all-function correlation proof of AM3. Freeze arbitrary coarse complements first and enlarge each observed chart-support region to whole cells as there.
- The original Wilson conditional specification has local exterior dependence; AM3 Section 6 gives (D) uniformly with its exponential correlation bound replaced by (7). The normalized unequal-charge split algebra then gives $C_A$ bounded and $C_B=(N/(2n))^4[1+O(\log N/N)]$ on fitting sufficiently large cubes.

All the constants and arguments in these conclusions are uniform at the radius (1). Their geometric details are the same as those audited in AM3 and AM6, rather than new assumptions about the projected conditional law.

## Scope and subsequent test

One may use the same line argument whenever the fine interaction conditioned on other lines still has pair form (2) and suitable uniform local oscillation and cross-line support bounds. General long-range induced interactions can break that pair form, so further RG iterations at the outer part of (1) require a separate uniform interaction control. The small-neighborhood contraction of AM5b remains a distinct result. This proof improves a fixed Wilson one-step radius without extending to rising physical coupling.

Independent review should check the assignment of each Wilson factor to a pair index of the updated line, the count of seventeen affected fine links per cell and four line supports per plaquette, the reversed-endpoint discrepancy indexing in Section 2, the localized marginal-TV coupling when $I$ contains prescribed cells, and the weighted minimal-coupling sum over line updates. The rational constants in (6)–(7) then follow directly.
