# YM-AM5j. An absolutely convergent local cluster expansion of the projected Wilson action at Haar

## Proposed result

For the projected SU(2) map of Hexagon v7, the uniform fine Wilson coupling direction admits an analytic induced interaction in an exponential vertex-box norm on a nonzero complex disk about Haar. A candidate explicit disk is $|\beta|\le10^{-7}$. The representation uses the inside-column Markov chains of the Haar conditional chart. They have a simple independent Haar reset part, so their unmarked line bridges can be split into a rank-one kernel and an exponentially small signed kernel.

This yields a connected polymer expansion of the coarse logarithmic density, with explicit uniform activity bounds and local support diameter control. For sufficiently small real Wilson coupling the analytic interaction represents the actual projected local relative action. The linear term vanishes by AM5a; the quadratic term is the one analyzed in AM5e–AM5f. Higher coefficients can also be obtained from local polymer moments. The expansion is for the uniform fine Wilson direction; the general interaction-space contraction remains a separate result.

## Labels

- **conjectured**: the new polymer construction, counting, analytic norm estimates and local pressure identification, pending independent review.
- **source-claims**: the projected chart at Haar and exact root inverse as in the earlier AM5 notes.
- No numerical experiment, hosted computation or formal verification was used. The activity constants below follow by elementary inequalities.

## Evidence

### 1. Haar conditional inside chains with a reset kernel

Use the integrated pair density $K_c(u,w)$ of AM5g (3). Its lower bound is
$$
 m=512/1331,\qquad q=1-m=819/1331<1.
$$
In fact $K_c$ is bistochastic with respect to product Haar on inside columns. Fix $u$ and integrate $w$ and the non-root crossing variables. For each active offset the two paths $p=u\ell,q_a=\ell w$ are independent Haar: first $\ell$ makes $p$ Haar, and then independent $w$ makes $q_a$ Haar conditional on it. Tree-type offsets have the two paths equal to one Haar crossing. These collections and the root are independent across offsets. Their joint law is independent of the fixed $u$. The projected link distribution is Haar by endpoint covariance (indeed right multiplication of all paths and the root preserves this joint law). This gives $\int K_c(u,w)dw=1$, for every $c,u$, by continuity of the densities. The analogous argument with $w$ fixed and $u$ integrated gives $\int K_c(u,w)du=1$.

On an infinite coarse directional line with fixed coarse links $c_i$, construct a Markov chain of inside columns with transitions $K_{c_i}$ and Haar one-site marginals. Both transition normalization identities guarantee consistency on all finite intervals. Given the inside columns, draw each non-root crossing vector independently with conditional density $J_i^{-1}/K_{c_i}$ at its pair. This is a normalized private-variable conditional law and gives exactly the conditional nearest-neighbor chart specification. The uniqueness argument of AM5a identifies it with the original infinite Haar field conditioned on all coarse data. Different directional lines are independent in this conditional chart law.

Let $P$ denote the integral kernel of density one, the transition to an independent Haar column. We have
$$
 K_{c_i}=mP+qQ_i,
$$
where $Q_i$ is a positive bistochastic kernel. A product of $g$ consecutive unmarked pair transitions thus has the exact decomposition
$$
 K_{c_i}\cdots K_{c_{i+g-1}}
 =P+R_{i,g},\qquad
 R_{i,g}=q^g(Q_i\cdots Q_{i+g-1}-P).
 \tag{1}
$$
Here the signed kernel has both its row and column absolute integrals at most $2q^g$. This follows from positivity and normalization of each $Q_i$ and its product. All these kernels are local functions of the coarse links of their line segment. The private-variable conditional law is normalized at prescribed inside endpoints, so it will carry no volume penalty in the expansion.

### 2. Exact finite-insertion polymer identity

Take a finite set $S_0$ of allowed fine plaquette insertions. With $W_p$ the normalized fundamental trace in chart variables put $f_p=e^{\beta W_p}-1$. Thus $|f_p|\le a:=e^{|\beta|}-1$ for complex $\beta$. The conditional partition ratio on the infinite Haar chart is
$$
 Z_{S_0}(c)=\mathbb E_{\nu_{c,0}}\prod_{p\in S_0}(1+f_p).
$$
Expand into occupied fine plaquette subsets $S\subset S_0$.

For each occupied plaquette mark the directional pair of each of its fine links, including both neighboring inside nodes of the marked pair and the private variables at its left node. Tree-fixed or otherwise unused arguments may also be marked. A fine plaquette has at most four marked pairs (possibly fewer if parallel links are in the same pair). It marks at most one pair on any given directional line, since its parallel links have the same fine lower coordinate in that direction. The four marked pairs suffice for the chart evaluation of its trace. At most sixteen original fine directional links belong to any one pair's base block, so at most 96 fine plaquettes mark a specified pair. At most 192 fine plaquettes mark a specified inside node, which is the endpoint of its preceding and following pair. These counts are overestimates when marks coincide.

The marked unit pair intervals on each line are a union of connected intervals. Between two consecutive such intervals there is a gap of $g\ge1$ unmarked pair transitions. The local private variables at the marked pairs are sampled from their normalized conditional distributions given the marked inside endpoints. Integrating the intermediate unmarked inside columns yields the transition kernel over each gap. At the two outermost ends of any line used by the finite insertion set, the Haar one-site marginals and normalization integrate the infinite tails exactly. Expand every gap kernel by (1).

For a choice of signed gap kernels $R_{i,g}$, form connected components of occupied plaquettes by joining plaquettes with overlapping marked inside nodes and by joining components linked by a selected signed bridge. Each plaquette itself connects all its marked nodes, which may belong to different directional lines. A component, called a polymer here, consists of its nonempty finite plaquette set and its selected signed bridges. Its footprint $F$ is the union, in the directional inside-node space, of its marked nodes and all nodes along its selected bridges. A polymer weight $w_\Gamma(c)$ is the integral of the product of its plaquette factors, normalized private emissions, retained marked-pair kernels, and the selected signed bridges. Unselected gap kernels contribute the density-one kernel $P$.

A pair of polymers is compatible exactly when their footprints are disjoint. In the original expansion different components have disjoint marked nodes, and no selected bridge of one can contain a marked node or bridge of another because gap endpoints were consecutive marked intervals. Conversely any collection of polymers with disjoint footprints gives an occupied plaquette set and admissible choices of signed gap bridges in its combined marked configuration. Inserting another polymer's marked interval inside an unselected gap of the first changes only density-one factors, leaving its weight unchanged. Thus the component integrals factor and
$$
 Z_{S_0}(c)=\sum_{\substack{\{\Gamma\}\text{ mutually compatible}\\
                  S(\Gamma)\subset S_0}}\prod_{\Gamma} w_\Gamma(c).
 \tag{2}
$$
The empty collection has weight one. This is a finite identity before taking any logarithm. Its polymer definition uses the selected bridge list as well as the plaquette set, so different choices are counted separately.

For $n=|S(\Gamma)|$, take absolute values inside the integral. Private emissions have mass one. On every line the retained kernels and selected bridges form disjoint paths, not cycles. Integrating absolute kernels repeatedly at an end of each path costs one for a marked-pair kernel and at most $2q^g$ for a selected bridge, by (1). Bounding the plaquette factors by $a$ then gives
$$
 |w_\Gamma(c)|\le a^n\prod_{\text{selected bridges }b}2q^{g_b}.
 \tag{3}
$$
This bound holds uniformly in the prescribed coarse field, even though the plaquette factors connect different lines.

Each weight is continuous in the coarse links of its footprint and gauge invariant. The chart and private conditional measures transform covariantly at coarse endpoints; the Haar reset and the signed kernel in (1) have the same covariance. All transformations preserve the line reference measures, so gauge invariance follows by changing variables in the displayed integral. A uniform bound without this observation would also permit the box gauge averaging of AM5b.

### 3. Counting weighted polymer activities

Fix $t>0$ with $q_t=qe^t<1$, and put
$$
 \bar a=a e^{8t}(1+2q_t)^4,\qquad
 C_t=1536+6144\frac{q_t}{1-q_t}.
 \tag{4}
$$
For a polymer of $n$ plaquettes, its marked nodes number at most $8n$. The union of all selected bridge interiors adds at most $\sum_b g_b$ nodes. Thus (3) gives
$$
 |w_\Gamma|e^{t|F(\Gamma)|}
 \le(ae^{8t})^n\prod_b2q_t^{g_b}.
$$
Connectivity requires a spanning tree of the plaquette graph with either overlapping-node edges or selected-bridge edges. In counting we may label any selected bridge by one plaquette at each endpoint; every connected polymer then has a spanning tree of these tagged edges. Unmarked gap bridges that are not used by that spanning tree can be summed permissively: there are at most $4n$ gaps, since the number of connected marked intervals is at most the number of marked pairs. Their summed additional weight is bounded by $(1+2q_t)^{4n}$. This yields the effective plaquette weight $\bar a$ in (4).

For a fixed plaquette, the sum of neighbor weights over all possible overlapping-node tree tags is at most $8\cdot192=1536$. A possible bridge tag can choose a marked node of the starting plaquette, a line distance $g\ge1$ in either direction, and one of at most 192 plaquettes marking the other node. Weight it by $2q_t^g$, even when these nodes would fail to be consecutive in an actual occupied configuration. Summing these overestimates gives the second term of $C_t$ in (4).

Root a spanning tree at a prescribed occupied plaquette. The number of rooted ordered tree shapes with $n$ vertices is at most $4^{n-1}$, by recording the down and up edge traversals in a depth-first traversal. Summing over neighbor assignments from the root along each edge contributes at most $C_t$ per edge, allowing even repeated plaquette choices as an overcount. Every connected polymer containing the root has at least one such description, and the permissive optional-bridge sum already bounds its remaining choices. Hence, provided $x_t:=4C_t\bar a<1$,
$$
 \sum_{\Gamma:\ p_0\in S(\Gamma)}|w_\Gamma|e^{t|F(\Gamma)|}
 \le \frac{\bar a}{1-x_t}.
 \tag{5}
$$
This is a bound on the sum over polymer types, with the coarse-field absolute values replaceable by their suprema.

For a prescribed line node $o$, a polymer whose footprint contains it either marks it or has a selected bridge whose interior contains it. The first case is summed by multiplying (5) by 192. In the second case force this bridge into the spanning tree. Its endpoints belong to distinct plaquettes because any individual plaquette marks only one pair on this line. Any chosen edge of a connected graph belongs to some spanning tree (add it to any tree and delete a different edge on the resulting cycle if necessary). The possible bridge endpoints at distances $g_1,g_2\ge1$ from $o$ and their two tagged plaquettes have total weighted count at most
$$
 2\cdot192^2
 \left(\sum_{g\ge1}q_t^g\right)^2
 =73728\left(\frac{q_t}{1-q_t}\right)^2 .
$$
Cut the specified bridge in this tree. Counting the two rooted ordered trees with total $n$ vertices costs at most $(n-1)4^{n-2}$ shapes. Their $n-2$ other edges cost $C_t^{n-2}$ and all vertices cost $\bar a^n$. Summing this geometric derivative and overcounting any alternative descriptions gives the uniform activity bound
$$
 \boxed{
 S_t:=\sup_o\sum_{\Gamma:o\in F(\Gamma)}\sup_c|w_\Gamma(c)|e^{t|F(\Gamma)|}
 \le192\frac{\bar a}{1-x_t}
     +73728\left(\frac{q_t}{1-q_t}\right)^2\frac{\bar a^2}{(1-x_t)^2}.
 } \tag{6}
$$
Selected bridges whose endpoints coincide with a marked node fall in the first case, so all footprint positions are covered.

### 4. Absolute convergence of the logarithmic cluster sum

Take $t=1/16$, $s=1/64$, $b=3/64$ so that $t=s+b$, and restrict $|\beta|\le10^{-7}$. Since $e^t\le16/15$, we get $q_t<2/3$, $C_t\le13824$ and $e^{8t}(1+2q_t)^4<60$. Also $a\le2\cdot10^{-7}$, so $\bar a\le12\cdot10^{-6}$ and
$$
 x_t\le4\cdot13824\cdot12\cdot10^{-6}<2/3.
$$
Formula (6) then gives
$$
 S_t\le192\cdot3\cdot12\cdot10^{-6}
   +73728\cdot4\cdot9\cdot(12\cdot10^{-6})^2
 <\frac1{64}=s .
 \tag{7}
$$

For clarity, the cluster argument can be given directly. Define a positive activity $z_\Gamma=\sup_c|w_\Gamma(c)| e^{b|F(\Gamma)|}$. Incompatibility of two polymers means that they share a node, including a polymer's incompatibility with itself. Then (7) gives
$$
 \sum_{\Gamma'\not\sim\Gamma} z_{\Gamma'} e^{s|F(\Gamma')|}
 \le s|F(\Gamma)|.
 \tag{8}
$$
Expand the compatibility indicator of (2) into graph edge factors $-1$ on incompatible pairs and zero on compatible pairs. The formal logarithm is the sum over connected graphs on ordered polymer lists, divided by the factorial of the list length. This follows by partitioning every graph into its connected components, the ordinary exponential generating-series identity.

The absolute value of the alternating connected-graph coefficient for a fixed incompatibility graph is bounded by the number of its spanning trees. One elementary proof fixes a total order of graph edges and groups connected subgraphs by their unique greedy minimal spanning tree. For a fixed tree, the subgraphs yielding it consist of the tree plus any subset of the eligible non-tree edges whose order exceeds every edge on the corresponding tree path. This is the cycle criterion for the greedy tree, checked by exchanging an earlier edge against the maximal path edge. Their alternating sum has magnitude at most one, proving the bound.

For a rooted tree with polymer $\Gamma$ at the root, the positive weighted sum over its labeled children and all their descendants is bounded by $z_\Gamma e^{s|F(\Gamma)|}$. Indeed the exponential generating series for rooted trees truncated at depth $d$ obeys $T_\Gamma^{(d+1)}=z_\Gamma\exp(\sum_{\Gamma'\not\sim\Gamma}T_{\Gamma'}^{(d)})$, taking $T^{(0)}=z$. Inequality (8) and induction give the bound at every depth and hence in the monotone limit. Combined with the connected-graph tree bound, this proves absolute cluster convergence. The additional root mark cancels the root factorial normalization in the usual way: for a cluster containing a specified node $o$, sum over a possible root polymer containing $o$, which overcounts and bounds its absolute contribution. Specifically, writing $L(\mathfrak C)$ for the coefficient times weight product of one logarithmic cluster and $N(\mathfrak C)=\sum_{\Gamma\in\mathfrak C}|F(\Gamma)|$ with multiplicities, the bound says
$$
 \sum_{\mathfrak C:\ o\in F(\mathfrak C)}
       \sup_c|L(\mathfrak C;c)|e^{bN(\mathfrak C)}\le S_t .
 \tag{9}
$$
All estimates use suprema over $c$ already in the activities. The cluster series coincides with the analytic logarithm of (2) normalized at $\beta=0$: for the finite polymer set this holds formally near zero, and the absolute uniform bounds extend the equality throughout the stated disk by analyticity. In particular the partition ratio has no zeros there. Infinite polymer sums and relative pressures below use (9) for their anchored convergence.

### 5. Exponentially local analytic interaction

Each marked plaquette joins its footprint nodes in base positions of diameter at most two: their projected corners have width at most one, with possibly an extra next inside-column position from conservative markings. A selected bridge is a chain of consecutive unit line edges and includes its whole node footprint. Hence any one connected polymer can connect its footprint physically by edges of length at most two in base maximum norm. A logarithmic cluster joins polymers by overlapping footprints. The enclosing coarse vertex box of that joined union has diameter $D\le2N(\mathfrak C)$. It contains all coarse link arguments on which its weight depends, since a pair argument has its two nodes in the footprint.

Assign the negative logarithmic cluster weight to this enclosing box and normalize the potential by subtracting its value at the identity field. Take for instance
$$
 \gamma_*=3/256<b/2 .
$$
For any fixed coarse vertex $y$, any cluster box containing $y$, and any footprint node $o$ of that cluster, $d(o,y)\le2N(\mathfrak C)$. Thus
$$
 e^{\gamma_*D}
 \le e^{bN(\mathfrak C)}
        e^{-(b-2\gamma_*)d(o,y)/2}.
$$
Sum the absolute oscillation contribution over all clusters with box containing $y$, overcounting them by choice of a footprint node and using (9). This gives the uniform interaction bound
$$
 \|\Theta(\beta)\|_{\gamma_*}
 \le 2S_t\sum_{o\in\mathbb Z^4\times\{0,1,2,3\}}
     e^{-(b-2\gamma_*)d(o,0)/2}<\infty .
 \tag{10}
$$
The factor two converts suprema into oscillations. Assignments are translation invariant under coarse shifts. Grouping the cluster potentials by their translation classes, the same estimate is an absolutely summable majorant of their contributions in the interaction norm. Each cluster weight is analytic in $\beta$ and local continuous in $c$. The uniform absolute majorant on the stated disk gives analytic interaction-valued dependence on its interior (and uniform convergence on compact subdisks). Reserve part of the strict exponential margin in (10) if an explicit decaying norm tail in the box diameter is wanted.

To identify the analytic interaction with the actual local relative action at real $\beta$, first keep the fine Wilson perturbation supported on a finite set $S_0$. The logarithmic polymer identity is then exact. The projected law of this finite-support tilt of original Haar has density $Z_{S_0}(c)/\mathbb E_\lambda\exp(\beta\sum_{p\in S_0}W_p)$ relative to coarse product Haar, by conditional expectation. Its local relative action is therefore the relative value of $-\log Z_{S_0}(c)$. The potential sum constructed from its logarithmic clusters represents this ratio by local energy differences.

Exhaust the fine lattice by $S_0$. The whole-line Wilson comparison of AM5h holds uniformly for this time-independent range, including the inhomogeneous choice of some plaquette couplings equal to zero (the local oscillation and factor count only decrease). Hence the conditional chart law and the local insertion ratios converge to the full uniform real Wilson versions. The absolute anchored cluster bounds permit passing to the same limit in local energy differences: for a fixed varied coarse edge only containing support boxes contribute, their absolute sum is bounded by (10), and every fixed cluster eventually appears. This identifies the analytic interaction at real small $\beta$ with the exact infinite projected relative action. Finite-period comparison to the actual finite projected law can then use AM5c as before.

The first coefficient at Haar vanishes by AM5a and the locality of individual fine plaquette conditional means. Thus the analytic interaction can be chosen with zero linear term; it has the quadratic local relative coefficient of AM5f. Cauchy coefficient bounds from (10) on any fixed smaller complex circle give a controlled higher-order expansion in the exponential norm. The activity proof is deliberately conservative, but demonstrates absolute local convergence of the full coefficient series for this fine Wilson direction.

## Review targets

- Verify that the base inside-column kernel is bistochastic for each fixed coarse link and that the stationary Markov construction with private emissions reproduces the infinite chart spec.
- Check both directions of the polymer compatibility correspondence in Section 2, including unselected gaps between interleaved components and shared private variables.
- Verify the spanning-tree overcounts, especially the distinction between marked-node anchoring and bridge-interior anchoring in (6), and that no extra kernel powers are charged in (3).
- Check the greedy-tree alternating-sum bound and rooted-tree recursion for the logarithmic expansion, then the uniform norm summation and analytic local-pressure limit in Section 5.

The abstract hard-core logarithmic cluster machinery is classical (cf. the Kotecký–Preiss and Penrose references in YM-R67 and YM-R103r); Section 4 includes the bounds used here directly. The projected Haar path representation and its specific activity estimates are the separate mathematical input.

This is a local strong-coupling expansion with explicit all-order control for one input direction. Its norm bound does not establish preservation of the larger Wilson-plus-residual family from AM5i at that family's outer radius, nor does it reach physical weak coupling.
