# YM-AM5a. Local nilpotence of the projected map linearized at Haar

## Proposed result

On the infinite four-dimensional lattice, the projected SU(2) block map of Hexagon v7 preserves the product Haar law. Its conditional expectation operator $T$ maps a local gauge-invariant function on the links of a finite fine vertex box $Q$ to a gauge-invariant function on the links of the coarse vertex box $\lfloor Q/2\rfloor$.

If the coordinate widths of $Q$ are all at most one, $Tf$ is constant. In particular $T$ annihilates the centered Wilson plaquette observable exactly. The annihilation involves the active inside links of the source's ordered block tree and holds for every bounded gauge-invariant function of the small box, including contributions in higher representations.

As an operator on local gauge-invariant interactions with an exponential box norm, the linearization $\mathcal T$ of the induced action consequently has zero spectral radius. This supplies a contraction after a fixed number of projected blocking steps at the linearized Haar fixed point. The nonlinear estimate is addressed separately.

## Labels

- **conjectured**: all claims above and their derivations, pending cross-family proof review.
- **source-claims**: the projected map, block tree and global inverse of Hexagon v7, at main.tex:25091–25124, 32939–33090, 33354–33372, opened and checked.
- No numerical checks, formal verification, or model calls were used.

## Evidence

### 1. Haar and the conditional line law

Use the factor-two blocks $B(y)=2y+\{0,1\}^4$ in the infinite original lattice with links carrying iid normalized SU(2) Haar. In a finite fitting periodic approximation perform the source's block tree gauge with identity at the even root. The tree variables are independent Haar and independent of all active variables. A tree-fixed inside link in direction $\mu$ is $I$ precisely when its transverse offset $a$ satisfies $a_\nu=0$ for every $\nu>\mu$ (main.tex:25091–25108). All other inside links, and all crossing links, are iid Haar.

For the pair $(y,\mu)$ on a coarse line, write its eight crossing links as $\ell_a$ with distinguished root crossing $g=\ell_0$. For $a\ne0$ let $u_a,w_a$ be the corresponding inside links of $B(y)$ and $B(y+e_\mu)$. Both are tree-fixed or both are active according to the same transverse offset. The projected average is
$$
 c=g e^A,\qquad A=\frac1{16}\sum_{a\ne0}
        [\Pi_{\mathfrak{su}(2)}(g^{-1}u_a\ell_a)
         +\Pi_{\mathfrak{su}(2)}(g^{-1}\ell_aw_a)] .
 \tag{1}
$$
Different coarse lines use disjoint active variables, including the inside links, which enter only the preceding and following pair of their own line. Independent gauge-like changes at vertices of each line conjugate the inside links and multiply the crossing links on the left and right. These changes preserve the active Haar law and act covariantly on the coarse links. On every proper subset of a finite periodic line the group action is transitive and forces the coarse marginal to be product Haar. The same conclusion on every fixed finite set holds on the infinite line, either directly on open subsequences or by taking the periodic limit. Combined with independence across lines, the infinite projected coarse law is exactly product Haar. All statements below regarding conditional expectations are in this infinite Haar law.

Given $c$ on a line, use the source global inverse to express $g=G(c;z,u,w)$, $z=(\ell_a:a\ne0)$, in each pair. The free chart variables may be grouped by site as $x_i=(u_i,z_i)$, with product Haar reference. The conditional line density consists of the nearest-neighbor factors
$$ K_i(x_i,x_{i+1})=J_i(c_i;z_i,u_i,u_{i+1})^{-1},\qquad
 0<a_0=512/3375\le K_i\le b_0=512. \tag{2} $$
This is the exact chart identity of Prop. 444. The argument in YM-AM3 Section 2 gives a direct uniqueness statement on an infinite line with arbitrary fixed $c$. Conditional on a finite interval's right endpoint, the reveal transition given its left previous value has density proportional to $K_i(x,y)H_i(y)$ for a positive future partition function $H_i$. It dominates $a_0/b_0$ times the probability proportional to $H_i$. Couple left boundary values at each reveal with this common part, and couple identically after meeting. The mismatch probability at a cell at distance $s$ from the changed endpoint is at most $(1-a_0/b_0)^s$. Reversing the chain treats the right endpoint. Two arbitrary endpoint laws therefore give local total variation differences bounded by the sum of these exponentially decreasing terms. Compactness of finite marginal laws and this estimate give existence and uniqueness of the infinite conditional line Gibbs law.

For completeness the infinite active Haar law conditioned on the infinite coarse data has exactly these conditional line specifications. One can establish this without choosing conditional versions by infinite products. In finite periodic volume, (2) gives the actual conditional law. For any bounded continuous local active function, the unique conditional line law gives the limit of its conditional expectation uniformly under arbitrary choices of the remote coarse data and seam boundary, once the relevant finite coarse values are matched, by the interval coupling. Test against any continuous coarse cylinder function and use independence of the original active Haar on the fixed local support. Passing to the limit proves the conditional expectation identity in the infinite law. Bounded measurable local functions follow by disintegration and approximation in $L^1$. For the interaction proof we use continuous local functions.

On an infinite line, any prescribed coarse configuration $c_i$ can be changed to $I$ on all pairs by recursively choosing $h_{i+1}=h_i c_i$, with $h=I$ at one selected vertex. Then
$$ u_i'=h_i u_i h_i^{-1},\quad z_i'=h_i z_i h_{i+1}^{-1},\quad
 \ell_a'=h_i\ell_a h_{i+1}^{-1},\quad c_i'=I. $$
The transformed conditional specifications equal (2) at coarse identity. Uniqueness transports their entire local distribution to the single identity-coarse reference law. This construction also handles arbitrary infinite $c$ and respects the gauge covariance of the projected map.

### 2. Exact independence for the active-type crossing variables of one pair

Call $a\ne0$ an active-type offset for direction $\mu$ when some $a_\nu=1$ for $\nu>\mu$. At such an offset $u_a,w_a$ are independent Haar, independent of $\ell_a$ and of all other inside and crossing variables of that pair. Under the Haar change
$$ (\ell_a,u_a,w_a)\longmapsto(\ell_a,u_a\ell_a,\ell_aw_a) $$
the three coordinates remain independent Haar, since their last two coordinates are independent Haar conditionally on the first. These changes have independent coordinate domains for different active offsets within one pair. In (1), $\ell_a$ at an active-type offset enters exclusively through the last two coordinates of this change. Hence in the original *unconditioned* Haar law the entire vector of active-type crossing links in a single pair is independent product Haar, independent jointly of $c_i$ and of all the remaining crossing links of that pair.

This exact independence extends to conditioning on the entire coarse field **for the crossing vector of a single pair**. Indeed in the infinite conditional line law choose $h_i=I$ at its left vertex, so $h_{i+1}=c_i$. The joint crossing vector law is the identity-coarse reference pair law, with every crossing right-multiplied by $c_i$. The conditional law consequently depends on $c_i$ alone and equals the actual Haar conditional law given $c_i$. The independence just proved therefore holds in the conditional law for the full coarse field as well. The argument is specific to the crossing vector of one pair: joint variables from several pairs or inside links in the same direction require separate treatment.

In the same way the joint law of all inside variables at a single line vertex, conditional on the entire coarse field, is independent of the coarse values (set $h_i=I$ there).

Consequently the active-type crossing variables have exactly zero conditional first moment. This is stronger than an estimate on the fundamental representation coefficient. No integration of the coupled root inverse Jacobian is needed for this fact.

### 3. Shrinking locality

Define $T f(c)=\mathbb E_\lambda[f\mid c]$ in the infinite Haar law. Suppose $f$ is gauge invariant and depends only on original links whose two endpoints are in a vertex box $Q=\prod_{\nu=0}^3[a_\nu,b_\nu]\cap\mathbb Z^4$. It may be evaluated at the block tree gauge, with each of these original links replaced by its gauge-fixed value. No fine link outside $Q$ is used as a direct argument in that evaluation. Active inside variables of these links belong to coarse vertices of $Q'=\lfloor Q/2\rfloor$. A crossing's two coarse endpoints both belong to $Q'$. On any line contributing arguments to $f$, choose the gauge of Section 1 to start at the first relevant coarse vertex in $Q'$. The resulting gauge multipliers at all relevant vertices depend only on coarse links along that line segment in $Q'$. The identity-coarse reference law does not depend on the values outside $Q'$; hence $Tf$ depends only on coarse links with both endpoints in $Q'$. Coarse gauge invariance follows from equivariance and Haar invariance. For continuous $f$ the displayed local transport description also supplies a continuous version. Its oscillation is at most $\operatorname{osc}(f)$.

### 4. Exact annihilation on a one-cell vertex box

Suppose now $b_\nu-a_\nu\in\{0,1\}$ for every coordinate. Let $S$ be the directions in which this fine vertex box crosses an even-block boundary. For every direction $\mu\in S$, any fine $\mu$-link in the box is a crossing link. Along any contributing coarse line in that direction, the arguments of $f$ form a subset of a **single pair's crossings**, with no inside $\mu$-links. Section 2 permits integrating every active-type crossing in that subset as independent Haar, independent of the other crossing arguments and of the coarse field. For $\mu\notin S$, the fine $\mu$-links are inside their blocks. Along a contributing line they lie at a single coarse vertex, so their entire joint law is independent of $c$.

The remaining coarse dependence of $Tf$ can therefore use only the edges of $Q'$, which is a hypercube with width one in the directions of $S$ and zero in the others, on which tree-type crossings can occur. For an edge in direction $\mu\in S$ to have a tree-type crossing among its fine arguments, each higher crossed direction $\nu\in S$, $\nu>\mu$, must put this edge on the **upper** coarse vertex in direction $\nu$. On a lower such vertex the original fine offset is $a_\nu=1$, making every crossing argument of that edge active-type. Higher directions that do not cross may further remove edges, which cannot increase the coarse dependence.

The graph of allowed edges is a tree of the hypercube: from a vertex, successively raise its zero coordinates in decreasing direction order to reach the all-upper vertex. Its edge count is $\sum_{\mu\in S}2^{|\{\nu\in S:\nu<\mu\}|}=2^{|S|}-1$. This is an upper bound on the graph of coarse variables of $Tf$. By coarse gauge invariance, any function of links on a tree is constant along the full space of their values (choose gauges at vertices successively to set each edge to $I$). Thus $Tf$ is constant.

This proof applies to any gauge-invariant bounded function supported on the one-cell box, with its continuous version when needed. In the zero-width case there are no edges and the statement is immediate. A Wilson plaquette uses such a box, so
$$ T\big(\tfrac12\operatorname{Tr} U_p\big)=0 \tag{3} $$
on the infinite Haar law: it is constant by the argument and its unconditional Haar mean is zero. The latter follows by integration of any one fine plaquette link. The zeroth-order coarse action is Haar, and the linearized Wilson plaquette coupling is precisely zero for this projected map in the infinite-volume Haar regime.

### 5. Contraction of the interaction linearization in an exponential box norm

Let $\Phi$ be a family of continuous, gauge-invariant real potentials $\Phi_Q$, one for each finite axis-aligned vertex box $Q$, with $\Phi_Q$ depending only on its internal links. Terms with fewer arguments may be assigned to this box. Constants in potentials are quotiented out; set the value at the identity field to zero for a representative. Use
$$
 \|\Phi\|_\gamma =\sup_{x\in\mathbb Z^4}\sum_{Q\ni x}
     e^{\gamma D(Q)}\,\operatorname{osc}(\Phi_Q),\qquad
 D(Q)=\max_\mu (b_\mu-a_\mu),\quad \gamma>0 .
 \tag{4}
$$
Here $\operatorname{osc}$ is supremum minus infimum. The space with finite (4) is a Banach space modulo constants (each term is continuous on a compact domain, with the uniform norm controlled by oscillation after normalization). Translation-invariant interactions form a closed subspace. The norm bounds total local interaction oscillation and exponential spatial tails.

Define $\mathcal T$ by mapping each term to its Haar conditioned function on $\lfloor Q/2\rfloor$, adding contributions assigned to the same coarse box and subtracting constants. Absolute convergence follows from (4) and shrinking locality: if a coarse vertex belongs to $\lfloor Q/2\rfloor$, then $Q$ intersects the corresponding fine block of sixteen vertices. The projected Haar coarse law is Haar, so the same linearization acts on successive lattices.

After $k$ projected maps, the containing box is $\lfloor Q/2^k\rfloor$ with diameter at most $\lceil D(Q)/2^k\rceil$. If $D(Q)\le2^{k-1}$, the containing box after $k-1$ maps has width at most one and the next step annihilates its centered function by Section 4. For a surviving term, if its output box contains $x$, the original box meets $(2^k x+[0,2^k)^4)\cap\mathbb Z^4$. By summing (4) over these $2^{4k}$ vertices and using the oscillation contraction of conditional expectation,
$$ \boxed{
 \|\mathcal T^k\|_{\gamma\to\gamma}
 \le 2^{4k}\sup_{D>2^{k-1}}
       \exp\{\gamma[\lceil D/2^k\rceil-D]\}
 \longrightarrow 0
 } \tag{5} $$
superexponentially in $k$. In particular some finite $k_0$ has norm at most $1/4$. The inequality does not require a uniform bound on the number of fine boxes whose potentials may contribute: the norm already sums them at each fine vertex.

The first variation of the coarse logarithmic density for a fine Haar perturbation by $\sum_Q\Phi_Q$ is its conditional mean. Thus $\mathcal T$ is the candidate derivative of the full induced-action map at Haar. Equation (5) is a quantitative contraction for the linearized interaction map, even though one application can enlarge the norm before the local supports collapse.

## Not done / not checked

- The infinite Haar conditional line law, including the exact independence of crossing subsets and the one-cell annihilation, needs the indicated cross-family proof audit. In particular the independence argument uses inside variables on both adjacent blocks and requires the specific ordered block tree.
- Existence of a nonlinear interaction map with a controlled remainder in the same norm (4), plus periodic-volume comparison, is the next part. Linear contraction alone does not prove nonlinear contraction.
- No finite-torus exact annihilation claim is made: periodic line holonomy can affect the local conditional distribution with a small error.
- The result concerns the Haar fixed point and supplies no physical continuum or weak-coupling estimate.
