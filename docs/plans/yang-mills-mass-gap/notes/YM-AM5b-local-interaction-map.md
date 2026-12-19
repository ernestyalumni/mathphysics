# YM-AM5b. A same-norm nonlinear interaction map near the projected Haar fixed point

## Proposed result

Take the translation-invariant, continuous, gauge-invariant vertex-box interaction space of YM-AM5a, with norm
$$
 \|\Phi\|_\gamma=\sup_x\sum_{Q\ni x}e^{\gamma D(Q)}\operatorname{osc}\Phi_Q .
 \tag{1}
$$
For an explicit sufficiently small fixed $\gamma>0$, there is a radius $p_*>0$ such that the infinite projected-block marginal is described by an induced interaction
$$
 \mathcal R(\Phi)=\mathcal T\Phi+\Psi(\Phi),\qquad
 \|\Psi(\Phi)\|_\gamma\le C_*\|\Phi\|_\gamma^{7/6}
 \quad ( \|\Phi\|_\gamma\le p_*).
 \tag{2}
$$
The baseline at $\Phi=0$ is product Haar. The linear operator $\mathcal T$ is the local conditional mean of YM-AM5a. In conjunction with its linear norm estimate, (2) gives contraction of the infinite induced-interaction map after some fixed finite number of projected steps, for a sufficiently small neighborhood of Haar. All estimates are uniform in the coarse field, including arbitrary additional freezing in the chart law.

This is a real-variable local interaction argument. Its estimates use hereditary weighted block comparison, conditional maximal correlation, and a mixed-difference decomposition of the effective action onto vertex boxes. The multiscale conclusion here concerns infinite-volume induced actions near Haar. A finite-period comparison is treated in the next part.

The original comparison here uses $\ell=13500$ and $\gamma=\log(4/3)/(2(\ell+8))$, about $1.06\cdot10^{-5}$. AM5a gives $\|\mathcal T\|\le16$ and $s_0=24$ suffices for $\|\mathcal T^{s_0}\|\le1/4$ with this exponent. The initial radius has to absorb the intermediate growth $M_0^{s_0}$ from Section 7 as well as the nonlinear remainder bound. The argument in this note leaves that radius as an existential smallness constant. Subsequent AM5g and AM5l improve the line comparator and explicitly track the resulting invariant radius. The contraction is toward the infinite-temperature Haar fixed point in a neighborhood chosen independently of the lattice cutoff. A finite-coupling trajectory entering this neighborhood remains a separate input.

## Labels

- **conjectured**: all new lemmas and conclusions of this note. It uses the source's exact projected inverse and the AM5a linear proof, which also requires independent checking.
- **source-claims**: the same chart source locations as AM5a and the comparison principle in Hexagon v7 Lemma 668 (main.tex:49683–49743), adapted below.
- No computation or formal verification occurred.

## Evidence

### 1. Chart interaction norm

Write $p=\|\Phi\|_\gamma$. Choose representatives of potentials with $\Phi_Q(I)=0$, so their sup norms are bounded by their oscillations. The infinite Gibbs specifications are well-defined by absolute summability of terms meeting a finite coordinate set. We will derive near-Haar chart uniqueness, so that the finite-volume constructions below have a unique limit.

The original interaction enters the chart through its invariant value $\phi_Q=\Phi_Q(\Gamma(c,z))$. Its support in chart cells is inside the coarse vertex box $Q'=\lfloor Q/2\rfloor$, where a cell has base $y$, direction $\mu$ and coordinates for inside links, non-root crossings and $c_{y,\mu}$. Indeed an inside fine link uses just its block; a crossing root is reconstructed from the cells of its two endpoint blocks, both of which lie in $Q'$ by the input vertex-box support assumption. Tree links are identity. Thus $D(Q')\le \lceil D(Q)/2\rceil$. For $0<\lambda_a<2\gamma$ the norm of the chart perturbations obeys
$$
 p_a:=\sup_y\sum_{Q:y\in Q'} e^{\lambda_a D(Q')}\operatorname{osc}\phi_Q
 \le 16e^{\lambda_a}p. \tag{3}
$$
A box with projected vertex $y$ meets the original block of its sixteen vertices. This accounts for the constant in (3). The same estimate holds for periodized interactions on fitting finite tori if unwrapped diameters and multiplicities are used; periodic distances are bounded by unwrapped ones.

For fixed coarse field the chart coordinates that remain free have compact product references; the base potential is the product of the pair Jacobians (2) of AM5a, with $a_0/b_0=\theta=1/3375$ and endpoint Hamming response $C_0=(1-\theta)/\theta=3374$. An interaction parameter $t\in[0,1]$ scales the perturbations $\phi_Q$. This whole family is covered by the small radius chosen below. Any subset of individual chart coordinates may be frozen to common values when comparing two laws; nonempty cells carry their remaining product reference. A perturbation factor's oscillation never increases when some variables are held fixed.

### 2. Weighted hereditary block comparison for small exponential interactions

Use the fixed update cube of side $\ell=4C_0+4=13500$ on the coarse base lattice, resampling all unfrozen chart cell coordinates with bases in the cube. There are at most four cells per base. Give each nonempty cell the discrete Hamming metric and use max-distance of base positions on the lattice or torus. Denote this distance by $d$ below.

For a free cell $j$ outside an update block $B$, let $C_t(B,j)$ bound its replacement response in Hamming transport of the block law, uniformly over any fixed frozen pattern and one-cell exterior discrepancy. At $p=0$ it vanishes except on the neighboring line intervals. The sum over blocks satisfies
$$
 \ell^{-4}\sum_{B\not\ni j} C_0(B,j)e^{\lambda r_B(j)}
 \le \frac{2C_0}{\ell}e^{\lambda(\ell+2)},\qquad
 r_B(j)=\max_{i\in B}d(i,j).
 \tag{4}
$$
The coefficient on the left uses the base conditional block law of the current frozen pattern; the notation $C_0$ on the right refers to the stated endpoint bound. This is the count of AM3 Section 3, with the extra weight. All fitting periodic sides are assumed at least $2\ell+16$.

Choose, for instance,
$$
 \gamma=\frac{\log(4/3)}{2(\ell+8)},\qquad
 \lambda=\frac74\gamma,\qquad \lambda_a=\frac{15}8\gamma .
 \tag{5}
$$
Then the right side of (4) is less than $2/3$ and $\gamma<\lambda<\lambda_a<2\gamma$.

Here are explicit perturbation bounds. Assume $p_a\ell^4\le1/2$.

* For blocks at distance at most one from $j$, compare each perturbed conditional law with its base conditional law at the same exterior values. The oscillation of all perturbations touching the block is at most $\ell^4p_a$. The normalized density ratios lie between $e^{-\ell^4p_a}$ and $e^{\ell^4p_a}$. Maximal coupling thus costs at most $4\ell^4(e^{\ell^4p_a}-1)$ per comparison. The triangle inequality adds at most $16\ell^8 p_a$ to the base response. The number of these blocks is bounded by $(\ell+2)^4$, with weight at most $e^{\lambda(\ell+2)}$. Their additional contribution to (4) is at most
$$ K_{\rm near}p_a,\qquad K_{\rm near}=16\ell^4(\ell+2)^4 e^{\lambda(\ell+2)}. $$
* For the other blocks the base conditional laws agree. Changing the exterior cell $j$ changes only perturbation factors containing $j$ and touching $B$. The oscillation of the difference in active potential is at most twice the sum of their oscillations. The total is at most $2p_a\le1$, so the Hamming response is bounded by $16\ell^4$ times that factor sum. A factor with support box $Q'$ containing $j$ can meet at most $(\ell+D(Q')+1)^4$ translated update cubes, with each weight at most $e^{\lambda(\ell+D(Q'))}$. Its contribution, after normalization, is bounded by that many weighted factor oscillations times sixteen. Summing by (3), the additional bound is
$$ K_{\rm far}p_a,\qquad
 K_{\rm far}=16e^{\lambda\ell}
  \sup_{s\ge0}(\ell+s+1)^4e^{-(\lambda_a-\lambda)s}<\infty . $$
These are conservative bounds. Fix $p_*$ so that $p_a\ell^4\le1/2$ and $(K_{\rm near}+K_{\rm far})p_a\le1/12$ whenever $p\le p_*$. Equations (3)–(5) give the hereditary weighted condition
$$
 \ell^{-4}\sup_j\sum_{B\not\ni j} C_t(B,j)e^{\lambda r_B(j)}
 \le \alpha=\tfrac34 . \tag{6}
$$
The argument works for arbitrary additional frozen coordinates, in particular for conditions on any coarse variables.

We also need changes of one *frozen parameter*, including a prescribed $c_j$ when the other coordinates of its cell remain free. Such a change can alter base factors in blocks meeting one of the two neighboring cells, a uniformly bounded family of blocks. Use the block diameter $4\ell^4$ as response bound there. Farther away the same direct perturbation-factor estimate used for $K_{\rm far}$ applies. The weighted sum over all relevant blocks, normalized by $\ell^4$, is bounded by a constant $K_{\rm ext}$ independent of the values, torus size, free pattern and $p\le p_*$. A fully frozen discrepant cell obeys the same estimate, including update cubes containing it with other active coordinates. This is stronger than a comparison restricted to modifications of free variables.

The weighted-coupling argument is included for clarity. On any finite free domain couple the two laws to minimize expected Hamming cost with weights $w_i=e^{-\lambda d(i,S)}$ for target set $S$. The cost is bounded and lower semicontinuous on the compact product and a minimizer exists. Replace the coordinates of each truncated block by a coupling of its conditional kernels. The needed approximate couplings can be chosen measurably: the positive compact block densities are continuous in boundary values in total variation by uniform summability of interactions. Approximate the pair of boundary parameters by finitely many representatives with small TV error, couple the representative laws optimally, and couple each representative marginal to the actual marginal by the density-formula maximal coupling. The additional cost tends to zero with the approximation. Replacement preserves the two specification marginals. Minimality and changing exterior coordinates one at a time give block-wise inequalities. Summing them, each free cell occurs in $\ell^4$ blocks, and for a contributing exterior discrepancy at $j$ the factor $w_i/w_j$ is bounded by $e^{\lambda r_B(j)}$. Equation (6) puts at most $\alpha$ times the total weighted discrepancy back on the right. For one changed fixed parameter at $j$, the source bound gives
$$
 W^{\rm Ham}_{S}\le K_1 e^{-\lambda d(j,S)},\qquad K_1=\frac{K_{\rm ext}}{1-\alpha}.
 \tag{7}
$$
For many changed boundary coordinates sum their right-hand sides by telescoping. Infinite exterior values may be approximated by finite changes because the specification on a finite block has uniformly summable tails. Its weak compactness and continuity give infinite-volume conditional Gibbs existence, by taking limits of finite-domain measures and passing the finite update identities. Equation (7) on large free domains makes local marginals independent of boundary conditions in the limit, since the sum over outside positions of $e^{-\lambda d(j,S)}$ tends to zero as the domain exhausts the lattice. This proves uniqueness and the same comparison estimates for infinite-volume conditional chart laws, uniformly over $c$ and frozen patterns. It also proves uniform local comparison between fitting periodic approximations and the infinite law when their specifications agree on an expanding region, up to the estimates for long factors discussed in the next part.

For disjoint cell sets $U,V$, (7), applied after freezing $V$ and changing one of its cells, bounds the Hamming Lipschitz constant of \(\mathbb E[f(U)\mid V]\) by $K_1e^{-\lambda d(U,V)}$ times that of $f$. The same estimate holds in the reverse direction. Bounded functions of finite cell sets are Lipschitz for the discrete metric. Iterate the positive self-adjoint alternating conditional expectation on the centered space, whose Lipschitz seminorm contracts by the square of this constant when below one. Bounding its centered norm by diameter times seminorm and using its spectral measure gives a maximal correlation bound by the same constant (and by one otherwise), extending from bounded functions by density. This proof holds also when both domains have other prescribed frozen data. In particular for bounded functions on finite cell supports,
$$
 |\operatorname{Cov}_t(A_U,B_V)|
 \le K_2 \|A_U\|_\infty\|B_V\|_\infty e^{-\lambda d(U,V)} ,
 \tag{8}
$$
including overlap by using a larger $K_2$ and distance zero. Every constant is uniform in $t,c$ and in fitting volume.

### 3. A three-function bound without halving the separation rate

Let $\kappa_t(A_U,B_V,C_W)$ denote the centered third moment in a conditional chart law. It is bounded by
$$
 K_3 \|A\|_\infty\|B\|_\infty\|C\|_\infty
 \min\{e^{-\lambda d(U,V)+\lambda D(W)},\ e^{-\lambda d(W,U\cup V)}\}.
 \tag{9}
$$
The support diameter of $W$ is measured in coarse block metric. To see this, condition on the cells of $W$, write $\tilde A=A-\mathbb E A$ and similarly for $B,C$, and split
$$
 \mathbb E[\tilde A\tilde B\tilde C]
 =\mathbb E[\tilde C\operatorname{Cov}(A,B\mid W)]
  +\mathbb E[\tilde C\,\mathbb E[\tilde A\mid W]\mathbb E[\tilde B\mid W]] .
$$
The first term costs $e^{-\lambda d(U,V)}$ by the hereditary estimate (8), including when $U$ or $V$ intersects $W$, because freezing variables cannot reduce the distance between their remaining supports. The second costs $e^{-\lambda(d(U,W)+d(V,W))}$ by maximal correlation and Cauchy–Schwarz. By the triangle inequality the sum of the last two distances is at least $d(U,V)-D(W)$. A second estimate on the entire centered moment is ordinary maximal correlation of the centered $C_W$ against $\tilde A\tilde B$ supported on $U\cup V$. This yields the other exponential of (9). The full separation $d(U,V)$ in the first bound is critical.

For later use, put the supports $U,V$ in balls of radii $R_U,R_V$ and set $d_0=d(U,V)$. A perturbation term on $W=Q'$ has sup norm at most its input oscillation after our constant normalization. Summing (9) over all perturbation terms gives
$$
 \sum_Q|\kappa_t(A_U,B_V,\phi_Q)|
 \le K_4 p\|A\|_\infty\|B\|_\infty
          (1+R_U+R_V+d_0)^4 e^{-\lambda d_0} .
 \tag{10}
$$
Indeed for terms with $d(W,U\cup V)\le d_0$ choose a vertex of $W$ in the $d_0$-neighborhood. Its size is bounded by the fourth-power polynomial, and (3) sums the weighted oscillations $e^{\lambda D(W)}$ over all terms at each such vertex. Use the first bound of (9) there. For farther terms choose a nearest vertex of $W$ and use the second bound of (9), summing shells at distances above $d_0$ with the decaying exponential. The sum of their fourth-power neighborhood volumes times that exponential has the same stated upper bound up to a constant. This proves (10) uniformly; it uses no global volume factor.

We will also use
$$
 \sum_Q|\operatorname{Cov}_t(A_U,\phi_Q)|\le K_5 p\|A\|_\infty(1+R_U)^4,\qquad
 \sum_{Q,Q'}|\kappa_t(A_U,\phi_Q,\phi_{Q'})|
 \le K_6 p^2\|A\|_\infty(1+R_U)^8 .
 \tag{11}
$$
The covariance sum follows from (8) by assigning each term a nearest vertex and summing neighborhoods. For the double third-moment sum, first apply (10) to $B_V=\phi_Q$ with $R_V=D(Q')$. Use the slack $\lambda_a>\lambda$ in (3), or merely its positive weight, to absorb the polynomial in $D(Q')$ when summing the second index by nearest vertex. The remaining polynomial in $R_U+d_0$ times the exponential is summable over neighborhoods of $U$. More explicitly $(1+R_U+R_V+d_0)^4\le(1+R_V)^4(1+R_U+d_0)^4$ and $(1+R_V)^4e^{-\lambda_a R_V}$ is bounded; at shell $d_0=r$ at most $O((1+R_U+r)^4)$ vertices can be chosen, so the remaining series is bounded by $O((1+R_U)^8)$. All inequalities survive the infinite-volume limit by these absolute sums.

### 4. Relative log density, its derivatives and a localized insertion

On a finite torus define the effective coarse logarithmic action $H_t(c)=-\log\int e^{-V_t(c,z)}\,dz$, where $V_t$ is the sum of the chart base potential $\sum\log J_i$ and $t\sum_Q\phi_Q$. Additive normalization constants are irrelevant. The finite chart identity of Prop. 444 gives this density relative to coarse Haar.

For a proposed change of a single coarse link $i$ write $c^i$ for the changed field and
$$
 D_i(t)=V_t(c^i,z)-V_t(c,z)=D_i^0(z)+tD_i^1(z),\qquad
 A_i(t)=e^{-D_i(t)} .
$$
Then
$$ \Delta_i H_t=H_t(c^i)-H_t(c)=-\log \mathbb E_{c,t}A_i(t). \tag{12} $$
The base difference $D_i^0$ involves only the Jacobian of its own pair, with oscillation and sup norm bounded by a constant via the ratio $b_0/a_0$. It is supported in the cells of the two blocks of the pair. The difference $D_i^1$ is a sum of terms $\phi_Q(c^i,z)-\phi_Q(c,z)$ whose chart support contains the base of $i$; each such difference has sup norm at most $\operatorname{osc}\phi_Q$. Equation (3) bounds their sum weighted by $e^{\lambda_a D(Q')}$ by $p_a=O(p)$. This also bounds the sum weighted by $e^{\lambda_a R}$ if each term is enclosed in the ball of radius $R=D(Q')$ about the base of $i$.

For use in (8)–(11), decompose $A_i(t)$ into local functions supported in successively larger balls. Starting with the base-only insertion $e^{-D_i^0}$, add the terms of $D_i^1$ of each integer radius and telescope the exponentials. If $B_R$ denotes the sum of their sup norms at radius $R$, then $\sum_R e^{\lambda_a R}B_R=O(p)$. The difference of consecutive exponential truncations is bounded in sup by $C B_R$, with $C$ independent of $t$ and the coarse data. Differentiating these truncated exponentials once or twice in $t$ produces bounds $C B_R$ and $C p B_R$ on the corresponding differences. Indeed the partial sums of $D_i^1$ have norms $O(p)$, and direct subtraction of $-D_i^1e^{-D_i}$ or $(D_i^1)^2e^{-D_i}$ at consecutive truncations gives the claimed bounds. Thus there are decompositions with ball radii and summable norms
$$
 \sum_R e^{\lambda_a R}\|A_{i,R}\|_\infty\le K,\qquad
 \sum_R e^{\lambda_a R}\|A'_{i,R}\|_\infty\le Kp,\qquad
 \sum_R e^{\lambda_a R}\|A''_{i,R}\|_\infty\le Kp^2 .
 \tag{13}
$$
A fixed adjustment of small radii includes the two-block base term. The full insertions $A_i$ lie between strictly positive constants, uniformly in $t,c$.

In finite volume, differentiation of an expectation with an insertions' explicit $t$-dependence gives
$$
 \partial_t\mathbb E_t A_t=\mathbb E_t A_t'-\operatorname{Cov}_t(A_t,P),\qquad
 \partial_t^2\mathbb E_t A_t
 =\mathbb E_t A_t''-2\operatorname{Cov}_t(A_t',P)+\kappa_t(A_t,P,P),
 \tag{14}
$$
where $P=\sum_Q\phi_Q$, and multilinearity expands the covariance or cumulant into the corresponding sums. Equations (11), (13) bound these first and second derivatives by $Kp,Kp^2$ for $A=A_i$. The polynomial radius factors in (11) are harmless under (13). Since $\mathbb E_t A_i$ is bounded below, (12) gives the uniform local nonlinear estimate
$$
 |\partial_t^2\Delta_i H_t|\le Kp^2.
 \tag{15}
$$
All the finite-volume formulas extend to local log-ratio limits on the infinite lattice. In fact (7) proves convergence of any fixed local expectation under expanding volumes that match the input interactions and coarse data on expanding neighborhoods; uniformity follows by truncating the absolutely summable interaction tails. Truncate also the insertion decomposition (13). The formulas (14) converge uniformly in $t$ by the absolute sums (11), with local terms converging by the same comparison. The positive lower bound in (12) permits log and derivative limits. This provides well-defined infinite-volume pressure differences and their derivatives without invoking an extensive infinite partition function.

There is also a direct formula for the first derivative of the log ratio at $t=0$:
$$
 \partial_t\Delta_i H_t\big|_0
 =\sum_Q\left[\mathbb E_{\nu_{c^i,0}}\phi_Q(c^i,z)
                    -\mathbb E_{\nu_{c,0}}\phi_Q(c,z)\right] .
 \tag{16}
$$
The finite-volume identity differentiates the two partition functions. Uniform convergence follows from (7): terms with direct support at $i$ are bounded by their oscillations, and other terms differ by at most a constant times their oscillation times $e^{-\lambda d(i,Q')}$. This sum is absolute using (3). The conditional means in (16) are exactly the local terms of $\mathcal T\Phi$ in AM5a. This identifies the linearization in the pressure-ratio sense.

### 5. Decay of mixed changes of the nonlinear remainder

For different coarse coordinates $i,j$, use the four fields $c,c^i,c^j,c^{ij}$. Put
$$
 D_{ij}(t)=V_t(c^{ij},z)-V_t(c^i,z)-V_t(c^j,z)+V_t(c,z).
$$
The base part is zero, since a pair's chart Jacobian depends on its own $c$ only. The perturbation terms in $D_{ij}$ have support containing the bases of both coordinates. If $d=d(i,j)$, their diameters are at least $d$. Equation (3) proves
$$ \|D_{ij}(t)\|_\infty\le Kt p e^{-\lambda_a d}. \tag{17} $$
This estimate is valid also for different direction coordinates with the same base ($d=0$).

Set $A=A_i(t)$, $B=A_j(t)$, evaluated at common $c$. The mixed pressure ratio is
$$
 \Delta_j\Delta_i H_t
 =-\log\left(1+\frac{\operatorname{Cov}_t(A,B)}
                         {\mathbb E_t A\,\mathbb E_t B}\right)+E_{ij}(t),
 \qquad
 |E_{ij}(t)|\le \|D_{ij}(t)\|_\infty .
 \tag{18}
$$
Indeed the exact numerator for the twice-changed partition ratio is $\mathbb E_t [ABe^{-D_{ij}}]$ and the denominators are the one-change expectations. Removing $e^{-D_{ij}}$ from this positive expectation changes its log by at most the sup norm. The positive insertion bounds make both the denominator of the covariance ratio and one plus that ratio bounded below uniformly.

For the covariance term of (18), equations (8), (10), (13) imply
$$
 |\operatorname{Cov}_t(A,B)|\le K e^{-\lambda' d},\qquad
 |\partial_t\operatorname{Cov}_t(A,B)|\le K p e^{-\lambda' d},
 \quad\lambda'=\tfrac32\gamma .
 \tag{19}
$$
In detail, $\partial_t\operatorname{Cov}_t(A,B)$ is the sum of $\operatorname{Cov}_t(A',B)$, $\operatorname{Cov}_t(A,B')$ and $-\kappa_t(A,B,P)$. Expand \(A,B\) by the radius decompositions (13) and use (10) on each pair of supports for the cumulant sum over $P$. Their support separation is at least $d-R-S$ (or zero when this is negative). The factor $e^{\lambda(R+S)}$ and polynomial terms are absorbed by the slack $\lambda_a-\lambda>0$ in (13), and the remaining polynomial in $d$ by $\lambda-\lambda'>0$. The derivative estimates carry one factor $p$. The derivative of each one-point expectation in the denominator is $O(p)$ by (14), (11), (13). Thus the absolute derivative of the entire log covariance expression is at most $Kp e^{-\lambda'd}$. The direct error in (18) is zero at $t=0$ and has both $|E_{ij}(1)|$ and $|\partial_t E_{ij}(0)|$ bounded by $Kp e^{-\lambda_a d}$, the latter by (17) and differentiability of the log insertions.

Define the pressure remainder, modulo additive constants, by $R(c)=H_1(c)-H_0(c)-H'_0(c)$. Equations (18)–(19) give
$$
 |\Delta_j\Delta_i R|\le Kp e^{-\lambda'd}.
 \tag{20}
$$
Independently, (15) gives $|\Delta_i R|\le Kp^2$ by Taylor's integral remainder. Taking one further change yields $|\Delta_j\Delta_i R|\le 2Kp^2$. Interpolate these two estimates with $\tau=1/6$, using $\min(u,v)\le u^\tau v^{1-\tau}$. Then
$$
 |\Delta_j\Delta_i R|\le K p^{1+\tau} e^{-\lambda''d},\qquad
 \lambda''=(1-\tau)\lambda'=\tfrac54\gamma>\gamma .
 \tag{21}
$$
This step keeps a strict margin over the input interaction-norm exponent. The third-cumulant estimate (9)–(10) is used specifically to avoid a loss of one-half in the spatial decay rate before this interpolation.

### 6. Decomposition into vertex-box potentials

Choose a relative pressure value zero at the all-identity coarse field. For configurations differing from it at finitely many coordinates, use the log ratios (12) to compute $R$. The cocycle identity holds because finite-volume log ratios satisfy it and the local limits preserve it. Equivalently a change of finitely many fixed coarse variables tilts the unique conditional chart Gibbs law by the corresponding bounded action difference. This identity transports the relative pressure differences to arbitrary coarse data. They are continuous in the product topology by (7), (13) and the interaction tails.

For a finite vertex box $Q=[a,b]$ let $c^Q$ keep the coarse links with both endpoints in $Q$ and replace all other coarse fields by $I$. Set $R_Q(c)=R(c^Q)$; evaluate invalid or empty boxes as zero. Define a box potential by the two endpoint differences in each direction,
$$
 \Psi_Q(c)=
 \sum_{\alpha,\beta\in\{0,1\}^4}
       (-1)^{|\alpha|+|\beta|} R_{[a+\alpha,b-\beta]}(c) .
 \tag{22}
$$
For any finite containing box $Q_0$, summing (22) over its valid subboxes telescopes to $R_{Q_0}(c)$ by the one-dimensional two-end telescoping identity in each of four axes. The support of $\Psi_Q$ is contained in the internal links of $Q$.

When $D(Q)\le1$ there are uniformly finitely many internal links; $|\Delta_iR|\le Kp^2$ gives $\operatorname{osc}\Psi_Q\le K'p^2$. If $D=D(Q)\ge2$, choose its longest coordinate. Keeping the other face choices in (22) fixed, the two endpoint deletions in that coordinate remove two disjoint sets of links, each of size at most $K(1+D)^3$. Their base-point separation in that coordinate is at least $D-1$ whenever both sets are nonempty (a conservative bound $D-2$ also suffices). The mixed face difference is a telescoping sum of at most $K(1+D)^6$ single-coordinate mixed differences: vary the first slab in one telescoping sum and the other slab in a second, using arbitrary common backgrounds. Apply (21) to every term, then sum the finitely many other endpoint choices. The result is
$$ \operatorname{osc}\Psi_Q
 \le K p^{1+\tau}(1+D)^6 e^{-\lambda''D} . \tag{23} $$
There are at most $O((1+D)^8)$ integer vertex boxes of maximal width $D$ containing a fixed vertex. The bound also includes all small widths after increasing the constant. Summing (23) with weight $e^{\gamma D}$ proves
$$ \|\Psi\|_\gamma\le K p^{1+\tau}. \tag{24} $$
The endpoint decomposition uses the mixed-difference bound across opposite box faces. A symmetric-radius truncation of a function with only one-coordinate variation bounds would instead enlarge the support diameter at twice the localization radius and would lose the exponent margin.

For coarse configurations $c,c'$ differing on a finite edge set, the sum $\sum_Q(\Psi_Q(c')-\Psi_Q(c))$ converges absolutely in view of (24). The finite telescoping identity and the continuity of local pressure ratios show that it reproduces exactly $R(c')-R(c)$ (understood as the relative pressure on this pair). This follows first for configurations of finite support and then, by their approximation with identity outside expanding boxes, for every such pair $c,c'$.

Each box term may be averaged over the independent coarse gauge transformations at its vertices and then normalized by subtracting its identity value. This preserves support, continuity, translation covariance and the oscillation bound. It also preserves the local energy differences just derived: the pressure differences are gauge invariant on arbitrary pairs differing in finitely many coordinates, by covariance of the conditional chart specs, invariance of their Haar references, and their uniqueness. Gauge transformations of such a pair still change only that finite coordinate set. Sum and gauge integration interchange by the absolute local-difference bound, so the gauge-averaged interaction represents the same relative action. Apply the same normalization to the terms of $\mathcal T\Phi$. We obtain the gauge-invariant induced interaction in (2).

### 7. Contraction after finitely many steps

The infinite free coarse marginal at $p=0$ is product Haar, by AM5a. The pressure-ratio limit (12) defines the exact local conditional densities of the projected coarse Gibbs measure; equation (22) and the gauge-averaging argument express these ratios by the interaction $\mathcal R(\Phi)=\mathcal T\Phi+\Psi$. A detailed finite-period comparison to the Gibbs measure of this interaction is given in the next part and also supplies the infinite-volume marginal statement via its local limit. The estimate (24) in the original same box norm proves differentiability at Haar with derivative $\mathcal T$.

Choose $s_0$ so large that $\|\mathcal T^{s_0}\|_{\gamma\to\gamma}\le1/4$, possible by AM5a equation (5). Let $M_0$ be a finite bound for $\|\mathcal T\|+C_*p_*^\tau$. For sufficiently small input $p$ all first $s_0$ outputs are within the small neighborhood used above, since the one-step norm is at most $M_0 p$. Then
$$
 \|\mathcal R^{s_0}(\Phi)-\mathcal T^{s_0}\Phi\|_\gamma
 \le \sum_{i=0}^{s_0-1}\|\mathcal T^{s_0-1-i}\|
                     C_*\|\mathcal R^i(\Phi)\|_\gamma^{1+\tau}
 \le C' p^{1+\tau}.
$$
Shrink the input radius once more so $C'p^\tau\le1/4$. We obtain
$$ \|\mathcal R^{s_0}(\Phi)\|_\gamma\le\tfrac12\|\Phi\|_\gamma. \tag{25} $$
Iterate these groups of $s_0$ projected steps, with the intermediate one-step bound $M_0$ to keep every law in the specified neighborhood. This is exponential decay of the infinite induced interaction norms along the tower toward Haar, for all sufficiently small initial interactions in (1). Equation (3) of AM5a in particular removes the whole first-order Wilson perturbation; (2) controls the resulting nonlinear action and the later perturbations of other gauge-invariant interaction shapes.

## Not done / not checked

- These are real small-interaction estimates in the infinite periodic-limit regime. The independent AM5r review followed the main estimates and requested the scope and radius clarifications above and further local-pressure limit details. AM5m supplies the explicit cocycle, continuity, derivative-limit and infinite relative-energy arguments. The radius is very conservative; entry from rising Wilson coupling remains open.
- Periodized finite-volume comparison and composition of the resulting small global density errors is a separate packet section. The exact induced-action interpretation at large tori needs that comparison before using the contraction inside a finite-size tower.
- Extending the one-step split estimate to the whole small interaction neighborhood requires the original-exterior information estimate for long-range fine interactions; this is a parallel packet. Neither the infinite induced-action contraction alone nor a local chart response gives the split directly.
- There is no current formal verification, evidence for the physical rising coupling, or continuum mass-gap conclusion.

## Resume here

Review the hereditary weighted chart comparison with partial coordinate changes, the conditional three-function bound (9), its volume-independent sums, the differentiated insertion (18), and the mixed-face box decomposition (22). A successful audit would establish the nonlinear local interaction input at the Haar fixed point, leaving the periodic comparison and generalized split as the next connected tasks.
