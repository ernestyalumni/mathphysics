# YM-AM5g. Improved Haar line comparison for the pinning patterns used in the split and projected RG

## Proposed result

For the projected SU(2) Haar chart of Hexagon v7, restrict the hereditary pinning class to arbitrary fixed coarse coordinates and arbitrary fixed entire chart cells. This includes the pinning patterns of the split estimate and local relative-action proof. Then the line endpoint Hamming response of YM-AM3 and YM-AM5b can be bounded by 23 instead of 3374. The improved bound integrates the private crossings in a free-cell interval before coupling its inside columns.

Consequently one can use auxiliary chart update cube side $\ell=96$ instead of 13500 in the small-coupling comparison, with the same later arguments for the specified pinning class. The explicit fixed Wilson one-step radius of AM3 becomes
$$
 \beta_* = \frac{1}{12288\cdot104^8}>0 .
 \tag{1}
$$
The same change improves the fixed-exponent and small-neighborhood constants in AM5b and AM6. These improvements still concern a very small strong-coupling region. The original AM3 argument covers the larger class with arbitrary individual inside or private crossing coordinates additionally pinned.

## Labels

- **conjectured**: the integrated pair comparison, coupling and dependency compatibility below, pending independent source review.
- **source-claims**: projected chart and global inverse of Hexagon v7 Theorem 441 and Proposition 444, with original inverse Jacobian bounds, at previously opened source lines 32939–33090 and 33354–33372.
- The finite rational expression in Section 2 is elementary exact arithmetic. No lattice run, model call or formal verification was used.

## Evidence

### 1. Integrating the pair density over private crossing variables

Use a directional cell $X_i=(u_i,z_i,c_i)$ of the chart, with the active inside column $u_i$, the seven non-root crossings $z_i=(\ell_a)_{a\ne0}$, and the coarse link $c_i$. In a free interval of cells all components of $u_i,z_i$ are free Haar reference coordinates. The coarse value $c_i$ can be either frozen or free. Exterior endpoint cells are fully fixed with arbitrary values.

For two given neighboring inside columns $u,w$, fill their tree-fixed coordinates with identity. In the projected expression write
$$
 M=\frac1{16}\sum_{a\ne0}(u_a\ell_a+\ell_aw_a),\qquad
 A(g)=\Pi_{\mathfrak{su}(2)}(g^{-1}M).
$$
The sum here is in the real quaternion vector space. Put $r=|M|\le7/8$. The derivative estimate of source Theorem 441(ii) holds for this fixed path sum with $7/8$ replaced by $r$: the differential of $A(ge^{t\zeta})$ is the imaginary projection of $-\zeta g^{-1}M$ and has operator norm at most $r$. The left-translated differential of $g\exp A(g)$ is a rotation times the identity plus a perturbation of norm at most $r$, as in the source proof. Equivalently one can repeat its metric Lipschitz argument at this fixed $M$. Thus after root inversion at prescribed $c$,
$$
 (1+r)^{-3}\le J^{-1}\le(1-r)^{-3}.
 \tag{2}
$$
The three powers are the real dimension of SU(2). Quaternion norm here is the source Hilbert–Schmidt norm divided by $\sqrt2$, so these are exactly the same singular-value estimates in matching units.

Integrate each pair over its non-root crossings to obtain a positive inside-column transition factor
$$
 K_c(u,w)=\int J(G(c;z,u,w);z,u,w)^{-1}\,dz .
 \tag{3}
$$
This is the conditional coarse link density for given inside columns. For a free coarse coordinate also integrate over $c$; the exact Haar change of root variable gives a factor identically one.

In (3) the original non-root crossings are iid Haar. Each summand of $M$ has the form $T_a=(p_a+u_a^{-1}p_aw_a)/16$ with iid Haar $p_a=u_a\ell_a$, for fixed $u,w$. It is a real linear image of a uniform unit quaternion by an operator of norm at most $1/8$, centered and symmetric. The seven $T_a$ are independent. Tree-fixed offsets satisfy the same statement with $u_a=w_a=I$.

### 2. Uniform integrated upper and lower bounds

For the lower bound in (2), the function $(1+r)^{-3}$ is convex and decreasing for $r\ge0$. Independence and centering give $\mathbb E r^2\le7/64$, hence Jensen's inequality yields
$$
 K_c(u,w)\ge (1+\mathbb E r)^{-3}\ge(8/11)^3=512/1331 .
 \tag{4}
$$

For the upper bound, use the exact directional moments of a Haar quaternion $X$:
$$
 \mathbb E(\theta\cdot X)^{2n}
 =\frac{(2n)!}{4^n n!(n+1)!},\qquad |\theta|=1,
$$
with all odd moments zero. For any fixed unit quaternion-space direction $\theta$, each scalar product $\theta\cdot T_a$ is a Haar coordinate scaled by at most $1/8$. Its even exponential-series coefficients are bounded coefficientwise by those of $\exp(t^2/512)$, since $(n+1)!\ge2^n$. Multiplying over the seven independent terms gives the coefficient bound $\exp(7t^2/512)$ for $\theta\cdot M$. Averaging the directional moment over a uniform independent $\theta$ and using the same coordinate formula at direction $M/|M|$ gives
$$
 \mathbb E |M|^{2n}\le M_n:=(7/128)^n(n+1)! .
 \tag{5}
$$
For odd moments Cauchy–Schwarz and the arithmetic-geometric mean yield
$$
 \mathbb E |M|^{2n+1}\le \sqrt{M_n M_{n+1}}\le M_n/4+M_{n+1}.
$$
Let $h=7/8$. Expand $(1-r)^{-3}=\sum_{k\ge0}\binom{k+2}{2}r^k$. For $k<16$ use (5) and the odd bound; for $k\ge16$ use $\mathbb E r^k\le M_8 h^{k-16}$. The latter weight sum is exactly
$$
 \sum_{m\ge0}\binom{m+18}{2}h^m=2624 .
$$
Combining these gives the explicit rational bound
$$
 \begin{aligned}
 K_c(u,w)&\le \mathbb E(1-r)^{-3}\\
 &\le\sum_{n=0}^7\Big[\binom{2n+2}{2}M_n+\binom{2n+3}{2}(M_n/4+M_{n+1})\Big]
          +2624M_8\\
 &=\frac{285078219209483}{70368744177664}<\frac{41}{10}.
 \end{aligned}
 \tag{6}
$$
The same lower and upper bounds contain the integrated free-$c$ factor one. These estimates use arbitrary inside columns and prescribed coarse values, even when the latter are far from identity.

### 3. Coupling free inside columns and then private variables

Fix a line interval of free cells with arbitrary common freezing of some of its coarse coordinates. The rest of the pinning class consists of fully fixed cells, which separate free intervals. Integrate all $z_i$ in the free interval and all its free $c_i$. The resulting inside-column density has the nearest-neighbor pair factors (3) when $c_i$ is fixed and the factor one otherwise. The left boundary's factor can be an arbitrary positive function of the first inside column because the prior cell's private variables and coarse coordinate are prescribed. The right boundary factor analogously uses the common last pair and prescribed neighboring column. All interior pair factors are in $[m,M]$ where $m=512/1331$ and $M=41/10$.

For two versions with the same right boundary and different left endpoint data, sample the first inside column with expected Hamming discrepancy at most one. Reveal the following columns from left to right. Every subsequent transition has density proportional to $K_{c_i}(u_i,u_{i+1})H(u_{i+1})$ with the positive future partition function $H$ common to both versions. Thus its common minorization is the probability proportional to $H$ with weight
$$
 \theta=m/M=5120/54571.
$$
Couple with this common part when inside columns differ, and identically thereafter once they meet. The expected number of mismatching inside columns is at most $\sum_{k\ge0}(1-\theta)^k=1/\theta$. A reversed reveal gives the same bound for a change at the right endpoint and common left endpoint.

Given all inside columns, the private crossing variables and any free coarse coordinates of the free cells have independent pair laws. Couple each of these pair laws identically when the two corresponding inside endpoints and fixed coarse values agree. A mismatch in its private variables can therefore occur only at a pair adjacent to a mismatching inside column or to the changed outside column. A whole cell mismatch costs at most one in the AM3 Hamming metric, and the indicator of mismatch in its cell is bounded by the sum of the mismatch indicators at its two inside endpoints (with a possible changed exterior right endpoint). Thus the expected total Hamming discrepancy inside the free interval is at most
$$
 2/\theta+1<23.
 \tag{7}
$$
When the changed endpoint is at the left, the fixed boundary private variables are outside the updated interval and contribute no additional cost. In a direction with zero active inside variables the free pair laws already separate; the same bound trivially holds. If a single changed fully frozen cell is both endpoints of an interval on a periodic line, telescope the two boundary changes. For the fitting auxiliary cubes of AM3, one outside discrepancy touches at most one endpoint of the free line interval inside the cube, since the cube is shorter than half a periodic line. Other internal pinned cells only reduce the relevant interval.

### 4. Consequences for the earlier proofs

The relevant comparison statements of AM3 Section 3 and AM5b Section 2 count $2\ell^3$ cube translates at which a discrepant free exterior cell is adjacent in its own direction, with $\ell^4$ update cubes containing each cell. At Haar use the endpoint response $C_0=23$ from (7) for the specified pinning class. Take $\ell=4C_0+4=96$. Then the unweighted base column ratio is at most $46/96<1/2$. The perturbation TV comparison and counting in AM3 apply verbatim, with at most $192(\ell+8)^4$ conditional Wilson action oscillation per cube. They give (1) and the column ratio at most $3/4$ at that radius.

For AM5b choose the same relative exponents but now with this smaller fixed cube side,
$$
 \gamma=\frac{\log(4/3)}{2(\ell+8)},\qquad
 \lambda=7\gamma/4,\qquad \lambda_a=15\gamma/8.
$$
Then $e^{\lambda(\ell+2)}\le(4/3)^{7/8}<4/3$, so the weighted base column ratio $2C_0 e^{\lambda(\ell+2)}/\ell<2/3$ as required. The long interaction estimates, near-block perturbation bounds, and nonlinear norm proof of AM5b use the same formulas with $\ell=96$. They still yield a nonempty neighborhood after shrinking its radius for the same inequalities. The AM6 generalized split similarly replaces the Haar column estimate with this one and keeps its separate top-law original-link comparison.

The restricted hereditary pinning class used here suffices for the intended applications:

- The fiber inequality fixes all coarse coordinates and can fix all cells outside a cube.
- Screening and layer estimates fix an arbitrary subset of coarse coordinates, then freeze full cells of either observed set for the maximal-correlation proof. Fine exterior information can be enlarged to entire chart cells as in AM3/AM6.
- The conditional residual estimates are given the complete coarse field, with maximal correlation between supports of full cells.
- AM5b's hereditary covariance and three-function bounds condition on supports enlarged to whole cells. Its relative-action differences require changes of one frozen coarse parameter, including when the rest of its cell remains free. The source-term bound there uses the block's diameter for blocks that meet that parameter or its neighbor, and the far interaction-factor bound. Internal comparison under common pinning uses precisely the class above.

A free cell in the internal block comparison can have its coarse coordinate already pinned; the transition (3) treats this case. The old wider pinning theorem remains available for problems that freeze individual inside or private crossing variables independently. The improved constants are asserted only for the specified class and its uses listed here.

## Review targets

Check the source inverse derivative with the actual path sum norm $r$, the independent Haar quaternion moment coefficient comparison, and the rational sum in (6). Verify the inside-column reveal with exterior private variables fixed, and the conditional private pairing after inside columns have been coupled, especially the right endpoint charge in (7). Review each of the four downstream uses of the restricted pinning class before using the radius improvement in the complete tower.
