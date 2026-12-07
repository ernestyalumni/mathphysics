# YM-G03e. A simultaneous growing-box weak-coupling window for the scalar response

**Conjectured** under the program's review convention. **Reproduced** for the exact axial-strip chain identities and quaternion checks on every edge through side four.

Let $B_L=[0,L]^4\cap\mathbb Z^4$ have free boundaries and $L\ge2$ edges per side. In the notation of the open-box weak-response note set
$$
 \eta=L^9(\log\beta)^{3/2}/\sqrt\beta .
$$
For large $\beta$ and $\eta$ at most a sufficiently small absolute constant, the absolute error in either fixed-box Wick covariance there is $O(\eta)$, uniformly in the two faces. This gives a simultaneous weak-coupling and growing-volume window. If the separation $r=|v-w|$ and minimum distance $h$ of their six-face sets to the boundary satisfy $1\ll r\le h$, the sum of six face energies obeys
$$
 \left|\beta^2 r^8\operatorname{Cov}_{B_L}(S_v,S_w)-9/\pi^4\right|
 \le C\{r^8\eta+r^{-1}+(r/h)^4\}.
$$
The same statement holds for the centered sum of $O$ functions with multiplier $\beta^{-2}$ and limiting coefficient $4/\pi^4$. Constants do not depend on $\beta,L,v,w$. This window concerns scales growing as small powers of $\beta$, much shorter than physical correlation lengths on a logarithmically running trajectory.

## 1. One chart with two high-probability sets

Gauge-fix the tree of canonically ordered paths from the corner, taking positive coordinate steps in increasing coordinate order. To compare the path to vertex $v$ followed by a positive edge in direction $j$ with the canonical path to $v+e_j$, swap this final step past the steps in larger coordinates. There are at most $3L$ adjacent swaps. Each swap inserts a conjugate elementary plaquette, with either orientation, and the plaquettes in a strip are distinct: their bases are the different vertices preceding the crossed steps. Bi-invariance of group distance and Cauchy–Schwarz give for every chord link principal angle
$$
 |a_e|^2\le 3L \sum_{f\in\mathrm{strip}} \theta_f^2\le C L S,
 \qquad S=\sum_f(1-\cos\theta_f),\quad 0\le\theta_f\le\pi .
$$
The last step uses $1-\cos\theta\ge2\theta^2/\pi^2$. The linear version for any real-valued chord field gives $|a_e|^2\le CL Q$, $Q=\|Da\|^2/2$, by the oriented boundary of the same strip. Both statements hold in three Lie-algebra components.

The chord count $M$ and plaquette count are $O(L^4)$. Fix a large numerical $A$ and $T=A L^4\log\beta/\beta$. For the normalized Wilson law, the tree-Haar partition of $e^{-\beta S}$ is at least $\exp[-C L^4\log\beta]$: restrict all $M$ chord angles to $\beta^{-1/2}$. Each Haar ball has mass at least $c\beta^{-3/2}$ and each face action is at most $C/\beta$. Thus $\Pr_W(S>T)\le\beta^{-12}$ for $A$ sufficiently large. For the Gaussian chord law of density proportional to $e^{-\beta Q}$, $2\beta Q$ is chi-square with $3M$ degrees of freedom. Its exponential moment gives $\Pr_G(Q>T)\le2^{3M/2}e^{-\beta T/2}\le\beta^{-12}$. The exponent 12 leaves room for bounded powers of the Wilson observables.

Set $b^2=C L T$. Both good sets lie in the common chart $\max_e|a_e|\le b$ by their respective strip inequalities, and $b=o(1)$ when $\eta$ is bounded and $\beta$ grows. Identify each of them there by the exponential map, and take their **union** $\Omega$. It has probability at least $1-\beta^{-12}$ under each corresponding law. At every point in $\Omega$ at least one of $S,Q$ is at most $T$.

## 2. Local moments under comparison of the densities

Let $H_f$ be the vector logarithm of the plaquette and $F_f=(Da)_f$. On the common chart the fixed four-link word expansion gives $|H_f-F_f|\le Cb^2$. Hence $\|H-F\|\le C L^2 b^2$. Also $\max_f |H_f|\le Cb$ and $|S-\|H\|^2/2|\le Cb^2\|H\|^2$. On $\Omega$, $\min(\|H\|,\|F\|)\le C\sqrt T$ and either norm is at most $C(\sqrt T+L^2b^2)$. It follows that
$$
 \beta |S-Q|\le C\beta(\sqrt T L^2b^2+L^4b^4+b^2T)\le C(\eta+\eta^2).
$$
The product Haar log-Jacobian relative to its constant value at zero has absolute value at most $C M b^2\le C L^9\log\beta/\beta$. Therefore the two **conditional normalized** densities on $\Omega$ differ by a multiplicative factor between $e^{-C\eta}$ and $e^{C\eta}$, with constants absorbing the two normalizations. No determinant bound depending on the tree is required.

For each face put $X_f=\beta(1-x_f)$ and $G_f=\beta |F_f|^2/2$. Their pointwise difference on $\Omega$ is at most $C\beta b^3\le C\eta$. The Gaussian $G_f$ has all fixed moments bounded uniformly because the face marginal covariance of $\sqrt\beta F_f$ per color is a projection diagonal at most one. This bounds their conditional moments on a set of Gaussian probability at least $1-\beta^{-12}$ as well. For products of two fixed face observables, substitute $G_f$ for $X_f$ on $\Omega$ and compare the densities there. Both errors are $O(\eta)$ by these moment bounds. Off $\Omega$, $0\le X_f\le2\beta$, while Cauchy–Schwarz and the Gaussian fourth moments control the corresponding Gaussian tail. This proves the uniform $O(\eta)$ errors in the means and covariances. For the orbital observable use the exact formula
$$
 O_f/\beta=-1+(2/3+1/\beta)X_f-X_f^2/(3\beta).
$$
The same conditional argument with fourth or higher Gaussian moments gives error $O(\eta+\beta^{-1})=O(\eta)$ against $-1+2G_f/3$. Its absolute Wilson magnitude is bounded by $1+\beta/3$ off $\Omega$. The finite-box Gaussian covariances are the Wick values $3P_B(p,q)^2/2$ and $2P_B(p,q)^2/3$ in the preceding note.

## 3. A quantitative distance-to-boundary estimate for the Gaussian curl

In the full lattice chain complex write $\partial_j=d_{j-1}^*$, and let $Q_\infty=I-P$ project on closed square chains. The componentwise nearest-neighbor Laplacian is $\Delta=d_1\partial_2+\partial_3 d_2$ on squares. For the unit face vector $e_p$ put $g=d_2\Delta^{-1}e_p$. The Fourier definition is unambiguous as an $\ell^2$ three-chain since its symbol is $O(|k|^{-1})$ near zero in dimension four. The Fourier identity $\partial_3g=Q_\infty e_p$ holds in $\ell^2$. Its kernels satisfy $|g(x)|\le C(1+|x-p|)^{-3}$ and $|(\partial_3g)(x)|\le C(1+|x-p|)^{-4}$. These bounds follow by the same smooth-cutoff shell argument as the full scalar tensor: a homogeneous-order numerator of order $-1$ or 0 contributes respectively $C_N\rho^3(1+\rho r)^{-N}$ or $C_N\rho^4(1+\rho r)^{-N}$ per shell.

Let $p$ have depth at least $h$. Multiply $g$ by a cutoff on three-cells equal to one within a ball of radius $h/4$ about $p$, zero outside radius $h/2$, and with neighboring differences at most $C/h$. For large $h$ the boundary $\partial_3(\chi g)$ is a finite closed square chain inside the box. The $\ell^2$ norm of its error from $Q_\infty e_p$ is $O(h^{-2})$. Squaring the tail gives $C\sum_{t\ge h/4}t^3t^{-8}=O(h^{-4})$, and the cutoff commutator squared contributes at most $C h^{-2}\sum_{h/5\le t\le h}t^3t^{-6}=O(h^{-4})$. Let $Q_B$ be the projection onto the finite closed square chains extended by zero. Since $Q_B\le Q_\infty$, the best-approximation bound gives $\|(Q_\infty-Q_B)e_p\|\le C h^{-2}$. The difference of these nested projections is itself a projection. Applying Cauchy–Schwarz to its matrix element for two interior faces of depths $h_p,h_q$ gives
$$
 |P_B(p,q)-P(p,q)|\le C h_p^{-2}h_q^{-2}.
$$
For the six face pairs the preceding note gives the full infinite kernel up to $O(r^{-5})$. Squaring, summing all 36 entries and multiplying by $r^8$ gives an $O(r^{-1}+(r/h)^4)$ error when $1\le r\le h$. This proves the simultaneous bound above.

For example take $L=\lfloor\beta^{1/32}\rfloor$, $r\asymp\beta^{1/64}$, and sites of depth comparable to $L$. Then $r^8\eta\to0$, $r/h\to0$ and the nonzero scalar limit follows in a single sequence. At logarithmic running $\beta=O(\log(1/\delta))$, such $\delta r$ tends to zero. Control at fixed positive physical distance, periodic geometry and the nonperturbative spectrum remains open.

## Reproduction

Run `OPENBLAS_NUM_THREADS=1 python3 weak_box_strips.py` in the G03e evidence directory. The script checks the exact integer boundary of every axial strip, the absence of repeated faces, and the angle inequality on deterministic noncommuting SU(2) links for $L=1,2,3,4$. The Gaussian projector and the scalar Fourier coefficient have separate exact and numerical checks in the preceding note.
