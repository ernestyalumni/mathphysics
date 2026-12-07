# YM-G03e. A finite positive heat rule with an exponential electric tail

**Conjectured** pending independent review. **Reproduced** for the low-spin quadratures and spin-weight checks below.

The preceding heat-mixture note gives the centered temporal plaquette insertion, up to its additive constant, as $J_\beta F(C_e)$ in the physical transfer trace, where $F(c)=v(c)/v(1)=\int H_y(c)d\Pi_\beta(y)$, $C_d=(d^2-1)/3$ and $H_y(c)=(1-y^c)/(1-y)$. Here $J_\beta\sim3/(2\beta^2)$. A finite positive rule recovers the insertion on its first $D$ representations exactly. At every spatial volume and time period its thermal error decreases exponentially in $D$ beyond a constant multiple of $\beta$. In particular one can reduce a sufficient temporal energy-decay estimate to finitely many same-link, same-heat-time correlations, at any prescribed additive accuracy. The decay of those correlations at weak coupling remains open.

## 1. Finite positive rule

Write $s=y^{1/3}$. For $d\ge2$ the identity
$$
 H_{s^3}(C_d)=\frac{1+s+\cdots+s^{d^2-2}}{1+s+s^2}
$$
extends to both endpoints. Let $d\nu(s)$ be the pushforward of $d\Pi_\beta(y)$ divided by $1+s+s^2$. All its moments follow from the Bessel function in the preceding note:
$$
 \int s^k d\nu(s)= F((k+1)/3)-F(k/3),\qquad k\ge0 .
$$
For $D\ge2$ an $M=\lfloor D^2/2\rfloor$-point positive Gauss rule integrates every numerator through degree $D^2-2$, since $2M-1\ge D^2-2$. If the measure has fewer than $M$ support points, take that measure itself. Equivalently, diagonalize the compression of multiplication by $s$ onto polynomials of degree below $M$ in $L^2(\nu)$ and use the spectral measure of the constant 1. Its moments agree up to degree $2M-1$ by splitting each monomial as $s^i s^j$ with $i,j<M$ or as $s^i\,s\,s^j$. The nodes lie in $(0,1)$ since the previous note excludes endpoint atoms. Multiply each Gauss weight by $1+s_j+s_j^2$. The resulting positive weights sum to one by the $d=2$ identity. They reproduce all $F(C_d)$ with $d\le D$, including $d=1$ where both sides vanish.

These weights can be compressed constructively to at most $D-1$ atoms $y_j=s_j^3$. Form the matrix with rows $d=2,\ldots,D$ and columns $H_{y_j}(C_d)$. Whenever it has more columns than rank, use a nonzero null vector $a$. The constant first row gives $\sum_j a_j=0$. Subtract $a\min_{a_j>0}w_j/a_j$ from the weights and delete zero weights. Each step preserves moments and nonnegativity and removes at least one column. The remaining convex combination $F_D(c)=\sum_j w_jH_{y_j}(c)$ depends only on $(\beta,D)$, independently of the lattice, time separation and gauge field. All its multipliers and the exact multipliers lie in $[0,C_d]$.

## 2. A volume-uniform thermal error

Write $\langle\cdot\rangle$ for the normalized periodic one-slice trace and $\|X\|_2^2=\langle X^*X\rangle$. Conditional on the one-link dimension $d$, the generator $T$ in a fixed unit color has equal weights on $1-d,3-d,\ldots,d-1$. Gauge rotations at the source act irreducibly on its left spin index. Tracing its other indices gives a scalar conditional left density. Thus $\mathbb E(T^2\mid d)=C_d$ and $\mathbb E(T^8\mid d)\ge C_d^4$. At least half the weights have $2|T|\ge d-1$. The preceding note gives $\langle e^{uT}\rangle\le\exp[\beta(\cosh u-1)]$ in both directions. For $\beta\ge1$, set $a=\cosh 1-1$. Using $u=1/\sqrt\beta$ in the eighth-order term of $\cosh(uT)$ gives
$$
 \langle C^4\rangle\le 8!e^a\beta^4 .
$$
The same bound at $u=\pm1$ gives $\Pr(d>D)\le4\exp(a\beta-D/2)$. This last inequality uses $d\ge D+1$ on the tail. Since the two multipliers agree pointwise below the cutoff, Cauchy–Schwarz twice gives
$$
 \|F(C_e)-F_D(C_e)\|_2
 \le \langle C_e^4\rangle^{1/4}\Pr(d>D)^{1/4}
 \le B\beta\exp[(a\beta-D/2)/4],\quad
 B=(4\cdot8!e^a)^{1/4}.
$$
All constants are uniform in spatial volume and time period. For any $K>0$, $D\ge2(a+4K)\beta$ gives error at most $B\beta e^{-K\beta}$. Integer ceilings are understood.

There is also a simple, coarser single-channel estimate. For $c=C_d$ with $d\ge3$, Taylor's bound for $(1-h)^c$ with $c\ge2$ gives $0\le c-H_y(c)\le c(c-1)(1-y)/2$. This is also exact at $c=0,1$. Since $\int(1-y)d\Pi_\beta=3/(2\beta^2)+O(\beta^{-3})$, the eighth moment above implies $\|F(C_e)-C_e\|_2=O(1)$ uniformly as $\beta\to\infty$. This estimate yields an additive $O(\beta^{-3})$ error when both physical plaquette insertions are replaced by their scaled Casimirs in a separated covariance. It gives no relative error when the covariance is smaller than that scale.

## 3. A diagonal sufficient condition

For physical self-adjoint insertions, define their centered time-$n$ pairing by the normalized trace with powers $A^{N-n},A^n$ of the positive physical transfer. In its eigenbasis the sesquilinear form on matrix entries has nonnegative weights $\lambda_i^{N-n}\lambda_j^n/Z_N$. Its diagonal on the centered $X$ is nonnegative and at most $\langle (X-\langle X\rangle)^2\rangle$ by weighted arithmetic–geometric mean and the symmetry $|X_{ij}|=|X_{ji}|$. This form obeys Cauchy–Schwarz, including between different spatial links. Centering contracts the one-slice norm. Since $\langle C_e^2\rangle\le K_0\beta^2$, $K_0<10.062$, changing both insertions from $F$ to $F_D$ gives an absolute error in the physical covariance of at most
$$
 2J_\beta^2\sqrt{K_0} B\beta^2\exp[(a\beta-D/2)/4].
$$

At links $e,f$ write $Q_{j,e}(n)$ for the nonnegative time-$n$ autocorrelation of the centered $H_{y_j}(C_e)$. Jensen in this same seminorm and Cauchy–Schwarz give the explicit finite reduction
$$
 |\operatorname{Cov}(x_e(0),x_f(n))|
 \le J_\beta^2\sqrt{\sum_j w_j Q_{j,e}(n)\sum_j w_j Q_{j,f}(n)}
 +2J_\beta^2\sqrt{K_0} B\beta^2\exp[(a\beta-D/2)/4].
$$
Here $x$ denotes the half-trace of a temporal face, with the two insertions in distinct slabs. The bound applies to arbitrary spatial displacement. For translated links the two diagonal sums agree. It bounds decay in the chosen temporal separation and does not give a separate spatial decay exponent at equal time. The square root uses only diagonal time correlations at identical heat parameters on the same link.

For the proposed scalar normalization $Z_{\mathcal E}(\beta)/(\delta^4 g_{\rm bare}^2)$ the additive error after normalization is $O(Z_{\mathcal E}^2\delta^{-8}e^{-K\beta})$. A fixed $D=O(\beta)$ makes this vanish at each fixed physical separation if $K\beta-8\log(1/\delta)-2\log |Z_{\mathcal E}|\to+\infty$. This condition specifies the assumed running and normalization. A finite-cutoff uniform bound with an $e^{-mR}$ envelope for unbounded physical separations $R$ requires adding $8mR$ to $D$ or proving further decay of the tail. The finite-channel reduction does not supply the required decay of the retained channels, the tuned continuum construction or its spectral gap.

## Reproduction

Run `python3 finite_heat_channels.py` from the G03e evidence directory. The check constructs the Gauss rule from two finite moment matrices, compresses it by positive-weight elimination and compares its multipliers with the Bessel formula at three couplings. It checks the eighth-moment and conditional-tail inequalities for every dimension through 200. The proof above, rather than finite floating-point comparison, gives the all-dimension statements.
