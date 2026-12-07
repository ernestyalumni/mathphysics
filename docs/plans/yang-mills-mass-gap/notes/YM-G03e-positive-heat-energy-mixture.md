# YM-G03e. A positive heat mixture for the kinetic face derivative

## Result

In the single-link dimension-$d$ channel let $C_d=(d^2-1)/3$ and $u_d=\partial_\beta\log(2I_d(\beta)/\beta)$. At every $\beta>0$ there is a probability $\Pi_\beta$ on $0<y<1$ such that
$$
 u_d-u_1=J_\beta\int H_y(C_d)\,d\Pi_\beta(y),\qquad
 J_\beta=u_2-u_1,\qquad H_y(c)=\frac{1-y^c}{1-y}.
$$
Here $y=e^{-t}$ represents angular heat evolution for time $t$. The normalization makes $H_y(1)=1$ for every time. The scalar multipliers obey $0\le H_y(C_d)\le C_d$ and are 1-Lipschitz on the discrete Casimir spectrum. In the exact periodic two-dimensional Wilson ensemble this gives the optimal area-uniform comparison $\operatorname{Cov}(O_p,O_q)\ge J_\beta^{-2}\operatorname{Cov}(x_p,x_q)$ for distinct-base faces. In four dimensions the same positive mixture recovers the physical plaquette covariance from a family of normalized heat insertions. Their absolute covariances are bounded by $O(\beta^2)$ at $\beta\ge1$, uniformly in spatial volume and temporal extent. This bound does not yet decrease with separation.

**Conjectured** under the program ledger convention pending independent review. **Reproduced** for the radial-clock identities, finite differences of its moments and exact-sector numerical comparisons.

## 1. The radial clock at an outer sphere

Start four-dimensional Brownian motion at radius $0<r<\beta$ as in the positive-angle note. Write $R_s$ for the radius, $\sigma$ for its first hit on radius $\beta$, and
$$
 T=\frac32\int_0^\sigma R_s^{-2}\,ds,\qquad
 \mathbb E_*(X)=\frac{\mathbb E(e^{-\sigma/2}X)}{\mathbb E(e^{-\sigma/2})}.
$$
The radius is continuous, hits the outer boundary almost surely in finite time, and does not hit zero. In particular this clock is finite on the compact stopped path. The dimension-four radial generator is $(\partial_r^2+3\partial_r/r)/2$. For every real $c\ge0$ put $\nu(c)=\sqrt{1+3c}$. The positive regular function $f_c(r)=I_{\nu(c)}(r)/r$ solves
$$
 f_c''+3f_c'/r-(1+3c/r^2)f_c=0.
$$
Stop the resulting martingale $e^{-s/2-(3c/2)\int_0^s R_u^{-2}du} f_c(R_s)$ first on an inner sphere or the outer sphere. The function is bounded up to both ends, since $f_c(r)=O(r^{\nu(c)-1})$ at zero. The probability of an inner hit tends to zero as the inner radius tends to zero, by optional stopping of the harmonic function $r^{-2}$. Bounded convergence therefore gives
$$
 p_c(r,\beta):=\mathbb E_* e^{-cT}
 =\frac{I_{\nu(c)}(r)/I_1(r)}{I_{\nu(c)}(\beta)/I_1(\beta)} .
$$
At $c=C_d$ this is exactly the normalized character coefficient of the conditional angular exit law in the positive-angle note. Hence its angular law is a positive mixture of the compact $C$-heat kernels with the law of $T$ under $\mathbb E_*$. Harmonic completeness proves the statement without assuming that angle and exit time are independent. In the usual polar generator the angular Brownian generator is $\Delta_{S^3}/(2R_s^2)$, which explains the stated time normalization for $C=-\Delta_{S^3}/3$.

Let $Y=e^{-T}$ and size-bias its conditional law by $(1-Y)/(1-p_1(r,\beta))$. Write $v(c)=\partial_\beta\log[I_{\nu(c)}(\beta)/I_1(\beta)]$. At $r=\beta-\epsilon$ the exact radial formula gives $p_c=1-\epsilon v(c)+O_c(\epsilon^2)$ for every fixed $c$. Here $v(1)=J_\beta>0$. Under the size-biased law the $n$th moment of $Y$ is $(p_n-p_{n+1})/(1-p_1)$, tending to $[v(n+1)-v(n)]/J_\beta$ for every integer $n\ge0$. Compactness and polynomial density on $[0,1]$ identify a unique limit $\Pi_\beta$. For fixed $c>0$, $H_y(c)$ extends continuously with values $c$ at $y=1$ and $1$ at $y=0$. Thus $v(c)=J_\beta\int H_y(c)d\Pi_\beta$ for all $c>0$, giving the asserted representation at $c=C_d$. For $c=0$ take the zero multiplier.

The limit has no mass at $y=0$ since $v(c)\to0$ as $c\downarrow0$ and $H_0(c)=1$. It has no mass at $y=1$ since $v(c)/c\to0$ as $c\to\infty$ and $H_1(c)=c$. For the latter, $v(c)=(\nu(c)-1)/\beta+I_{\nu(c)+1}(\beta)/I_{\nu(c)}(\beta)-I_2(\beta)/I_1(\beta)=O_\beta(1+\sqrt c)$. The ratio lies in $(0,1)$ by its positive spherical integral. This derivation first stops inside the ball at every fixed $r<\beta$; the outer-boundary limit uses only bounded tests of the explicit size-biased laws.

As $\beta\to\infty$, $\int(1-y)d\Pi_\beta=[2v(1)-v(2)]/J_\beta=3/(2\beta^2)+O(\beta^{-3})$. This follows by applying the fixed-order expansion in the positive-angle note at $\nu=1,2,\sqrt7$. It describes the truncated time $1-e^{-T}$ under the limiting normalized law.

## 2. Optimal comparison on the two-dimensional torus

The Casimir spectrum starts at $0,1$. On $c\ge1$,
$$
 0\le\partial_c H_y(c)=-y^c\log(y)/(1-y)\le -y\log(y)/(1-y)\le1 .
$$
Together with $H_y(0)=0$ and $H_y(1)=1$ this proves the Lipschitz and pointwise bounds on the entire discrete spectrum. For any probability on dimensions, the paired-difference formula yields $\operatorname{Var}u\le J_\beta^2\operatorname{Var}C$. In the common-label periodic Wilson measure the earlier exact identities therefore give
$$
 \operatorname{Cov}(O_p,O_q)\ge J_\beta^{-2}\operatorname{Cov}(x_p,x_q)>0 .
$$
Their ratio tends exactly to $J_\beta^{-2}$ as the torus area grows at fixed $\beta$, since labels one and two dominate the two variances. Thus the constant cannot be improved uniformly in area. At $\beta\to\infty$, $J_\beta^{-2}\sim4\beta^4/9$. The three-state example in the first G03e paper still prevents a general comparison between nonzero-time autocorrelations of $C$ and $u(C)$ from this Lipschitz inequality alone.

## 3. A uniform moment bound in the full Wilson ensemble

The single-face identity of YM-G03c is the characteristic function of the electric generator $T_e^X$ on one spatial link for a unit color. Continue the face angle to $is$ for real $s$. The source integral is entire in the complex angle at fixed lattice. On the transfer side the Wilson Fourier coefficients decay factorially at fixed $\beta$ and lattice size; both $e^{sT_e^X}K^{1/2}$ and its weighted trace exist for every finite $s$. Analytic continuation and $\operatorname{Re}\tau(Pe^{isX})=\tau(P)\cosh s$ give
$$
 \operatorname{Tr}(\rho e^{s T_e^X})\le e^{\beta(\cosh s-1)}.
$$
The first two even terms give $\langle(T_e^X)^2\rangle=\langle C_e\rangle\le\beta$ by taking $s\to0$. At $s=\beta^{-1/2}$ and $\beta\ge1$, monotonicity of $(\cosh s-1)/s^2$ and $\cosh z\ge1+z^4/24$ give
$$
 \langle(T_e^X)^4\rangle\le24(e^{\cosh1-1}-1)\beta^2 .
$$
The color-averaged dimension-$d$ fourth generator moment is the mean of $(d-1-2j)^4$ over $0\le j<d$, namely $(9C_d^2-4C_d)/5$. Physical gauge invariance makes a fixed color's expectation equal to this average. Therefore
$$
 \langle C_e^2\rangle\le K_0\beta^2,\qquad
 K_0=[120(e^{\cosh1-1}-1)+4]/9 .
$$
In particular every normalized heat insertion has variance at most $\operatorname{Var}_\rho C_e$ by the same paired-difference identity.

For distinct temporal faces at separation $n$ in a periodic trace of length $N$, replace their kinetic coupling derivatives by the positive integral of $H_y(C_e)$ and $H_z(C_f)$ from section 1. Constants drop out on centering. This expresses the physical covariance as $J_\beta^2$ times the $\Pi_\beta\otimes\Pi_\beta$ average of the centered two-time heat products. Their absolute magnitudes are at most $K_0\beta^2$. To see this, use Cauchy–Schwarz in the eigenbasis of the physical transfer $A$ with positive weights $\lambda_i^{N-n}\lambda_j^n$. For a centered self-adjoint insertion $D$,
$$
 \sum_{ij}\lambda_i^{N-n}\lambda_j^n |D_{ij}|^2
 \le\sum_{ij}\lambda_i^N|D_{ij}|^2 .
$$
Weighted arithmetic–geometric mean followed by interchanging $i,j$ proves the inequality, including the endpoints. Division by the partition and the preceding variance bound give the claim and justify integration by domination. This comparison concerns heat averages of the angle responses. Individual unaveraged large-angle insertions can have much larger pointwise bounds.

The volume-uniform moment estimate controls the size before spatial or temporal decay. After scalar continuum normalization, the remaining task is a Wilson-specific suppression of the weighted separated heat correlations by order $\delta^8$ at fixed nonzero physical distance, together with the physical exponential envelope and the renormalization factors specified in the positive-angle note.

## Reproduction

Run `python3 heat_mixture.py` in the G03e evidence directory and compare with `heat-checks.txt`. An independent regular radial ODE series checks starts at relative distance $10^{-18}$ from the boundary. The script compares 14 boundary moments and all 105 mixed Hausdorff inequalities through degree 13 at each test coupling, checks the exact two-dimensional sharpness ratio at three areas, and evaluates the uniform thermal moment constant $K_0<10.062$.
