# YM-R257 | Angular averaging through a maximizing center

## Result

Consider the seven-link Wilson conditional law of YM-R239 and YM-R241. For the six exterior vectors \(b_i\in\mathbb R^4\) with \(a_i=|b_i|\le5\), define
\[
 G(x)=\sum_{i=1}^6|x+b_i|,\qquad
 E=36-\max_{S^3}G,\qquad h=81/20 .
\]
For every exterior the central marginal and the joint seven-link law admit Poincaré coefficients bounded by \(P(t)e^{tH}\) for one exterior-independent polynomial \(P\), with degrees at most 12 for the center and 14 for the joint law when taken separately. Take \(H=6 B_0+\ell E\) as in Section 3, where
\[
 H\le \frac {1197}{5000}+\frac9{250}E,\qquad
 H\le \frac{107}{1125}E\quad(E\ge h).                         \tag{1}
\]
Using the \(436/t\) bound of YM-R239 on \(E\le h,\ t\ge100\), the single-link and separated joint inverse moment conclusions of YM-R241 hold for \(t\ge100\) throughout \(1\le p<1125/107\), under the structural and separated face assumptions of that note. The nonseparated case retains the corresponding restriction on the product of the power and overlap multiplicity. This improves \(14013/1600\). The earlier hypotheses on Wilson lattices, coupling and the joint face moment still apply.

A positive barrier for the limiting potential \(G\) requires a critical point with three independent transverse directions in positive balance. Section 5 gives a quantitative global rank condition and the local Hessian condition. Neither condition suffices for a barrier.

## Labels

**conjectured**. Paper calculation using the semicircle inequalities in YM-R244 Sections 1 and 2, the spin comparison in its Section 4, the local face estimates of YM-R174 and YM-R238, the aligned estimate of YM-R239 and the joint face moment application of YM-R241. The new steps use a maximizing endpoint to charge the projected transverse directions to its excess price and give (1). The conclusions concern conditional variances and a sufficient moment range.

## Evidence

### 1. Circle interpolation with a squared transverse projection

For \(x=n\) use the constant path with zero loss. Otherwise fix a maximizer \(n\) of \(G\) and any other point \(x\in S^3\). Set \(p=(n+x)/2,\ R=|x-n|/2,\ e=(n-x)/(2R)\). Take a two-plane \(P\) perpendicular to \(p,e\), including the case \(p=0\). In particular \(P\perp n\). For a unit \(v\in P\) join \(n\) to \(x\) by the semicircle \(p+R(e\cos\theta+v\sin\theta)\). Its length is \(\pi R\le\pi\).

Use one exterior vector \(b\) and put \(m=|p+b|\). The length is constant if \(m=0\). Otherwise put \(\lambda=\min(m,R)\), \(r=\max(m,R)/\lambda\), \(u_0=(p+b)/m\), \(k=r u_0\cdot e,\ w=r u_0\cdot v\). In units of \(\lambda\), write the endpoint lengths as \(A\pm B=\sqrt{1+r^2\pm 2k}\). Define \(A'\) and \(S\) by \(A'\pm S=\sqrt{1+r^2\pm2\sqrt{k^2+w^2}}\). Thus \(A\ge A'\ge r,\ |B|\le1,\ A B=k\).

The affine minorant of YM-R244 Section 2 bounds the length below by its cosine interpolation between endpoint lengths plus a sine coefficient odd in \(v\), minus a nonnegative even loss \(L(v)\). In unscaled units that proof gives, whenever \(w\ne0\),
\[
 L(v)\le\lambda(A-A')\left(1+\frac{B^2}{2(r^2-B^2)}\right),
 \qquad
 A-A'=\frac{w^2}{(A+A')(A'^2-B^2)} .
\]
The identity follows from \(w^2=(A^2-A'^2)(A'^2-B^2)\). For \(w=0\) take zero loss and zero sine coefficient, using concavity in \(\cos\theta\). If \(r^2=B^2\), then \(w\) vanishes identically. For the same minorant, the pointwise bound in YM-R244 equations (3) and (4) is \(L(v)\le (3/7)\lambda(1-|\sin\phi|)\), where \(\phi\) is the angle of \(v\) to the projected \(u_0\). A zero projection has zero loss.

With uniform circular averaging,
\[
 \mathbb E_v w^2=\frac{r^2|\Pi_P b|^2}{2m^2}
 \le \frac{r^2-k^2}{2}
 =\frac{(r^2-B^2)(1-B^2)}{2}.
\]
Also \((1-B^2)(1+B^2/(2(r^2-B^2)))\le1\), since \(1+B^2\le2r^2\). Since \(\lambda\le R\le1\), it follows that \(H_b=\mathbb E_v L(v)\) satisfies
\[
 H_b\le\min\left\{\gamma,\frac{\lambda}{4r}\right\},
 \qquad \gamma=\tfrac37(1-2/\pi)<12/77 .
\]
When \(a=|b|>1\), let \(z=|p|\), so \(R^2=1-z^2,\ m\ge a-z\). Since \(\lambda/r\le R^2/m\), maximizing \((1-z^2)/(a-z)\) gives
\[
 H_b\le c(a)=\frac1{2(a+\sqrt{a^2-1})}.
                                                                    \tag{2}
\]
Choose a single \(v\) with the sum of the individual losses at most the sum of their means. Reversing \(v\) leaves each loss unchanged and permits the total sine coefficient to be nonnegative. Thus \(G\) along this path is at least \(G(x)-\sum_i H_{b_i}\). In the bounds below each \(H_{b_i}\) is replaced by a number independent of the starting point \(x\).

### 2. Angular misalignment with the maximizing endpoint

Let \(\delta=1+a-|b+n|\) and \(d=5-a\). For \(a>0\),
\[
 |\Pi_P b|^2\le a^2-(n\cdot b)^2\le2a(a-n\cdot b)
  =a\delta(1+a+|b+n|)\le2a(1+a)\delta .
\]
In particular \(\sum_i(d_i+\delta_i)=E\). For \(a>3\), \(m>R\). Keeping the actual projection in the second-moment calculation gives
\[
 H_b\le
 \frac{R^2|\Pi_P b|^2}{4m(m^2-R^2)}
        \left(1+\frac{R^2}{2(m^2-R^2)}\right)
 \le K(a)\delta .                                                   \tag{3}
\]
Here one may use
\[
 q=\frac1{a^2-1},\quad
 K(a)=\frac{a+1}{2a^2}
       \frac2{1+\sqrt{1-9/a^2}}\frac{1-q/2}{(1-q)^2}.
\]
Indeed \(R^2/m^2\le\max_z(1-z^2)/(a-z)^2=q\). Also \((1-z/a)^3\ge1-3z/a\), and \(\max_{0\le z\le1}(1-z^2)/(1-3z/a)=2/(1+\sqrt{1-9/a^2})\). Substitution into the first bound proves (3). All factors defining \(K\) are nonincreasing in \(a\).

### 3. Exact scalar majorants and inverse moments

Write \(\ell=9/250,\ B_0=399/10000\). We claim that every indicated circular mean satisfies
\[
                        H_b\le B_0+\ell(d+\delta).                  \tag{4}
\]
The following checks cover the endpoints as well.

* For \(a\le16/9\), use \(\gamma<12/77<1559/10000=B_0+\ell(5-16/9)\).
* On \([16/9,9/2]\) the positive function \(c(a)=(a-\sqrt{a^2-1})/2\) is convex. At the endpoints it is bounded respectively by \(1559/10000\) and \(579/10000\), the values of \(B_0+\ell(5-a)\). Each endpoint check follows from \(4a s\ge1+4s^2\) at the stated bound \(s<1/2\). The affine bound follows throughout.
* On \([9/2,19/4]\), \(K\le9/50\). In fact \(q\le1/19\), \(\sqrt{1-9/a^2}\ge7/10\), and \(K\le(11/81)(20/17)(19/18)^2<9/50\). For positive \(K_0\ge\ell\), \(\min(c,K_0\delta)-\ell\delta\le(1-\ell/K_0)c\). Thus \(H_b-\ell\delta\le (4/5)c(9/2)<(4/5)(57/1000)<489/10000\), the smallest permitted intercept on this interval.
* On \([19/4,5]\), \(K\le4/25\). Indeed \(q\le1/21\), the square root is at least \(3/4\), and \(K\le(46/361)(8/7)(861/800)<4/25\). Hence \(H_b-\ell\delta\le(31/40)c(a)\). At \(19/4\) and \(5\), \(c(a)\le54/1000\) and \(51/1000\), respectively. Multiplying by \(31/40\) gives bounds below the required \(489/10000\) and \(399/10000\). Use convexity between the endpoints.

Now \(H=6B_0+\ell E\) is a valid loss for every arc to \(n\). The ratio \(H/E\) decreases with \(E>0\) and has value \(107/1125\) at \(h\), which proves (1).

For clarity, on the exceptional blocks of YM-R241 Section 4 choose the smaller of the existing bounds and the new joint bound of Section 4 below. For \(p<1125/107\) take \(107p/1125<\alpha<1\) in the joint face moment of YM-R174. Each specified exceptional block has \(E>h\). Its polynomial prefactor raised to \(p\) is absorbed by \(\exp[-(\alpha-107p/1125)t h]\) at large \(t\). Assigned face sets of distinct blocks are disjoint even when their exterior link neighborhoods overlap. The single power of the conditional coefficient in the exceptional diagonal bound and the uniform aligned bound on the complementary event are exactly as in YM-R241 (6)–(8). Singletons, incidence multiplicities and the separated products obey the same restrictions stated there.

### 4. Passage from the paths to a coefficient on the full conditional law

Let \(j(s)=\int_{S^3}e^{s y_1}d\sigma(y)\), where \(\sigma\) is probability Haar. The true central log density before normalization is \(F(x)=\sum_i\log j(t|x+b_i|)\). A geodesic ball of radius \(0<\eta\le1\) has Haar measure \(v_\eta\ge 8\eta^3/(3\pi^3)\). Integrating \(j(s)\) in the cap of radius \((1+s)^{-1/2}\) gives \(c_0 e^s(1+s)^{-3/2}\le j(s)\le e^s\), where \(c_0=8e^{-1/2}/(3\pi^3)\). Hence
\[
 tG-D_t\le F\le tG,\quad
 D_t=6\log(1/c_0)+9\log(1+6t),\qquad {\rm Lip}(F)\le6t .
\]
If \(\rho=e^F/\int e^F d\sigma\), every point within \(\eta\) of the selected semicircle from \(x\) to \(n\) therefore satisfies \(\rho\ge\rho(x)e^{-tH-D_t-6t\eta}\). The maximizer \(n\) was chosen for \(G\) only.

For smooth \(f\) put \(D_f=\int|\nabla f|^2\rho d\sigma\). Write \(f_\eta(x)\) for the normalized Haar average of \(f(xg)\) over the ball around the group identity. Right translations act isometrically. Differentiating the average and applying Jensen gives \(|\nabla f_\eta(y)|^2\le v_\eta^{-1}\int_{B(y,\eta)}|\nabla f|^2d\sigma\). On the full semicircle, the preceding neighborhood bound makes this at most \(e^{tH+D_t+6t\eta}D_f/(v_\eta\rho(x))\). Integrating along its length at most \(\pi\) and squaring proves a bound on \(|f_\eta(x)-f_\eta(n)|^2\) by \(\pi^2\) times the same expression. After averaging in \(x\) the factor \(1/\rho(x)\) cancels. This pointwise argument requires no measurable choice of paths. Finally
\[
 \|f-f_\eta\|_{L^2(\rho d\sigma)}
          \le \eta e^{3t\eta}\sqrt{D_f}.
\]
Indeed express the differences \(f(x)-f(xg)\) by integration along \(xg^s\) for \(0\le s\le1\), of speed at most \(\eta\). Apply Cauchy and change variables by the right translations, whose density distortion is bounded by \(e^{6t\eta}\).

Compare variance with the fixed constant \(f_\eta(n)\). The triangle inequality gives the central coefficient
\[
 C_X\le e^{6t\eta}\left(\eta+
       \pi v_\eta^{-1/2} e^{(tH+D_t)/2}\right)^2 .
\]
Take \(\eta=(1+6t)^{-1}\). The ball-volume bound and the displayed \(D_t\) give an exterior-independent polynomial prefactor of degree at most 12 before \(e^{tH}\), since \(H\ge0\). By YM-R244 Section 4, the selected spins given the center have product Poincaré coefficient at most \(1/3\) and directional score variance at most \(6t^2/4\). Conditional variance and Cauchy yield the joint coefficient \(1/3+(1+t^2/2)C_X\). Thus intermediate paths in a lower-dimensional set give a bound on the full weighted variance through neighborhoods of positive Haar measure.

### 5. A necessary balance and rank test for a positive barrier

Define the barrier of \(G\) by
\[
 D(G)=\sup_{x,y\in S^3}\left[
 \min(G(x),G(y))-\sup_{\gamma:x\to y}\ \min_{s\in[0,1]}G(\gamma(s))
 \right]
\]
using continuous paths. For every two-plane \(V\), the comparison potential \(G_V(x)=\sum|x+\Pi_V b_i|\) depends only on \(\Pi_V x\). It is concave on the projected disk via the affine square-root formula. Each fiber is connected, including the boundary singleton. To lift a disk segment choose a fixed unit direction in \(V^\perp\), attach the square root of the remaining squared length in that direction, and first and last rotate through the respective fibers. This gives \(D(G_V)=0\). Since \(\|G-G_V\|_\infty\le\sum_i|(I-\Pi_V)b_i|\),
\[
 D(G)\le2\inf_V\sum_i|(I-\Pi_V)b_i|\le2\sqrt{12\lambda_3},
\]
where \(\lambda_3\) is the third largest eigenvalue of \(\sum_i b_i\otimes b_i\). Take the two leading eigenvectors and apply Cauchy to the six residual norms.

There is also a local balance test. If \(D(G)>0\), a strict superlevel set has two distinct components, each containing a local maximum. Indeed choose a level strictly between the best connecting height and the smaller endpoint value. Open connected components in the sphere are path connected. The maximum on the closure of each endpoint component is above the level and is attained in that component. At any such maximum \(z\), no \(r_i=|b_i+z|\) vanishes. A vanishing term has strictly positive one-sided slopes in every pair of opposite unit tangent directions, while the slopes of the smooth terms cancel in the pair.

Set \(P_z=I-z\otimes z\). At a smooth local maximum the derivative and Hessian give
\[
 K=\sum_i b_i/r_i=\lambda z,\qquad
 \sum_i P_z b_i/r_i=0,\qquad
 Q=\sum_i(P_z b_i)\otimes(P_z b_i)/r_i^3 \succeq-\lambda I_{T_z S^3}.
\]
The ambient function \(\sum_i\sqrt{1+a_i^2+2 b_i\cdot x}\) is concave on the closed unit ball. If \(\lambda>0\), its supporting plane proves that \(z\) is the unique global maximizer there. If \(\lambda=0\), the point is also a global maximizer. A pair with one positive multiplier and one zero is impossible, since uniqueness at the first point contradicts maximality at the second. Throughout \(Q\) is restricted to \(T_z S^3\) and its range is \(P_z S\) with \(S\) the span of the \(b_i\). Thus among the two component maxima there is either one with \(\lambda<0\), where \(Q\) is positive definite, or both have \(\lambda=0\). In the latter case the two points have equal projection onto \(S=\operatorname{span}\{b_i\}\) by strict concavity of the square root whenever at least one projected coordinate differs. Dimension four would force equality of the points and dimension at most two would give connected superlevels by the disk argument. Therefore \(\dim S=3\), both points have nonzero normal component to \(S\), and \(P_z\) is injective on \(S\). Again \(Q\) is positive definite. At this critical point the nonzero transverse vectors span the tangent three-space and have a positive weighted sum of zero. This requires at least four nonzero transverse vectors. Neither an exactly regular cone nor uniform relative sizes of individual vectors follows from this argument.

## Not done / not checked

GAP: the sufficient inverse moment range and the rare-event obstruction at large exponents in YM-R253 leave a quantitative interval. The topology test concerns the limiting central potential at a fixed exterior. No value of the optimal Poincaré prefactor or sharp moment cutoff is determined. The interacting exterior entropy bound, a continuum seed and a physical spectral gap remain open. No measurement or formal replay.

## Resume here

A sharper scalar optimization could keep the actual angular projection, the endpoint length difference and all six length constraints simultaneously. The directional Hessian test may distinguish barriers near balanced rank-three exteriors from harmless high-price configurations before a probability bound is applied.
