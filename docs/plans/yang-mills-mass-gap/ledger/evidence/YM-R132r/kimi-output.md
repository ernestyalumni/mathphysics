## Verdict

The internal proof of (1), and consequently of (2) for spatial period \(L\ge2\) and \(q=\sqrt3\,\beta_W<1\), is correct. I found no counterexample within those hypotheses. The constants are consistent: six incident bonds give
\[
D_{xy}=\frac{\beta_Wm_{xy}}{2\sqrt3},\qquad 
\sum_yD_{xy}=\frac{6\beta_W}{2\sqrt3}=\sqrt3\,\beta_W .
\]
The period-one case should be explicitly excluded from the six-neighbour argument. The area-law and literature assertions remain conditional on external sources, as detailed below.

## 1. Measure, variance, and the spherical eigenvalue bound

With \(d\sigma\) **probability** Haar measure, normalization gives
\[
c(b)=\int_{S^3}e^{bu_0}\,d\sigma(u)
=\sum_{k\ge0}\frac{b^{2k}}{4^kk!(k+1)!}
=\frac{2I_1(b)}b,\qquad c(0)=1 .
\]
Thus \(c(b)=1+b^2/8+b^4/192+\cdots\), as required.

For \(\rho=c'/c\), the covariance of \(u\) under \(\mu_h\) is \(\nabla_h^2\log c\), with tangential eigenvalue \(\tau=\rho/b\) and radial eigenvalue \(\rho'\). The stated identity for \(\tau\) is correct:
\[
\tau(b)=
\frac{\sum_{k\ge0}a_kb^{2k}/[2(k+2)]}
{\sum_{k\ge0}a_kb^{2k}},\qquad
a_k=\frac1{4^kk!(k+1)!}.
\]
Increasing \(b\) strictly tilts these weights toward larger \(k\), so \(\tau\) decreases from \(\tau(0)=1/4\). Since \(\rho=b\tau\),
\[
\rho'=\tau+b\tau'\le\tau\le1/4,
\]
and at \(b=0\) the removable radial limit is also \(1/4\). Hence
\(\operatorname{Var}_{\mu_h}(v\cdot u)\le |v|^2/4\).

The polar computation also checks. With \(w=\sin^2\theta\,e^{b\cos\theta}\),
\[
L_0=\partial_\theta^2+(2\cot\theta-b\sin\theta)\partial_\theta
\]
is the radial weighted Laplacian. Direct differentiation confirms
\[
\frac{H_1g_\alpha}{g_\alpha}
=3+(1-5\alpha)b\cos\theta
+\alpha(1-\alpha)b^2\sin^2\theta ,
\qquad g_\alpha=\sin\theta\,e^{-\alpha b\cos\theta}.
\]
For transverse modes, \(H_\ell\ge H_1\) for \(\ell\ge1\); choosing \(\alpha=1/5\) makes the displayed potential at least \(3\). For a nonconstant radial eigenfunction, differentiation indeed gives
\[
(H_1+b\cos\theta)f'=\lambda f'.
\]
Adding \(b\cos\theta\) to the ground-state potential and choosing \(\alpha=2/5\) again leaves \(3\) plus a nonnegative quadratic term. Thus \(\lambda\ge3\).

Both pole limits are harmless. Near \(\theta=0\),
\[
w=O(\theta^2),\qquad g_\alpha=O(\theta),
\]
with analogous behavior in \(t=\pi-\theta\) at the other pole. Smooth transverse modes have \(v=O(\theta)\) or \(O(t)\), while smooth radial functions have quadratic leading corrections, so \(f'=O(\theta)\) or \(O(t)\). These expansions, not merely the pointwise \(O(\sin\theta)\) statement, make every integration-by-parts endpoint term vanish.

The resulting spectral gap is at least \(3\). A chord-\(1\)-Lipschitz function is intrinsically \(1\)-Lipschitz because chord distance is at most geodesic distance, so its variance is at most \(1/3\). Therefore
\[
\left|\partial_v\int f\,d\mu_h\right|
=|\operatorname{Cov}(f,v\cdot u)|
\le \frac{|v|}{2\sqrt3}.
\]
Integration along a field segment and Kantorovich–Rubinstein duality—a standard external duality input—give exactly (1).

At zero field, \(\mathbb E_{\mu_h}u=h/4+O(|h|^3)\). Testing with \(f(u)=v\cdot u\), \(|v|=1\), shows that no universal constant below \(1/4\) could hold. This does not prove the global sharp-quarter claim, but it confirms that \(1/(2\sqrt3)\approx0.288675\) is consistent and merely nonsharp.

## 2. \(U(2)\) twists and pinning without ferromagnetism

For unit quaternions,
\[
\operatorname{ReTr}(uv^*)/2=u\cdot v .
\]
Left and right \(SU(2)\) multiplications are orthogonal, so the real linear map \(M\) in a bilinear bond is a contraction. Reversing the bond replaces \(M\) by \(M^T\).

For general \(A,B\in U(2)\), factor every matrix as \(e^{i\phi}s\), \(s\in SU(2)\). A product of the \(s\)'s remains \(SU(2)\) and therefore has real trace. If the total phase is \(\Phi\), its real part contributes precisely \(\cos\Phi\), multiplying the previous orthogonal map by a factor of modulus at most \(1\). Signs and indefinite effective interactions are irrelevant: only \(\|M\|\le1\) enters.

For \(L\ge2\), there are six incident bonds, counting multiplicity. In particular, at \(L=2\), there are three distinct neighbours, each with multiplicity two. Changing one neighbour changes \(h\) by at most
\(\beta_Wm_{xy}|u_y-u'_y|\). No ferromagnetic inequality is used.

The heat-bath minorization is valid: \(|h|\le6\beta_W\), so every conditional density has a uniform positive lower bound on the compact configuration space, and a full sweep is irreducible. The coupled distance recursion yields, at the free sites,
\[
d\le D_{\rm free}d+D_{{\rm free},y}\,|u_y-u'_y|.
\]
Since \(D\) is nonnegative with row sums at most \(q<1\), inversion is valid regardless of interaction signs. Moreover,
\[
[(I-D_{\rm free})^{-1}D_{{\rm free},y}]_{x}
\le\sum_{j\ge d(x,y)}q^j
=\frac{q^{d(x,y)}}{1-q}.
\]

Matrix elements and inverse matrix elements are complex coordinates, conjugates, or signs thereof, hence chord-\(1\)-Lipschitz and bounded by \(1\). Global multiplication of all dynamical spins by \(-1\) leaves every bilinear interaction invariant and centers these observables, including with \(U(2)\) backgrounds. Integrating the second pinned value over its marginal and using chord diameter \(2\) gives exactly the prefactor \(2\) in (2). The coincident-site case is separately valid by Cauchy–Schwarz.

## 3. What is not proved

A fundamental Wilson-loop area estimate is a charged-observable statement. It does not control neutral transfer sectors, degeneracies, or a sum over exponentially many transfer states. Consequently it supplies neither a full crossover-box trace/purity estimate nor the required quantifiers along a continuum trajectory. A fixed-lattice estimate also cannot, by itself, establish a continuum mass gap.

## External statements not independently verified

I did not inspect the linked sources. Therefore the following are **external and unverified here**: the Hexagon Math lemmas and sharp-quarter Theorem 125; the precise hypotheses and \(R,T\le L/2\) restriction of Cao–Nissim–Sheffield Theorem 2.3; the Durhuus–Fröhlich implication; Theorem 1.6’s \(\beta_W<1/6\); and the Borgs–Seiler \(12/17\) interval and averaging interpretation. The algebraic conversion \(\beta=\beta_W/4\) is correct **if** the quoted action \(2\beta\operatorname{ReTr}\) with unnormalized trace is exact.

If the sharp chordal bound \(W_1\le|h-k|/4\) were independently proved, substitution would give \(q_{\rm sharp}=3\beta_W/2\) and threshold \(\beta_W<2/3\). That substitution was not needed or verified above.
