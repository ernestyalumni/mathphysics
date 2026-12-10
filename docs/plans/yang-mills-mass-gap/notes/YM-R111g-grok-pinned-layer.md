# Long-range order in a pinned SU(2) layer

The conjecture below is **not proved**. What is proved is the geometry of one explicit diagonal field: its only covariantly constant configurations are the center, its transverse Hessian is gapped with a sharp constant, and, on every even torus, the Gibbs measure at large coupling is concentrated near that axis and aligned between neighbors. The passage from neighbor alignment to a uniform two-point bound is where each of the three proposed strategies stops. The consequence for Durhuus–Fröhlich (1.35) is stated as a conditional theorem.

Normalization throughout: \(S=(c,v)\in S^3\subset\mathbb R^4\), \(c=\tfrac12\operatorname{tr} g\), and the diagonal layer weight is
\[
\exp\Bigl(\kappa\sum_{\langle xy\rangle}\langle S_x,\operatorname{Ad}(b_{xy})S_y\rangle\Bigr)
=\exp(\kappa|B|)\,e^{-\kappa\mathcal E},\qquad
\mathcal E(S)=\sum_{\langle xy\rangle}\bigl(1-\langle S_x,\operatorname{Ad}(b_{xy})S_y\rangle\bigr).
\]
Haar measure \(\mu\) is the probability measure on \(S^3\). In coordinates \(c=\cos\psi\), \(\psi\in[0,\pi]\), it is \((2/\pi)\sin^2\psi\,d\psi\) times the uniform probability measure on the direction of \(v\). The identity
\[
\mathcal E=\frac12\sum_{\langle xy\rangle}\Bigl((c_x-c_y)^2+|v_x-R(b_{xy})v_y|^2\Bigr)
\]
follows from \(|S|=1\), where \(R(b)\in\mathrm{SO}(3)\) is conjugation on the imaginary quaternions. For \(b\in Q_8=\{\pm1,\pm i,\pm j,\pm k\}\),
\[
\begin{aligned}
R(\pm1)&=I,\\
R(\pm i)&=\operatorname{diag}(1,-1,-1),\\
R(\pm j)&=\operatorname{diag}(-1,1,-1),\\
R(\pm k)&=\operatorname{diag}(-1,-1,1),
\end{aligned}
\]
on the basis \((i,j,k)\). Thus \(\operatorname{Ad}(b)=\operatorname{diag}(1,R(b))\) fixes \(c\) and never mixes \(c\) with \(v\). Both constant configurations \(S\equiv e_0=(1,0)\) and \(S\equiv -e_0\) have \(\mathcal E=0\), and \(S\mapsto -S\) preserves \(\mathcal E\) and \(\mu\).

The coupling \(\kappa\) is the one in the task. Relative to Durhuus–Fröhlich, \(\operatorname{Re}\operatorname{tr}=2\langle S,S'\rangle\), so \(\kappa=2\beta_{\mathrm{DF}}\) when their character is the ordinary trace.

## 1. The field

Index sites by \(\mathbb Z^2\). Write \(H(x,y)\) for the link from \((x,y)\) to \((x+1,y)\) and \(V(x,y)\) for the link from \((x,y)\) to \((x,y+1)\), both of period \(2\):

\[
\begin{aligned}
H(0,0)&=1,& H(1,0)&=j,& H(0,1)&=-i,& H(1,1)&=1,\\
V(0,0)&=1,& V(1,0)&=1,& V(0,1)&=1,& V(1,1)&=k.
\end{aligned}
\]

Plaquette holonomy, based at the lower-left corner and traversed right, up, left, down:
\[
U(x,y)=H(x,y)\,V(x+1,y)\,H(x,y+1)^{-1}\,V(x,y)^{-1}.
\]

**Lemma 1.** \(U(0,0)=U(1,1)=i\) and \(U(1,0)=U(0,1)=j\).

*Proof.* Direct multiplication in \(Q_8\). The same products are recomputed by `hessian_check.py`. \(\square\)

**Lemma 2.** On any connected region that contains at least one plaquette of each checkerboard color, the only configurations with \(\mathcal E=0\) on every bond of the region, and with the region regarded as a subgraph of the infinite lattice with this periodic field, are the two constants \(S\equiv e_0\) and \(S\equiv -e_0\). In particular this holds on every even torus and on every box large enough to contain both colors, with or without a boundary condition.

*Proof.* Vanishing of a bond excess means \(S_y=\operatorname{Ad}(b_{xy})S_x\), i.e. \(g_y=b_{xy}^{-1}g_x b_{xy}\). Transport around a plaquette forces \(g\) at the base point to commute with the holonomy. At \((0,0)\), \(g\) commutes with \(i\), so \(g=\cos\theta+i\sin\theta\). The link \(H(0,0)=1\) carries this value unchanged to \((1,0)\). There \(g\) must commute with \(j\), so \((\cos\theta+i\sin\theta)j=j(\cos\theta+i\sin\theta)\). The relation \(ij=-ji\) gives \(\sin\theta=0\). Thus \(g(0,0)=\pm1\), and covariant constancy spreads the same value to every site of a connected region. Both constants do satisfy the bond relation, because \(\operatorname{Ad}(b)\) fixes \(\pm e_0\). \(\square\)

The same computation shows that a single plaquette of holonomy \(i\) has a circle of zero-energy configurations, \(g=\cos\theta+i\sin\theta\). Both colors are necessary. A field whose holonomies lie in one \(U(1)\), for instance \(i\) and \(-i\) in alternate columns, has the same circle and does not pin \(c=\tfrac12\operatorname{tr} g\).

## 2. The quadratic gap

For a real function \(\varphi\) on the sites and a sign \(\varepsilon_{xy}=\pm1\) on each bond, write
\[
Q(\varphi,\varepsilon)=\sum_{\langle xy\rangle}(\varphi_x-\varepsilon_{xy}\varphi_y)^2.
\]
The three imaginary components decouple. If \(\varepsilon^{(a)}\) is the \(a\)-th diagonal entry of \(R(b_{xy})\), and \(v=(v^{(1)},v^{(2)},v^{(3)})\), then
\[
\sum_{\langle xy\rangle}|v_x-R(b_{xy})v_y|^2=\sum_{a=1}^3 Q(v^{(a)},\varepsilon^{(a)}).
\]

**Lemma 3.** On the \(4\)-cycle with exactly one antiferromagnetic edge, the form \((a-b)^2+(b-c)^2+(c-d)^2+(d+a)^2\) has matrix
\[
\begin{pmatrix}
2&-1&0&1\\
-1&2&-1&0\\
0&-1&2&-1\\
1&0&-1&2
\end{pmatrix}
\]
in the basis \((a,b,c,d)\). Its eigenvalues are \(2-\sqrt2\) and \(2+\sqrt2\), each of multiplicity two. In particular the form is at least \((2-\sqrt2)\) times the sum of the four squares.

*Proof.* The matrix is the expansion of the form. Its characteristic polynomial, computed by the Faddeev–LeVerrier algorithm in integers, is
\[
\det(tI-M)=t^4-8t^3+20t^2-16t+4=(t^2-4t+2)^2,
\]
which is \(\bigl(t-(2-\sqrt2)\bigr)^2\bigl(t-(2+\sqrt2)\bigr)^2\). The identity \((M-2I)^2=2I\) is the same fact without naming the roots. Both checks are in `hessian_check.py`. \(\square\)

The sign product of \(\varepsilon^{(a)}\) around a plaquette is the corresponding diagonal entry of \(R(U)\). Thus:

- component \(1\) (the \(i\)-axis) is frustrated exactly on the \(j\)-plaquettes;
- component \(2\) is frustrated exactly on the \(i\)-plaquettes;
- component \(3\) is frustrated on every plaquette.

Color plaquettes by the parity of \(x+y\): one color carries holonomy \(i\), the other \(j\). Same-color plaquettes are bond-disjoint, and every bond lies in exactly one plaquette of each color. Every vertex lies in two plaquettes of each color, hence in four plaquettes altogether.

**Theorem 4.** For every finitely supported real \(\varphi\) on \(\mathbb Z^2\), and for the sign pattern of any one of the three components,
\[
Q(\varphi,\varepsilon^{(a)})\ge(4-2\sqrt2)\sum_x\varphi_x^2.
\]
The constant is sharp. Consequently, for every such section \(v\),
\[
\mathcal E(c,v)\ge\mathcal E_v(v)\ge(2-\sqrt2)\sum_x|v_x|^2,
\]
where \(\mathcal E_v=\tfrac12\sum_b|v_x-R_b v_y|^2\). The same lower bound holds for the quadratic form of every even torus, and for plus boundary conditions (spins outside a box fixed at \(e_0\), equivalently \(v=0\) outside the box).

*Proof.* Let \(\lambda_-=2-\sqrt2\). For component \(1\), only the \(j\)-colored plaquettes are frustrated, and they partition the bonds, so
\[
Q=\sum_{P:\,j\text{-color}}Q_P\ge\lambda_-\sum_{P:\,j\text{-color}}\sum_{x\in P}\varphi_x^2.
\]
Each site lies in two such plaquettes, and the inner sum equals \(2\sum_x\varphi_x^2\). Thus \(Q\ge 2\lambda_-\sum\varphi^2=(4-2\sqrt2)\sum\varphi^2\). Component \(2\) is the same with the colors exchanged. For component \(3\) every plaquette is frustrated, and summing \(Q_P\) over all plaquettes counts each bond twice, so
\[
Q=\frac12\sum_P Q_P\ge\frac12\lambda_-\sum_P\sum_{x\in P}\varphi_x^2=\frac12\lambda_-\cdot4\sum_x\varphi_x^2=(4-2\sqrt2)\sum\varphi^2.
\]
Adding the three components and multiplying by \(\tfrac12\) gives the bound on \(\mathcal E_v\). The scalar part of \(\mathcal E\) is nonnegative, so \(\mathcal E\ge\mathcal E_v\).

On an even torus the same partition of bonds closes. For plus boundary conditions, extend \(v\) by zero outside the box: every bond that meets the box is a bond of \(\mathbb Z^2\), boundary bonds contribute \(|v_x|^2\) when the outside spin vanishes, and the finitely supported estimate applies.

Sharpness: on the \(2\times2\) torus at momentum zero, the quadratic form of component \(1\) in the basis \(((0,0),(1,0),(0,1),(1,1))\) is
\[
\begin{pmatrix}4&0&-2&0\\0&4&0&0\\-2&0&4&-2\\0&0&-2&4\end{pmatrix}.
\]
Its characteristic polynomial is \(t^4-16t^3+88t^2-192t+128=(t-4)^2\bigl((t-4)^2-8\bigr)\), so the eigenvalues are \(4\), \(4\), \(4-2\sqrt2\), \(4+2\sqrt2\). Component \(2\) has the same spectrum. The lowest eigenvalue of \(Q\) is therefore exactly \(4-2\sqrt2\), and the constant in Theorem 4 is achieved. Component \(3\) at the same momentum has characteristic polynomial \(t^4-16t^3+88t^2-192t+144=(t-2)^2(t-6)^2\), so its gap on this fiber is \(2>4-2\sqrt2\). \(\square\)

The Hessian of \(\mathcal E\) at \(S\equiv e_0\), on the tangent space \(v\in(\mathbb R^3)^{\mathrm{sites}}\) (the coordinate \(c\) is second order), is exactly \(\mathcal E_v\). The soft eigenvalue \(4-2\sqrt2\) is the mass gap of that Hessian. There is no zero mode and no spin wave.

The distance to the center and the transverse radius are comparable:
\[
|v|^2=1-c^2=(1-|c|)(1+|c|),\qquad\operatorname{dist}(S,\{\pm e_0\})^2=2(1-|c|),
\]
so \(|v|^2\le\operatorname{dist}^2\le 2|v|^2\) whenever one compares a spin with the nearer of \(\pm e_0\), and in all cases \(|v|^2\le\operatorname{dist}(S,\{\pm e_0\})^2\cdot(1+|c|)\le 2\operatorname{dist}^2\). The gap is a lower bound by \(\sum|v_x|^2\), not by \(\sum\operatorname{dist}(S_x,\{\pm e_0\})^2\). A configuration sitting on the minus sheet has vanishing transverse radius and vanishing energy on the torus.

## 3. What is proved about the Gibbs measure

Let \(\Lambda_N=(\mathbb Z/N\mathbb Z)^2\) with \(N\) even, so that the period-\(2\) field closes, and let \(\langle\cdot\rangle_{N,\kappa}\) be the Gibbs measure with probability Haar at each site and energy \(\mathcal E\) summed over the \(2N^2\) bonds of the torus. Write \(m_+(\delta)\) for the Haar mass of the cap \(\{c\ge\sqrt{1-\delta^2}\}\),
\[
m_+(\delta)=\frac2\pi\int_0^{\arcsin\delta}\sin^2\psi\,d\psi\in(0,1/2).
\]

**Theorem 5.** For every \(\delta\in(0,1]\) and every even \(N\),
\[
\frac1{N^2}\langle\mathcal E\rangle_{N,\kappa}
\le 6\delta^2+\frac{-\log m_+(\delta)}{\kappa}.
\]
Write \(\rho=2-\sqrt2\) and \(\eta=6\delta^2+(-\log m_+(\delta))/\kappa\). For every site \(x\) and every nearest-neighbor pair,
\[
\langle|v_x|^2\rangle_{N,\kappa}\le\frac{4\eta}{\rho},
\qquad
\langle c_x c_y\rangle_{N,\kappa}\ge 1-\frac{4\eta}{\rho}-4\eta.
\]
In particular, for every \(\varepsilon>0\) there exists \(\kappa_1<\infty\), independent of \(N\), such that for all \(\kappa\ge\kappa_1\), every site satisfies \(\langle|v_x|^2\rangle<\varepsilon\) and every nearest-neighbor pair satisfies \(\langle c_x c_y\rangle>1-\varepsilon\).

*Proof.* The partition function \(Z_N(\kappa)=\int e^{-\kappa\mathcal E}\,d\mu^{\Lambda_N}\) obeys \(Z_N(0)=1\) and \(0<Z_N(\kappa)\le1\). On the cap \(c_x\ge\sqrt{1-\delta^2}\) at every site one has \(|v_x|\le\delta\) and, for each bond,
\[
\frac12(c_x-c_y)^2\le\frac12\delta^4,\qquad
\frac12|v_x-R v_y|^2\le\frac12(2\delta)^2=2\delta^2.
\]
For \(\delta\le1\), \(\tfrac12\delta^4\le\tfrac12\delta^2\), so the bond excess is at most \(3\delta^2\). With \(2N^2\) bonds, \(\mathcal E\le 6\delta^2 N^2\) throughout the cap. The cap has mass \(m_+(\delta)^{N^2}\), so
\[
\log Z_N(\kappa)\ge N^2\log m_+(\delta)-\kappa\cdot6\delta^2 N^2.
\]
The map \(\kappa\mapsto\log Z_N(\kappa)\) is convex, because its second derivative is \(\operatorname{Var}(\mathcal E)\). Its derivative is \(-\langle\mathcal E\rangle\). For a convex differentiable function with value \(0\) at \(0\), the derivative at \(\kappa\) is at least the chord slope \((\log Z_N(\kappa))/ \kappa\). Therefore
\[
\langle\mathcal E\rangle_{N,\kappa}\le-\frac1\kappa\log Z_N(\kappa)
\le N^2\Biggl(6\delta^2+\frac{-\log m_+(\delta)}{\kappa}\Biggr).
\]
Theorem 4 gives \(\langle\mathcal E\rangle\ge\rho\sum_x\langle|v_x|^2\rangle\), so the average of \(\langle|v_x|^2\rangle\) over the torus is at most \(\eta/\rho\). Translation by \(2\) is a symmetry. The four cosets of \(2\mathbb Z^2\) have equal size, so if the average is \(\eta/\rho\), every site satisfies \(\langle|v_x|^2\rangle\le 4\eta/\rho\).

For a bond, \(\mathcal E=\sum_b e_b\) with \(e_b\ge\tfrac12(c_x-c_y)^2\), hence \(\langle(c_x-c_y)^2\rangle\le 2\langle e_b\rangle\). There are eight orbits of bonds under translation by \(2\), each of size \(N^2/4\), and \(\sum_b\langle e_b\rangle=\langle\mathcal E\rangle\le\eta N^2\). Every bond therefore satisfies \(\langle e_b\rangle\le 4\eta\), and \(\langle(c_x-c_y)^2\rangle\le 8\eta\). From \(\langle c_x^2\rangle=1-\langle|v_x|^2\rangle\) and
\[
\langle c_x c_y\rangle=\frac12\bigl(\langle c_x^2\rangle+\langle c_y^2\rangle-\langle(c_x-c_y)^2\rangle\bigr)
\]
one obtains
\[
\langle c_x c_y\rangle\ge 1-\frac12\cdot 2\cdot\frac{4\eta}{\rho}-\frac12\cdot 8\eta=1-\frac{4\eta}{\rho}-4\eta.
\]
The coefficients are not optimal. The existence statement only needs that the right-hand side tends to \(1\) if \(\delta\to 0\) and then \(\kappa\to\infty\). \(\square\)

The factor \(4\) and the coefficients \(6\) and \(3\) are not optimal. The existence statement is the part that is used below.

**Corollary 6.** Under the hypotheses of Theorem 5, for every \(\varepsilon>0\) there exists \(\kappa_1\) such that for \(\kappa\ge\kappa_1\) and every site \(x\) of every even torus,
\[
\bigl\langle\bigl(\tfrac12\operatorname{tr} g_x\bigr)^2\bigr\rangle_{N,\kappa}>1-\varepsilon.
\]
Neighboring spins satisfy \(\langle c_x c_y\rangle>1-\varepsilon\). This is alignment in \(L^2\) at distance \(1\). It is not a lower bound on \(\langle c_0 c_x\rangle\) at arbitrary distance.

*Proof.* \(c_x^2=1-|v_x|^2\). \(\square\)

Plus boundary conditions, with \(S=e_0\) outside a box of side \(N\), give the same chord argument with an extra surface energy. On the cap, each of the at most \(4N\) boundary bonds contributes at most \(\delta^2\), and interior bonds contribute as before, so
\[
\langle\mathcal E\rangle_+\le 6\delta^2 N^2+4\delta^2 N+\frac{-N^2\log m_+(\delta)}{\kappa}.
\]
The energy density is small for large \(N\) after \(\delta\) is sent to \(0\) and \(\kappa\) to \(\infty\), in that order. The measure is not translation invariant, so the density bound controls the average of \(\langle|v_x|^2\rangle\) over the box and not yet every site. Sites within a fixed distance of the boundary are at least as concentrated as the torus estimate, because the boundary spins are exactly \(e_0\); the center is the site the density bound does not isolate.

## 4. The conditional Ising structure

Write \(c_x=\sigma_x r_x\) with \(r_x=|c_x|\in[0,1]\) and \(\sigma_x=\operatorname{sign}(c_x)\in\{\pm1\}\), the sign being \(+1\) when \(c_x=0\). The product Haar measure disintegrates as follows. On each open hemisphere the map \(S\mapsto v\) pushes \(\mu\) forward to the density \(dv/(2\pi^2 r)\) on the unit ball, with \(r=\sqrt{1-|v|^2}\), and the two hemispheres have equal mass. Conditionally on all the \(v_x\), the signs are independent fair bits under the reference measure.

The bond excess depends on the signs only through \(c_x c_y=\sigma_x\sigma_y r_x r_y\):
\[
\mathcal E=\frac12\sum_b(r_x-r_y)^2+\sum_b r_x r_y\,1_{\{\sigma_x\neq\sigma_y\}}+\mathcal E_v(v).
\]
Equivalently, the Boltzmann weight in the signs, at fixed \(v\), is that of a ferromagnetic Ising model with couplings \(J_{xy}=\kappa r_x r_y\) and, in the case of plus boundary conditions, boundary fields \(h_x=\kappa r_x\cdot\#\{\text{frozen plus neighbors of }x\}\). No magnetic field is produced by \(v\), because \(\operatorname{Ad}(b)\) does not mix \(c\) into \(v\).

Griffiths' inequalities apply pathwise in \(v\). On the torus,
\[
\langle\sigma_0\sigma_x\mid v\rangle\ge0,
\]
and the conditional correlation is at least the correlation of the Ising model on any subgraph, in particular at least \(\prod_{b\in\pi}\tanh(\kappa r_u r_v)\) for every path \(\pi\) from \(0\) to \(x\). With plus boundary conditions the same inequalities give \(\langle\sigma_z\mid v\rangle\ge0\).

This comparison does not yield a distance-uniform lower bound. One factor \(\tanh(\kappa r_u r_v)\) is at most \(\kappa r_u r_v\), so a single site with \(r_u=0\) on every path kills the product. The conditional representation is exact; the obstruction is integration over radii.

## 5. Where the three strategies stop

### 5.1. Peierls

The classical injection is available for a region of definite sign, and it is not available uniformly for a thin transverse interface.

**The sign flip.** On the torus or with plus boundary conditions, the map which sends \(c\mapsto -c\) on a fixed set \(D\) and leaves \(v\) unchanged preserves Haar measure (it is an isometry of each \(S^3\)) and is an involution. Internal bonds are unchanged. A boundary bond drops in energy by \(-2 c_{\mathrm{in}}c_{\mathrm{out}}\). Whenever the boundary spins have opposite signs, the drop equals \(2 r_{\mathrm{in}}r_{\mathrm{out}}\ge0\). If every boundary radius is at least \(r_\star\), the drop is at least \(2r_\star^2|\partial D|\), and the standard Peierls injection gives
\[
\mathbb P(D\text{ is a minus component and }r\ge r_\star\text{ on }\partial D)
\le\exp(-2\kappa r_\star^2|\partial D|).
\]
The number of nearest-neighbor edge contours of length \(L\) through a fixed dual site is at most \(4\cdot 3^{L-1}\). The resulting sum is small for large \(\kappa\), uniformly in the volume.

**The radii are not bounded below on the interface.** Theorem 5 makes the marginal \(\mathbb P(r_z<r_\star)\) small, uniformly in the site, because \(r^2=1-|v|^2\) and \(\langle|v|^2\rangle\) can be made small. It does not make the joint event small. For a fixed animal \(D\),
\[
\mathbb P(r<\ r_\star\text{ on all of }D)
\le\min_{z\in D}\mathbb P(r_z<r_\star),
\]
which is only as small as a single marginal. A union bound over animals of length \(L\) is then at most \(\mu^L\) times that marginal. The geometric series \(\sum_L\mu^L\) diverges, so the union bound does not show that a separating ring of transverse sites is rare.

The energy does give an extensive cost for that ring: Theorem 4 says \(\mathcal E\ge(2-\sqrt2)\eta^2|D|\) whenever \(|v|\ge\eta\) throughout \(D\), regardless of the other spins. The Boltzmann weight of this event is at most \(e^{-\kappa(2-\sqrt2)\eta^2|D|}\). Dividing by the partition function reintroduces the volume. The lower bound of Theorem 5 is
\[
Z_N\ge\exp\bigl(N^2\log m_+(\delta)-\kappa\cdot6\delta^2 N^2\bigr),
\]
so
\[
\mathbb P(|v|\ge\eta\text{ on }D)
\le\exp\bigl(-\kappa(2-\sqrt2)\eta^2|D|+\kappa\cdot6\delta^2 N^2-N^2\log m_+(\delta)\bigr).
\]
The second term is proportional to the volume of the torus, not to \(|D|\). The estimate is useless for a thin contour. This is the same cancellation that makes the crude Markov bound \(\mathbb P(r_z<r_\star)\le e^{-\kappa\rho}/Z\) false as a uniform exponential: \(Z\) itself may be exponentially small in the volume while remaining only polynomially small in \(\kappa\) after the entropy of the cap is paid. Theorem 5 extracts the averaged consequence of that competition and nothing more.

**Repair by projection to \(e_0\).** Replacing one spin by \(e_0\) changes each of the four incident bonds by at most \(2\), so the energy can rise by \(8\). The gap contributes at most \((2-\sqrt2)|v|^2\le2-\sqrt2<1.2<8\). The factor \(e^{8\kappa}\) dominates \(e^{-\kappa(2-\sqrt2)}\). The same comparison on a block of side \(L\), projected to \(e_0\), has boundary cost \(O(L)\) and, for a single bad spin inside the block, gap gain \(O(1)\).

If the exterior of a region \(D\) is already in a cap \(c\ge\alpha\) and one only repairs sites with \(|c|\le\beta\), the boundary contribution to \(\mathcal E(S)-\mathcal E(S_D\mapsto e_0)\) is at least
\[
\psi(\alpha,\beta)=\alpha-\beta-\sqrt{1-\beta^2}\sqrt{1-\alpha^2}
\]
per boundary bond, and the internal excess is nonnegative. For \(\alpha=0.95\) and \(\beta=0.3\), \(\psi>0.35\). The injection would close for regions whose entire vertex boundary lies in the cap \(\alpha\). The level set \(\{|c|\le0.3\}\) has vertex boundary only in \(\{|c|\ge0.3\}\), not in \(\{|c|\ge0.95\}\). Thickening the contour until the boundary reaches the cap \(\alpha\) puts sites with \(c\) near \(\alpha\) into the repaired region, and for those sites \(\psi(\alpha,\alpha)=-(1-\alpha^2)<0\). One returns to a repair that can increase the energy.

**Block compactness, which is real and not sufficient.** On any fixed block that contains both holonomy colors, for instance the \(3\times3\) block of sites, the only configurations with vanishing internal energy are the two constants, by Lemma 2. The internal energy is continuous and the set of configurations at distance \(\ge\zeta\) from both constants is compact, so the internal energy has a positive minimum \(e_{\min}(\zeta)\) on that set. This is the Peierls input one would hand to a Pirogov–Sinai argument. It is not yet a probability bound: the minimum is taken with free or empty boundary, whereas a block in the middle of the lattice feels an arbitrary neighbor configuration. An adversarial boundary of strength \(O(1)\) per bond scales with the same factor \(\kappa\) as the bulk gap, and a uniform-in-boundary estimate on a block of fixed size fails. Plus boundary conditions remove the adversary only outside the whole box, not outside an interior block.

**What would finish the argument.** A bound
\[
\mathbb P(D\subset\{r<r_\star\})\le e^{-\tau|D|}
\]
for every finite \(D\), with \(\tau>\log\mu\) and with \(\kappa r_\star^2\) larger than the two-dimensional Ising threshold, would let the sign-flip injection of the first paragraph sum. Theorem 4 provides the energy half of this bound. The missing half is a comparison of the restricted partition function on \(D\) with the full partition function in which the volume factors cancel. Reflection positivity produces exactly that comparison, by disseminating \(D\) over the torus and taking an \(|\Lambda|\)-th root. Section 5.2 records why that route is not available for this field.

### 5.2. Reflection positivity

The criterion used by Fröhlich–Lieb and recorded in Friedli–Velenik, Example 10.10, puts a Hamiltonian
\[
-\sum_{\langle xy\rangle}\sum_{m=0}^3 J_{xy}^{(m)}S_x^{(m)}S_y^{(m)}
\]
into the form \(A+\Theta A+\sum C_\alpha\Theta(C_\alpha)\) for a reflection \(\Theta\) through edges, with real \(C_\alpha\), precisely when every bond crossed by \(\Theta\) has \(J^{(m)}\ge0\). Product Haar measure is reflection positive for those reflections. Chessboard estimates need the condition for every reflection between neighboring blocks, in both lattice directions.

For the present interaction \(J^{(0)}=\kappa\) on the scalar component and \(J^{(a)}=\kappa\varepsilon^{(a)}_{xy}\) on the imaginary components. A crossing bond has all \(J^{(a)}\ge0\) if and only if \(R(b)=I\), i.e. the link lies in the center \(\{\pm1\}\).

If every vertical bond and every horizontal bond must be a crossing bond for some reflection in a family that separates all adjacent rows and all adjacent columns, then every link is in the center, every plaquette is flat, and Lemma 2 does not apply. Curvature and two-direction chessboard reflections through every nearest-neighbor line are incompatible for this class of interactions.

Reflections only between \(2\times2\) blocks leave the internal bonds of each block free to carry curvature, provided the crossing bonds are central and the adjoint pattern is invariant under reflection through every block boundary. That class was searched exhaustively. The fundamental internal bonds of one \(2\times2\) block were ranged over \(Q_8^4\) (4096 fields). The rest of a period-\(4\) torus was filled by the reflections \((x,y)\mapsto(3-x,y)\) and \((x,y)\mapsto(x,3-y)\), and every block-boundary bond was set to \(1\). In all 4096 cases every pair of plaquette holonomies commutes (`hessian_check.py`). The mirror of an \(i\)-holonomy is an \(\pm i\)-holonomy. Alternating \(i\) with \(j\) breaks the reflection.

A reflection twisted by a fixed conjugation, sending the \(i\)-axis to the \(j\)-axis on one half, was not carried out. It is not ruled out. It is also not a proof.

One-direction reflection positivity is easier: gauge-fix every vertical link to \(1\) by flipping imaginary components row by row, using that each component's sign pattern is an independent \(\mathbb Z_2\) gauge field. Crossing kernels for horizontal reflections become ferromagnetic. The price is visible in the plaquette formula. With all vertical links central, \(U(x,y)\) is determined by the two horizontal links \(H(x,y)\) and \(H(x,y+1)\). A pattern invariant under \(y\mapsto -y\) and under row-wise component flips can be written down (vertical links \(1\), horizontal links equal to \(1\) on even rows and alternating between \(i\) and \(j\) on odd rows). Its holonomies are \(\pm i\) and \(\pm j\). Chessboard dissemination in the single direction \(y\) replicates a defect along a column. Identical spins on a ferromagnetic vertical bond cost nothing, so the replicated defect has energy proportional to the height, not to the area. The \(|\Lambda|\)-th root no longer cancels the cap entropy of the complementary volume. Friedli–Velenik's estimate in the proof of Lemma 10.19 uses dissemination in both directions, so that the number of copies is proportional to the area.

Friedli–Velenik, Theorem 10.2 and Remark 10.21, give long-range order for the anisotropic \(O(N)\) model
\[
-\beta\sum_{\langle xy\rangle}\Bigl(S_x^{(1)}S_y^{(1)}+\alpha\sum_{m\ge2}S_x^{(m)}S_y^{(m)}\Bigr),\qquad 0\le\alpha<1,
\]
by the two-direction chessboard estimate. The anisotropy parameter is the same on every bond. A bond with \(R(b)=I\) in the pinned layer has \(\alpha=1\) on every component. The theorem does not apply.

### 5.3. Correlation inequalities

Section 4 is the correlation-inequality reduction. It produces a ferromagnetic Ising model with random couplings \(J_{xy}=\kappa r_x r_y\). Griffiths' inequalities lower-bound the conditional spin correlation by a path product. The path product is not uniform in the distance.

There is no inequality in hand that compares the law of \(\sigma\) under the annealed measure with the Ising model at coupling \(\kappa(1-\varepsilon)\). The radii are dependent through \(\mathcal E_v\), and the dependence includes the frustrated signs \(\varepsilon^{(a)}\). Ginibre's comparison for a uniformly anisotropic ferromagnet uses a single \(\alpha<1\) on every bond, which is the same hypothesis that Section 5.2 does not have.

A density bound does not replace the missing tail. Theorem 5 says that the expected number of sites with \(r<r_\star\) is a small fraction of the volume. A separating ring of length \(L\) contains \(L\) sites, which is a vanishing fraction, and the marginal bound does not forbid it.

## 6. Consequence for (1.35), if the conjecture holds

The conjecture is stated here exactly as in the task, for this field.

**Conjecture.** There exist \(\kappa_0<\infty\) and \(c>0\) such that for every \(\kappa\ge\kappa_0\) and every even \(N\),
\[
\bigl\langle c_0 c_x\bigr\rangle_{N,\kappa}\ge c\qquad\text{for all sites }x\in\Lambda_N,
\]
and the same lower bound holds uniformly in the box for plus boundary conditions \(S=e_0\) outside the box.

(The torus statement is the even observable under periodic boundary conditions. Plus boundary conditions would also give \(\langle c_x\rangle\ge c\), because \(c_0\) may be replaced by the frozen boundary value \(1\) along a short chain of inequalities; that replacement is not needed below.)

**Theorem 7 (conditional).** Assume the conjecture. Let \(b\) be the period-\(2\) field of Section 1 and let the layer be the diagonal pair \((b,t)=(b,b)\). Then at every coupling \(\kappa\ge\kappa_0\), hypothesis (1.35) of Durhuus–Fröhlich fails for every function \(V(j)\to\infty\).

The matrix elements in question are the diagonal ones of the fundamental representation. With the Pauli convention,
\[
U(g)=\begin{pmatrix}c+iv_3& v_2+iv_1\\ -v_2+iv_1& c-iv_3\end{pmatrix},
\]
one has \(\tfrac12\operatorname{tr} U(g)=c\) and \(\tfrac12\operatorname{tr} U(g)^{-1}=c\). Therefore
\[
\langle c_0 c_x\rangle
=\frac14\sum_{a=1}^2\sum_{b=1}^2
\Bigl\langle U(g_0)^{-1}_{aa}\,U(g_x)_{bb}\Bigr\rangle.
\]
If every matrix element of \(\langle U(g_0)^{-1}\otimes U(g_x)\rangle\) were bounded by \(e^{-V(|x|)}\) with \(V\to\infty\), the right-hand side would tend to \(0\) as \(|x|\to\infty\). The conjecture says the left-hand side does not.

The thermodynamic limit in (1.35) is the limit of the layer expectations as the spatial box exhausts \(\mathbb Z^2\), taken before the supremum over external fields. On even tori the conjecture bounds \(\langle c_0 c_x\rangle\) independently of the torus and of \(x\). Every weak limit point of the periodic layer measures is a Gibbs measure for the infinite layer in the field \((b,b)\), and the same numerical lower bound passes to the limit because \(c_0 c_x\) is continuous and bounded. Durhuus–Fröhlich require the bound (1.35) for every \((b,t)\), after that limit. One field is enough to violate the supremum.

The boundary conditions in the conjecture that enter this argument are the periodic ones. Plus boundary conditions are not among the boundary conditions named in Durhuus–Fröhlich, Theorem 1.1; they are not used in Theorem 7.

**The averaged hypotheses are not touched.** The review's (AH) bounds the spectral radius of the charged transfer operator obtained by integrating the layer kernel against the Yang–Mills weight of a whole slice. (A2) bounds the one-step conditional expectation of the norm of the layer two-point function under the stationary slice chain. The block criterion bounds
\[
\sup_b\mathbb E_b\Biggl[\prod_{u<r}w_j(B_u,B_{u+1})\Biggr]
\]
for some \(r\ge2\). Each of these is an integral, or an expectation, over pairs of slices. The diagonal field \((b,b)\) constructed here is one point of that space. The Yang–Mills measure of a single periodic gauge field vanishes. A lower bound on the two-point function at one field does not lower-bound an average, does not force the spectral radius of an averaged operator, and does not force the boundary vector of a Wilson loop to overlap the top of the charged spectrum. Long-range order for one pinned field is compatible with a small expectation of \(w_j\), if the slices on which the field is this badly curved are rare.

## 7. Sanity check

Command, from this directory:

```text
python3 hessian_check.py
```

The script uses only integer arithmetic. It prints:

- \(R(\pm1),\ R(\pm i),\ R(\pm j),\ R(\pm k)\) as above;
- \(U(0,0)=U(1,1)=i\) and \(U(1,0)=U(0,1)=j\);
- the frustrated-cycle characteristic polynomial \(t^4-8t^3+20t^2-16t+4=(t^2-4t+2)^2\), and the identity \((M-2I)^2=2I\);
- the period-cell characteristic polynomials at momentum zero: components \(1\) and \(2\) equal \(t^4-16t^3+88t^2-192t+128\), whose roots are \(4,4,4\pm2\sqrt2\); component \(3\) equal to \(t^4-16t^3+88t^2-192t+144=(t-2)^2(t-6)^2\);
- the count `RP block search: 4096 fields, 0 with a noncommuting holonomy pair`.

The soft eigenvalue of the Hessian of \(\mathcal E_v\) on the period cell is \(4-2\sqrt2\), of multiplicity two (components \(1\) and \(2\)). The corresponding lower bound on \(\mathcal E\) is \((2-\sqrt2)\sum|v_x|^2\).

## 8. Literature

No published theorem found in this search applies off the shelf. The pinning here is produced by curvature of a background gauge field. There is no single-site potential, and the transverse coupling is not a uniform factor \(\alpha<1\).

Opened and read:

- Friedli–Velenik, *Statistical Mechanics of Lattice Systems*, Chapter 10 (reflection positivity), revised 22 August 2017, the PDF `Reflection_Positivity.pdf` from `unige.ch`. Theorem 10.2, Remark 10.21, the chessboard estimate (Theorem 10.11 in their numbering), and the proofs of Lemmas 10.19 and 10.20 were read in full from the extracted text. The anisotropic \(O(N)\) argument is the nearest complete proof, and it needs a uniform \(\alpha<1\) together with reflection positivity in both directions.
- This directory: `YM-R109-layer-reduction.md` and `YM-R109r-codex-review.md`, for the statement of (1.35), the matrix-element form, the thermodynamic limit, and the averaged hypotheses (AH), (A2) and the block criterion.
- Project Euclid HTML extracts of Fröhlich–Lieb, *Phase transitions in anisotropic lattice spin systems*, Commun. Math. Phys. 60 (1978), 233–267: abstract, the statement that the method requires reflection positivity, and the opening of the Peierls/chessboard section. The PDF download returned an HTML shell. The article was not line-checked.
- zbMATH review of Dobrushin–Zahradník, *Phase diagrams for continuous-spin models*, Math. Appl. Sov. Ser. 6 (1986), 1–123. The Hamiltonian in the review is \(\sum|x_t-x_s|^2+\sum U(x_t)\) with a single-site double well. That is not this model.
- Search text of Zahradník, Commun. Math. Phys. 93 (1984), 559–581: the paper treats discrete spins and says a continuous-spin extension is deferred.
- Search extract of Kennedy, J. Stat. Phys. 40 (1985), on the quantum anisotropic Heisenberg model, citing Malyshev for the classical anisotropic case and Bricmont–Fontaine for an improvement, and citing Speer for the failure of reflection positivity in some anisotropic quantum models. The classical argument itself was not opened.

From memory, not opened, not used as a proof:

- Bricmont–Fontaine on the classical anisotropic Heisenberg model; Malyshev's earlier proof; Bricmont–Lebowitz–Pfister, Commun. Math. Phys. 78 (1980), 117–135, on low-temperature expansions for ferromagnetic continuous spins with an even single-site measure; Zahradník's Prague 1998 notes on contours for continuous spins; Borgs–Imbrie and Borgs–Waxler on Pirogov–Sinai theory. None of these was matched to a theorem whose hypotheses were checked against the pinned layer.

Durhuus–Fröhlich, Theorems 2.1–2.2, already record that a diagonal ladder with noncommuting holonomies pins the spin to the center as \(\beta'\to\infty\). That is a zero-temperature statement. It is the ground-state half of Lemma 2, not long-range order at positive temperature.

## 9. Not proved, not checked

- The conjecture, on the torus and with plus boundary conditions. No \(\kappa_0\) and no numerical \(c\) are obtained. Theorem 5 gives an explicit sufficient condition only for neighbor alignment: once \(\delta\in(0,1]\) is chosen, every
  \[
  \kappa\ge\frac{-\log m_+(\delta)}{\eta-6\delta^2}
  \]
  with \(\eta>6\delta^2\) makes the energy density at most \(\eta\). Promoting \(\eta\) to a two-point bound at arbitrary distance is the missing step.
- A joint tail \(\mathbb P(r<r_\star\text{ on }D)\le e^{-\tau|D|}\). The energy lower bound and the marginal bound are proved; the partition-function comparison on a thin contour is not.
- Reflection positivity for any curved field in this family, including reflections twisted by a conjugation. The 4096-field search covers only untwisted reflections between \(2\times2\) blocks with central crossing bonds.
- The eigenvalues of the Hessian at momenta other than zero, beyond the plaquette lower bound. Theorem 4 already forbids any momentum from going below \(4-2\sqrt2\). The Bloch symbol at nonzero momentum was not re-expanded in this text.
- A numerical value of the block minimum \(e_{\min}(\zeta)\) on a \(3\times3\) block. Compactness shows it is positive. It was not computed.
- Any statement about the Yang–Mills average of the layer two-point function, about (AH), (A2), or the block criterion, except that long-range order for one field does not decide them.
- The Fröhlich–Lieb, Dobrushin–Zahradník, Bricmont–Fontaine and Malyshev arguments were not re-read as proofs. The citations in Section 8 say what was opened.
