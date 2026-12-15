# YM-R442. Ferromagnetic holonomy signs after integrating Wilson cylinders

## Result

On a finite \(SU(2)\) Wilson lattice with a periodic x direction of length \(m\), retain all mixed plaquettes containing x and set the couplings of all purely transverse plaquettes to zero. The exact marginal on the x-holonomies has ferromagnetic scalar signs conditional on their magnitudes, for every \(m\ge1\) and every positive mixed coupling. This follows after integrating transverse link variables. At \(m>1\) the sign statement generally fails before that integration, as in YM-R440b.

There is a second conclusion about turning on the omitted plaquettes. At central boundary holonomies the coefficient of order two in the normalized transverse coupling in the log holonomy weight has nonnegative coefficients as a polynomial in even products of the holonomy signs. A single active transverse plaquette at two different layers produces a strictly positive coefficient for every even spin product on its four corners. This is a finite perturbative statement at that boundary, not a sign theorem at nonzero transverse coupling.

## Labels

**Conjectured** under the program's review convention. This paper calculation uses the classical exact leading Polyakov-loop action. The conditional sign comparison, its patch application, and the central-boundary second-order coefficient are the objects for fresh source review.

## Evidence

### 1. Exact independent cylinders with the transverse plaquettes omitted

Let \(r,s\) be neighboring vertices of the transverse graph. In x-axial gauge put the nontwisted x-links of each line to one and its seam holonomy to \(H_r\). The transformed Haar law factors into independent Haar for the holonomies and the remaining links. For a transverse edge let \(V_j\) be its link at layer j. The conditional density on its cylinder is proportional to
\[
 \prod_{j=0}^{m-2}f_t(V_{j+1}V_j^{-1})
                         f_t(H_r V_0 H_s^{-1}V_{m-1}^{-1}),
 \qquad f_t(g)=e^{t\operatorname{Re}g}/Z_1(t).
\]
Different transverse edges are independent when conditioned on the holonomies. Integrate the cylinder to obtain
\[
 K_t(H_r,H_s)=\int f_t^{*m}(H_r V H_s^{-1} V^{-1})\,dV
      =\sum_{i\ge0} a_i(t)^m\chi_i(H_r)\chi_i(H_s),
 \qquad a_i(t)=I_{i+1}(t)/I_1(t).                             \tag{1}
\]
Here \(\chi_i\) is the unscaled character of spin \(i/2\). The equality follows from central convolution and the conjugacy average in the i-th representation. The Fourier \(i+1\) prefactor of \(f_t^{*m}\) cancels the dimension denominator in the conjugacy average. This is the classical zero-transverse-coupling Polyakov-loop action, for example Billò, Caselle, D'Adda and Panzeri, arXiv:hep-lat/9601020 and hep-lat/9701145.

For \(t>0\), all \(f_t^{*m}\) are strictly increasing as functions of the scalar quaternion coordinate. To check the convolution step write \(h(q)=\int F(e\cdot y)G(q\cdot y)\,dy\) on \(S^3\), with \(e=1\). Suppose \(e\cdot q_1>e\cdot q_2\) and reflect across the plane orthogonal to \(q_1-q_2\), swapping \(q_1,q_2\). Pair each integration point on the positive side of that plane with its reflection. The integrand of \(h(q_1)-h(q_2)\) there is
\[
             [F(e\cdot y)-F(e\cdot Ry)]
                        [G(q_1\cdot y)-G(q_2\cdot y)] ,
\]
which is strictly positive on the interior if both F and G are strictly increasing. This proves the needed monotonicity by induction. The quaternion identity \(\operatorname{Re}(q^{-1}y)=q\cdot y\) gives exactly the convolution above.

Write \(b_r=|\operatorname{Re}H_r|\) and \(\sigma_r=\operatorname{sgn}\operatorname{Re}H_r\). In (1) the scalar input to \(f_t^{*m}\) has law
\[
   \sigma_r\sigma_s b_r b_s
                  +\sqrt{(1-b_r^2)(1-b_s^2)}\,T,\qquad T\sim{\rm Unif}[-1,1].
\]
It follows from rotation of the imaginary direction by a Haar conjugation. When a vector vanishes the second term is zero. Thus \(K_t\) is larger for a matching pair of signs whenever \(b_rb_s>0\). Conditional on the magnitudes, the kernel product is a zero-field Ising measure with edge coupling \(J=\frac12\log(K_+/K_-)\ge0\). Independent Haar holonomy measures give equal prior signs.

### 2. Two consequences of the sign law

The Bessel Turán inequality \(I_\nu(t)^2>I_{\nu-1}(t)I_{\nu+1}(t)\) gives \(a_i(t)\le a_1(t)^i\). See Baricz, *Turán type inequalities for modified Bessel functions*, Bull. Aust. Math. Soc. 82 (2010), 254–264. With \(q=a_1(t)^m\) define
\[
        \varepsilon(q)=(1+q)/(1-q)^3-1 .
\]
By \(|\chi_i|\le i+1\), (1) gives \(|K_\pm-1|\le\varepsilon(q)\). If \(\varepsilon<1\) then \(0\le\tanh J\le \varepsilon/(1-\varepsilon)=:h\). On a transverse graph of maximum degree at most \(\Delta\ge2\), with \((\Delta-1)h<1\), the sign two-point function in this restricted model is at most the sum of weights of paths between its endpoints. For each source subgraph choose a simple path between the sources and remove its edges, leaving an even subgraph; the nonnegative expansion weights then give this bound by counting all possible paths. At graph distance \(d\ge1\) this yields the uniform bound
\[
 |\langle\chi_1(H_r)\chi_1(H_s)\rangle|
 \le \frac{4\Delta h\,[(\Delta-1)h]^{d-1}}
                    {1-(\Delta-1)h}.
\]
The one-point functions of the fundamental character vanish by global center symmetry. This is a correlation bound in the anisotropic cylinder action.

If the transverse graph includes an integer periodic time direction, the analogue of the patch insertion in YM-R440b can be made from two disjoint x-holonomy characters at neighboring spatial vertices. Each has electric multiplier \(a_1(t)^m\), since it is fundamental on all m x-links and trivial elsewhere. The corresponding marked trace removes two entire temporal cylinders at one time crossing. The same Ising path proof shows a strictly positive off-diagonal for any \(m\) when the remaining time path and a connecting spatial cylinder are present and have positive couplings. The unmarked spatial and temporal transverse planes remain omitted. This recovers the same local fitting direction as YM-R440b without collapsing x, within the restricted action.

### 3. First effect of the purely transverse plaquettes on central holonomies

First, for any boundary holonomies the expectation of one transverse fundamental plaquette \(F_{p,j}=\operatorname{Tr}U_{p,j}/2\) under the independent-cylinder law is zero. Multiply every \(V_j\) on one of its boundary cylinders by the center sign \(-1\). This preserves the cylinder law and reverses the observable. These flips also show that the two-plaquette expectation vanishes unless their sets of boundary cylinders have the same mod-two incidence. Take a transverse squared-face graph with distinct footprint edge sets for distinct faces and four distinct edges per face. Perturb the action by \(u\sum_{p,j} F_{p,j}\). Its first log derivative vanishes and its \(u^2\) coefficient is one half of the sum of the two-plaquette expectations, with only same-footprint pairs contributing.

Now fix \(H_r=\sigma_r\mathbf1\). On one cylinder the seam sign is \(z=\sigma_r\sigma_s\). Two transverse links in layers \(j<j'\) with difference \(l=j'-j\) have a relative quaternion Q with density proportional to
\[
              f_t^{*l}(Q)\ f_t^{*(m-l)}(z Q^{-1}).
\]
Conditioned on the earlier link, the relative law has this form up to conjugation and separately on each cylinder. The earlier link itself is Haar because both ends of the twist are central. Set \(c_l(z)=\mathbb E_z[\operatorname{Re}Q]\). The average matrix of Q is \(c_l(z)\mathbf1\) by centrality. For a pair of identical footprint plaquettes at such layers, independence between their four transverse cylinders gives
\[
       \mathbb E_0[F_{p,j}F_{p,j'}\mid H]
               =\frac14\prod_{e=\{r,s\}\in\partial p} c_l(\sigma_r\sigma_s).
                                                               \tag{2}
\]
Indeed, conditional on earlier links, average the later fundamental trace, using the scalar mean in each factor and the same mean for inverses. The earlier single plaquette is a product of independent Haar group variables, so \(\mathbb E F_{p,j}^2=1/4\). The same-layer term is constant.

As functions of the scalar x of Q, write \(A(x)=f_t^{*l}(Q)\) and \(B(x)=f_t^{*(m-l)}(Q)\), both positive and strictly increasing. The density ratios of the plus relative law \(A(x)B(x)\) to the minus law \(A(x)B(-x)\) and to the reflection of the minus law \(A(-x)B(x)\) are increasing in x. For positive densities on the same interval, an increasing likelihood ratio increases the mean of x: this follows by symmetrizing the covariance of the ratio and x. Strictness follows on a positive-measure set here. Consequently \(c_l(+1)>|c_l(-1)|\) for \(0<l<m\) and \(t>0\). Each \(c_l(z)\) can be written as \(A_l+B_l z\) with \(A_l,B_l>0\).

After expanding (2), each term has a nonnegative coefficient times an even product of corner signs. Every even corner subset occurs since the subsets of edges of a connected square realize each even boundary. Its coefficient for distinct layers is strictly positive. This includes a four-spin term. It does not imply the lattice FKG condition for arbitrary perturbations. At any fixed \(m,t>0\) with \(m\ge2\), by continuity the strict signs of these local even coefficients survive for representatives sufficiently near the central configurations, using the independent center choices \(\sigma_r\) on the four fixed representatives. No quantitative radius uniform in \(m,t\) is claimed.

## Not done / not checked

GAP: The factorization in (1) requires zero transverse couplings. Formula (2) is a second-order statement at central holonomies, with a local continuity consequence. It does not control the sign or strength of the full holonomy weight at nonzero transverse action, especially on an isotropic weak-coupling trajectory. It also gives no neutral spectral count. The next check should compute the first genuinely coupled transverse correction away from central holonomies and determine whether any sign estimate survives over the full compact domain.
