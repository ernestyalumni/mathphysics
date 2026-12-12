# YM-R137 | A trial field on one periodic torus bounds the lost boundary information

## Result

Let \(m\ge2\) be even. On the spatial \(L^3\) torus, \(L\ge4\), use the four-dimensional \(SU(2)\) Wilson transfer with probability Haar reference measure, one positively oriented plaquette per plane per site and a common \(\beta\ge0\). Each plaquette contributes \(\exp[-\beta(1-\operatorname{Re}\operatorname{Tr} U_p/2)]\) to the density. Let \(Z_j\) be the partition with temporal period \(j\) on **this same spatial slice**. The following two sufficient tests give
\[
            50Z_m^2\le53Z_{2m}.                                      \tag{1}
\]
The tests separate information lost in a chosen averaging operation from what survives it.

* Bound the trace loss \(\delta\) in (3) by \(1/54\) and the normalized purity after averaging from below by \(49/50\).
* Alternatively, for averaging that preserves the mean, bound \(\delta\) by \(1/54\) and the remaining vector variance by \(1/100\).

For Wilson heat-bath updates, **the loss alone** has the upper bound (10) below involving expectations on the unmodified period-\(m\) torus, evaluated on the original vector. The other part of either test remains necessary in this argument. No mixing assumption on the gauge theory is needed to prove these implications.

When \(L=2m\) and \(m\ge512\), (1) would suffice for the wider branch of YM-R134L. Indeed \(\log(53/50)<1/17\), since \(1+1/17+1/(2\cdot17^2)>53/50\). The premise (1) is **not established** on the physical sequence.

## Labels

**conjectured** for the finite paper derivation. Two mathematical reviews and a separate projection challenge are recorded in YM-R137r. No measurements or numerical validation. The single-link tilt estimate, the method of score matching, and the sequential projection bound have prior sources below.

## Evidence

### 1. One-sided averaging and the exact budgets

Write \(K_j(x,y)=T^j(x,y)\) for the transfer kernel on spatial link configurations with reference measure \(\nu\). The temporal links are integrated in every layer and each end receives half the spatial action. For clarity, if \(x_e,y_e\) are unit quaternions and \(u\) is a site gauge transformation, the electric part before integration over \(u\) is proportional to
\(\exp(\beta\sum_e x_e\cdot (y^u)_e)\).
The omitted constant is independent of both ends. Positive semidefiniteness follows by the tensor expansion of the unaveraged kernel, multiplication on both sides by the magnetic half weight, and the commuting orthogonal projection onto gauge invariants. The physical kernel is symmetric, smooth and strictly positive pointwise. These finite integrals are on compact spaces. For the identities below it suffices to compose Hilbert–Schmidt kernels and close the time cycle.

Cut the period-\(m\) torus at time zero. Let \(X\) denote that entire spatial link slice. Under the periodic law \(\mu\) of the full configuration \(\omega\), the density of \(X\) relative to \(\nu\) is \(h(x)=K_m(x,x)/Z_m\). Introduce unit vectors in the real Hilbert space \(\mathcal H=L^2(\nu)\) by
\[
 v(x)=\frac{K_{m/2}(x,\cdot)}{\sqrt{K_m(x,x)}},\qquad
 H(x,x')=\langle v(x),v(x')\rangle
   =\frac{K_m(x,x')}{\sqrt{K_m(x,x)K_m(x',x')}}.                     \tag{2}
\]
Then \(V(\omega)=v(X(\omega))\) has squared norm one in \(L^2(\mu;\mathcal H)\), and
\[
 \rho=\mathbb E_\mu[V\otimes V]=T^m/Z_m,\quad
 \operatorname{Tr}\rho=1,\quad
 P=\operatorname{Tr}(\rho^2)=Z_{2m}/Z_m^2 .
\]
Here \(a\otimes a\) denotes the positive rank-one operator with quadratic form \(\langle a,\cdot\rangle^2\). In the kernel of \(\rho\) the factor \(K_m(x,x)\) cancels and the two half-strips compose.

Apply any scalar \(L^2\) contraction \(Q\), possibly into another probability space, coordinatewise to \(V\). For example \(Q\) can take conditional expectation given a noisy record generated from \(\omega\). Write
\[
 W=QV,\quad \sigma=\mathbb E[W\otimes W],\quad
 r=\operatorname{Tr}\sigma=\mathbb E\|W\|^2,\quad
 \delta=1-r,\quad P_c=\operatorname{Tr}(\sigma^2)/r^2 \quad(r>0).   \tag{3}
\]
For every test vector, contraction gives \(0\le\sigma\le\rho\). Consequently \(P\ge r^2P_c\), since \(\operatorname{Tr}[(\rho-\sigma)(\rho+\sigma)]\ge0\). This last trace is nonnegative by positivity and cyclicity, with no commutativity assumption. For two independent records \(u,u'\), the numerator in \(P_c\) is the expectation of the squared inner product of the two conditional mean vectors. It is not the purity of the pointwise square root of a table of bin probabilities.

If \(Q\) preserves the mean, then
\[
 P\ge\|\mathbb E V\|^4=(1-\delta-\mathbb E\|W-\mathbb EW\|^2)^2.      \tag{4}
\]
Indeed the outer product of the mean is dominated by \(\rho\). The two rational checks are \((53/54)^2(49/50)>50/53\) and \((1-1/54-1/100)^2=(2623/2700)^2>50/53\). This proves both tests. For a mean-preserving \(Q\), exactly
\[
 \delta+\mathbb E\|QV-\mathbb E QV\|^2
     = 1-\|\mathbb E V\|^2 = \operatorname{Var}(V).
\]
The two allowances are a way of estimating this fixed sum. They cannot make an initially large variance small. A sufficient combined allowance is \(1-\sqrt{50/53}\). The purity criterion itself can be weaker.

### 2. A positive mixed response at the cut

Use the round unit \(S^3\) metric on \(SU(2)\). Let \(D_{ea}\), \(1\le a\le3\), be the three Haar-divergence-free unit left-invariant frame derivatives at the spatial link \(e\) of \(X\). In particular a unit imaginary quaternion generates a unit-speed curve. The convention is \(\exp(i t\sigma_a)\) for Pauli matrices \(\sigma_a\). Inserting \(1/2\) in the exponent would change the squared derivative by a factor of four. For a tangent vector \(\xi\) at \(x\), use the same direction at both endpoints of \(K_m\), differentiating them **independently** before setting them equal. Then
\[
 \|D_\xi v(x)\|^2
   = D^L_\xi D^R_\xi\log K_m(x,x')\big|_{x'=x}
   =\operatorname{Cov}_{x,x}(F_L^\xi,F_R^\xi).                       \tag{5}
\]
The subscripts mean the open length-\(m\) Wilson bridge with both ends fixed at \(x\). The forces \(F_L^\xi,F_R^\xi\) are the derivatives of the log of the unintegrated bridge **weight** in the two endpoints. They include the half spatial terms, the first or last electric terms and their actual orientations. In the periodic integral these are the two contributions to the derivative at the cut. The right derivative uses the frame at the identical link, without changing its sign.

To prove (5), differentiate \(\log H\). The single-end normalizations contribute no mixed term. On the diagonal \(H=1\) and its first derivatives vanish by the unit normalization, leaving \(\langle D_\xi v,D_\xi v\rangle\). On the other hand, differentiation of an integral of a positive weight gives a covariance plus the mean of the mixed derivative of the log weight. The latter vanishes. For \(m\ge2\) no plaquette contains both **open** ends. At \(m=2\) the two electric layers share the intermediate spatial field but have distinct temporal links. At \(m=1\) a contact term would have to be retained. Dropping it is invalid. The half spatial terms are constant under the pinned bridge and drop from the covariance.

Polarization gives a positive semidefinite quadratic form on the full tangent space. In particular all infinitesimal gauge directions lie in its kernel, because independent gauge transformations at the two ends do not affect \(K_j\). Positivity concerns this pinned mixed response, not the sign of individual products in the path integral.

### 3. A variational upper bound involving just one periodic law

Fix \(D=D_{ea}\) and abbreviate the two forces by \(F_L,F_R\). Conditioned on \(X=x\), the remaining fields have exactly the bridge law in (5). By symmetry of \(K_m\), their two conditional means agree and equal
\[
        b_*(x)=\tfrac12D\log h(x).
\]
Therefore, for every real square-integrable trial function \(b=b(X)\),
\[
 \mathbb E_\mu[(F_L-b)(F_R-b)]
 =\mathbb E_\mu\|Dv(X)\|^2+\mathbb E_\mu(b-b_*)^2 .                    \tag{6}
\]
In particular the infimum is attained. The identity uses the **product across the cut**. Replacing it by a square on one side adds conditional fluctuations. If the trial could depend on the inside of the bridge, for example by taking \(b=F_L\), (6) would be false in general.

For smooth \(b\), integration by parts against Haar in the seam variable gives the equivalent form
\[
 J_{ea}(b)=\mathbb E_\mu[F_L F_R + D b+b^2].                           \tag{7}
\]
Indeed \(2h b_*=D h\), so the integrated linear term in (6) is \(-\int b D h\,d\nu=\int h D b\,d\nu\). All three terms of (7) are ordinary periodic observables. There is no partition ratio or fitted marginal density in them. The factors at the cut must use the same convention throughout. One can omit the half magnetic forces from (6) only by making the corresponding shift in \(b\). Equation (7) as displayed uses the full half weights.

For a finite vector of smooth trial functions \(f(X)\) put \(b=c^\top f\). With \(A=\mathbb E F_LF_R,\ d=\mathbb E Df,\ G=\mathbb E ff^\top\), the bound is the convex quadratic \(A+c^\top d+c^\top Gc\). Any solution of \(2Gc=-d\) minimizes it. Even with a singular \(G\) the system is consistent since a null combination vanishes almost everywhere under a strictly positive smooth density and hence everywhere by continuity. This is a score-matching calculation with the additional observable \(A\) fixing the absolute level of the bound. An experimental fit on the same samples is not a certified upper bound on its population value.

### 4. Updates on the full torus, including overlapping sweeps

Take \(P_\ell\) to be conditional expectation over a single link \(\ell\) in the **whole periodic configuration**, with every other link held fixed. This is an orthogonal projection on \(L^2(\mu)\). It preserves constants and the mean. Define
\[
 B_\ell=0\quad(\ell\text{ off the cut}),\qquad
 B_e=\tfrac13\sum_{a=1}^3 J_{ea}(b_{ea})\quad(e\text{ on the cut}).
\]
Then
\[
                     \|(I-P_\ell)V\|_2^2\le B_\ell.                   \tag{8}
\]
Off the cut the left side vanishes. On the cut the conditional single-link law is a tilted sphere with density proportional to \(\exp(k\cdot U_e)\) because each incident plaquette contains that link once, with inversion linear in quaternions. Here \(k\) may depend on every fixed neighbor and may vanish. There are no degenerate spatial loops in the stated range. The two time orientations at \(m=2\) give distinct occurrences in distinct plaquettes. The intrinsic Poincaré bound \(1/3\) from YM-R132 applies uniformly. Apply it to each Hilbert coordinate, sum by monotone convergence and use (6). This step would not follow by treating the marginal \(h\) itself as a product of single-link tilts.

Consider any deterministic list of links \(\ell_1,\ldots,\ell_N\), repetitions allowed, and \(Q=P_{\ell_N}\cdots P_{\ell_1}\). Let \(V_0=V,\ V_i=P_{\ell_i}V_{i-1}\) and \(a_i=V_{i-1}-V_i\). Orthogonality yields
\[
 \delta=\sum_i\|a_i\|_2^2,\qquad
 1-\langle V,V_N\rangle
   =\sum_i\langle(I-P_{\ell_i})V,a_i\rangle
   \le\sqrt{S\delta},\qquad S=\sum_i B_{\ell_i}.                       \tag{9}
\]
The second identity uses \(P_{\ell_i}a_i=0\). In particular **the bounds in (8) are on the original vector**, even for overlapping updates. It would be incorrect to use them as individual termwise bounds on \(\|a_i\|^2\). If \(S\le1\), then \(1-\sqrt{1-\delta}\le\sqrt{S\delta}\) implies
\[
                 \delta\le \frac{4S}{(1+S)^2}\le4S.                  \tag{10}
\]
For positive \(\delta\), divide by its square root and square, obtaining \((1-\sqrt{1-\delta})/(1+\sqrt{1-\delta})\le S\). Zero loss is immediate. Thus \(S\le1/216\) suffices for the loss budget. In fact \(S\le1/214\) suffices since the middle expression is increasing on \([0,1]\) and \(856\cdot54=46224<215^2\). One single simultaneous projection on a collection of links with no common plaquette admits the better bound \(\delta\le\sum B_\ell\) directly, by conditional independence and tensorization.

There is a second choice with no ordered product. Give the links nonnegative rates \(c_\ell\), set \(D_0=\sum_\ell c_\ell(I-P_\ell)\), and let \(Q=\exp(-tD_0)\), \(t\ge0\). This bounded-generator heat bath preserves \(\mu\). By the spectral theorem and Jensen's inequality on the unit vector \(V\),
\[
 \|QV\|_2^2=\langle V,e^{-2tD_0}V\rangle
   \ge e^{-2t\langle V,D_0 V\rangle}\ge \exp(-2t\sum c_\ell B_\ell).
                                                                    \tag{11}
\]
Here \(t\sum c_\ell B_\ell\le1/108\) suffices, since \(1-e^{-u}\le u\) for \(u\ge0\). Arbitrarily many updates away from the seam incur no direct charge in (9) or (11). They can still affect the remaining variance.

### 5. What would close the second budget?

For any of the Markov operators above, take independent \(\mu\)-distributed starts \(\omega,\omega'\). Given both starts, couple the two output laws of the kernel \(Q\) in any measurable way and call the final seam slices \(Y,Y'\). Each conditional marginal must be the specified kernel from its own start. The usual variance identity and conditional Jensen give
\[
 \mathbb E\|QV-\mathbb E QV\|^2\le \mathbb E[1-H(Y,Y')].               \tag{12}
\]
For an ordered product on functions, sample its kernels from left to right, here \(\ell_N\) through \(\ell_1\). One can bound \(1-H\) by one half the squared length of any path joining the endpoints, in the seminorm of (5), capped at one because \(H\ge0\). This follows by integrating \(Dv\) along the path. Gauge-equivalent endpoints may be identified.

Equation (12) supplies no estimate of order \(1/100\). The periodic average in (7) does not bound the length of paths sampled under a different law. That comparison needs a separate estimate on the distribution and tangent speeds along the paths. At independent stationary endpoints the mean affinity \(a=\mathbb E H\) satisfies \(a^2\le P\le a\). Those inequalities need not be equalities. Under a coupling the final endpoints can have a different joint law even though their individual laws are stationary. For example \(Q=I\) has zero loss and places the whole burden on the second test. Averaging to constants eliminates the remaining variance but then the loss itself is \(1-\|\mathbb E V\|^2\), essentially the earlier YM-R47 test. A useful intermediate \(Q\) must remove the relevant variation before the budget in (9) or (11) is spent. Small errors per link need not sum to a small error as the area \(3L^3\) grows. No uniform bound on the trial error or the coupled remainder is proved here.

### Sources and scope

* YM-R47 gives the endpoint affinity (2) and the square-root marginal trial. YM-R52 treats two-sided compression onto chosen cell functions. YM-R135 controls loss using a coarse table and a conditional information difference. The one-sided random record (3) can use interior links in addition to the spatial slice. Equations (5)–(11) specify how to charge its loss without assuming a Poincaré estimate for the full marginalized slice.
* YM-R132, section on the tilted sphere, derives the intrinsic single-link Poincaré constant. The metric convention in (8) is different from a transport inequality for ambient chords.
* For the integration by parts in score matching, see A. Hyvärinen, *Estimation of Non-Normalized Statistical Models by Score Matching*, JMLR 6 (2005), Theorem 1, and K. V. Mardia, J. T. Kent and A. K. Laha, *Score matching estimators for directional distributions*, arXiv:1604.08470, for compact oriented manifolds. Formula (6) supplies the Wilson-specific mixed term.
* Equations (9)–(10) are a specialization of the quantum union bound. See J. Gao, *Quantum union bounds for sequential projective measurements*, Phys. Rev. A 92, 052331 (2015), and R. O'Donnell and R. Venkateswaran, *The Quantum Union Bound made easy*, Theorem 1.3 and the displayed refinement immediately after it. Their improvement includes \(4S/(1+S)^2\) for \(S\le1\). The Hilbert-space argument here is included to make explicit which vector is charged at every step.

## Not done / not checked

A physical proof still needs both budgets for an admissible sequence and the correct attachment of the resulting finite bounds to continuum observables. A stochastic heat-bath time here is an algorithmic parameter. It is unrelated to the Euclidean separation in a mass-gap statement.
