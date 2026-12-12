# YM-R207 | Local gauges at low observation precision

## Result

For the Wilson Gaussian observations of YM-R202 there is a volume-uniform estimate on the low-precision part of the integrated heat variance. Use \(0<U\le1,\ q\ge0\), spatial site count \(V\), and the original \(B_U(q)\) of YM-R202 (3). There are absolute constants \(c,C>0\) such that
\[
 \begin{aligned}
        2I(Y;\Theta_U)&\le C V U^4,\\
        B_U(q)&\le C V\left[U^4+Ue^{-cq}+\frac{U^2}{1+q}\right].
 \end{aligned}                                                       \tag{1}
\]
This holds for all \(t\ge0\). On the physical trajectory one may replace \(U^4\) in both bounds by \(U^4/t^2+U^5\). The leading gauge-invariant response comes from spatial plaquettes.

We also give a second, fully gauge-invariant heat test \(\overline B_U(q)\) that can replace \(B_U(q)\) throughout the sufficient test in YM-R202, with **the same constants and heat times**. This uses the heat flow of the gauge-averaged posterior. It satisfies the first bound of (1), including its physical improvement, without the two extra terms in the heat estimate. A conditional score identity controls the derivative cost despite the nonlocal spatial tilt. Section 6 explains why direct gauge orthogonality for the original heat flow stops after the initial cancellation.

On the physical list of heat times these estimates remove all precisions up to \(U=o(\sqrt t\,m^{-3/4})\) at vanishing total cost. This includes precision of order \(1/m\). They do not control the entire remaining integral.

## Labels

**conjectured**. Paper derivation using the observation and propagation comparisons of YM-R202. The plaquette moment refinement uses the cell comparison of YM-R174, recalled below. No measurement or formal replay. The infrared estimate is open.

## Evidence

### 1. The orbit of one observed link

Use the finite volume and notation of YM-R202. Time has even period \(m\ge8\) and all three spatial periods are even and at least four. For the refinement using the plaquette expansion we require spatial periods at least six, as eventually holds on the physical list. The original field law \(\mu\) is fundamental \(SU(2)\) Wilson with price \(1-\operatorname{Re}U_p\) on unit quaternions. The spatial links \(X\) at zero form a vector of \(12V\) real coordinates, \(|X|^2=3V\), and \(Y\) is the opposite spatial field. At precision \(u\), \(\Theta_u=uX+\sqrt u\,G\) for standard independent Gaussian \(G\). The posterior \(\mu_\theta\) is proportional to \(e^{\theta\cdot X}\mu\), \(a_\theta=\mathbb E_{\mu_\theta}X\), and \(P_q^\theta\) is its reversible heat flow for the ordinary gradient energy. The outside expectation \(\mathbb E_\theta\) uses the observation law at \(u\). In particular
\[
 B_U(q)=\int_0^U\mathbb E_\theta\sum_{\alpha=1}^{12V}
                  \|P_q^\theta(X_\alpha-a_{\theta,\alpha})\|_2^2\,du ,
\]
where the norm is under \(\mu_\theta\).

For one observed link \(e=xy\), take \(A\) to consist of \(x,y\) and all their spatial neighbors at time zero. This uses at most 12 sites. Write \(E\) for the observed links touching \(A\), at most 72, and \(r=|\theta_E|\). Rotate the whole field \(\omega\) by the product group of site gauges \(g\) on \(A\), identity elsewhere. The action \(U_{vw}\mapsto g_v U_{vw}g_w^{-1}\) rotates all incident links including temporal links. It preserves \(\mu\), the metric and \(Y\). Set
\[
       H(\omega)=\sum_{f\in E}\theta_f\cdot X_f(\omega),\qquad
       \mathcal Z(\omega)=\int e^{H(g\omega)}\,dg,\qquad
       \mathcal P f(\omega)=\int f(g\omega)\frac{e^{H(g\omega)}}{\mathcal Z(\omega)}\,dg .
\]
All group integrals are probability Haar. Changing variables under the original symmetry, with the remaining tilt invariant, proves that \(\mathcal P\) is the orthogonal projection onto gauge-invariant functions for this group in \(L^2(\mu_\theta)\). In particular it is conditional expectation given the orbit. Write \(\mathcal Q=I-\mathcal P\) and
\[
                       b_e=\mathcal P X_e=\nabla_{\theta_e}\log\mathcal Z .
\]
Since \(Y\) is invariant,
\[
     \mathbb E_{\mu_\theta}[X_e-a_{\theta,e}\mid Y]
                      =\mathbb E_{\mu_\theta}[b_e-a_{\theta,e}\mid Y]. \tag{2}
\]

### 2. The first field-dependent coefficient

Uniformly in all raw links, \(b_e=\theta_e/4+O(r^3)\). For spatial periods at least six there is the more precise expansion
\[
 b_e=\frac{\theta_e}{4}+C_e(\theta_E)
    +\frac1{64}\sum_{p\ni e} W_p\,
              T_{p,e}\!\left(\bigotimes_{f\in p,\ f\ne e}\theta_f\right)
    +O(r^4).                                                        \tag{3}
\]
The sum is over the four incident spatial plaquettes, \(W_p=\operatorname{Re}U_p\), and \(C_e\) is a homogeneous cubic independent of the field. The tensor \(T_p\) is the multilinear expression for the real part of the oriented product of the four positive link variables, conjugating those used backwards. The notation \(T_{p,e}\) leaves the \(e\) index uncontracted. The remainder bounds use only an absolute number of variables. Every fixed-order derivative of \(\log\mathcal Z\) in the tilts is a finite combination of products of moments of bounded coordinates under the corresponding tilted group law. Thus Taylor bounds of these orders are uniform even away from zero.

Here are details that account for boundary links of \(A\). Taylor derivatives of \(\log\mathcal Z\) at zero are joint cumulants of coordinates of the rotated links, with one occurrence of \(e\) from the derivative defining \(b_e\). Equivalently, introduce a separate scalar source for each occurrence and extract the mixed derivative of the log moment generating function. Two tests for a nonzero derivative are immediate.

* The link occurrences must be connected through shared vertices in \(A\). Otherwise the moment generating function factors over disjoint sets of independent site rotations and the mixed log derivative vanishes.
* Every vertex in \(A\) must have even incidence counting multiplicity. Changing its group variable by the central minus sign preserves the law and reverses the sign of a derivative of odd incidence.

In particular a pair of boundary links with a common internal endpoint could enter the normalizer alone. Disconnected contributions of that type cancel in the log derivative.

For at most four occurrences containing \(e\), no occurrence can have an endpoint outside \(A\). The number of such boundary occurrences would be even. With at least two, at most two internal occurrences remain, one of them \(e\). Neither \(x\) nor \(y\) can touch a boundary link. Making both endpoints even with the remaining internal occurrence would require a second copy of \(e\), disconnecting the boundary occurrences. With all edges inside, odd counts are impossible by bipartiteness and even incidence. At degree two there must be two copies of \(e\), giving the first term of (3) by uniformity of a Haar quaternion. At degree four the possibilities are repetitions on a forest or a simple four-cycle. On a forest the group action can set all links to identity by choices along each tree, so its moments are independent of the field. A simple four-cycle is an elementary plaquette when all periods exceed four. At period four it might wind, which is why the refined formula needs the extra size condition.

On a plaquette every proper nonempty subset of its four edges has an odd vertex. Hence the joint cumulant is the ordinary moment. The invariant real multilinear forms on these four quaternion variables are spanned by \(W_p\). To see this, fix a tree of three links to identity by vertex changes. The fourth is then the holonomy or its inverse. The residual common conjugation leaves only a multiple of its real part as a linear form. Multilinearity extends this determination on unit inputs to all inputs. Since the action is orthogonal, Haar averaging of the coordinate tensor is projection onto this invariant line. The squared Euclidean norm of \(T_p\) is \(4^3=64\), because every choice of three quaternion basis elements leaves exactly one nonzero fourth coefficient of magnitude one. Thus the moment tensor is \(T_p W_p/64\). The six permutations of the other three distinct links cancel the Taylor factorial. This proves (3).

### 3. Averaged estimates and the plaquette moment

Under the joint law, for any fixed positive integer \(j\) and \(0<u\le1\),
\[
             \mathbb E[|\Theta_{u,E}|^{2j}\mid\omega]\le C_j u^j       \tag{4}
\]
by bounded dimension and unit link norms. Since \(a_{\theta,e}\) is the posterior mean of \(b_e\), comparison with \(\theta_e/4\) gives
\[
         \mathbb E_\theta\|b_e-a_{\theta,e}\|_2^2\le C u^3 .
\]
Here and below vector norms sum the coordinate squares. For the refined estimate compare with the deterministic polynomial obtained from (3) by setting all \(W_p=1\). Then
\[
    \mathbb E_\theta\|b_e-a_{\theta,e}\|_2^2
       \le C\left(u^3\sum_{p\ni e}\mathbb E_\mu(1-W_p)^2+u^4\right).  \tag{5}
\]
Indeed the error is bounded by \(C(r^3\sum_{p\ni e}|1-W_p|+r^4)\) before squaring, and (4) applies conditionally on the true field. We have not assumed a small-price estimate at a fixed tilt.

On the physical trajectory \(\mathbb E_\mu(1-W_p)^2\le C/t^2\) for every face. We recall the argument from YM-R174. With \(n=mV\) four-dimensional sites the moment for one face satisfies
\[
    \mathbb E_\mu e^{t(1-W_p)/2}\le[Z(t/2)/Z(t)]^{4/n}.
\]
Give each elementary four-cell one quarter of each incident face price. Lower the couplings of all four cells at \(p\) to \(t/2\). This fully softens \(p\) and can only lower other prices in the exponent of the action. The cell integral with nonnegative couplings \(t_C\) is bounded above by \(\prod_C Z(t_C)^{1/n}\). Indeed in each time slab the spatial weights on its two ends are the same function, the electric kernel in temporal gauge is a product of positive semidefinite kernels \(e^{a x\cdot y}\) with \(a\ge0\) by the tensor-power expansion, up to positive constants, and integrating the temporal links is a commuting site projection. Conjugation by the shared end weight preserves positivity. Schatten Hölder on the slab product bounds the integral by the geometric mean of the traces repeating each individual slab through the entire period. Repeat this argument in each of the other axes. The pattern repetitions commute because each replaces one cell index by a fixed index. The resulting patterns have constant couplings and give the asserted product.

For \(t\ge1\) an upper bound on \(Z(t/2)\) follows by dropping spatial prices and one temporal layer. Integrating successive spatial fields along the open chain gives at most \((C t^{-3/2})^{3V(m-1)}\) by the radial integral on the three-sphere. For a lower bound on \(Z(t)\), gauge a spanning tree to identity by successive Haar changes. There are \(3n+1\) remaining links. Restrict them to chord distance at most \(t^{-1/2}\) of the identity. Each restriction has probability at least \(c t^{-3/2}\), and each face then has \(t(1-W_p)\le8\) by the triangle inequality. Thus
\[
     \tfrac1n\log[Z(t/2)/Z(t)]\le C+\tfrac{3(3V+1)}{2n}\log t .
\]
This is bounded when \((\log t)/m\) is bounded, as on the physical trajectory. The exponential moment gives the stated second moment. In this refinement constants may depend on an upper bound for \((\log t)/m\).

Summing (5) or the preceding bound over links and integrating in \(u\), (2) and YM-R202 (1) imply the information estimate of (1) here, with its indicated improvement.

### 4. The original posterior heat flow

Fix \(\theta\) and the local group of section 1. The gradient is on the full product of links. For \(r\le1/64\) an orbit Poincaré inequality gives
\[
           \gamma\|k\|_2^2\le\|\nabla k\|_2^2
                     \quad(\mathcal P k=0),\qquad \gamma=1/16.       \tag{6}
\]
Indeed at each fixed field, the product Haar law on the site rotations has Poincaré constant \(1/3\) by the sphere eigenvalues and tensorization. The ratio of the largest to the smallest tilted density is at most \(e^{2\sqrt{72}r}\). Comparing the variance by minimization over constants and comparing the energy gives the same multiplier on the Poincaré constant. For one site the rotation derivative of a test of \(g\omega\) is a sum of at most eight incident-link gradients after isometries. Summing their squared bounds over the sites costs at most \(16\) times the total gradient squared, since a link has at most two endpoints in the group. Integrating the tilted orbit averages gives (6), as \(16e^{2\sqrt{72}/64}/3\le16\).

We need the cross term between invariant and complementary functions. Extend \(\mathcal P\) to averaging covectors by pulling back from \(g\omega\) by the rotation. Denote this average by \(\mathcal P_1\). By the isometries and Jensen its \(L^2(\mu_\theta)\) norm is at most one. Pairing an invariant covector with an arbitrary covector gives the same integral if the latter is averaged. This follows by applying \(\mathcal P\) to the scalar pairing. Direct differentiation of the normalized orbit integral gives
\[
           d\mathcal P f=\mathcal P_1(df)
                        +\mathcal P_1((f-\mathcal P f)dH).
\]
Here \(|dH|\le r\) since each tilt is a linear functional restricted to its unit sphere. For \(h=\mathcal P f,\ k=\mathcal Q f\) this implies
\[
   \|dh\|_2\le\|df\|_2+r\|k\|_2,\qquad
   |\langle dh,dk\rangle|
        =|\langle dh,\mathcal P_1(k\,dH)\rangle|
        \le r\|dh\|_2\|k\|_2 .                                      \tag{7}
\]
In the second formula apply the derivative identity to \(\mathcal P k=0\).

Let \(f=P_v^\theta F\) with \(\|F\|_2\le1\). The projection is fixed throughout this heat evolution. For \(y(v)=\|\mathcal Q f\|_2^2\), (6)–(7) yield
\[
 \tfrac12 y'=-\|dk\|_2^2-\langle dh,dk\rangle
       \le-(\gamma-r^2)y+r\sqrt y\,\|df\|_2
       \le-\tfrac\gamma2 y+\tfrac{r^2}{\gamma}\|df\|_2^2 .
\]
We used \(r^2\le\gamma/4\) and Young's inequality. By heat dissipation \(\int_0^\infty\|df\|_2^2\,dv\le1/2\) and \(\|df\|_2^2\le1/(2v)\) for \(v>0\). Integrate the last differential inequality to \(q\), using the first bound up to \(q/2\) with the exponential factor \(e^{-\gamma q/2}\), and the second bound afterwards. For \(0\le q\le1\) use contractivity. We obtain
\[
       \|\mathcal Q P_q^\theta\|_{2\to2}^2
                \le C\big(e^{-cq}+r^2/(1+q)\big)
                                    \qquad (r\le1/64).               \tag{8}
\]
Smooth approximation justifies an arbitrary \(L^2\) input. Self-adjointness gives the same bound for \(P_q^\theta\mathcal Q\).

Split the centered source into \(b_e-a_{\theta,e}\) and \(\mathcal Q X_e\). Use heat contractivity for the first, (8) for the second on small tilts, and the bound one on its vector norm otherwise. By (4), \(\Pr(r>1/64)\le C u^4\) and \(\mathbb E_\theta r^2\le C u\). The squared sum and integral give precisely the heat bound in (1), with (5) giving the refinement. No estimate of the largest tilt over the whole spatial slice is needed.

### 5. A gauge-invariant replacement at every precision

There is another way to use (2) that avoids propagating a noninvariant source. Now use **all** time-zero site rotations, with identity elsewhere. Write \(gx\) for their action on a spatial slice. Set
\[
 Z_\theta(x)=\int e^{\theta\cdot gx}\,dg,\qquad
 b_\theta(x)=\nabla_\theta\log Z_\theta(x),\qquad
 d\bar\mu_\theta=\frac{Z_\theta(X)\,d\mu}{\mathbb E_\mu Z_\theta(X)}.
\]
The symbol \(Z_\theta(x)\) here denotes an orbit integral. The last measure is the group average of \(\mu_\theta\) under unweighted Haar rotations. The two measures agree on invariant functions, including those of \(Y\). The vector \(b_\theta\) is the conditional expectation of \(X\) given the full orbit under \(\mu_\theta\), invariant as a function of \(x\). In particular
\[
 \mathbb E_{\mu_\theta}[X-a_\theta\mid Y]
              =\mathbb E_{\bar\mu_\theta}[b_\theta-a_\theta\mid Y].
                                                                    \tag{9}
\]
Let \(\bar P_q^\theta\) be the ordinary reversible heat flow for \(\bar\mu_\theta\). Define
\[
      \overline B_U(q)=\int_0^U\mathbb E_\theta
         \|\bar P_q^\theta(b_\theta-a_\theta)\|_{L^2(\bar\mu_\theta)}^2\,du .
\]
For \(0<U\le1\), the right side is bounded by \(CV U^4\), or \(CV(U^4/t^2+U^5)\) under the assumptions of (5) and the price estimate. Indeed the full invariant space is contained in each local invariant space. The posterior norm of its centered projection is no larger than the corresponding local one. The full projection has the same norm under both measures, and the new heat flow is contractive.

For arbitrary finite \(U\) the integrated gradient bound needed for the propagation argument is
\[
           \int_0^U \mathbb E_\theta
             \|d b_\theta\|_{L^2(\bar\mu_\theta)}^2\,du
                                      \le 9VU .                     \tag{10}
\]
The left side sums the squared gradients of all coordinates. To prove this with no volume loss fix the representative \(x\). Draw \(g\) by Haar independently of a standard Brownian motion \(B\), set \(z=gx\), and use \(\Theta_u=u z+B_u\) at all observation times. In the tangent space at \(x\), put
\[
              S_x(\theta)=\nabla_x\log Z_\theta(x),\qquad
              D_g=d_x(gx).
\]
Here \(D_g\) is an isometry of the \(9V\)-dimensional tangent space into the ambient coordinate space and \(D_g^* z=0\). The conditional law of \(g\) given the observation history through \(u\) has density proportional to \(e^{\Theta_u\cdot gx}\), by multiplying the increment likelihoods and using \(|gx|^2=3V\). Therefore
\[
       S_x(\Theta_u)
          =\mathbb E[D_g^*\Theta_u\mid\Theta_{[0,u]}]
          =\mathbb E[D_g^*B_u\mid\Theta_{[0,u]}].
\]
This is a square-integrable martingale, the projection of the martingale \(D_g^*B_u\) onto the observation filtration. It starts at zero. The quadratic variation of \(\Theta\) is identity per unit time, and the Jacobian in \(\theta\) of \(S_x\) is the transpose of \(d_x b_\theta\) by equality of mixed derivatives. Thus the martingale isometry gives
\[
       \int_0^U \mathbb E\|d_x b_{\Theta_u}\|_{\rm F}^2\,du
         =\mathbb E|S_x(\Theta_U)|^2
         \le\mathbb E|D_g^*B_U|^2=9VU .
\]
One may compute quadratic variation directly by the chain rule for the smooth function \(S_x\) of the observation semimartingale. All terms on bounded observation intervals have finite moments by bounded group rotations and Gaussian tails. Finally draw the representative from the original law \(\mu\), retaining its other links. Its conditional law given \(\Theta_u\) is \(\bar\mu_{\Theta_u}\), since the randomized spatial signal has likelihood proportional to \(Z_{\Theta_u}(X)\). The observation marginal is the original one by gauge symmetry. This proves (10).

In the new heat flow the change to the log density depends only on spatial links at zero, although it may involve all of them jointly. Its Hessian blocks never connect two different times. They contribute no error when conjugating by the time weights of YM-R199. The source \(b_\theta-a_\theta\) also has derivatives supported at time zero. Equations (9)–(10) now give **exactly** the sufficient estimate of YM-R202 (6) with \(\overline B_U\) in place of \(B_U\). For \(K_m=2\log Z_m-\log Z_{2m}\) at fixed spatial sides and \(E_U=\min(48\sqrt2\,tV/\sqrt U,12000V(1+t^2)/U)\), the estimate reads
\[
 \sqrt{(K_m-E_U)_+}
   \le\sqrt{\overline B_U(S)}
        +2\sqrt2\sum_{0\le j<J}2^{j/2}e^{-L_j}
                              \sqrt{\overline B_U(s_{j+2})}
        +2\sqrt{9VUS}\,e^{-L_J}.                                     \tag{11}
\]
Indeed the integrated conditional projection in YM-R202 (1) is unchanged, the interval propagation uses the same mixed-time error, and (10) pays for the initial gradients. The information remainder \(E_U\) concerns the original observation law and stays unchanged.

Even the high-precision tail comparison in YM-R202 (4) survives for \(q>0\):
\[
        0\le\overline B_\infty(q)-\overline B_U(q)
                       \le 12000 V(1+t^2+q^{-1})/U .                 \tag{12}
\]
The new flow commutes with the rotations since both metric and density are invariant. To compute a source coordinate's heat norm by duality it suffices to test on an invariant unit vector, by averaging the test. Put \(h=\bar P_q^\theta H\) for such a centered test. Its squared norm and its squared gradient norms on each link are invariant and hence have identical integrals under the two measures. Thus \(\|h\|_{L^2(\mu_\theta)}\le1\), \(\|d_e h\|_{L^2(\mu_\theta)}^2\le1/(2q)\), and the pairing against the centered \(b_\theta\) in the averaged measure is the pairing against the centered \(X\) in the original posterior. The integration by parts and Gaussian tail bound in YM-R202 (5) apply to this test without any change, proving (12). We make no general pointwise comparison of the two heat flows.

### 6. The cubic response and the limits of a second cancellation

For a **fixed** box with spatial periods at least six, fixed \(t\) and fixed \(q\), there are the expansions
\[
 \begin{aligned}
 2I(Y;\Theta_U)
    &=\frac{U^4}{64}\sum_{p\ {\rm spatial\ at\ zero}}
                    \operatorname{Var}_\mu(\mathbb E_\mu[W_p\mid Y])
                          +o(U^4),\\
 \overline B_U(q)
    &=\frac{U^4}{64}\sum_{p\ {\rm spatial\ at\ zero}}
           \|P_q^0(W_p-\mathbb E_\mu W_p)\|_{L^2(\mu)}^2+o(U^4)
                                    \qquad(U\downarrow0).
 \end{aligned}                                                      \tag{13}
\]
The superscript zero is zero tilt at the chosen Wilson coupling. The error terms here are not used for uniform estimates.

Apply the expansion (3) to the full group, where the same connected terms occur through cubic order. Subtracting \(a_\theta\) centers the \(W_p\)'s under \(\bar\mu_\theta\), removing all field-independent terms. As \(\theta\to0\) the density ratio to \(\mu\) tends uniformly to one. Conditional expectations of the bounded plaquettes given \(Y\) therefore converge uniformly up to null sets by the ratio formula. The heat operators on fixed smooth inputs converge in \(L^2(\mu)\) since the conjugated potentials converge uniformly on this fixed compact box. The centered plaquettes thus give the two limiting vectors in (13).

To compute the coefficient, couple \(\Theta_u/\sqrt u=G+\sqrt u\,X\) with the same \(G,X\) as \(u\downarrow0\). Divide the squared integrand by \(u^3\). The Taylor bounds, contraction of conditional expectation or heat in the current measure and the finite Gaussian moments give domination by a fixed-box polynomial in \(|G|\). In the limit the triples of Gaussian variables belonging to two different plaquettes at the same \(e\) are orthogonal, since some complementary edge appears only once. On a single plaquette, squaring and summing over the four coordinates at \(e\) gives the tensor factor \(\|T_p\|^2/64^2=1/64\) by independence and identity covariance on each of the other three links. Each plaquette is counted at four choices of \(e\). Integration of \(u^3\) gives \(U^4/4\). This proves (13).

For the **original** heat flow the orthogonality used in (2) need not persist after positive heat time. Here is a direct check at \(t>0\). Tilt a single component \(\beta\) of \(X_e\) by a scalar \(\varepsilon\), with all other tilts zero. Let \(g\) be the sum of the prices of all six elementary plaquettes incident to \(e\), including the two temporal ones, and let \(L_0\) denote the unperturbed Wilson heat generator at this \(t\), with nonnegative sign. Then
\[
 \left.\partial_\varepsilon
     \langle P_q^\theta(X_e^\alpha-a_{\theta,e}^\alpha),g
                                   \rangle_{\mu_\theta}\right|_{0}
     =-\frac{\delta_{\alpha\beta}}8\, t q^2
                     \|\nabla_e g\|_{L^2(\mu)}^2+O(q^3)
                           \qquad(q\downarrow0).                    \tag{14}
\]
In fact move the heat flow onto \(g\). The derivative of the density cancels the derivative of the mean since \(P_q^0g\) is gauge invariant and the one-link second moment against any invariant function is its expectation times \(I/4\). Differentiating the heat equation introduces \(\nabla X_e^\beta\cdot\nabla\) once, with positive sign in the heat evolution. Variation of constants and self-adjointness give
\[
 \int_0^q\mathbb E_\mu\big[(P_{q-v}^0 X_e^\alpha)
                       (\nabla X_e^\beta\cdot\nabla P_v^0g)\big]\,dv
   =\frac{\delta_{\alpha\beta}}4\int_0^q\mathbb E_\mu\big[
                (P_{q-v}^0 X_e)\cdot\nabla_e P_v^0 g\big]\,dv .
\]
The tensor is scalar by the full left and right site rotations of the link, giving \(SO(4)\), and taking the trace uses the ambient tangent vector at the sphere. These differentiations also follow from the heat equation on smooth functions on the compact product. The leading term \(X_e\cdot\nabla_e P_v^0 g\) vanishes pointwise. But
\[
              L_0 X_e=3 X_e+t\nabla_e g,
\]
as an ambient vector, by the sphere eigenvalue and the Wilson drift. Expanding \(P_{q-v}^0 X_e\) to first order and \(\nabla_e P_v^0 g=\nabla_e g+O(v)\) gives (14). The needed remainders hold in \(L^2\) by smoothness and the heat equation. The gradient norm in (14) is positive because the incident price is nonconstant in \(X_e\) on an open set of other links and the law has full support.

In this single-link tilt the orbit mean of \(X_e\) is a constant in the field, by the transitive site rotations and the absence of any other tilt. Nevertheless the heat-evolved source has a nonzero linear response against an invariant test at small positive \(q\). Thus removing the complementary term in (8) by a second exact orthogonality argument would be invalid. This example does not show that the rate \(U^2/(1+q)\) is sharp at large heat time.

### 7. Window on the physical list

Take \(m=LM\) even, spatial periods \(2m\), and \(t\sim a\log M,\ a>0\). Use the list of YM-R202 section 4 with \(D=m/2,\ S=D^2/t,\ J=\lceil2\log_2(4608\log m)\rceil\), and full cutoff \(U_{\rm max}=(1+t^2)m^4\). Put \(s_j=2^{-j}S,\ r_j=2^{-j/4}D,\ L_j=\min(r_j/16,r_j^2/(768t s_j))\). The smallest test time is \(S/2^{J+1}\), at least \(c_1 m^2/[t(\log m)^2]\). Uniformly at the required times, each of \(B_{U_0}(q)\), \(\overline B_{U_0}(q)\) is \(o(1)\) if
\[
                      0<U_0=o(\sqrt{t}\,m^{-3/4}).                  \tag{15}
\]
Indeed \(V U_0^4/t^2=o(1)\), and \(V U_0^5=O(t^{5/2}m^{-3/4})\to0\). The term \(V U_0 e^{-cq}\) vanishes and \(V U_0^2/(1+q)\lesssim t^2(\log m)^2/\sqrt m\to0\). Without the plaquette refinement the same argument covers \(U_0=o(m^{-3/4})\).

The coefficient sum in YM-R202 (6) or (11) here is bounded uniformly in the list length, since eventually \(L_j=2^{j/2}/768\). Taking square roots in the split of each integral at \(U_0\) shows that the total cost from this window tends to zero in the weighted test as well. Alternatively (1) already gives \(2I(Y;\Theta_{U_0})=o(1)\) without a heat estimate. The part beyond \(U_{\rm max}\) is covered by YM-R202 (4) or (12) here. These conclusions concern absolute information, without division by the spatial volume.

## Not done / not checked

GAP: there is no small bound here for the intermediate precisions from \(U_0\) to \(U_{\rm max}\). In particular a precision of order one lies outside (15). Gauge averaging changes the heat test and preserves its sufficiency. It does not prove relaxation of the gauge-invariant modes. The fixed-box expansion (13) gives no uniform control of its remainder on growing boxes. No physical seed, continuum construction or mass gap is proved.

## Resume here

Investigate the invariant observation source \(b_\theta\) and the heat flow of \(\bar\mu_\theta\) at intermediate precision. The conditional score identity (10) already bounds the integrated gradient term. The missing quantity is the spectral weight of the centered invariant source at the heat times in (11).
