# YM-SEED71qvzp. A two-slice diffusion upper bound for the weighted excited count

## Result

Use the fundamental SU(2) Wilson transfer \(T=D\Pi\) of SEED71qvzq §1 on the periodic spatial cube of side \(2m\), with \(N=(2m)^3,\ \beta>0\). Work in the physical sector, or in its part even under an order-two translation \(R^m\). Write \(\mathcal G\) for the group of all site gauges, including the translation in the latter test. Write
\[
            \lambda=\|T\|,\quad u_i=\lambda_i(T)/\lambda,\qquad
            S_m^{\mathcal G}=\sum_{i>1}u_i^m .
\]
Count all positive eigenvalues in the chosen sector with multiplicity. Take any smooth strictly positive \(\mathcal G\)-invariant trial vacuum v. No normalization is needed. Let
\[
 d(x)=\frac{Tv(x)}{v(x)},\qquad
 L=\frac{\sup_x d(x)}{\ell}\quad(0<\ell\le\lambda),\qquad
 d\rho(x,y)=\frac{v(x)D(x,y)v(y)}{\langle v,Tv\rangle}\,dx\,dy .
\]
The two spatial layers use the **aligned** electric action \(\beta|x-y|^2/2\). Gauge transformations in \(\mathcal G\) act on the pair simultaneously. For \(0<\gamma<1\) let \(H_{\rho,\gamma}\) be the nonnegative elliptic operator on the pair with probability \(\rho\) and form
\[
 {\cal E}_{\rho,\gamma}(f)=
   \int[(1-\gamma)|\nabla_x f+\nabla_y f|^2+
                         \gamma|\nabla_x f-\nabla_y f|^2]\,d\rho .
\]
Both gradients here are arrays of derivatives along \(\mathrm i x_e,\mathrm i y_e\) for the same orthonormal imaginary basis i on each corresponding link. Use the positive heat trace
\(F_{\rho,\gamma}(s)=\operatorname{Tr}_{\mathcal G}e^{-sH_{\rho,\gamma}}\), with the constant included.

For \(\gamma_*=\min(\gamma,1-\gamma)\) I obtain
\[
 \boxed{\quad S_m^{\mathcal G}\le L^m
    \left[(1-e^{-2m\gamma_*})^{-12N}
       F_{\rho,\gamma}\left(\frac{m}{2\beta}\right)-1\right].\quad} \tag{1}
\]
The reference can be the actual Perron vector with \(L=1\). On \(m\ge\beta\to\infty\) another choice from short cylinders gives \(L^m=1+o(1)\) with no Perron-function input. Taking \(\gamma_*\ge3\log m/m\) costs \(1+O(m^{-3})\) in the oscillator factor. Thus in the sector even under the half translation a sufficient asymptotic test is
\[
                  \limsup F_{\rho,\gamma}
                 \left(\frac{m}{2\beta}\right)\le1.0164 .   \tag{2}
\]
Indeed then \(S_m\le2S_m^{\mathcal G}\) by SEED71qvzn (2), so \(\limsup K_m\le 2\log(1.0328)<.0648\). SEED71qvzo (7) applies at a fixed enlargement. The full physical sector without the translation can instead use \(1.0328\) in (2).

This is an upper estimate of a **heat trace** at large diffusion time. There is no rank multiplier or discarded-state error in (1). The estimate is conditional on the size of the pair heat trace for smallness. No such physical-size upper bound is assumed or verified.

## Labels

**Conjectured** pending independent review. **Source-claims** for the Wilson transfer and short-operator approximation, the translation-sector bound and the later thermal implication. A parallel paper calculation supplied the continuous Gaussian interpolation and the static pair lift. The PI and two author-side readers verified the joint gauge projection, Gaussian coefficient, supersolution residual and rotated-frame formula. The resolvent trial and its accuracy are checked below.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED71qvzq-lower-count SEED71qvzl-short-cylinder SEED71qvzn-diagonal-sectors SEED71qvzo-mixed-transverse-entropy R428c-thermal-order
do
    git show 281a04c98:"$N/YM-$f.md" | grep -n '^#'
done
~~~

### 1. Normalization and the Gaussian bridge

Use the smooth kernel \(D(x,y)=a(x)e^{-\beta|x-y|^2/2}a(y)\), where a is the magnetic half weight, and write \(p=12N\) for the ambient dimension. The stationary Markov operator of the pair is
\[
                  P_v f(x)=\frac{D(vf)(x)}{d(x)v(x)} .
\]
Its marginal \(\pi_v\) has density \(d v^2/\langle v,Tv\rangle\). On the invariant sector this operator is unitarily equivalent to \(d^{-1/2} T d^{-1/2}\), and has positive eigenvalues \(1=\xi_1>\xi_2\ge\cdots\). Positivity and simplicity follow from strict kernel positivity and the Gaussian factorization. Congruence and min–max give \(u_i\le L\xi_i\) individually. For example the generalized Rayleigh quotient for the normalized transfer has denominator \(\langle f,df\rangle\le\sup d\,\|f\|^2\). We will apply this comparison only to the excited terms.

Let \(b(x)=a(x)v(x)\) in this section. Write \(\phi_s\) for the centered Euclidean Gaussian density with covariance \(sI\). For \(0<t<1\) define
\[
       h_t(z;f)=\int \phi_{t/\beta}(z-x)b(x)f(x)\,dx,\qquad
       h_t(z)=h_t(z;1),\qquad W_t f=h_t(z;f)/h_t(z).
\]
Use probability Haar on the slice. On ambient space use the probability measure \(\nu_t\) proportional to \(h_t h_{1-t}\,dz\). Its normalizer is independent of t by convolution. Sample \((X,Y)\sim\rho\) and an independent standard Gaussian G. Then
\[
             Z_t=(1-t)X+tY+\sqrt{t(1-t)/\beta}\,G
\]
has law \(\nu_t\), \(W_t f=E[f(X)\mid Z_t]\), and the two endpoints are conditionally independent given \(Z_t\). These assertions follow by factoring the joint density into the two Gaussian steps. At \(t=1/2\) the two conditional laws agree. Thus
\[
        \langle W_{1/2}f,W_{1/2}g\rangle_{\nu_{1/2}}
                       =\langle f,P_v g\rangle_{\pi_v} .           \tag{3}
\]

For any finite list of bounded real continuous slice functions, its Gram matrix \(\Gamma_t\) under \(W_t\) satisfies
\[
   (\Gamma'_t)_{ij}=-\beta^{-1}\int
              \nabla W_t f_i\cdot\nabla W_t f_j\,d\nu_t.           \tag{4}
\]
Indeed \(2\beta\,\partial_t W_t f=\Delta W_t f+2\nabla\log h_t\cdot\nabla W_t f\), and
\(2\beta\,\partial_t(h_t h_{1-t})=\operatorname{div}(h_t h_{1-t}\nabla\log(h_t/h_{1-t}))\).
After integration by parts the drifts cancel. The derivatives of the log Gaussian convolutions have at most polynomial growth on compact time subintervals by bounded endpoints, and the measures have Gaussian tails there. All integrations and derivatives are justified by these bounds. The Gram at \(t\downarrow0\) converges to the original one in \(\pi_v\), since predicting each bounded continuous \(f_i(X)\) by a bounded continuous extension evaluated at \(Z_t\) has vanishing mean square error.

### 2. Ordered energies

Take the first k orthonormal eigenfunctions of \(P_v\) in the chosen sector. They are smooth by the kernel and their positive eigenvalues. In view of (3)–(4), \(\Gamma_t\) is positive definite through time \(1/2\). Write \(\mu_i(t)\) for the ordered nonnegative eigenvalues beginning at zero of the form \(\int|\nabla f|^2\,d\nu_t\) in the same invariant class on the ambient space. Here \(\mathcal G\) acts by orthogonal linear maps on the ambient coordinates. For fixed t this form has compact resolvent. For example conjugating by the square root of the density adds the potential
\(\frac14|\nabla\log\nu_t|^2+\frac12\Delta\log\nu_t\) to the ordinary negative Laplacian. The log gradient is \(-\beta z/[t(1-t)]+O_t(1)\) and its derivative is bounded at fixed cutoff, by differentiation of the endpoint convolutions. This gives quadratic confinement. Eigenvalues are measurable, also by min–max on a countable smooth form core averaged over the compact group.

At each time, orthonormalize the columns \(W_t f_i\) using \(\Gamma_t^{-1/2}\). Equation (4) and the variational principle for sums of eigenvalues give
\[
           -\partial_t\log\det\Gamma_t
             \ge\beta^{-1}\sum_{i\le k}\mu_i(t).
\]
Integrate from zero to \(1/2\) using the endpoint limits of the Gram and \(\nu_t=\nu_{1-t}\). For every k this yields
\[
             \sum_{i\le k}(-\log\xi_i)
                    \ \ge\ \frac1{2\beta}\int_0^1
                                      \sum_{i\le k}\mu_i(t)\,dt .  \tag{5}
\]
Arguments on closed subintervals followed by monotone convergence suffice. No regularity at t equal to zero is required. This ordered-energy argument uses the actual interpolation for the selected v and has no small magnetic-action hypothesis.

### 3. Lifting all times to the same compact pair

For each t lift a scalar function f to \(f(Z_t)\) on \(\rho\) times standard Gaussian. This is an isometry preserving simultaneous invariance. The paired gradients come from tangent arrays at x and y, with multipliers \(1-t,t\). Each array has norm at most \(|\nabla f(Z_t)|\) before its multiplier by orthonormality within each link. On expanding the paired form, the cross term carries the additional coefficient \(1-2\gamma\). Hence the lift costs at most
\[
   [(1-t)^2+t^2+2|1-2\gamma|t(1-t)]|\nabla f(Z_t)|^2
                 =[1-4\gamma_*t(1-t)]|\nabla f(Z_t)|^2 .
\]
Its squared Gaussian derivative is \(t(1-t)|\nabla f(Z_t)|^2/\beta\). Therefore the ordered eigenvalues \(\eta_i\) of
\[
          H_{\rho,\gamma}+4\beta\gamma_*\,{\cal N}_G                \tag{6}
\]
on the **jointly invariant** product are at most \(\mu_i(t)\) for every t, by min–max. Here \({\cal N}_G\) is the nonnegative Gaussian number operator of form \(\int|\nabla_G f|^2\,d\gamma_{\rm Gauss}\). The lift and form comparison extend by closure from smooth test functions. The two terms in (6) act on separate factors.

By (5) the increasing energy list \(-\log\xi_i\) dominates \(\eta_i/(2\beta)\) in every initial sum. Both begin with the single zero, which can be removed. For clarity, sum \((z-E_i)_+\) over excited levels of either list. This sum is the supremum over k of kz minus the first k excited energies, including \(k=0\). Integrating the resulting inequality against \(m^2 e^{-mz}\,dz\) on \(z\ge0\) proves
\[
       \sum_{i>1}\xi_i^m\le
              \operatorname{Tr}_{\mathcal G}
                 \exp[-m(H_{\rho,\gamma}
                         +4\beta\gamma_* {\cal N}_G)/(2\beta)]-1 .   \tag{7}
\]
Without (6) the same argument also gives the bound by the sum of
\(\exp[-(m/(2\beta))\int_0^1\mu_i(t)\,dt]\) over \(i>1\).

One cannot identify the invariant sector of a tensor product with the product of the invariant sectors. Instead let \(s=m/(2\beta)\) and \(R(g)\) be the pullback action on the compact pair. Its shifted trace
\(\operatorname{Tr} R(g)e^{-sH_{\rho,\gamma}}\) is **nonnegative** for every group element. Indeed the operator is a smooth weighted elliptic diffusion with positive heat kernel, and this trace integrates that kernel between \(z\) and \(g^{-1}z\). Ellipticity follows by using \(0<\gamma<1\). Invariance follows because a site gauge rotates both left tangent arrays at their common tail by the same orthogonal transformation. Translations permute the links simultaneously. For each Gaussian degree j the absolute character is at most its dimension \({p+j-1\choose j}\) by the Hermite basis. Average the product of the shifted traces over g, bound the Gaussian character by its dimension, and sum with weights \(e^{-2m\gamma_* j}\). This bounds the trace in (7) by
\((1-e^{-2m\gamma_*})^{-p} F_{\rho,\gamma}(s)\). The series converges absolutely. Applying \(u_i\le L\xi_i\) to the excited sum proves (1).

Using the moving spectrum in (5) directly avoids introducing an auxiliary Gaussian trace. The particular static lift above makes its correction \(O(m^{-3})\) at the indicated choice of \(\gamma_*\).

### 4. A positive supersolution from the short matrix

For the exact Perron vector take \(\ell=\lambda\) and obtain \(L=1\). Here is a second option without unknown spectral data. Restore the integer b and the approximation A of SEED71qvzl §§1–2, with
\[
         0\preceq A\preceq T^b,\qquad
         \operatorname{Tr}(T^b-A)\le\lambda^b\epsilon,\qquad
         \epsilon=\beta^{-200N}.
\]
Let \(\rho_1=\|A\|\), read from the finite Gram matrices, and define
\[
 \sigma=\beta^{-180N},\quad a_*=(1+\sigma)\rho_1,\quad
 \Lambda=a_*^{1/b},\qquad \ell=\rho_1^{1/b}.
\]
We have \((1-\epsilon)\lambda^b\le\rho_1\le\lambda^b<a_*\) at sufficiently large \(\beta\). On the raw slice set
\[
 R=(I-A/a_*)^{-1}1,\quad u=1+T^b R/a_*,\qquad
 v_0=\sum_{j=0}^{b-1}\Lambda^{-j}T^j u .
\]
One should not assume that the finite-rank inverse or its columns preserve pointwise positivity. Instead,
\[
   (I-T^b/a_*)u=1-(T^b/a_*)((T^b-A)/a_*)R .
\]
By \(\|R\|_2\le 2/\sigma\), \(\|T^b\|_{2\to\infty}\le\lambda^{b-1}\) from \(T(x,y)\le1\), and \(\lambda\ge\beta^{-12N}\) from SEED71qvzl (5), the last subtracted term has supremum norm at most
\(2\epsilon/(\sigma\lambda)=o(1)\). The resolvent of the **exact** positive kernel at \(a_*>\lambda^b\) is positive by its convergent power series. Thus \(u\ge1/2\) everywhere, and
\[
       v_0>0,\qquad (1-T/\Lambda)v_0=(1-T^b/a_*)u\ge1/2.
\]
All terms are smooth, and the inequalities first obtained in second norm extend by continuity. Average \(v_0\) over \(\mathcal G\) to get v, retaining \(Tv\le\Lambda v\). Therefore \(1\le L^m\le (1+\sigma)^{m/b}=1+o(1)\) even if m grows very fast relative to \(\beta\), since \(N=(2m)^3\).

Indeed \(R-1\) belongs to the column span of \(T^b(\cdot,x_i)\) in SEED71qvzl (6) and its coefficients are obtained by a linear solve on that span, using the b and \(2b\) Gram matrices and their constant pairings. Applying \(T^b\) and then at most \(b-1\) further steps uses only cylinder lengths at most \(3b-1\). The group average of the resulting terms needs at most the extra half translate since the columns are already gauge invariant. This specifies the coefficient function of a finite-dimensional diffusion using exact short-cylinder data. Finding the selected columns, evaluating these data and bounding the heat trace of that diffusion can still be expensive.

### 5. Soft-mode calibration and a local form identity

For a scalar Gaussian example take a stationary pair with variance \(w\), correlation \(0<r<1\), and the same cross precision \(\beta=r/[w(1-r^2)]\). On the line with no gauge group its Markov eigenvalues on Hermite polynomials are \(r^j,\ j\ge0\), by the Gaussian generating function. The common and relative coordinates \((x+y)/\sqrt2,(x-y)/\sqrt2\) have variances \(w(1+r),w(1-r)\) and form coefficients \(2(1-\gamma),2\gamma\). Thus at heat time \(m/(2\beta)\) the two oscillator exponents are
\[
                 m(1-\gamma)\frac{1-r}r,\qquad
                 m\gamma\frac{1+r}r .
\]
At \(r=\exp(-E/m)\) with fixed positive E and \(\gamma=3\log m/m\), the first tends to E and the second is at least \(6\log m\). The auxiliary oscillator in (1) is equally suppressed. For any fixed finite product of these soft modes the upper and actual trace limits coincide. This calculation tests the coefficient of the kinetic term. It does not compare the nonlinear Wilson law to Gaussian modes.

Here is a more flexible form of (1). Replace \((1-2\gamma)I\) in the cross term by any smooth equivariant matrix \(J(x,y)\) of operator norm at most \(1-2\gamma_*\). In components the form integrand is
\[
     |\nabla_x f|^2+|\nabla_y f|^2+
                           2\langle\nabla_x f,J(x,y)\nabla_y f\rangle .
\]
The same proof gives (1) for this new heat trace, since the lift used just the cross norm. In particular one can prescribe a relative rotation of the two frames before measuring derivatives. Equivariance means precisely that the two arrays and this bilinear pairing transform together under \(\mathcal G\).

For a linkwise choice, setting \(u=y x^{-1}\) link by link gives a simple separation. In the coordinates \(x,u\), write \(a_e\) for the derivative array along a left change of x alone at fixed u and \(b_e\) along a left change of u alone. A left change of the original x sends \(u\mapsto u\exp(-t\mathrm i)\). Its original derivative array is \(a_e-\operatorname{Ad}_{u_e}^{-1} b_e\). The original y derivative array is \(b_e\). Hence using \(J_e=(1-2\gamma)\operatorname{Ad}_{u_e}^{-1}\) yields the exact form integrand
\[
         \sum_e\left[
             (1-\gamma)|a_e|^2+
                      4\gamma|b_e-\tfrac12\operatorname{Ad}_{u_e}a_e|^2
                 \right] .                                        \tag{8}
\]
Indeed completing the square gives (8), and u transforms by conjugation at the common tail. This choice aligns the relative increments of the two raw slices. Neither term of (8) by itself controls all derivatives. The conditional density of u given x is proportional to
\[
          \exp\left[-\beta\sum_e(1-\operatorname{Re}u_e)\right]
                                   a(ux)v(ux)
\]
against product Haar. The magnetic weight and trial must be retained when estimating the relative modes.

## Not done

**GAP.** The remaining estimate in (2) concerns all excited modes of the indicated weighted heat operator, with the true pair normalization. Its dimension grows with the spatial volume. Neither the lift, the example, nor the short-cylinder supersolution proves its smallness. A continuum conclusion would still require passing the thermal test at bounded physical size on the prescribed returns and verifying the source and reconstruction hypotheses.
