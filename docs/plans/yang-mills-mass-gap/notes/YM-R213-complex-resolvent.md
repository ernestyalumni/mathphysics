# YM-R213 | Complex weights and separated correlations

## Result

The correlation estimate of YM-R198 can be improved by a complex change of weight and the maximum modulus principle. It is possible to integrate a **low spectral weight of the source** in place of a Poincaré constant. The improvement concerns the exponent and costs a fixed prefactor. In the small-gap regime the available exponent for the correlation itself approaches \(\sqrt{2g/(3t)}\), where \(g\) is a scalar relaxation rate and \(t\) the Wilson parameter. The estimate in YM-R198 has half this asymptotic exponent. No bound on a positive spectral gap of the full one-form operator is required.

Here are two conditional applications.

* In the unscaled test of YM-R198 take \(g=c t(\log m)^2/m^2\). The sufficient condition \(c>54\) can be lowered to \(c>27/2\). A uniform coefficient at this scale is a very demanding hypothesis.
* In the screened information test of YM-R209 with a bounded reference cost, use \(m=LM\). The estimate works with \(g=c t(\log L)^2/m^2\), again for \(c>27/2\), uniformly in the mesh along the stated hits. The shift from a logarithm of the lattice size to a logarithm of the **fixed physical multiplier** is already available from YM-R209 (4) with \(c>54\). Here the improved exponent reduces the sufficient constant. The relaxation coefficient in units of \(M^2/t\) can grow as \(L^2/(c\log^2 L)\). The absolute reference bound and the relaxation estimate remain open.

## Labels

**conjectured**. Paper proof. The estimates can use scalar spectral support, a weighted low spectral tail, or one heat time. No measurement or formal replay. These are sufficient conditions attached to finite lattice laws.

## Evidence

### 1. Statement with constants

Use the hypotheses and notation of YM-R198 Section 1 on a finite periodic fundamental \(SU(2)\) Wilson field. Each free link has the unit round metric. Fixed links can be held at arbitrary values. Multiplication of the density by a smooth strictly positive function of links all at the same time is allowed, as are products of such factors. This includes the ordinary and orbit-averaged observation laws at zero, even with spatially nonlocal observations there. Write \(\mu\propto e^{-W}\) times product Haar, \(L_0=d^*d\) on scalars and \(\mathcal H=dd^*+d^*d\) on one-forms, with weighted adjoints. Use complexified spaces with inner product linear in the second argument.

Let centered \(F,G\) in \(L^2(\mu)\) depend on coordinates in two lists separated by time distance at least \(D>0\), using midpoint times for temporal links. Let \(g>0\) be a trial rate and \(E\) the spectral resolution of \(L_0\). For constants \(H>1,\ 0<d_0<d_1<d_2<1\) set
\[
 \begin{split}
 A&=\frac{D}{H}\operatorname{arcosh}
             \left(1+\frac{g(H^2-1)}{3t}\right),\\
 C_0&=1+\frac{1+H^2}{d_0^2}
       +\frac1{d_0(d_2-d_1)}
       +\frac{\sqrt{H^2+1}}{d_0\sqrt{1-H^{-2}}},\\
 C_1&=1+\frac1{H^2-1}+\frac{2}{d_1^2-d_0^2},\\
 R_g(F)^2&=\int_{(0,g)}
         e^{-2A(1-\sqrt{1-\lambda/g})}\,d\|E_\lambda F\|^2 .
 \end{split}                                                       \tag{1}
\]
Then
\[
       |\langle G,F\rangle|\ \le\
    \|G\|\left(C_0 e^{-(1-d_2)A}\|F\|+C_1 R_g(F)\right).              \tag{2}
\]
All unqualified norms here are in \(L^2\). In particular \(R_g(F)=0\) if the spectral measure of \(F\) is supported on \([g,\infty)\). For a general source and \(P_s=e^{-s L_0}\),
\[
 \begin{split}
 R_g(F)&\le\|P_{A/(2g)}F\|,\\
 R_g(F)&\le e^{-A(1-1/(4h))} e^{Ah}\|P_{Ah/g}F\|\qquad(h>0).
 \end{split}                                                       \tag{3}
\]
Indeed \(1-\sqrt{1-q}\ge q/2\) on \([0,1]\), and \(\sqrt{1-q}-h(1-q)\le1/(4h)\) by completing a square. In particular the one-time bound \(\|P_{Ah/g}F\|\le e^{-Ah}\|F\|\) suffices in (2), with \(h\ge1/(4d_2)\) and \(C_0+C_1\) in place of \(C_0\). These times differ from the one used in YM-R209.

All these estimates pass to the \(L^2\) norm of the regression of \(F\) onto the second list, by taking the supremum over \(G\). They also pass to vectors of observations, and to square-integrals over posterior settings with the same parameters, by the triangle inequality in the corresponding direct sum or integral. In particular it suffices to have the one-time heat estimate in that norm. This does not require the bound separately on every component or every posterior.

### 2. An estimate in the slit plane

For centered smooth \(F,G\) and \(w\) off the nonpositive real axis define
\[
       \Psi(w)=\langle G,L_0(L_0+w)^{-1}F\rangle,\qquad
          \sqrt w=|w|^{1/2} e^{i\theta},\quad |\theta|<\pi/2 .
\]
We prove
\[
        |\Psi(w)|\le \sec\theta\,e^{-\kappa D}\|F\|\|G\|,
 \qquad
       3t(\cosh\kappa-1)\le (\operatorname{Re}\sqrt w)^2,\quad
             \kappa\ge0 .                                         \tag{4}
\]
Take the distance from the first list of times, clipped at \(D\), multiplied by \(\kappa\), giving weights \(v_i\) constant on each link factor of the one-forms, as in YM-R198. Put
\[
      a=d(L_0+w)^{-1}F,\qquad y=e^v a,\qquad
      u=e^{i p v} y,\qquad p=\tan\theta .
\]
Thus \((\mathcal H+w)a=dF\). At each fixed finite volume all quantities in this calculation are smooth by elliptic regularity. The multiplier acts on form components and is constant on the field manifold. We use
\[
 \operatorname{Re}\!\left(e^{-i\theta}
           \langle e^{2v} a,\mathcal H a\rangle\right)
   \ge \cos\theta\,\langle u,\mathcal H u\rangle
                    -\sec\theta\,3t(\cosh\kappa-1)\|y\|^2 .          \tag{5}
\]

To check (5), the connection Laplacian and Ricci term preserve the individual cotangent summands of the product. They have the same contribution on the two sides before the error is subtracted. The remaining block term is the Hessian \(W_{ij}\). For an ordered pair put \(x=v_i-v_j\). Taking the real part by pairing the two orders, the coefficient of \(\langle y_i,W_{ij}y_j\rangle\) is
\[
    \tfrac12(e^{x-i\theta}+e^{-x+i\theta})
           =\cos\theta\,(\cosh x-i p\sinh x)
\]
on the left, compared with \(\cos\theta\,e^{-ip x}\) on the right. For \(x\ge0\) the difference inside the parentheses satisfies
\[
 \cosh x-i p\sinh x-e^{-ipx}
    =(1+p^2)\int_0^x\sinh(x-r)e^{-ipr}\,dr .
\]
Both sides have zero value and derivative at zero and solve \(f''-f=(1+p^2)e^{-ipx}\). For \(x<0\) use conjugation. Its modulus is bounded by \((1+p^2)(\cosh x-1)\). Thus the coefficient error is bounded by \(\sec\theta(\cosh x-1)\). The symmetric matrix of block norms times \(\cosh(v_i-v_j)-1\) has row bound \(3t(\cosh\kappa-1)\). A spatial row has at most two time-one and four time-half contributions and a temporal row at most twelve time-half contributions, each block norm per occurrence at most \(t\). Use \(\cosh(\kappa/2)-1\le(\cosh\kappa-1)/4\). Same-time terms vanish. The inequality \(2ab\le a^2+b^2\) now proves (5).

The \(w\) term after rotation contributes \(|w|\cos\theta\|y\|^2\), enough to absorb the loss in (5). On the support of \(dF\), the weight is zero, so \(\langle e^{2v}a,dF\rangle=\langle u,dF\rangle=\langle d^*u,F\rangle\). Consequently
\[
  \cos\theta\,\|d^*u\|^2\le
          \cos\theta\,\langle u,\mathcal H u\rangle
                       \le\|d^*u\|\,\|F\| .
\]
Here the **whole** Hodge form is needed because \(u\) need not be exact. On the support of \(dG\), the multiplier equals \(e^{(1+ip)\kappa D}\). Hence
\[
       |\Psi(w)|=|\langle dG,a\rangle|
              = e^{-\kappa D}|\langle G,d^*u\rangle|.
\]
This proves (4), including the case \(\|d^*u\|=0\). Smooth approximation in the two lists proves (4) for \(L^2\) data since \(L_0(L_0+w)^{-1}\) is bounded at fixed such \(w\).

### 3. Continuing to zero with a controlled low spectrum

We give the argument for \(\|F\|=\|G\|=1\), the zero cases being trivial. Let \(d\tau(q)\) be the complex cross spectral measure \(\langle G,dE_\lambda F\rangle\) pushed forward by \(q=\lambda/g\). It has no mass at zero by connectedness and centering, and
\[
      \int |f(q)|\,d|\tau|(q)\le\|f(L_0/g)F\|
\]
for bounded Borel \(f\), by Cauchy–Schwarz for spectral projections. In particular its total variation is at most one. For \(w=g(z^2-1)\) in the domain of (4) we have
\[
      \Psi(w)=\int_{(0,\infty)}
                      \frac{q}{z^2+q-1}\,d\tau(q).
\]
At \(z=1\) use the value \(\langle G,F\rangle\).

Consider the circular segment
\[
                    \operatorname{Re} z\ge d_0,\qquad |z|\le H .
\]
On it define
\[
 \begin{split}
 B(z)={}& e^{Az}\int_{[1,\infty)}
               \frac{q}{z^2+q-1}\,d\tau(q)\\
 &+\int_{(0,1)}
       \frac{q(e^{Az}-e^{Aa})}{(z-a)(z+a)}\,d\tau(q),
                       \qquad a=a(q)=\sqrt{1-q}.                    \tag{6}
 \end{split}
\]
This removes the possible pole at each \(a\) before applying the maximum principle. Indeed the divided difference, with the continuous value at the possible pole, is
\[
            \frac{e^{Az}-e^{Aa}}{z-a}
                   = A\int_0^1 e^{A(a+v(z-a))}\,dv .
\] The remaining denominator \(z+a\) has real part at least \(d_0\). In the first term, \(|z^2+q-1|\ge d_0^2\) by factoring at the two imaginary roots, so the ratio is bounded by \(1+(1+H^2)/d_0^2\). These estimates, also valid locally with slightly enlarged constants, give analyticity on the open right half-plane and continuity on the closed segment.

Write \(N_A=\int_{(0,1)}e^{Aa}\,d|\tau|\le e^A R_g(F)\). On the vertical boundary, the first term in (6) costs at most \((1+(1+H^2)/d_0^2)e^{A d_0}\). For \(a\le d_1\) the low integrand costs at most
\[
     A e^{A d_1}/d_0\le e^{A d_2}/(d_0(d_2-d_1)).
\]
For \(a>d_1\), \(|z-a||z+a|\ge d_1^2-d_0^2\), so this part costs at most \(2N_A/(d_1^2-d_0^2)\).

On the circular boundary write \(x=\operatorname{Re} z\). Since \(x\ge d_0>0\), the imaginary part of \(w\) is nonzero when \(z\) is nonreal. The only real point on this arc is \(H>1\), where \(w>0\). For the square root with positive real part use \((\operatorname{Re}\sqrt\zeta)^2=(|\zeta|+\operatorname{Re}\zeta)/2\) and \(|z^2-1|^2=(H^2+1)^2-4x^2\). Thus
\[
 \begin{aligned}
 (\operatorname{Re}\sqrt{z^2-1})^2
   &=x^2\left(1-\frac{2}{H^2+1+|z^2-1|}\right)
     \ \ge\ (1-H^{-2})x^2,\\
 \sec\theta&\le\frac{\sqrt{H^2+1}}{d_0\sqrt{1-H^{-2}}}.
 \end{aligned}
\]
The identity follows by squaring \(|z^2-1|\), and the inequality uses \(|z^2-1|\ge H^2-1\). The function \(v\mapsto\operatorname{arcosh}(1+v^2)=2\operatorname{arsinh}(v/\sqrt2)\) is increasing and concave on \(v\ge0\) and vanishes at zero. Thus (4) permits
\[
        D\kappa=D\operatorname{arcosh}\left(1+
           \frac{(\operatorname{Re}\sqrt w)^2}{3t}\right)
                  \ \ge\ A x .
\]
On this arc we can write (6) as \(e^{Az}\Psi(w)\) minus the integral of \(q e^{Aa}/(z^2-a^2)\) over \(q<1\). The first part costs at most the displayed secant bound by (4) since the multiplier \(e^{A x}\) is canceled by \(e^{-\kappa D}\). The integral costs at most \(N_A/(H^2-1)\).

The maximum modulus principle at \(z=1\) now gives
\[
       |B(1)|\le C_0 e^{A d_2}+(C_1-1)N_A .
\]
Since \(1-a^2=q\), the subtracted part at 1 has modulus at most \(N_A\). Divide by \(e^A\) to obtain (2). In particular no assumption on the scalar spectral law near the trial rate was made. It is important to subtract the poles **after** the exponential multiplier is introduced. Simply projecting \(F\) to the high spectrum would lose its spatial support.

### 4. Rate, scale and sharpness check

At fixed \(H,d_0,d_1,d_2\), when \(g/t\to0\) we have
\[
       \frac{(1-d_2)A}{D\sqrt{2g/(3t)}}
                      \ \longrightarrow\ (1-d_2)\sqrt{1-H^{-2}} .
                                                                    \tag{7}
\]
Thus any relative loss is possible by choosing the constants **before** taking the limit. All prefactors in (2) then stay fixed. At fixed nonzero \(g/t\) this statement does not assert the exact exponent \(\operatorname{arcosh}(1+g/(3t))\).

For an abstract check, the real Gaussian chain with precision \(gI+u\Delta\), \(u>0\), has scalar gradient gap \(g\) by the Hermite expansion, and its row bound is \(2u(\cosh\kappa-1)\). Use \(2u\) in place of \(3t\) throughout. The form calculation applies first on polynomials, preserved by the resolvent and the scalar generator, then by density. The linear two-site correlation at distance \(j\) on a ring of length \(n\) is
\[
      \frac{e^{-\omega j}+e^{-\omega(n-j)}}{1+e^{-\omega n}},
      \qquad \cosh\omega=1+\frac{g}{2u}.
\]
Indeed this function, equal to one at zero, satisfies the homogeneous covariance recurrence away from zero, and uniqueness follows by strict positivity of the Dirichlet restriction. Take \(n\to\infty\) first at fixed \(j\), then \(j\to\infty\) to see that the rate \(\omega\) cannot be exceeded for that row hypothesis and gap. With \(2u=3t\) this verifies the limiting coefficient in (7) for the abstract row bound. It is not an optimality result for the Wilson law.

For a separate consequence on Wilson tori, assume at one fixed spatial size and coupling that the scalar invariant gap is at least \(g\) on an unbounded sequence of time periods. The invariant subspace is preserved by the heat flow. In particular the spectral condition in (2) holds for every centered invariant slice observable. Taking the stationary limit at fixed distance \(D\) and then \(D\)-th roots as in YM-R198 Section 4 gives, for each positive excited projected transfer ratio \(\lambda_j/\lambda_0\),
\[
   -\log(\lambda_j/\lambda_0)\ \ge\
       \sup_{H>1}\frac1H
              \operatorname{arcosh}\left(1+\frac{g(H^2-1)}{3t}\right).
                                                                    \tag{8}
\]
For the stationary limit, normalize the excited eigenfunction in slice Haar and divide by the normalized positive ground function. The quotient is bounded at fixed size, and has mean zero and variance one under the ground marginal. Use centered and variance-normalized versions under the actual finite periodic law before taking its limit. Under the limiting stationary law its correlation is precisely \((\lambda_j/\lambda_0)^D\). The \(D\)-independent prefactor disappears before sending \(d_2\) to zero. At small \(g/t\) the limiting coefficient improves the one in YM-R193 (3), since the earlier rate \(\operatorname{arcosh}(1+\pi g/(6\sqrt3\,t))\) has squared leading coefficient \(\pi/(3\sqrt3)<2/3\). The arguments can be used separately at other parameter values. A bound on the largest excited transfer ratio alone omits the number of excited states.

### 5. Information estimates

For the link-by-link bound of YM-R198, use the hypotheses of its Section 2 including the charges on bad prefixes. At good prefixes suppose the free scalar gap is at least \(g\). One may instead impose the last heat estimate following (3) on the centered conditional one-link density as a function of the free field, separately for almost every tested spin value. Write
\[
         \alpha=\min(1,(C_0+C_1)^2 e^{-2(1-d_2)A}).
\]
The centered one-link conditional density is a function only of links sharing a plaquette with the specified link. These times are within one unit of that link, so \(D=m/2-w-1\) in the notation of YM-R198 suffices. The squared regression coefficient in YM-R198 (5) is at most \(\alpha\). The same integration over the spin gives
\[
     K_m\le 2N(H_t-1)\alpha+2\log H_t\sum_i p_i^{\rm bad}.           \tag{9}
\]
For \(t\sim a\log m,\ a>0,\ N=O(m^3),\ D=m/2-O(1)\) and \(g=c t(\log m)^2/m^2\),
\[
      \frac{2(1-d_2)A}{\log m}\to
                (1-d_2)\sqrt{1-H^{-2}}\,\sqrt{2c/3}.
\]
For \(c>27/2\) choose the constants so this exceeds three. Then the first term of (9) tends to zero since \(H_t=O((1+t)^{3/2})\). For instance the second term at most \(1/40\) gives \(K_m<1/20\) eventually. A uniform full-field gap of that size would force vanishing separated correlations at any fixed positive fraction of \(m\). The one-time formulation does not require such a uniform assertion.

For YM-R209 take a reference \(r=bM\) and \(m=LM\) even, positive integer multipliers with \(L>2b\). Here \(D=m/2-r\). At the same bare parameter use \(K_{bM}\le B<\infty\) and \(\Lambda(E)\le1/40\) in the notation of that note. The exceptional budget includes any tails of the observation window. For \(t\sim a\log M,\ a>0\), the window \(1/m\le u\le (1+t^2)m^4\) gives a vanishing outside charge by YM-R209 (6). On good observations use a scalar gap on the invariant space of at least
\[
                  g=c\,t(\log L)^2/m^2,\qquad c>27/2 .
\]
Use full gauge invariance with the averaged tilt and invariance off time zero with the ordinary tilt. Alternatively write \(f_\theta(C)\) for the centered vector regression on the two screening slices and \(d\pi=du\,p_u(d\theta)\). It suffices to have, on the good set \(E^c\),
\[
  \int_{E^c}\|P_{Ah/g}^{\nu_\theta} f_\theta\|^2\,d\pi
        \le e^{-2Ah}\int_{E^c}\|f_\theta\|^2\,d\pi,\qquad
                           h\ge1/(4d_2).                            \tag{10}
\]
This weaker assumption is enough because (2)–(3) apply in the integrated norm. By the same conditional independence and entropy identity as in YM-R209 (2)–(4),
\[
       K_m\le4\alpha(2L/b-1)^3 B +(1-\alpha)\Lambda(E).
\]
The rate computation now gives, first as \(M\to\infty\) for fixed \(L\),
\[
      \frac{2(1-d_2)A}{\log L}\to
           (1-2b/L)(1-d_2)\sqrt{1-H^{-2}}\,\sqrt{2c/3}.
\]
Choose the constants independent of the multiplier so the limit on the right as \(L\to\infty\) is strictly greater than three. If for arbitrarily large fixed \(L\) and every mesh threshold there is a larger \(M\) satisfying the hypotheses simultaneously with common \(B,b,c\), then a **single** such \(L\) gives arbitrarily fine hits with \(K_m<1/20<\log(53/50)\). This uses the order of the two limits and allows no positive-density conclusion.

One can also use the low spectral integral directly. For example let \(T=\Lambda(E^c)\) and \(R^2=\int_{E^c}R_g(f_\theta)^2d\pi\), summing the squared spectral norms over all coordinates. Then
\[
       K_m\le (C_0 e^{-(1-d_2)A}\sqrt T+C_1 R)^2+\Lambda(E).         \tag{11}
\]
In particular, since \(T\le4(2L/b-1)^3 B\), a bounded reference and \(\lim_{L\to\infty}\limsup_{M\to\infty\text{ along hits}} R=0\) on the eligible multipliers suffice with the same \(c>27/2\), good sets and absolute exceptional allowance. This test charges the information that actually has low energy, including its spectral weight. No bound on the largest heat relaxation time of an unrelated observable follows from it.

## Not done / not checked

GAP: no estimate giving (10), the low spectral cost in (11), the physical partly pinned bound in (9), or the absolute reference bound has been established here. Neither the continuum construction nor a mass gap follows without further input.

## Resume here

Study the low spectral measure of the screened regressions directly. An estimate on their integrated spectral weight could hold even when an unrelated slow mode defeats a full Poincaré test. For the mathematical constant at nonzero \(g/t\), examine weights adapted to the discrete propagation geometry.
