# YM-R400 | Thermal entropy and a likelihood quantile on the same ring

## Result

Use a symmetric positive semidefinite transfer \(T\) with a continuous strictly positive kernel on a compact metric space of spatial slices with full-support probability \(\sigma\). This includes the projected fundamental \(SU(2)\) Wilson transfer at fixed spatial periods and positive bare coupling. Define
\[
       A=T/\|T\|,\qquad
       S_j={\rm Tr}\,A^j,\qquad z_j=\log S_j,\qquad
       \nu_j(i)=\alpha_i^j/S_j\qquad(j\ge2),
\]
where \(\alpha_i\) are the nonzero eigenvalues of \(A\), with multiplicities. In particular \(\alpha_0=1\). Write \(H(\nu_j)\) for the entropy in nats of these **spectral** weights. In a ring of period \(m\), let \(X,Y,Z\) be the slices at \(0,a,-a\), respectively, and put
\[
 \begin{gathered}
    I_a=I_m(X:Y),\qquad
    L_a=\mathbb E_m\log A^a(X,Y),\qquad
    L_{m-a}=\mathbb E_m\log A^{m-a}(Y,X),\\
    \ell_a(x,y)=\frac{dP_a^{(m)}}{d(\rho_m\otimes\rho_m)}(x,y),
 \end{gathered}
\]
where \(P_a^{(m)}\) is the joint law of \(X,Y\) and \(\rho_m\) their common marginal. These are Euclidean separations on one and the same ring. The claim for every integer \(1\le a<m/2\), including odd \(m\), is
\[
 \boxed{\begin{aligned}
 m\log(S_m/S_{m+1})&\le H(\nu_m)-z_m\\
  &\le\frac{m}{m-2a}(L_a-L_{m-a}-J_a)\\
  &\le\frac{m}{m-2a}(I_a-z_m-J_a) .
 \end{aligned}}                                                      \tag{1}
\]
The correction \(J_a\ge0\) of Section 3 is an expectation on the same three slices. It is positive unless \(T\) has rank one, and one can drop it throughout for a simpler bound. In particular \(m=d a\) gives the coefficient \(d/(d-2)\) for every even \(d\ge4\).

A second test needs only a **single upper quantile** of the lag likelihood. For \(m=2r,\ 0<\xi<1\), take the bounded spectral cost of YM-R396,
\[
         D_\xi=\sum_i\nu_m(i)\min(1,\xi/\alpha_i^r).
\]
Write \(d_a=(m-2a)/r\). Take \(0<b<1,\ 0<\tau<1,\ K>0\) and set \(v=\xi^{d_a}\tau^{-(d_a-1)_+}\). Then
\[
 \boxed{\qquad
      D_\xi\le \tau\mathbf1_{\{d_a>1\}}+
        \frac{\Pr_m\{\ell_a(X,Y)>K\}}{1-b}
                    +\frac{\sqrt{vK}}{2\sqrt{b(1-b)S_m}} .
       \qquad}                                                       \tag{2}
\]
Using \(S_m\ge1\) removes it from the right side. The choice \(a=m/4\), when integral, has \(d_a=1,\ v=\xi\) and pays no \(\tau\). The probability in (2) is under the actual pair law. The product of the two marginals would give a different test.

These estimates supply the thermal input to YM-R396 via joint laws of slices at the terminal period only. The stochastic heat input there is separate. Section 6 gives a sufficient finite test with explicit tolerances. Section 7 separates the hypotheses on strictly positive finite transfers.

## Labels

**conjectured**. Paper argument. The transfer notation and the comparison of the two lag laws follow YM-R296 (8) and YM-R391 (4). We prove a comparison to the divergence between spectral weights using a signed linear map with two exact moment properties. The finite heat application assumes the propagation criterion YM-R396. No measurements, formal replay or physical mass-gap assertion.

## Evidence

### 1. A single linear map at all admissible periods

Fix a lag \(a\ge1\). For every integer \(j\ge2a\) the ring law gives the density
\[
      p_j(x,y)=A^a(x,y)A^{j-a}(y,x)/S_j
\]
of \(P_a^{(j)}\) against \(\sigma^2=\sigma\otimes\sigma\), with marginal \(d\rho_j/d\sigma=A^j(x,x)/S_j\). All powers here have continuous positive kernels and the second power is trace class by the Hilbert–Schmidt property. Splitting a trace into two positive integer lengths gives the normalization. In the Wilson case the density and marginal are constant along site orbits separately at each end, so quotienting observations by the site gauge group preserves their likelihoods and information. This retains every spatial center sector.

Use orthonormal real eigenfunctions \(u_i\) of \(A\) for its positive eigenvalues. For a bounded measurable real test \(f\) define a Hilbert–Schmidt operator \(F\) and a sequence \(\mathcal T f\) by
\[
        F(x,y)=A^a(x,y) f(x,y),\qquad
        (\mathcal T f)_i=\alpha_i^{-a}\langle u_i,F u_i\rangle .
\]
Then \(\mathcal T1=1\) and
\[
 \begin{aligned}
       \mathbb E_{\nu_j}\mathcal T f
           &= \mathbb E_{P_a^{(j)}} f ,\\
       \mathbb E_{\nu_j}(\mathcal T f)^2
           &\le \mathbb E_{P_a^{(j)}} f^2-\mathcal V_j(f),
       \qquad
       \mathcal V_j(f)=\tfrac12\mathbb E_j
                    [f(X_0,X_a)-f(X_0,X_{-a})]^2 .
 \end{aligned}                                                       \tag{3}
\]
These identities require no positivity of the map \(\mathcal T\) itself. For example, eigenfunctions changing sign can give signed contributions in the definition of \(\mathcal T f\).

For the first line take the trace of \(F A^{j-a}\), divided by \(S_j\). For the second use
\[
 \sum_i\alpha_i^{j-2a}|\langle u_i,F u_i\rangle|^2
     \le \sum_i\alpha_i^{j-2a}\|F u_i\|^2
     \le {\rm Tr}(F^*F A^{j-2a}).
\]
At \(j=2a\) the last factor is the identity including the null space. In this case the trace is \(\int f^2 A^{a}(x,y)^2d\sigma^2\), and \(\mathcal V_j=0\) since both observed slices coincide. For \(j>2a\) the trace divided by \(S_j\) is exactly
\[
      \mathbb E_j f(X_0,X_a)f(X_0,X_{-a}).
\]
Indeed the three-slice density is \(A^a(x,y) A^a(x,z) A^{j-2a}(y,z)/S_j\), and either of its two indicated pair marginals has density \(p_j\). Expanding the square gives (3). Cauchy or the second line gives integrability of \(\mathcal T f\) for every such period.

### 2. Comparing relative entropies of two periods

Let \(P,Q\) denote the lag laws for two admissible periods, with spectral laws \(\nu,\pi\) in that order. Each period uses the same spatial space, transfer and lag. For \(s>0\) put
\[
     \mathcal D_s(P,Q)=\int\frac{(p-q)^2}{p+s q}
        =\max_f\left\{2\int f\,d(P-Q)-\int f^2d(P+sQ)\right\}
\]
in common reference densities \(p,q\). Use sums for discrete probabilities. The identity follows by completing the square, and the maximizing \(f_s=(p-q)/(p+s q)\) is bounded. Write \(\mathcal V_P,\mathcal V_Q\) for the two losses in (3). Testing the spectral expression with \(\mathcal T f_s\), which is square-integrable under both laws, gives
\[
       \mathcal D_s(\nu,\pi)\ge\mathcal D_s(P,Q)+
                          \mathcal V_P(f_s)+s\mathcal V_Q(f_s).
                                                                    \tag{4}
\]
The same argument works for probability mixtures of the periods with their matching mixtures of the losses, by linearity in (3).

For \(h>0\),
\[
        h\log h-h+1=(h-1)^2\int_0^\infty
                               \frac{s\,ds}{(h+s)(1+s)^2}.
\]
This follows by subtracting \(h-1=(h-1)\int_0^\infty(1+s)^{-2}ds\) from \(h\log h\) expressed by integrating \(h[(1+s)^{-1}-(h+s)^{-1}]\). Integrating (4) with weight \(s/(1+s)^2\) therefore gives
\[
  D(\nu\Vert\pi)\ge D(P\Vert Q)+
       \int_0^\infty\frac{s}{(1+s)^2}
          \left[\mathcal V_P(f_s)+s\mathcal V_Q(f_s)\right]ds .     \tag{5}
\]
The exchange of integrals uses nonnegativity. This is a divergence comparison for the specified laws. It does not assert a stochastic channel on individual eigenstates.

### 3. The entropy bound and its strict correction

Specialize (5) to periods \(m>2a\) and \(2a\). By the direct ratios of the two densities and of the two spectral weights,
\[
 \begin{aligned}
   D(P_a^{(m)}\Vert P_a^{(2a)})
      &=z_{2a}-z_m-(L_a-L_{m-a}),\\
   D(\nu_m\Vert\nu_{2a})
      &=z_{2a}-z_m-\frac{m-2a}{m}\big(H(\nu_m)-z_m\big).
 \end{aligned}                                                       \tag{6}
\]
Indeed \(H(\nu_m)-z_m=\sum_i\nu_m(i)(-m\log\alpha_i)\). This is finite since \(m\ge3\) and \(\sum_i\alpha_i^2<\infty\). Jensen on \(S_{m+1}/S_m=\sum_i\nu_m(i)\alpha_i\) gives the first inequality of (1).

In (5) the loss at \(2a\) vanishes and the loss at \(m\) integrates to
\[
 \begin{gathered}
      R(x,y)=\frac{A^a(x,y)}{A^{m-a}(x,y)},\qquad
      W=\log\frac{R(X,Y)}{R(X,Z)},\\
      J_a=\frac12\mathbb E_m\!\left[ W\coth(W/2)-2\right],
                                                                    \tag{7}
 \end{gathered}
\]
where the bracket is zero at \(W=0\). To verify this, let \(u,v\) be the values of \(p_m/p_{2a}\) on \((X,Y),(X,Z)\), respectively. The squared difference of \(f_s\) at the two arguments is
\((1+s)^2(u-v)^2/[(u+s)^2(v+s)^2]\). For \(u\ne v\),
\[
    \int_0^\infty\frac{s(u-v)^2}{(u+s)^2(v+s)^2}\,ds
       =\frac{u+v}{u-v}\log(u/v)-2 .
\]
For instance the integrand decomposes as
\[
   \frac{u+v}{u-v}\left(\frac1{v+s}-\frac1{u+s}\right)
               -\frac{u}{(u+s)^2}-\frac{v}{(v+s)^2}.
\] The expression equals \(W\coth(W/2)-2\) because \(\log(u/v)=-W\). Both the transfer norm and the partition functions cancel in \(W\). The integral representation gives nonnegativity, strict for unequal arguments. If its expectation vanishes, full support and continuity imply \(R(x,y)=R(x,z)\) for all triples. By symmetry this makes \(R\) constant, so \(A^{m-a}\) is proportional to \(A^a\). Applying this identity to the top eigenfunction and then every other nonzero eigenfunction gives \(\alpha_i^{m-2a}=1\). The positive top eigenfunction is simple by the Rayleigh principle and strict kernel positivity, hence only rank one is possible.

For the fundamental Wilson transfer at \(t>0\) and spatial sides at least three, at least two independent invariant functions have a strictly positive quadratic form on their span. To see this, use the constant and the real trace of one spatial plaquette as two independent polynomials \(p\) of the quaternion coordinates, and multiply their span by the inverse of the positive magnetic half weight. The gauge projection fixes these functions. In the quadratic form the surviving kernel is a positive constant times \(e^{t x\cdot y}\). Its power series gives a sum of positive coefficients times squared monomial moments of \(p\) against spatial Haar, by uniform convergence on the compact space at fixed volume. If they all vanish then \(\int p^2d\sigma=0\). Thus the rank-one exception is absent in this case.

Equations (5)–(7) give the middle inequality of (1). For the last one let \(L_m=\mathbb E_m\log A^m(X,X)\). Then the pair likelihood gives
\[
    I_a=z_m+L_a+L_{m-a}-2L_m,\qquad L_{m-a}-L_m\ge0 .
\]
For the sign take a positive eigenfunction \(\phi\) of \(A\) at one. It can be taken continuous and strictly positive by the integral equation. In the mean divergence of the conditional \(Y\) law given \(X\) from the probability kernel \(A^a(x,y)\phi(y)/\phi(x)\) against \(\sigma\), the two expectations of \(\log\phi\) cancel, leaving \(L_{m-a}-L_m\). This proves (1).

In particular if \(a+b=m/2\) with positive integral \(a,b\), multiplying the two slope bounds by \((m-2a)/m,(m-2b)/m\) and adding gives
\[
       H(\nu_m)+z_m\le I_a+I_b-J_a-J_b .
\]
The arguments use only nonnegative integer powers of \(A\), including when \(m\) is odd in (1).

### 4. A bounded spectral price by a quadratic minimum

Now take \(m=2r\). As a first application of (1), put \(B=\log(1/\xi)\). The function \(\min(1,\xi e^w)\) for \(w\ge0\) is bounded above by \(\xi+(1-\xi)w/B\), by the secant on \([0,B]\) and the constant bound beyond. At \(w=-r\log\alpha_i\) this gives
\[
         D_\xi\le \xi+(1-\xi)\frac{H(\nu_m)-z_m}{2B} .               \tag{8}
\]
Under failure \(K_m=2z_m-z_{2m}\ge1/20\), one has \(z_m\ge1/40\). In (8) one may therefore use the upper bound \(m(I_a-1/40-J_a)/(m-2a)\) on the entropy excess in a proof by contradiction.

For a comparison requiring no entropy moment at all, let \(h_b(y)=y/[b+(1-b)y]\), \(y>0,\ 0<b<1\). Then
\[
 \min(1,y)\le h_b(y)
         =\min_{f\in\mathbb R}
              \left\{\frac{(1-f)^2}{1-b}+\frac{y f^2}{b}\right\},
       \qquad f_{\rm min}=\frac{b}{b+(1-b)y}.
\]
Apply this with spectral ratio
\(y_i=v\alpha_i^{2a-m}=(vS_{2a}/S_m)\nu_{2a}(i)/\nu_m(i)\).
The corresponding ratio of pair densities is
\((v S_{2a}/S_m)p_{2a}/p_m=vR\).
For any bounded test \(f\) on pairs, use \(\mathcal T f\) as the trial sequence. Equation (3) applied to \(1-f\) at \(m\) and \(f\) at \(2a\) gives
\[
 \begin{aligned}
    \mathbb E_{\nu_m}h_b(y_i)
       &\le\mathbb E_m\left[\frac{(1-f(X,Y))^2}{1-b}
                      +\frac{vR(X,Y) f(X,Y)^2}{b}\right]
                  -\frac{\mathcal V_m(f)}{1-b}\\
       &=\mathbb E_m h_b(vR(X,Y))-\frac{\mathcal V_m(f)}{1-b}
                \quad\text{for}\quad
                f=\frac{b}{b+(1-b)vR}.
 \end{aligned}                                                       \tag{9}
\]
No sign assumption is needed on the trial sequence in the unconstrained quadratic minimum.

With \(x=\xi/\alpha_i^r\) and the \(v\) in (2), one has \(y_i=\tau^{-(d_a-1)_+}x^{d_a}\). If \(d_a\le1\), then \(\min(1,x)\le\min(1,y_i)\). When \(d_a>1\) this still holds for \(x\ge\tau\), and for \(x<\tau\) one can pay \(\tau\). Consequently
\[
       D_\xi\le \tau\mathbf1_{\{d_a>1\}}+
              \mathbb E_m h_b(vR(X,Y))-\frac{\mathcal V_m(f)}{1-b}
                                                                    \tag{10}
\]
with the \(f\) from (9). Keeping just the first two terms gives a monotone test in \(R\). The transfer norm in \(R=\|T\|^{m-2a}T^a/T^{m-a}\) can then be bounded from above by any \(({\rm Tr}\,T^j)^{1/j}\), \(j\ge2\). For (2) it can be eliminated directly.

### 5. From the bounded price to the upper tail of a likelihood

Write \(D_m(x)=A^m(x,x)\). Since
\(\ell_a(x,y)=S_m A^a(x,y) A^{m-a}(y,x)/(D_m(x)D_m(y))\), direct cancellation gives
\[
    \mathbb E_m\sqrt{\frac{R(X,Y)}{\ell_a(X,Y)}}
       =\frac{\langle\sqrt{D_m},A^a\sqrt{D_m}\rangle_{L^2(\sigma)}}{S_m^{3/2}}
       \le \frac1{\sqrt{S_m}} .                                     \tag{11}
\]
The bound uses \(\int D_m\,d\sigma=S_m\) and the operator norm. One has
\[
      h_b(y)\le \frac1{1-b},\qquad
      h_b(y)\le\frac{\sqrt y}{2\sqrt{b(1-b)}} ,
\]
the latter by the arithmetic-geometric mean inequality in the denominator. In (10) use the first bound on \(\{\ell_a>K\}\) and the second on the complementary event, where \(\sqrt{vR}\le\sqrt{vK}\sqrt{R/\ell_a}\). This proves (2) by (11).

The same calculation allows any event \(G\) of pairs on which one controls \(\ell_a\) from above. The omitted cost is its true complementary probability divided by \(1-b\). Knowing only the likelihood after replacing either slice by a coarser observation would not establish the required upper tail. The estimate concerns the full spatial orbit at each end.

### 6. A single-period application with finite tolerances

For the application use the ordinary \(SU(2)\) Wilson geometry and heat of YM-R396 with spatial periods \(2m\), coupling \(t>0\), probability Haar and unit round link metrics. Put
\[
 p_*=1-e^{-1/40},\qquad c_*=\tfrac23(1-p_*)^2,\qquad
 b_*=\sqrt{p_*(2-p_*)(1-p_*)}.
\]
Suppose that \(K\ge1\) is such that \(\Pr_m\{\ell_a>K\}\le\eta<p_*\). Choose
\[
  h=p_*-\eta,\quad b=h/(4p_*),\quad \tau=h/4,\qquad
  \xi=\left(\frac{b(1-b)h^2\,\tau^{(d_a-1)_+}}{4K}\right)^{1/d_a}.
\]
Then \(0<\xi<1\), \(\eta/(1-b)=p_*-3h/[4(1-b)]\le p_*-3h/4\), and the square-root term in (2) is at most \(h/4\). Consequently \(D_\xi\le p_*-h/4\).

Let \(\mathcal L\) be the full Wilson equilibrium heat generator on all original links, with energy \(\mathbb E_m|df|^2\). Let \(J\) lift functions of the spatial orbit at time zero to the field, and \(\mathcal P_s\) be the pair law of that same observation before and after a stationary heat step of duration \(s\). Use
\[
 \begin{gathered}
    w=\log(4/(c_*\xi)),\qquad
    \Lambda_w=3t(\cosh(2w/r)-1),\qquad s_w=w/\Lambda_w,\\
    \chi_s^2=\int\left(\frac{d\mathcal P_s}{d\rho_m^2}-1\right)^2d\rho_m^2,
    \qquad N_2(\Lambda)={\rm Tr}\left[\left(J^*{\bf1}_{(0,\Lambda]}(\mathcal L)J\right)^2\right],
 \end{gathered}
\]
where \(\rho_m^2\) here denotes the product of the two orbit marginals. By YM-R396 (1) and \(b_*/c_*<1/2\), either estimate
\[
       \chi_s^2<(h/2)^2\quad (0<s\le s_w),\qquad
          N_2(\Lambda)<(h/2)^2\quad(\Lambda\ge\Lambda_w)                \tag{12}
\]
at a single eligible parameter suffices for \(K_m<1/20\). By YM-R396 (2) the ordinary information alternative, with \(u=c_*h/4\), is
\[
   D(\mathcal P_s\Vert\rho_m^2)
       <\xi^2[(1+u/\xi)\log(1+u/\xi)-u/\xi],\qquad 0<s\le s_w .
\]
This uses only the terminal-period lag price and stochastic observation. There is no reconstruction of a heat law on a shorter period.

For example, take \(m=LM\) even, \(t\asymp\log M\), \(\eta<p_*\) fixed, and \(a/m\) tending to a fixed fraction in \((0,1/2)\) in the fine limit. A uniform bound \(K=K(L)\) on the required quantile gives
\(w=(\log K(L)+O_\eta(1))/d_a+O(1)\).
At fixed \(L\) the band and time scales are \(\Lambda_w\sim24tw^2/m^2\), \(s_w\sim m^2/(24tw)\). Thus if \(\log K(L)=o(L^2)\), any fixed positive multiple of \(M^2/t\) is eligible for the first test of (12) at large \(L\) and sufficiently fine meshes. If \(\log K(L)=o(L)\), any fixed positive multiple of \(t/M^2\) is eligible for the second test. These are conditions for availability of the tests. The smallness requirements remain in force on the very same meshes.

YM-R391 uses a difference of two mutual informations together with the one-slice ensemble cost, and YM-R392 schedules such costs on a range of times. The present quantile tolerates arbitrarily large likelihoods on a small set of true pair mass. Its input from YM-R396 is a different condition on the heat. The difference of informations and the single likelihood quantile cannot generally replace one another, as the following controls illustrate.

### 7. Finite positive controls

These are transfer tests only. Take \(m=n\to\infty\) through even integers and \(a/m\to\theta\in(0,1/2)\), writing \(\theta_n=a/m\).

**A sharp slope and a small difference of informations.** On \(n\) uniform states let \(\Pi\) average globally and
\[
       A=\Pi+\alpha(I-\Pi),\qquad \alpha^m=c/n
\]
for a fixed constant \(c>0\) and \(n>c\). All kernels are strictly positive and all eigenvalues positive. Put \(p=c/(1+c)\) and \(p_n=(n-1)c/(n+(n-1)c)\). Then
\[
 H(\nu_m)-z_m=p_n\log(n/c),\qquad
                   K_m\longrightarrow 2\log(1+c).
\]
At lag \(a\), put \(u=(c/n)^{\theta_n}\), \(v=(c/n)^{1-\theta_n}\). The density of \(A^a\) relative to uniform is \(1+u(n\mathbf1_{\{x=y\}}-1)\). Thus the probability \(q_a\) of a coincident pair is
\[
          q_a=\frac{(1+(n-1)u)(1+(n-1)v)}{n S_m}=p_n+O(u+v+1/n).
\]
The lag likelihood is \(n q_a\) on coincidences and \(n(1-q_a)/(n-1)\) elsewhere. Consequently
\[
        I_a=q_a\log n-h_2(q_a)+O(1/n),\qquad
        h_2(q)=-q\log q-(1-q)\log(1-q).
\]
The same formula holds at \(r\), with \(u=v=\sqrt{c/n}\). Thus \(I_a-I_r\to0\), even though \(H(\nu_m)-z_m\to\infty\). On coincidences \(\log R=(1-2\theta_n)\log(n/c)+O(u+v)\), since \(1/(nu)=v/c,\ 1/(nv)=u/c\). Elsewhere it is \(O(u+v)\). Hence
\[
            \frac m{m-2a}(L_a-L_{m-a})
                          =p_n\log(n/c)+o(1).
\]
This saturates the coefficient of the middle inequality in (1) up to an additive \(o(1)\), even before the correction. If \(p>p_*\), any fixed finite threshold \(K\) has upper tail at least \(p-o(1)\), despite vanishing information difference.

**Small upper tail and divergent information difference.** First use a direct sum of two blocks. The first is a single uniform sign transfer with kernel \(1+\gamma xy\) for \(x,y=\pm1\), \(\gamma=e^{-1/m^2}\). Its eigenvalues are \(1,\gamma\). The second is the product of \(n\) uniform sign transfers with one-coordinate kernel \(1+\alpha xy\), \(\alpha^m=1/n\), multiplied by the scalar \(s=(\log n)^{-1/(2m)}\). Use orthonormal coordinates for the direct sum, equivalently use finite symmetric matrices on the disjoint state sets with counting measure. Changing to a probability reference by unitary conjugation leaves the laws unchanged.

The two period-\(m\) traces are \(1+\gamma^m\to2\) and
\[
           s^m(1+1/n)^n\sim e/\sqrt{\log n}.
\]
The period-\(2m\) traces tend to two and zero, respectively, so \(K_m\to\log 2\). At period \(m\) the second block has probability \(\varepsilon_n\sim e/(2\sqrt{\log n})\). Under the thermal weights its count of nonconstant sign factors, given the second block, has binomial law with parameters \(n,1/(n+1)\). Writing this count as \(B\), the spectral cost \(V=-m\log\alpha_i\) there is \(B\log n+\frac12\log\log n\). In the first block it is at most \(1/m\). Thus \(\mathbb E V=H(\nu_m)-z_m\sim(e/2)\sqrt{\log n}\) while \(\mathbb E V^2=O((\log n)^2)\). The next-period slope also diverges since
\[
        \mathbb E V-\mathbb E V^2/(2m)
          \le -m\log\mathbb E e^{-V/m}\le\mathbb E V ,
\]
by \(1-e^{-x}\ge x-x^2/2\) for \(x\ge0\), \(-\log y\ge1-y\) and Jensen.

Conditional on a block, the slice marginals are uniform. In the first block the lag likelihood relative to those conditional marginals is at most two, so the total likelihood there is at most \(2/(1-\varepsilon_n)<3\) eventually. Hence \(\Pr_m\{\ell_a>3\}\le\varepsilon_n\). For each of the \(n\) signs in the second block the conditional pair correlation is
\[
      \rho_a=\frac{n^{-\theta_n}+n^{-(1-\theta_n)}}{1+1/n}.
\]
Indeed the two kernel powers multiply pointwise and their normalized product is \(1+\rho_a xy\). The information of one such pair is
\[
        \tfrac12[(1+\rho_a)\log(1+\rho_a)
                        +(1-\rho_a)\log(1-\rho_a)]
                   =\rho_a^2/2+O(\rho_a^4).
\]
The signs are independent in this block. Their total lag information is asymptotic to \(n^{1-2\theta_n}/2\), and their opposite information tends to two. The information of the full pair is the entropy of the common block plus the average information within blocks, by the chain rule. The block entropy cancels between lags, the first-block difference is bounded, and
\(\varepsilon_n n^{1-2\theta_n}\to\infty\). Thus \(I_a-I_r\to\infty\).

To restore strict kernel positivity, add a positive multiple of the projection onto the global constant vector in the finite counting space, and divide by the new operator norm. At each fixed \(n\) every single-state marginal before the perturbation is positive. Pair probabilities, likelihoods, finite entropies, spectral weights and the normalized trace comparisons vary continuously with the multiple. Pair entries initially zero pose no entropy problem by continuity of \(x\log x\) at zero. Choose a sufficiently small positive multiple so all displayed absolute scalar errors in the traces, entropies, information differences and slope are below \(1/n\), the first-block likelihood stays below three and the probability outside a first-block pair increases by at most \(1/n\). There are only finitely many integer lags, so these choices can be made simultaneously. All eigenvalues stay positive, and all entries are now strictly positive. The claimed limits persist. This example separates the quantile test from an untrimmed slope or information condition. It need not defeat an already localized forward slope test.

**A small spectral price with expensive lag likelihoods.** For the converse distinction take only a product of \(n\) sign kernels as above, now with \(d=\alpha^m=1/(n\log^2 n)\). Then \(H(\nu_m)-z_m=n d\log(1/d)/(1+d)\to0\), so \(D_\xi\to\xi\) for fixed \(0<\xi<1\) by (8) and the trivial lower bound. Yet \(\rho_a=(d^{\theta_n}+d^{1-\theta_n})/(1+d)\to0\) and \(n\rho_a^2\to\infty\). Under the lag law the log likelihood is a sum of independent \(\log(1+\rho_a xy)\). Its mean is asymptotic to \(n\rho_a^2/2\), and its variance is \(O(n\rho_a^2)\) by the bound on the individual logarithms for small \(\rho_a\). Chebyshev shows \(\Pr_m\{\ell_a>K\}\to1\) for every fixed \(K\). Thus the bounded spectral price can remain small when a fixed sub-opposite lag quantile becomes expensive.

## Not done / not checked

GAP: Neither the required quantile nor the absolute stochastic heat bound in (12) has been proved for the physical family. Marginalizing or approximating a likelihood can hide its upper tail. The finite controls use positive transfers without any asserted Wilson heat realization. No continuum construction, uniqueness or physical mass-gap conclusion follows here.

## Resume here

Check the power \(j-2a\) and the null-space convention in (3), then the integral for the correction (7) and the direction of the minimum in (9). For a physical application an upper bound on a single high quantile of the full lag likelihood would suffice on the same ring as an absolute heat test.
