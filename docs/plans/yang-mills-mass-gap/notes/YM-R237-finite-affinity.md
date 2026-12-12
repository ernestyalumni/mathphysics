# YM-R237 | Finite reference and branch experiments without the ground function

## Result

There is a finite-volume version of the sufficient tests of YM-R223. It uses a positive trial function \(\phi\) on the slice, finite transfer powers and no stationary limit. A particular choice \(\phi=\sqrt{\mu_r}\), the square root of the one-slice density on the ring of period \(2r\), works in both fair-label experiments without an extra correction. Other choices can require a correction on the branch. We give an explicit failure if it is omitted.

The threshold implication is valid for **any** positive trial function of unit \(L^2\) norm. One can take \(\phi=1\) and use the raw transfer rows divided by their Haar integrals, testing returns against an open \(h\)-step law. This changes both the sets and the return law from YM-R223. It gives the same conditional contraction of the true trace. Entire exceptional anchors can be charged by their probability on the ring of period \(2r+h\). With the numerical parameters of YM-R223 (11), even an additional exceptional probability \(1/1024\) leaves a limiting error below \(1/50\) in the log trace. For the ring trial, a symmetric version removes the clipping hypothesis. With a reference bound at a shorter width, only a finite number of return tests with **absolute**, anchor-averaged tolerances is needed at each stride. This number and the tolerances can be held fixed in the mesh limit at a fixed physical multiplier. They can deteriorate rapidly as the multiplier increases. For the Haar trial, a Wilson estimate proves that the bounded-error contraction test below cannot succeed in that regime. The return estimates for the ring trial remain open.

## Labels

**conjectured**. Paper argument using ordinary positive transfer kernels, square-root affinity and the indicator estimates of YM-R223. A finite formula in this note is an identity or a sufficient test on finite integrals. It carries no assertion of efficient sampling, uniform control of the integrands or a physical mass gap. No measurements or formal replay.

## Evidence

### 1. Trial reference laws

Let \(T\) be a real symmetric positive semidefinite transfer with continuous strictly positive kernel on a compact metric slice space with a full-support reference probability \(dx\). This includes the projected fundamental Wilson transfer with slice Haar as in YM-R194 Section 1 and YM-R215 Section 1. Fix the spatial torus and coupling throughout a comparison. Write \(T^k(x,y)\) for a kernel of an operator power, \(\lambda_0\) for the top eigenvalue, \(Z_k={\rm Tr}\,T^k\) and \(S_k=Z_k/\lambda_0^k\) for \(k\ge2\). These traces exist by the Hilbert–Schmidt property, and \(S_k\ge1\) is nonincreasing. Use integers \(r,h\ge1\), and set
\[
                 z=\log S_{2r},\qquad z'=\log S_{2r+h}.
\]
The exponents at the two ends of the stride refer to the same transfer.

Take \(\phi>0\) almost everywhere with \(\int\phi^2 dx=1\). This is the square root of a trial probability density. Define
\[
 \begin{split}
  c_j&=\langle\phi,T^j\phi\rangle,\qquad
  u=T^r\phi,\qquad \nu(dy)=\phi(y)^2dy,\qquad
                   \xi(dx)=u(x)^2dx/c_{2r},\\
  g_x(y)&=\frac{T^r(x,y)}{u(x)\phi(y)},\qquad
   M_x=\int g_x^2\,d\nu=\frac{T^{2r}(x,x)}{u(x)^2},\\
  X&=\frac{Z_{2r}}{c_{2r}}=\int M_x\,\xi(dx),\qquad
             X'=\frac{Z_{2r+h}}{c_{2r}c_h}.
 \end{split}                                                       \tag{1}
\]
Here \(u\) is continuous and bounded away from zero for this fixed input, and \(\int g_x\,d\nu=1\). All statements involving \(g_x\) ignore null sets. The operator norm gives \(c_j\le\lambda_0^j\). Consequently
\[
           X\ge S_{2r},\qquad
           \frac{X'}{X}=\frac{Z_{2r+h}}{Z_{2r}c_h}
                      \ge\frac{S_{2r+h}}{S_{2r}} .
                                                                    \tag{2}
\]
In particular a bound \(X'\le e^a X^\theta\) with \(0<\theta<1\) implies \(z'\le\theta z+a\), since \(z'\le z+\log(X'/X)\) and \(z\le\log X\). More precisely, writing \(\rho_j=\log(\lambda_0^j/c_j)\ge0\), the same hypothesis gives
\[
                 z'+(1-\theta)\rho_{2r}+\rho_h\le\theta z+a .
\]
This step avoids iterating trial quantities. The trial function can be chosen afresh at the next stride.

Use the ring pair \(C_r(dx,dy)=T^r(x,y)^2dx\,dy/Z_{2r}\), with pointwise square. Its two marginals have common density \(\mu_r(y)=T^{2r}(y,y)/Z_{2r}\). Relative to \(\xi\otimes\nu\) its density is \(g_x(y)^2/X\). Thus its affinity with this product is \(X^{-1/2}\), so the order-\(1/2\) Rényi divergence is \(\log X\). This product maximizes affinity over the first factor given the second factor \(\nu\). Indeed for any probability density \(f^2\), \(f\ge0\), the affinity is
\[
        \frac{\langle f,T^r\phi\rangle}{\sqrt{Z_{2r}}}
                  \le\sqrt{\frac{c_{2r}}{Z_{2r}}}
\]
by Cauchy–Schwarz, with equality at \(f=u/\sqrt{c_{2r}}\). One can also use the **same** trial law \(\nu\) at both ends, obtaining the affinity \(c_r/\sqrt{Z_{2r}}\). Both choices therefore give an upper estimate on \(z\) from the full divergence. Coarsening requires the overlap-weighted reconstruction charge of YM-R223 (4) for whichever product is used.

### 2. A finite branch and its correction

Define a symmetric pair probability and a quadratic form by
\[
 B_h(dy,dv)=\frac{\phi(y)T^h(y,v)\phi(v)}{c_h}\,dy\,dv,\qquad
          \|f\|_{B_h}^2=\int f(y)f(v)\,B_h(dy,dv).
\]
The marginal is \(\beta_h(dy)=\phi(y)(T^h\phi)(y)dy/c_h\), generally different from \(\nu\). For \(f\in L^2(\nu)\) the form is \(\langle\phi f,T^h(\phi f)\rangle/c_h\). Thus it defines a continuous seminorm by spectral positivity. It satisfies \(\|1\|_{B_h}=1\) and is monotone on nonnegative functions by pointwise kernel positivity. Cauchy–Schwarz in the two marginal variables gives the separate estimate \(\|f\|_{B_h}^2\le\int f^2d\beta_h\) when the right side is finite. We will not assume contraction from \(L^2(\nu)\).

The trial factors cancel in the cross product of the two normalized rows. For any measurable set \(E\) of anchors,
\[
 \begin{split}
   \int_E\|g_x\|_{B_h}^2\,\xi(dx)
    &=\frac{1}{c_{2r}c_h}\int_E T^{2r+h}(x,x)\,dx\\
    &=X'\,\mathbb P_{2r+h}(E),\qquad
 \mathbb P_j(dx)=\frac{T^j(x,x)}{Z_j}\,dx .
 \end{split}                                                       \tag{3}
\]
In particular the full integral is \(X'\). The probability is exactly the one-slice marginal on the longer ring.

For a fair-label branch let
\[
         d_\phi=\int\mu_r(y)\frac{(T^h\phi)(y)}{\phi(y)}\,dy .
\]
This part assumes \(d_\phi<\infty\), automatic for positive continuous \(\phi\) on the compact space. With reference \(\xi(dx)B_h(dy,dv)\), use densities
\[
      \frac{g_x(y)^2}{X\,d_\phi/c_h},
                    \qquad \frac{g_x(v)^2}{X\,d_\phi/c_h}
\]
for labels \(L,R\). The normalization follows by integrating first over \(x\) and then against \(\beta_h\). Explicitly the first law has density
\[
 \frac{T^r(x,y)^2}{Z_{2r}}\,
            \frac{T^h(y,v)\phi(v)}{d_\phi\,\phi(y)}
\]
against the three reference factors. This is a global reweighting. Conditional on \(y\) the final transition uses the separate denominator \((T^h\phi)(y)\). Treating the first two coordinates as an unchanged ring pair and then running this conditional transition would implement a different law in general.

By (3) and symmetry the branch affinity is
\[
       H=\mathcal A(L,R)=\frac{X'}{X\,d_\phi/c_h}
                         =\frac{Z_{2r+h}}{Z_{2r}d_\phi}.
\]
Hence any observed affinity \(H_{\rm obs}\) using a common channel under the two labels gives
\[
              z-z'\ge -\log H_{\rm obs}-\log(d_\phi/c_h).           \tag{4}
\]
Indeed \(H_{\rm obs}\ge H\) by Cauchy–Schwarz on the fibers and (2) bounds the trace ratio. One may replace \(c_h\) in the correction by any positive certified lower bound on \(\lambda_0^h\). A branch decrement sufficient for contraction with coefficient \(\theta\) and limiting error \(\gamma\) is a lower bound of \((1-\theta)(z_{\rm up}-\gamma)\) from (4), where \(z_{\rm up}\ge z\) comes from the reference comparison, including any fiber loss.

With \(\phi=\sqrt{\mu_r}\), \(d_\phi=c_h\). The same trial product \(\mu_r\otimes\mu_r\) in density notation and this branch give uncorrected sufficient inequalities using only finite rings and a finite branch. The fact that a full affinity is at most one gives \(c_j\ge Z_{2r+j}/Z_{2r}\) for every \(j\ge1\) by taking stride \(j\). Thus \(0\le\rho_j\le z-\log S_{2r+j}\) for this trial. In particular the reference divergence \(\log X\) is at most \(2z-\log S_{4r}\), and the same-law product divergence \(z+2\rho_r\) is at most \(3z-2\log S_{3r}\).

This choice also minimizes \(d_\phi\). Write \(a=\sqrt{\mu_r}\) and \(b=\phi/a\). Symmetrizing gives
\[
        d_\phi=\iint a(y)T^h(y,v)a(v)
                  \cosh(\log b(v)-\log b(y))\,dy\,dv .
\]
The minimum is \(\langle a,T^h a\rangle\). If \(\log b\) has essential oscillation at most \(\Delta\), using this minimum as the trial lower bound for \(\lambda_0^h\) costs at most \(\log\cosh\Delta\) in (4).

For arbitrary trial functions a correction can be necessary. On a two-point space of uniform reference take the constant kernel one and a nonconstant positive normalized \(\phi\). Then \(z=z'=0\), \(\mu_r=1\), and \(d_\phi=(\int\phi)(\int1/\phi)>1\). The full branch would give the spurious positive decrement \(-\log H=\log d_\phi\) if one omitted the correction.

### 3. The return test without stationary rows

This part uses (1)–(3) directly and needs no finiteness assumption on \(d_\phi\). Fix \(1<p<2\), \(\eta\ge0\), and put
\[
 A_x(q)=\{y:g_x(y)>q\},\quad a_x(q)=\nu(A_x(q)),\quad
 \theta=2(p-1)/p,\quad C_p=(2-p)^{-1/p}2^{-(p-1)/p}.
\]
The test at a chosen threshold is
\[
                 B_h(A_x(q)\times A_x(q))
                                  \le e^\eta a_x(q)^{2/p}.         \tag{5}
\]
The left side uses the actual pair \(B_h\). The right side uses the trial probability \(\nu\), including when the pair has a different marginal. This difference can be a severe constraint on the test.

If all thresholds hold at an anchor, the layer representation and the triangle inequality give
\[
       \|g_x\|_{B_h}\le e^{\eta/2}\int_0^\infty a_x(q)^{1/p}dq
                        \le e^{\eta/2} C_p M_x^{\theta/2}.
\]
For the second inequality use \(\int a_x=1\), \(\int q a_x=M_x/2\), and Hölder with weight \(1+\lambda q\). The resulting upper bound is
\[
      (1+\lambda M_x/2)^{1/p}
        \left(\frac{p-1}{(2-p)\lambda}\right)^{(p-1)/p}.
\]
Use \(\lambda=2(p-1)/((2-p)M_x)\). The layer argument is valid first with a finite cutoff and then by convergence in \(L^2(\nu)\), since \(M_x<\infty\). Squaring and integrating over anchors gives \(X'\le e^\eta C_p^2 X^\theta\) by (3), Jensen and (1). This implies the corresponding true log trace bound by (2).

For a finite list choose \(u_0,s>0\), integer \(J\ge1\), \(u_j=u_0(1+s)^j\), \(\Delta_j=u_{j+1}-u_j\), \(R=u_J\). One can omit a measurable anchor set \(E\) with
\[
                        \mathbb P_{2r+h}(E)\le\varepsilon<1 .
\]
For the remaining anchors test (5) at \(1\le j<J\) or include that index in the measurable exception list \(I_x\). Define
\[
 e_x=\|(g_x-R)_+\|_{B_h}
      +\sum_{j\in I_x}\Delta_j
        \left[\sqrt{B_h(A_x(u_j)\times A_x(u_j))}
                          -e^{\eta/2}a_x(u_j)^{1/p}\right]_+ .
\]
Assume
\[
          \left(\int_{E^c}e_x^2\,\xi(dx)\right)^{1/2}
                   \le\zeta X^{\theta/2}.                           \tag{6}
\]
An absolute upper bound \(\zeta\) suffices. The pair term under the square root is at most \(\beta_h(A_x(u_j))\). The propagated tail may also be bounded in \(L^2(\beta_h)\) when finite. These replacements use the actual marginal.

The positive function
\[
        u_0+\sum_{j=0}^{J-1}\Delta_j\mathbf1_{\{g_x>u_j\}}
                                     +(g_x-R)_+
\]
dominates \(g_x\), including equality at threshold points. The seminorm costs at most \(u_0+\Delta_0=(1+s)u_0\) for the first two terms involving the lower cutoff. For each \(j\ge1\), monotonicity gives
\[
      \Delta_j a_x(u_j)^{1/p}
           \le(1+s)\int_{u_{j-1}}^{u_j}a_x(q)^{1/p}dq .
\]
Use (5) and the excess above it on the selected levels. Thus outside \(E\),
\[
       \|g_x\|_{B_h}\le
             (1+s)e^{\eta/2} C_p M_x^{\theta/2}+(1+s)u_0+e_x .
\]
Taking the \(L^2(\xi)\) norm there, using (3), (6), \(\int M_x\,d\xi=X\) and \(X\ge1\), gives
\[
 \sqrt{(1-\varepsilon)X'}\le D_* X^{\theta/2},\qquad
         D_*=(1+s)e^{\eta/2}C_p+(1+s)u_0+\zeta .
\]
In particular (2) proves
\[
 \boxed{\displaystyle
           z'\le\theta z+2\log D_*-\log(1-\varepsilon).}            \tag{7}
\]
The same proof applies to any trial function in (1), including an input too singular to normalize the branch in Section 2. The return test can be demanding even when the raw probabilities and thresholds have elementary formulas.

### 4. Finite geometries, constants and limits

For \(\phi=1\), \(\nu\) is Haar in the Wilson case and
\[
       g_x(y)=\frac{T^r(x,y)}{(T^r1)(x)},\qquad
       B_h(dy,dv)=\frac{T^h(y,v)}{\langle1,T^h1\rangle}dy\,dv .
\]
The anchor law \(\xi\) is the middle slice of a free-ended path of \(2r\) crossings. Here free ends use the original transfer including its half spatial weights. The test compares the return probability for this open pair with a power of the Haar mass of the same set. A choice with collars is \(\phi=T^a1/\|T^a1\|_2\), integer \(a\ge0\). Then \(B_h\) has \(a\) additional crossings beyond each endpoint and \(\nu\) is the middle slice of the \(2a\)-crossing path. These statements follow by integrating the two outside segments. Any site-invariant trial yields invariant sets in the projected Wilson model. No estimate on how fast the collars approach stationarity is used.

For \(p=65/64\), \(0\le\eta,\zeta,\varepsilon\le1/1024\) and \(0<s,u_0\le1/1024\), \(\theta=2/65\). The rational estimate in YM-R223 (11) follows from \(\log C_p\le11/2016\), \(C_p\ge1\) and \(\log(1+x)\le x\). For the first bound use \(\log(64/63)\le1/63,\ \log 2\ge2/3\). Group the first term in \(D_*\) before taking the logarithm. Since it is at least one,
\[
       \log D_*\le\log C_p+\log(1+s)+\eta/2+(1+s)u_0+\zeta.
\]
Including the additional anchor charge,
\[
 \frac{2\log D_*-\log(1-\varepsilon)}{1-\theta}
   \le \frac{130}{63}
      \left(\frac{11}{2016}+\frac7{2048}+\frac1{1024^2}\right)
                   +\frac{65}{63\cdot1023}
   <\frac{37}{2000}+\frac3{2000}=\frac1{50}.
\]
The first summand is \(38109695/2080899072\) and the second uses \(-\log(1-\varepsilon)\le\varepsilon/(1-\varepsilon)\).

Under the common-width and common-coupling hypotheses of YM-R223 Section 4, use (7) at every required stride. Explicitly, \(m=LM\) is even, the spatial sides are \(2m\), \(u=b_0M\ge2\) is an integer reference width with \(K_u\le B<\infty\) at sides \(2u\), and \(2r_0=2\lceil u/2\rceil\). For an even positive \(h\le H_*M\), use \(k=\lfloor(m-2r_0)/h\rfloor\) steps. YM-R165 (1) gives the initial upper bound \((2L/b_0-1)^3B\) on \(\log S_{2r_0}\) when \(L\ge b_0\). Indeed the transferred \(K_u\) bounds \(\log S_u\), which bounds \(\log S_{2r_0}\) since \(2r_0\ge u\). This does not bound \(K_{r_0}\) by monotonicity when \(r_0<u\). Equations (2) and (7) propagate the true log trace, giving
\[
 K_m\le2\log S_m
       \le 2\theta^k(2L/b_0-1)^3 B+2(1-\theta^k)/50 .
\]
Here \(K_m=2\log S_m-\log S_{2m}\) at the final spatial size. With common constants at arbitrarily fine meshes for each of arbitrarily large fixed \(L\), the geometric term drops below \(1/100\) at one fixed multiplier. All estimates at each hit are needed simultaneously, including the reference bound at the same bare coupling. This gives the strict \(1/20\) test there. No finite trial function is asserted to meet these hypotheses.

### 5. A finite list without a clipping hypothesis

We now specialize to \(r\ge2\) and \(\phi=\sqrt{\mu_r}\). This version uses a **different** set of thresholds from (5). Use the common marginal probability \(d\mu=\mu_r(x)dx\) of \(C_r\). Put
\[
 \ell(x,y)=\frac{T^r(x,y)}{\sqrt{Z_{2r}}\sqrt{\mu_r(x)\mu_r(y)}},
       \qquad d(x)=\int \ell(x,y)\,d\mu(y).
\]
Thus \(\ell\) is the square root of the density of the ordinary ring pair against the independent product of its marginals. Its rows have second moment exactly one, and
\[
      \int d(x)^2\,d\mu(x)=c_{2r}/Z_{2r}\le e^{-z}.
                                                                    \tag{8}
\]
Here \(\ell(x,y)=d(x)g_x(y)\). We use \(\ell\) directly, so no row means enter the thresholds.

Suppose a bound \(D\ge K_r\) is available at the current spatial size, where
\[
 K_j=2\log S_j-\log S_{2j}=\log(Z_j^2/Z_{2j}) .
\]
Then \(D\ge K_r\ge z\). For the density \(w=d\mathbb P_r/d\mu\) from the shorter ring, positive semidefiniteness gives
\[
           \ell(x,y)\le e^{K_r/2}\sqrt{w(x)w(y)}.
\]
Indeed \(T^r(x,y)^2\le T^r(x,x)T^r(y,y)\), by applying operator positivity to linear combinations of approximations of two point masses and using continuity and full support. Cauchy–Schwarz under \(C_r\) and its two marginals therefore give
\[
     \mathbb E_{C_r}\ell\le e^{K_r/2},\qquad
             C_r\{\ell>R\}\le e^{D/2}/R .                           \tag{9}
\]

For the proof alone use the seminorm
\[
        \|f\|_*^2=\frac{c_h}{\lambda_0^h}\|f\|_{B_h}^2.
\]
It is at most each of \(\|f\|_{B_h}^2\) and \(\int f^2\,d\mu\) in squared units, by the operator norm estimate on \(T^h\). Direct multiplication as in (3) gives
\[
 \int\|\ell(x,\cdot)\|_*^2\,d\mu(x)=e^{z'-z},\qquad
 \int\|(\ell(x,\cdot)-R)_+\|_*^2\,d\mu(x)
           \le C_r\{\ell>R\}.                                       \tag{10}
\]
The unknown eigenvalue in the proof does not enter any proposed test.

Take \(p=65/64,\ 0\le\eta\le2^{-10}\), \(s=2^{-10}\), and start at \(u_0=2^{-10}e^{-D/2}\). Use the geometric grid of Section 3 with \(J\) the first index at which
\[
     R=u_J\ge 2^{22}e^{3D/2},\qquad R<2^{23}e^{3D/2}.
\]
There are at most \(1+(32\log2+2D)/\log(1+s)\) steps. For \(1\le j<J\), put
\[
 \begin{split}
 A_j(x)&=\{y:\ell(x,y)>u_j\},\qquad
 a_j(x)=\mu(A_j(x)),\qquad b_j(x)=B_h(A_j(x)\times A_j(x)),\\
 \delta&=2^{-68}e^{-4D}.
 \end{split}
\]
The new sufficient hypothesis is only
\[
       \int [b_j(x)-e^\eta a_j(x)^{2/p}]_+\,d\mu(x)
                         \le\delta \qquad(1\le j<J).              \tag{11}
\]
This test uses \(r\ge2,\ 0\le z\le K_r\le D\) at every stride, and positive even \(h\) for the iteration. Under these conditions no additional clipping or exceptional-anchor premise is imposed.

To prove sufficiency, the layer bound of Section 3 applied to \(\ell(x,\cdot)\) gives \(C_p d(x)^{1-\theta}\) for the integral of the \(1/p\) power of its superlevel mass. This follows by scaling the row to mean one and using its original second moment one. At level \(j\) the excess in the seminorm above \(e^{\eta/2}a_j(x)^{1/p}\) is at most \([b_j(x)-e^\eta a_j(x)^{2/p}]_+^{1/2}\). Indeed \(\|\mathbf1_{A_j(x)}\|_*^2\le b_j(x)\). Use \(\sum_{j=1}^{J-1}\Delta_j<R\), so the accumulated error in the integrated seminorm is at most \(R\sqrt\delta\). Apply the finite sum of Section 3, then Minkowski in \(x\) and (8)–(11). The result is
\[
 \begin{split}
 e^{(z'-z)/2}\le{}&
  (1+s)e^{\eta/2}C_p e^{-(1-\theta)z/2}
     +(1+s)u_0+R\sqrt\delta+e^{D/4}/\sqrt R .
 \end{split}
\]
Here \(\int d^{2(1-\theta)}d\mu\le(\int d^2d\mu)^{1-\theta}\). The last two terms are each at most \(2^{-11}e^{-D/2}\). Since \(D\ge z\), this proves (7) with \(\varepsilon=0\) and \(D_*=(1+s)e^{\eta/2}C_p+(1+s)2^{-10}+2^{-10}\). Section 4 bounds the resulting limiting error by \(1/50\).

Even the anchor-averaged positive part in (11) admits a sufficient test on finitely many copies. Given \(x\sim\mu\), draw \(n\) independent samples from \(\mu\) and \(n\) independent pairs from \(B_h\). Use \(\widehat a,\widehat b\) for the fractions of samples in \(A_j(x)\) and pairs in \(A_j(x)\times A_j(x)\), respectively. Conditional expected absolute errors of these two fractions are at most \(1/(2\sqrt n)\) each by the Bernoulli variance. The function \(v\mapsto v^{2/p}\) has Lipschitz constant \(2/p\) on \([0,1]\). It suffices that
\[
   \mathbb E[\widehat b-e^\eta\widehat a^{2/p}]_+\le\delta/2,\qquad
         \sqrt n\ge(1+(2/p)e^\eta)/\delta .
\]
Indeed the error in the expectation is then at most \(\delta/2\). This is a statement about a bounded expectation, with potentially enormous copy count. The sets depend on the exact ring density. Drawing the open pair \(B_h\) also requires the two square-root boundary factors. Neither ingredient follows merely from having samples of a periodic ring.

To obtain a single \(D\) for the iteration, start at \(2r_0=2u\) instead of \(2\lceil u/2\rceil\), with \(L\ge2b_0\). At final spatial size YM-R165 (1) gives \(K_u\le D=(2L/b_0-1)^3B\) from the smaller reference. For every \(r\ge u\), \(K_r\le K_u\) because \(j\mapsto\log S_j\) is convex by Hölder, so the forward difference over \([2j,2j+2]\) is at least twice that over \([j,j+1]\). Thus (11) suffices with the same \(D,J,\delta\) at every stride. The argument of Section 4 now has \(k=\lfloor(m-2u)/h\rfloor\), still growing at least linearly in \(L\) for large \(L\) at the stated stride bound. At a fixed \(L\) the number of strides can also be kept bounded in the mesh if the tested \(h\) has a positive lower bound in units of \(M\). No such lower bound is needed for the implication.

### 6. Asymptotic failure of the Haar trial on the logarithmic trajectory

We show that the contraction test of Section 3 with bounded errors cannot work at bounded \(z\) for the simplest trial. Take the fundamental \(SU(2)\) Wilson model of YM-R215 Section 1 with \(V\) spatial sites, all spatial periods even and at least four, and \(t\ge1\). Write \(c(g)=1-\operatorname{ReTr}(g)/2\) and let \(\alpha\) be the round distance from \(g\) to the identity. Then \(c=1-\cos\alpha\). With probability Haar, put
\[
       j(t)=\int e^{-t c(g)}dg,\qquad
       v(t)=\mathbb P_{\rm Haar}\{\alpha\le t^{-1/2}\}.
\]
There are absolute constants \(a_1,a_2>0\) with \(v(t)\ge a_1 t^{-3/2}\), \(j(t)\le a_2 t^{-3/2}\). Indeed the density of \(\alpha\) on the unit three-sphere is \(2\sin^2\alpha/\pi\). Use \(\sin\alpha\ge2\alpha/\pi\) on the small ball and \(1-\cos\alpha\ge2\alpha^2/\pi^2,\ \sin\alpha\le\alpha\) on \([0,\pi]\).

Rescale the entire transfer by \(j(t)^{-3V}\), which leaves all ratios \(c_j/\lambda_0^j\) unchanged. The unprojected transfer is then \(T_{\rm raw}=BKB\), where \(B\) multiplies by the exponential of minus \(t/2\) times the sum of spatial prices. The kernel \(K\) is the product over links of \(e^{-t c(x_e^{-1}y_e)}/j(t)\). It is symmetric Markov, hence an \(L^2\) contraction. The site averaging projection commutes with \(T_{\rm raw}\). Its strictly positive kernel has a simple positive top state, by maximizing the Rayleigh quotient and taking absolute values of real functions. A sign-changing maximizer would strictly improve, and two independent maximizers would give one orthogonal to a positive one. Every simultaneous site gauge therefore fixes the normalized positive maximizer. Thus the projected transfer \(T\) has the same top eigenvalue.

On the set where every link has angle at most \(t^{-1/2}\), every spatial face has round distance at most \(4t^{-1/2}\), by the bi-invariant metric. As \(1-\cos\alpha\le\alpha^2/2\) and there are \(3V\) spatial faces, \(B\ge e^{-12V}\) there. Two configurations from the set have corresponding link distances at most \(2t^{-1/2}\), so \(K\ge e^{-6V}j(t)^{-3V}\) on its square. The Rayleigh quotient of its indicator for \(T_{\rm raw}\) gives
\[
                \lambda_0\ge e^{-30V}(v(t)/j(t))^{3V}\ge e^{-C V}.
\]
This indicator need not be gauge invariant. We used it before projection with the equality of top eigenvalues just proved.

By contraction of \(K\), and the commuting projection with positive semidefinite \(T_{\rm raw}\), we have \(c_1\le\langle\phi,T_{\rm raw}\phi\rangle\), including for trials lacking site invariance. Equality in this comparison holds for site-invariant trials. Thus
\[
          c_1\le \|B\phi\|_2^2
                          \le \|\phi\|_\infty^2 j(t)^{V/4}.
\]
For the last bound keep only the spatial plaquettes in directions 1 and 2 based at even coordinates in both of those directions. Their link sets are disjoint, their count is \(V/4\), and their independent Haar products each have Haar law. Dropping the other spatial terms only increases the integral. Spectral positivity gives \(c_j/\lambda_0^j\le c_1/\lambda_0\) for \(j\ge1\). With a new absolute \(C\), this proves
\[
           \rho_j\ge \tfrac38 V\log t-C V-2\log\|\phi\|_\infty .
                                                                    \tag{12}
\]
For example the radial bounds above allow \(a_1=8/(3\pi^3)\) and \(a_2=\pi^{5/2}/2^{5/2}\), by integrating a Gaussian on the positive half-line for the latter. Thus \(C=30+3\log(a_2/a_1)+(\log a_2)/4\) suffices in (12). These constants give no useful estimate at moderate coupling.

In particular for \(\phi=1\), \(t\sim a_0\log M\) with \(a_0>0\), and \(V=(2LM)^3\), both trial prices diverge as \(M\) increases. At a fixed \(L\) and bounded reference cost the initial \(z\) is bounded independently of \(M\). The sharper inequality just after (2) precludes \(X'\le e^a X^\theta\) with bounded \(a\) there. This applies to the sufficient hypotheses of Section 3 with bounded \(D_*\) and \(1-\varepsilon\) bounded away from zero, since the proof gives \(X'\le D_*^2X^\theta/(1-\varepsilon)\). The same obstruction holds if \(\log\|\phi\|_\infty=o(V\log t)\). It concerns the trial test, without giving a lower bound on \(z'\). For the ring trial the upper bounds on both prices in Section 2 apply instead.

## Not done / not checked

GAP: A mismatch between \(B_h\) and the trial marginal can make (5) fail on a single rare row set. For the symmetric ring trial, (9)–(11) handle clipping at a price fixed by the reference. The reference cost and the integrated two-time return bounds (11) remain open for physical Wilson fields. Values of \(T^r(x,y)\) are themselves many-variable integrals. There is no constructive continuum measure or physical mass gap in this calculation.

## Resume here

Test the symmetric sets of Section 5 against the square-root boundary law. For other finite collars compare (5) at the same coupling using the correct trial marginal and return law. One can price whole-anchor exceptions on the longer ring as in (3). For a fair-label branch with a different trial function, keep the normalization correction in (4).
