# YM-R396 | One heat pair and a bounded forward spectral test

## Result

Use one ordinary periodic fundamental \(SU(2)\) Wilson ring at coupling \(t>0\), with even time period \(m=2r\ge4\), spatial sides \(2m\), probability Haar and the unit round link metrics. Let \(T\) be the projected positive transfer, with nonzero eigenvalues \(\alpha_i\) of \(T/\|T\|\) counted with multiplicity, \(\alpha_0=1\). Write
\[
    S_j=\sum_i\alpha_i^j,\quad z=\log S_m,\quad K_m=2z-\log S_{2m},
    \qquad \nu_i=\frac{\alpha_i^m}{S_m}.
\]
The comparison uses a **bounded** average under the thermal weights \(\nu_i\). It can be tested by a forward diagonal ratio, allowing an exceptional set of spatial slices. No upper estimate of \(z\), no change to a shorter period, and no heat law at a second geometry are needed.

At Euclidean time zero observe the spatial field modulo site gauges, with probability \(\rho\). Let \(J\) lift slice functions to the full ring. Use the nonnegative generator \(\mathcal L\) of the energy \(\int |df|^2d\mu\) on **all** original links of the full Wilson probability \(\mu\). For \(s>0\), write \(\mathcal P_s\) for the joint observation law before and after stationary stochastic heat of duration \(s\). Put
\[
  \chi_s^2=\int\left(\frac{d\mathcal P_s}{d(\rho\otimes\rho)}-1\right)^2d(\rho\otimes\rho),
      \qquad I_s=D(\mathcal P_s\Vert\rho\otimes\rho).
\]
For a band ending at \(\Lambda>0\) also set
\[
       N_2(\Lambda)={\rm Tr}\left[\left(J^*{\bf1}_{(0,\Lambda]}(\mathcal L)J\right)^2\right].
\]
The square is after compression. All spatial center sectors are kept.

Use constants
\[
 p_*=1-e^{-1/40},\qquad c_*=\tfrac23(1-p_*)^2,\qquad
 b_*=\sqrt{p_*(2-p_*)(1-p_*)}.
\]
For any \(0<\xi<1\) set
\[
 \begin{gathered}
    D_\xi=\sum_i \nu_i\min(1,\xi/\alpha_i^r),\qquad
    w=\log(4/(c_*\xi)),\\
    \Lambda_w=3t(\cosh(2w/r)-1),\qquad s_w=w/\Lambda_w .
 \end{gathered}
\]
For \(0<s\le s_w\) and \(\Lambda\ge\Lambda_w\) we propose
\[
 \boxed{\quad
 D_\xi+\frac{b_*}{c_*}\min\{\sqrt{\chi_s^2},\sqrt{N_2(\Lambda)}\}<p_*
                 \quad\Longrightarrow\quad K_m<1/20 .
 \quad}                                                             \tag{1}
\]
Either squared norm suffices by itself. For \(u=c_*(p_*-D_\xi)>0\) a test using only ordinary information is
\[
 \boxed{\quad
    I_s<\xi^2\big[(1+u/\xi)\log(1+u/\xi)-u/\xi\big]
                  \quad\Longrightarrow\quad K_m<1/20 .
 \quad}                                                             \tag{2}
\]
The value of \(D_\xi\) in either test can be replaced by any upper bound. For example, put \(d_j(x)=(T/\|T\|)^j(x,x)\) and
\[
        \delta_j(x)=1-\frac{d_{m+j}(x)}{d_m(x)}
                                \qquad(j\ge1).
\]
For any nonempty set of positive integer lags,
\[
    D_\xi\le\xi+(1-\xi)\int\min\left\{1,
                  \inf_j\frac{\delta_j(x)}{1-\xi^{j/r}}\right\}d\rho(x).
                                                                    \tag{3}
\]
Here \(d_j\) is first a kernel diagonal in spatial Haar. It is constant along site orbits. The test allows choosing the lag separately at each slice value. Section 5 gives explicit thresholds using just the next step on a large set. When \(w=o(m)\), the scales are
\(s_w\sim m^2/(24tw)\) and \(\Lambda_w\sim24tw^2/m^2\).

## Labels

**conjectured**. Finite paper argument using the weighted propagation bound of YM-R254 (6). The transfer calculation adapts the triple-product estimate and localized slope of YM-R258 to a spectrally truncated square root of the pair density. The squared compression is that of YM-R377. All of (1)–(3) refer to the same terminal spatial geometry and bare parameter. No numerical measurements, formal replay or physical mass-gap claim.

## Evidence

### 1. Propagating an operator inequality to one observed heat

Let \(X,Y\) be opposite spatial slices of the Euclidean ring and \(Q\) the operator of \(Y\) given \(X\), on the common slice space. Use \(P\) for projection onto constants and \(C=I-P\). Write \(J_r\) for the lift to \(Y\). Stationarity under time translations makes the two compressed heat operators identical. The estimate YM-R254 (6) for \(f\) centered, with any \(\kappa>0\), gives
\[
 \begin{aligned}
 \langle f,Q f\rangle
    &=\langle Jf,J_r f\rangle\\
    &\le\langle Jf,e^{-s\mathcal L}J_r f\rangle+
       \frac{\exp(3ts(\cosh\kappa-1))}{2\sinh(\kappa r)}\|f\|^2\\
    &\le\langle f,J^*e^{-s\mathcal L}J f\rangle+
       \frac{\exp(3ts(\cosh\kappa-1))}{2\sinh(\kappa r)}\|f\|^2 .
 \end{aligned}                                                       \tag{4}
\]
The last line uses Cauchy after splitting the heat in two equal times. Use real functions throughout. The propagation estimate initially concerns functions supported on the two spatial slices and extends in second norm. Site-orbit functions are among them. It is applied on the full field before any symmetry restriction. The lifted observations are invariant under site gauges and even under time reflection about zero. These symmetries commute with the heat, so the restrictions to their joint invariant subspace are available. There is no projection onto invariants under independent spatial center changes.

Choose \(\kappa=2w/r\). For \(s\le s_w\) the additive error coefficient is bounded by
\(e^{-w}/(1-e^{-4w})\le 2e^{-w}\), since \(w>1\). For a band comparison take \(s=s_w\) in (4) and pay at most \(e^{-w}\) to discard energies above \(\Lambda\). Thus either
\[
     R=J^*e^{-s\mathcal L}J-P,\qquad\text{or}\qquad
     R=J^*{\bf1}_{(0,\Lambda]}(\mathcal L)J
\]
is a positive semidefinite operator killing constants and obeys
\[
                 Q-P\preceq R+\epsilon C,\qquad
                                  \epsilon=c_*\xi .                 \tag{5}
\]
Only constants have zero energy, by connectedness and positivity of the field density. The heat has a bounded kernel at positive time by ellipticity on the compact smooth field space. Its compression is obtained by conditioning on the spatial orbit at each end. Thus \(\|R\|_{\rm HS}^2=\chi_s^2\) in the heat case. In the band case the norm square is \(N_2(\Lambda)\) and finiteness follows from the discrete spectrum.

### 2. A positive test adapted to the thermal weights

Let \(\sigma\) denote spatial Haar, using representatives for the moment. The transfer product formula gives the marginal \(d_m(x)d\sigma(x)/S_m\) and the opposite pair density relative to its marginals
\[
      Q(x,y)=A(x,y)^2,\qquad
      A(x,y)=\frac{\sqrt{S_m}\,(T/\|T\|)^r(x,y)}
                                  {\sqrt{d_m(x)d_m(y)}} .
\]
The square here is pointwise. Both kernels pass to the orbit law by independent site invariance. In products of measures below, \(\rho^2\) means \(\rho\otimes\rho\). They are continuous on the compact spaces in this finite problem. The kernel \(A\) is strictly positive pointwise and positive semidefinite as an operator. Multiplication by \(\sqrt{d_m/S_m}\) sends it to \((T/\|T\|)^r/\sqrt{S_m}\) on the spatial Haar space, with all nonzero modes in the site-invariant space. In particular
\[
       A=\sum_i w_i v_i\otimes v_i,\qquad
       w_i=\frac{\alpha_i^r}{\sqrt{S_m}}=\sqrt{\nu_i},\qquad
       \lambda=w_0,\quad p=1-\lambda^2.
\]
Use orthonormal real eigenfunctions \(v_i\) in \(L^2(\rho)\). The top eigenfunction is strictly positive and simple by the strictly positive kernel and the Rayleigh principle. All \(v_i\) here are continuous by their nonzero eigenvalues. Every row of \(A\) is orthogonal to its null space, by continuity of the image under \(A\), and has squared norm one by the pair law. Consequently
\[
     \sum_i w_i^2 v_i(x)^2=1,\qquad
     0<\lambda v_0(x)\le1,\qquad
     c_0:=\int v_0\,d\rho\ge\lambda .
                                                                    \tag{6}
\]
For the last bound integrate \(\lambda v_0^2\le v_0\).

Keep indices with \(\alpha_i^r>\xi\), denoting this finite set by \(E\). It includes 0. Take the positive semidefinite kernel
\[
    B=\sum_{i\in E}w_i v_i\otimes v_i,\qquad
    g=\sum_{i\notin E}\nu_i,\qquad
    R_E=\sum_{i\in E}\nu_i/\alpha_i^r .
\]
Then \(\lambda{\rm Tr}\, B=R_E\), \(\int AB\,d\rho^2=1-g\), and \(D_\xi=g+\xi R_E\). The kernel entries of \(B\) may have either sign despite the order \(0\preceq B\preceq A\). Define
\[
               M=\lambda\,{\rm Tr}\big[B(Q-P)\big].
\]
We claim
\[
   \boxed{\quad M\ge
       \max\left\{p-2g+g^2,\ \tfrac23(1-p)^2(p-g)\right\} .\quad}     \tag{7}
\]

For the first lower bound write all integrals on the independent pair \(\rho\otimes\rho\). We have
\[
     \int A^2 B\ \ge\ \int A B^2\
               \ge\ \frac{(\int A B)^2}{\int A}\
               \ge\ \frac{(1-g)^2}{\lambda}.
\]
The first difference is \(\int A(A-B)B\ge0\). Indeed for finite spectral sums the integral of a product of three positive semidefinite real kernels is a sum of nonnegative multiples of squares of triple integrals. Approximate \(A\) and \(A-B\) in second norm, keeping the finite bounded \(B\) fixed. The second inequality is Cauchy using \(A\ge0\) pointwise, and the third uses the operator norm. Since \(0\le\int B\le\lambda\), subtraction gives the first term in (7).

For the second lower bound, center each test \(v_l\) at \(c_l=\int v_l d\rho\). With \(d_{ijl}=\int v_i v_j v_l d\rho\),
\[
 M=\lambda\sum_{l\in E}\sum_{i,j}
       w_l w_i w_j (d_{ijl}-\mathbf1_{\{i=j\}}c_l)^2 .
\]
To see this, \(Q\) fixes constants, so the centered test against \(Q\) gives the original test against \(Q-P\). Expand the pointwise square of \(A\) inside that centered test. The spectral sums for \(A\) converge in second norm, hence their squares in first norm. The centered tests are bounded. For each \(i\in E\) with \(i>0\), keep the three distinct ordered triples \((i,i,0),(0,i,i),(i,0,i)\). Their contribution is
\[
   \lambda^2 w_i^2\big[(d_{ii0}-c_0)^2+2d_{ii0}^2\big]
       \ge \tfrac23\lambda^2 w_i^2 c_0^2
       \ge \tfrac23\lambda^4 w_i^2 .
\]
These triples are disjoint over the selected \(i\). Their sum proves (7).

### 3. The centered norm and absolute threshold

Testing (5) by \(\lambda B\) gives
\[
      M-\epsilon R_E
        \le \lambda{\rm Tr}(BR)
        \le b(p)\|R\|_{\rm HS},\qquad
         b(p)=\sqrt{p(2-p)(1-p)} .                                   \tag{8}
\]
Indeed \({\rm Tr}(BC)\le{\rm Tr} B\), and only \(CBC\) is paired with \(R\). For its Hilbert–Schmidt norm use
\[
     \|CBC\|_{\rm HS}^2\le{\rm Tr}(CB^2 C)
            =\|B\|_{\rm HS}^2-\|B1\|^2\le 1-\lambda^4 .
\]
Here \(\|B1\|^2\ge\lambda^2 c_0^2\) by retention of the top eigenfunction. Multiplication by \(\lambda^2\) gives \(b(p)^2\).

Suppose \(K_m\ge1/20\), so \(p\ge p_*\) by \(K_m\le2\log S_m\). Assume \(D_\xi<p_*\), the only case needed. We show simultaneously
\[
       \lambda{\rm Tr}(BR)\ge u,\qquad
       b_*\|R\|_{\rm HS}\ge u,\qquad
                       u=c_*(p_*-D_\xi)>0 .                        \tag{9}
\]
On \(p_*\le p\le1/4\), \(b(p)\) is increasing by differentiation. The function
\[
       \frac{(1-p)^2(p-g)}{b(p)}
\]
also increases there. Its logarithmic derivative is at least
\[
     -\frac{3}{2(1-p)}+\frac{1}{2p}+\frac{1}{2(2-p)}>0,
\]
using \(0\le g<p_*\). Subtracting the term \(\epsilon R_E/b(p)\) from a positive multiple of this function preserves monotonicity. Thus (7)–(8) give
\[
        \frac{M-\epsilon R_E}{b(p)}
            \ge\frac{c_*(p_*-g)-\epsilon R_E}{b_*}
            =\frac{u}{b_*}.
\]
Together with \(b(p)\ge b_*\) this proves (9) in this range. For \(p\ge1/4\), the first bound in (7) gives
\(M-\epsilon R_E\ge1/4-2 D_\xi>1/5\).
This exceeds both \(u\) and \(u/b_*\), since
\(1/41<p_*<1/40,\ 1/5<b_*<1/4,\ 1/2<c_*<1\).
As \(b(p)\le1\), (9) follows in this range too. This proves (1).

### 4. A bounded test for ordinary information

In the heat case the first assertion of (9) reads
\[
     \mathbb E_{\mathcal P_s}\Theta-\mathbb E_{\rho^2}\Theta\ge u,
                       \qquad \Theta(x,y)=\lambda B(x,y).
\]
The test is bounded even if the entire square root \(A\) has large diagonal. By (6),
\[
       \lambda B(x,x)=\sum_{i\in E}\frac{\nu_i v_i(x)^2}{\alpha_i^r}
                               \le 1/\xi .
\]
Positive semidefiniteness gives \(|\Theta(x,y)|\le1/\xi\). The independent mean is nonnegative by positivity of \(B\) as an operator. Thus \(Z=\Theta-\mathbb E_{\rho^2}\Theta\) has \(Z\le 1/\xi\), mean zero and second moment at most one under \(\rho^2\), since \(\lambda^2\|B\|_{\rm HS}^2\le1\).

For any \(v>0\),
\[
         \log\mathbb E_{\rho^2}e^{vZ}
              \le \xi^2(e^{v/\xi}-1-v/\xi).
\]
Indeed \((e^x-1-x)/x^2=\int_0^1(1-u')e^{u'x}\,du'\) is increasing, with the continuous convention at zero. Apply this to \(vZ\le v/\xi\) and use \(\log(1+x)\le x\). Nonnegativity of divergence from the normalized exponential tilt gives
\[
         I_s\ge vu-\xi^2(e^{v/\xi}-1-v/\xi).
\]
Using \(v=\xi\log(1+u/\xi)\) proves (2). This proof uses the bounded upper tail of the truncated test. A bound using only its range in total variation followed by squaring would lose a power of \(\xi\).

### 5. Localizing the spectral input

The probability on pairs \((x,i)\) with weights \(\nu_i v_i(x)^2 d\rho(x)\) has the two marginals \(\rho,\nu\) by (6). The conditional mean of \(1-\alpha_i^j\) at \(x\) is \(\delta_j(x)\). Indeed the diagonal expansion of the normalized transfer at period \(m+j\) in spatial Haar gives the weights at period \(m\) multiplied by \(\alpha_i^j\). One may expand by splitting its kernel into two integer powers of positive lengths and applying Parseval on the two rows. This also checks the formula for odd \(j\).

For \(0\le y\le1\), put \(f(y)=\min(1,\xi(1-y)^{-r/j})\), taking value one at \(y=1\). The uncapped function is convex up to \(y=1-\xi^{j/r}\), so the secant from \(y=0\) to that point and the constant bound beyond give
\[
     f(y)\le \xi+(1-\xi)\min(1,y/(1-\xi^{j/r})).
\]
At \(y=1-\alpha_i^j\) the left side is independent of \(j\). Take conditional means and both upper bounds at each \(x\). Minimizing over lags and integrating gives (3). The infimum is measurable since the lags form a countable set. More generally one can use any nonnegative majorant of \(\min(1,\xi/\alpha^r)\) built from a constant and a finite linear combination of \(1-\alpha^j\), valid for every \(0<\alpha\le1\). Integrate the majorant with the exact conditional means before taking any minimum. This permits a joint use of several lags.

Let \(G\) be any measurable set of slice orbits with \(\rho(G^c)\le\eta<p_*\), and write \(\delta_{j,G}=\int_G\delta_j\,d\rho\). A single lag gives
\[
         D_\xi\le \xi+(1-\xi)
                \min\left(1,\eta+\frac{\delta_{j,G}}{1-\xi^{j/r}}\right).
                                                                    \tag{10}
\]
This pays no slope outside \(G\). For the upper bounds (3) and (10) one can replace \(\|T\|\) by \(Z_l^{1/l}\) for any integer \(l\ge2\), \(Z_l={\rm Tr}\,T^l\), in the normalization of each \(\delta_j\). This increases each deficit by at most \(1-e^{-j z_l/l}\le j z_l/l\), with \(z_l=\log S_l\). Indeed the ratio \(1-\delta_j(x)\) is thereby multiplied by \(S_l^{-j/l}\). This is a finite alternative to a top-eigenvalue estimate, as in YM-R258 (10). Estimating any of these diagonals or traces can itself be difficult.

Here are two explicit choices of \(\xi\). Put
\[
 p'=p_*-\eta,\qquad c=\log(64/p'),\qquad
             v=\frac rj\log\frac1{1-\delta_{j,G}/p'} .
\]
Use this formula when \(0\le\delta_{j,G}<p'\), and assume \(v\le r/j\). An available upper bound in place of \(\delta_{j,G}\) is also allowed in the formula for \(v\), with the same restrictions.

* For \(\xi=e^{-2v-c}\), (10) gives
\[
             p_*-D_\xi\ge p'/8 .
\]
Indeed the ratio \((1-e^{-vj/r})/(1-e^{-(2v+c)j/r})\) is at most \(1/(1+e^{-vj/r})\), with zero numerator at \(v=0\). The remaining price \(\xi\) is at most \(p'/64\), and \(1/(1+e)>1/4\). Consequently either \(\chi_s^2<(p'/4)^2\) or \(N_2(\Lambda)<(p'/4)^2\) at the indicated parameters suffices by (1).
* For \(\xi=e^{-v-c}\), assume also \(c\le r/j\). Then
\[
    p_*-D_\xi\ge
       p'\frac{e^{-vj/r}(1-e^{-cj/r})}{1-e^{-(v+c)j/r}}-\xi
                      \ge\frac{p'}{8(1+v)} .
\]
For the last step the fraction is at least \(c/[2e(v+c)]\) by \(1-e^{-x}\ge x/2\) on \([0,1]\), and \(\xi\le p'/(64(1+v))\). Hence \(u\ge p'/(16(1+v))\) and \(u/\xi\ge4e^v/(1+v)\). The tangent bound \(\log(1+v)\le\log 2+(v-1)/2\) gives
\(\log(1+u/\xi)-1\ge(1+v)/8\), since \(\log 2>5/8\). In particular (2) gives the sufficient test
\[
                    I_s<\frac{(p')^2}{8192}e^{-v}.                  \tag{11}
\]
Indeed its right side is at most \(\xi u[\log(1+u/\xi)-1]\). The slope enters this information price through a single exponential.

When \(j=1\) and \(G\) is the entire slice space, \(\delta_{1,G}=1-S_{m+1}/S_m\). Put \(D=m\log(S_m/S_{m+1})\). If \(D^2=o(m)\), the exponent \(v\) in (11) is \(D/(2p_*)+o(1)\). The forward exponent in the covariance test of YM-R258 (1) thus also works in a sufficient test using ordinary stochastic-time information. This does not prove sharpness for information. The control in YM-R262 concerns a different statistic.

### 6. Physical scales and order of limits

Take \(m=LM\) even with \(t\asymp\log M\) and a fixed \(\eta<p_*\). Suppose on the common family being tested that \(m\delta_{1,G}\le D(L)\), with eligible sets \(G\) of mass at least \(1-\eta\). Hold \(L\) fixed first and increase \(M\). In Section 5 use \(j=1\) and \(D(L)/m\) in the formula for \(v\). For all sufficiently fine meshes at this \(L\), the restrictions on \(v,c\) hold and \(v\to D(L)/(2p')\).

For the norm test put \(w_L=D(L)/p'+c+\log(4/c_*)\). With the first choice of \(\xi\),
\[
     \frac{s_w}{M^2/t}\ \longrightarrow\ \frac{L^2}{24w_L},
       \qquad
     \frac{\Lambda_w}{t/M^2}\ \longrightarrow\ \frac{24w_L^2}{L^2}.
\]
Thus \(D(L)=o(L^2)\) suffices for availability of any fixed positive heat duration \(\tau M^2/t\) at large eligible \(L\), provided that \(\chi_s^2<(p'/4)^2\) at that duration. For the band version \(D(L)=o(L)\) suffices for availability of any fixed positive cutoff times \(t/M^2\), provided the squared band test holds there. With \(O\) in place of the respective \(o\), one may take a sufficiently small fixed heat multiplier or sufficiently large fixed band multiplier. For (11) the time ratio has the same limit with \(D(L)/(2p')\) in place of \(D(L)/p'\) in \(w_L\). For instance when \(D(L)=o(L)\), an estimate
\(\limsup_{M\to\infty} I_{\tau M^2/t}\le C e^{-aL}\) at fixed \(\tau,a>0\) would suffice at large eligible \(L\). All the hypotheses must refer to the same tested meshes. The comparisons at shorter \(s\) follow directly from (4). No monotonicity of the compressed pair information in \(s\) is assumed.

YM-R377 charges a band on a series of different periods, and YM-R383 charges an ordinary or higher-order information on such a series. Here the observation is at a single period and time, with a separate thermal input (3). The argument does not train or assume a classifier as in a possible use of YM-R378. The short-duration capacity estimates of YM-R389 do not supply any of these absolute heat bounds. In particular (1) asks for a small absolute squared norm even when the spatial volume grows.

### 7. A control on the necessary orders

The following version of the Gaussian example of YM-R308 tests the heat and spectral scales when the forward slope is allowed to grow. Its spatial sites are independent and carry a real scalar field without gauge degrees of freedom.

Let \(N=(2m)^3\), with \(m\to\infty\) even, and use \(t=\log m\). Choose fixed \(a>1/40\), and put
\[
       \omega=\log(N/a)/m,\qquad \mu_0=2\sinh(\omega/2).
\]
At each time take \(x\in\mathbb R^N\), with Lebesgue reference and one-step kernel
\[
     T(x,y)=\exp\left[-\tfrac t2|x-y|^2
                        -\tfrac{t\mu_0^2}4(|x|^2+|y|^2)\right].
\]
It is positive pointwise and positive semidefinite by the Gaussian convolution, split into two half convolutions between the outer multipliers. The resulting factors are Hilbert–Schmidt, since the squared row integral of each half convolution is constant and the outer Gaussian is square-integrable. On period \(l\) the precision divided by \(t\) has eigenvalues \(\mu_0^2+4\sin^2(\pi j/l)\) per spatial coordinate. Their product over \(j\) equals \(4\sinh^2(l\omega/2)\), by factoring \(e^\omega|1-e^{-\omega+2\pi i j/l}|^2\) over the roots of unity. Gaussian integration and then taking \(l\)-th roots for the top eigenvalue give \(S_l=(1-e^{-l\omega})^{-N}\). Thus
\[
 \begin{aligned}
      K_m&=N\log\frac{1+a/N}{1-a/N}\longrightarrow2a>1/20,\\
      D&=mN\log\frac{1-(a/N)e^{-\omega}}{1-a/N}
             =a\log(N/a)+o(1).
 \end{aligned}
\]
The expansion uses \((\log N)^2=o(m)\).

Use ordinary reversible heat for the gradient on all coordinates of this Gaussian ring. The precision diagonalizes the generator into independent Gaussian directions with rates \(t q_j,\ q_j=\mu_0^2+4\sin^2(\pi j/m)\). The two observations of the same spatial slice have \(N\) independent bivariate normal pairs with common correlation
\[
      \rho_s=\frac{\sum_j e^{-st q_j}/q_j}{\sum_j1/q_j}.
\]
Indeed each temporal Fourier vector has squared component \(1/m\) at the observed time and the variance in that mode is \(1/(t q_j)\). For \(s=Cm^2/(t\log N)\) with fixed \(C>0\),
\[
               \rho_s=N^{-C+o(1)} .
\]
The upper bound uses \(q_j\ge\mu_0^2\) and \(m^2\mu_0^2\sim(\log N)^2\). For the lower bound keep the zero frequency, of fractional weight at least a constant times \(1/\log N\). In fact \(\sin(\pi j/m)\ge2j/m\) through the midpoint, so
\[
  \sum_j\mu_0^2/q_j
     \le 1+2\sum_{j\ge1}(1+16j^2/(m^2\mu_0^2))^{-1}
     \le 1+C_0 m\mu_0
\]
by an integral comparison. For a single standardized normal pair the information is \(-\tfrac12\log(1-\rho_s^2)\), by the covariance determinant. The integral of the squared pair likelihood against the product is \((1-\rho_s^2)^{-1}\). Indeed for covariance matrix \(\Sigma\) the remaining Gaussian precision \(2\Sigma^{-1}-I\) has determinant one, with positive eigenvalues \((1\pm\rho_s)/(1\mp\rho_s)\). Independence gives
\[
        I_s=-\tfrac N2\log(1-\rho_s^2),\qquad
        \chi_s^2=(1-\rho_s^2)^{-N}-1 .
\]
Both tend to zero for \(C>1/2\), and diverge for \(0<C<1/2\). The smallest positive generator energy is \(t\mu_0^2\), by the Hermite basis in the orthogonal coordinates. Hence \(N_2(\Lambda)=0\) for \(\Lambda=o(tD^2/m^2)\).

This control also obeys the comparison between the two slice operators used in (4), for all sufficiently large \(m\). To check it directly, the opposite Euclidean pair has independent correlations
\[
                     \rho_{\rm opp}=\frac{2e^{-r\omega}}{1+e^{-m\omega}}
                                         =O(N^{-1/2}).
\]
Indeed the cyclic inverse precision is proportional at lag \(j\) to \(e^{-j\omega}+e^{-(m-j)\omega}\), by applying the difference operator. Both slice operators diagonalize in the same Hermite products with eigenvalues \(\rho_{\rm opp}^d,\rho_s^d\) at total degree \(d\). This follows by conditioning the generating function \(e^{ux-u^2/2}\) of the Hermite polynomials of a standard normal. For \(s\le m^2/(8t\log N)\), the estimate at \(C=1/8\) and the explicit monotonicity of \(\rho_s\) give \(\rho_s\ge\rho_{\rm opp}\). For greater \(s\), at any \(\kappa>0\) the error in (4) is at least
\[
        \exp(3ts\kappa^2/2-\kappa r)
               \ge \exp(-r^2/(6ts))\ge N^{-1/3} .
\]
It dominates the centered norm \(\rho_{\rm opp}\). Thus the control satisfies the propagation comparison and demonstrates the need for a time restriction of order \(m^2/(tD)\) for fixed absolute squared-norm tolerances, or an energy range reaching order \(tD^2/m^2\) for the band version, within this class. This conclusion concerns orders only. It establishes no optimal Wilson constant and no obstruction based on Wilson-specific interactions.

## Not done / not checked

GAP: The thermal average \(D_\xi\) or a sufficient forward slope bound and the corresponding absolute heat test remain open on the physical Wilson family. The argument assumes the propagation input and does not give either interacting estimate. Tests at one stochastic time and several forward lags still require the same bare coupling and spatial periods. No continuum construction, uniqueness or physical mass-gap result is established.

## Resume here

Check (7) for truncations with possibly negative kernel entries, then the two uses of the centered norm in (8)–(9) and the clipped secant in (3). For a physical application the open question is whether the mean cost in (3) can be made small on the same meshes as one of the tests in (1)–(2).
