# YM-R288 | Simultaneous lifting, two obstructions and a Gaussian construction

## Result

The scalar likelihood lift and the pointwise ensemble constraint of YM-R284 pose different requirements. The following finite Gaussian checks separate them.

1. An arithmetic average of the posterior likelihoods at a common random cut has the right prior mean and the right opposite prediction. Its energy need not obey any bound \(C(t/r^2)[I(A:X)-I(A:Y)]\) with an absolute \(C\). The example is a periodic massive scalar chain with a rare binary source. It covers every distribution of cut position and interpolation time. At \(r=8192\) the ratio is at least 24.
2. Separate scalar lifts by the motion of YM-R284 need not preserve even the single initial marginal in the prior average. Pointwise normalization of the two likelihoods changes the joint law of the label and \(Y\). A constant shift of the log odds chosen to restore the prescribed prior still fails. An explicit example uses \(r=2\), fair priors and bounded strictly positive likelihoods. This holds both on the augmented continuous path and when averaging out the bridges **before** normalization.
3. There is a common exact lift in all the finite Gaussian models of Section 5, including the isotropic massive scalar lattice in four dimensions. One Markov channel preserves both constraints for every source. The energy coefficient can be taken \(3t/r^2\), or \(2t/r^2\) for even \(r\).

The examples concern methods of extension. Neither failure is an impossibility result for the Wilson problem or for an arbitrary correction depending on the endpoint.

## Labels

**conjectured**. Paper analysis of the estimates and motion in YM-R280 and YM-R284. The bounded Gaussian calculation below uses only conditional expectations, finite covariance identities and the differential equation for bounded potentials. No numerical measurements or formal verification.

## Evidence

### 1. A periodic control with two arms

On \(2r\) real variables \(U=(x_j)_{j\bmod 2r}\), \(r\ge2\), use the centered Gaussian law \(\mu\) with action
\[
       \tfrac t2\sum_j [(x_{j+1}-x_j)^2+\kappa^2 x_j^2],
                   \qquad t>0,\quad\kappa>0 .
\]
Set \(X=x_0,\ Y=x_r,\ \Sigma=\operatorname{Cov}(U),\ v=\operatorname{Var}(X)\). Use ordinary Euclidean gradient energy \(\mathcal E(F)=\mathbb E_\mu|\nabla F|^2\). Expose the two arms of the cycle in increasing distance from zero. Insert independent real bridges of variance parameter \(1/t\) between successive values on each arm, keeping all integer variables. Write \(Z_u\) for the two arm values at time \(u\in[0,r]\), using one value at zero and \(r\). Given \(Z_u\), the earlier and later variables are independent. This follows from Gaussian kernel composition since a nearest-neighbor weight is proportional to a time-one heat kernel and the on-site weights are local. Let \(\widehat\mu\) denote the augmented law. Write
\[
   l_u=\mathbb E[X\mid Z_u],\qquad a_u=\mathbb E l_u^2,\qquad
   \widehat l_u=\mathbb E[l_u\mid U]=\xi_u^{\mathsf T}U .
\]
All unmarked expectations below use the original or its augmented law as appropriate.

Put \(\cosh\gamma=1+\kappa^2/2\). For \(u=i+z,\ i=0,\ldots,r-1,\ 0\le z\le1\), the conditional linear prediction is
\[
    l_u=b_u\,\frac{Z_u^++Z_u^-}{2},\qquad
    b_u^{-1}=(1-z)\cosh(i\gamma)+z\cosh((i+1)\gamma) .               \tag{1}
\]
For equal observed values one, the conditional means on the inner chain are \(c\cosh(j\gamma)\) by the linear difference equation with diagonal \(2+\kappa^2\). At \(i>0,\ z>0\) the last equation is
\((x_i-x_{i-1})+\kappa^2 x_i+(x_i-1)/z=0\)
for the means. Substitution gives \(c=b_u\). At \(i=0\) the common mean solves \(\kappa^2 x_0+2(x_0-1)/z=0\). The coefficients for general observations follow by symmetry and linearity, including the integer equations. Conditioning on \(U\) replaces \(Z_u^\pm\) by the straight-line interpolation between its endpoints. Thus \(\xi_u\) is supported on at most four coordinates and its coordinate sum is \(b_u\). In addition,
\[
   \widehat l_{i+z}=(1-\beta)l_i+\beta l_{i+1},
        \qquad \beta=\frac{z\cosh((i+1)\gamma)}
           {(1-z)\cosh(i\gamma)+z\cosh((i+1)\gamma)} .               \tag{2}
\]
This is an increasing interpolation parameter from zero to one. At all times \(\mathbb E[l_s l_u]=a_{\max(s,u)}\) by conditional separation, so the \(a_u\) are nonincreasing.

### 2. Arithmetic posterior averaging and a rare source

Here take \(\kappa=1/r\). Let \(\zeta\) be any probability on \([0,r]\). For an input probability likelihood \(h(X)\) form
\[
            G(U)=\int \mathbb E[\mathbb E[h(X)\mid Z_u]\mid U]\,d\zeta(u).
\]
The map is Markov and its predictions at \(Y\) are exact by the separation at every cut. The proof below needs no lower bound on the amount of weight given to any cut.

Write \(T={\rm Tr}\,\Sigma^{-1}=2rt(2+r^{-2})\), \(b^2=64T,\ b>0\). Define the positive label event \(\{X\ge b v\}\), of probability \(p\), and take \(h_+(X)={\bf1}_{X\ge bv}/p\), with the complementary density \(h_-\) and prior \(1-p\). Denote the two outputs by \(G_+,G_-\). For any cut the expectation of \(\Sigma^{-1}U\) under the corresponding positive-label output is \(\xi_u\,\mathbb E[h_+(X) X]/v\). To verify this, regress \(U\) on \(Z_u\). Its regression residual is independent of \(Z_u\), and the covariance of that regression with \(X\) is \(\mathbb E[U l_u]=\Sigma\xi_u\). Conditional linear regression on \(X\) proves the formula. Since \(b_u\ge1/\cosh(1)>1/2\) by \(\gamma\le1/r\), it follows that \(|\xi_u|^2\ge1/16\). Jensen **within each cut** gives
\[
             Q=\mathbb E G_+|\Sigma^{-1}U|^2\ \ge\ b^2/16=4T .
\]
Integration by parts against the vector field \(\Sigma^{-1}U\) gives
\[
      \mathcal E(\sqrt{G_+})\ge\frac{(Q-T)^2}{4Q}
                                      \ge\frac{9b^2}{1024}.
\]
Indeed the pairing with \(dG_+\) is \(Q-T\). Apply Cauchy to \(2\sqrt{G_+}\,d\sqrt{G_+}\). If the square root has infinite energy the lower bound is automatic. Otherwise use spatial cutoffs and the boundedness \(G_+\le1/p\) to justify the identity.

The Fourier sum for \(v\) gives
\[
  \frac r{2t}\le v
       =\frac1{2rt}\sum_{j=0}^{2r-1}
          (r^{-2}+4\sin^2(\pi j/(2r)))^{-1}\le\frac rt .
\]
For the upper bound use \(\sin(\pi j/(2r))\ge j/r\) through \(r\) and \(\sum_{j\ge1}j^{-2}\le2\). For a standard Gaussian and \(x=b\sqrt v\ge2\), integrating its density on \([x,x+1]\) gives \(\log(1/p)\le 2x^2\). Hence the label entropy is at most \(p(1+\log(1/p))\le3pb^2r/t\). For the label \(A\),
\[
 \frac{p\mathcal E(\sqrt{G_+})+(1-p)\mathcal E(\sqrt{G_-})}
            {(t/r^2)[I(A:X)-I(A:Y)]}\ge\frac{3r}{1024}.             \tag{3}
\]
The denominator is positive by the strictly positive Gaussian joint density. This proves the first assertion, with \(3r/1024=24>2\pi^2\) at \(r=8192\). It is the energy of a common arithmetic average that fails the comparison. The lower bound on the positive label alone even allows its weights to be chosen after the label is specified.

### 3. The quadratic defect of separate probability lifts

For a bounded centered real \(f(X)\) take \(h_\pm=1\pm\epsilon f\), \(\epsilon>0\) and \(\delta=\epsilon\|f\|_\infty\le1/100\), with equal priors. Put \(w(u)=\frac{\pi}{2r}\sin(\pi u/r)\). For either sign use the bounded-potential motion of YM-R284,
\[
 \begin{aligned}
   \phi&=\log h_\pm,\quad\ell_0=0,\qquad
       \partial_\theta\ell_\theta(u,Z_u)
                         =\mathbb E_{\nu_\theta}[\phi(X)\mid Z_u],\\
   \frac{d\nu_\theta}{d\widehat\mu}
        &\ \propto\
       \exp\left((1-\theta)\phi(X)+\int_0^r w(s)\ell_\theta(s,Z_s)\,ds\right),
                \qquad 0\le\theta\le1 .
 \end{aligned}
\]
The derivative is bounded by \(\|\phi\|_\infty\) and Lipschitz in the bounded potential by conditional covariance. Thus the integral iteration on small \(\theta\) intervals applies here as well. At fixed \(u\), conditioning separates the banks under these tilted probabilities. The derivative of the log of the unnormalized message at \(Y\) is
\(-\mathbb E_{\nu_\theta}[\phi(X)\mid Y]+\int w(u)\mathbb E_{\nu_\theta}[\mathbb E_{\nu_\theta}[\phi(X)\mid Z_u]\mid Y]du=0\).
The normalizations are therefore one. The final augmented likelihoods \(H_\pm=\exp\int w\ell_1\) have exactly the prescribed predictions at \(Y\).

Set
\[
 \begin{aligned}
 m_s&=\mathbb E[f(X)\mid Z_s],\qquad M=\int_0^r w(s)m_s\,ds,\\
 B&=\int_{0<v'<u<r}w(v')w(u)
      \left\{\mathbb E[(m_{v'}-m_u)^2\mid Z_u]-(m_{v'}-m_u)^2\right\}\,dv'du.
 \end{aligned}
\]
We will use the uniform expansion
\[
               H_\pm=1\pm\epsilon M+\tfrac12\epsilon^2 B+R_\pm,
                       \qquad \|R_\pm\|_\infty\le100\delta^3 .       \tag{4}
\]
For projected outputs replace \(H_\pm,M,B,R_\pm\) by their conditional means given \(U\), preserving the error bound.

Here are checks of the coefficient and remainder. The input log equals \(\pm\epsilon f-\epsilon^2 f^2/2\) up to \(2\delta^3\). The field exponent at \(\theta\) has absolute value at most \(2\delta\), since \(|\ell_\theta|\le2\theta\delta\). Interpolate from zero to this exponent in the conditional expectation of \(\phi\). Its first correction is the conditional covariance, bounded by \(8\delta^2\). Thus \(\ell_\theta=\pm\epsilon\theta m_u+O(10\delta^2)\) with the indicated absolute bound, and the exponent is \(\pm\epsilon[(1-\theta)f+\theta M]\) up to \(12\delta^2\). In the second-order expansion of the conditional expectation the interpolation remainder is bounded by \(32\delta^3\), since the second derivative is the expectation of the centered \(\phi\) times the squared centered exponent under the interpolated conditional law. Replacing the covariance by its leading term costs at most \(32\delta^3\) using the preceding uniform bounds.

After integration in \(\theta\) this gives
\[
   \ell_1(u,Z_u)=\pm\epsilon m_u+\frac{\epsilon^2}{2}
        \big[-m_u^2+\operatorname{Cov}(f,M\mid Z_u)\big]
               +O(66\delta^3).
\]
For \(v'<u\) the covariance with \(m_{v'}\) equals \(\mathbb E[(m_{v'}-m_u)^2\mid Z_u]\) by the cut split. For later times it vanishes. Also \(M^2-\int w m_u^2=-\int_{v'<u} w(v')w(u)(m_{v'}-m_u)^2\). These give \(B\). The exponential remainder through the quadratic term is at most \(2\delta^3\), and replacing its squared exponent by \(\epsilon^2 M^2\) after division by two costs at most \(15\delta^3\). This proves (4).

Write \(D=(H_+-H_-)/2,\ L=(H_++H_-)/2\) and \(S_0=D/L\), using either the path or the projected likelihoods consistently. \(S_0\) is the sign mean after normalizing the two entries at every field. Then
\[
          \|S_0-D+\tfrac12\epsilon^3 MB\|_\infty\le300\delta^4,
                   \qquad \mathbb E[D\mid Y]=\epsilon m_r .        \tag{5}
\]
Indeed \(|B|\le2\|f\|_\infty^2\), \(|L-1|\le2\delta^2\) and \(|D|\le2\delta\). Expand \(D/L-D\) through \(-D(L-1)\) and use (4). No cubic coefficient of a single likelihood is needed.

A constant log-odds shift gives \(S_c=\tanh(\operatorname{arctanh} S_0+c)\). There is a unique constant \(c\) for which \(\mathbb E S_c=0\), by strict monotonicity and the endpoint limits. Equations (4)–(5) give \(|S_0|\le3\delta,\ |\mathbb E S_0|\le4\delta^3\). On \(|c|\le8\delta^3\) the derivative with respect to \(c\) is at least \(1/2\). Therefore the required constant is in this interval and
\[
                  |S_c-S_0-c|\le128\delta^5 .                      \tag{6}
\]
The residual cubic defect against any centered endpoint test is unchanged to this order.

### 4. A finite cubic failure before and after projection

Use \(r=2,\ t=1,\ \kappa=1/2\). First compute the coefficients for \(f_*(X)=X^2-v\) in moments only. This unbounded function is not used to form source densities. The actual inputs below use a bounded clip. Gaussian regression gives
\[
            m_u=l_u^2-a_u,\qquad \psi(Y)=l_r^2-a_r .
\]
For \(v'<u\) put \(D_1=l_{v'}-l_u\), \(d_1=a_{v'}-a_u\). Then \(D_1\) is centered normal of variance \(d_1\) independent of the later observation \(Z_u\) and its future. In particular the integrand of \(B\) before the weights is
\[
 B_{v',u}=4l_u^2(d_1-D_1^2)-4l_u D_1(D_1^2-d_1)
                                  +2d_1^2-(D_1^2-d_1)^2 .
\]

For the path calculation take \(l_s'=l_s\). For the projected calculation take \(l_s'\) from a second independent set of bridges given the same original field \(U\). This computes \(\mathbb E[\mathbb E[M\mid U]\mathbb E[B\mid U]\mid Y]\) by conditional independence of the copies given \(U\). Put
\[
 e_1=\operatorname{Cov}(l_s',D_1),\qquad
 e_2=\operatorname{Cov}(l_s',l_u)-a_r .
\]
In either case the three Gaussian variables \(l_s'-l_r,\ l_u-l_r,\ D_1\) are independent of \(Y\) as a vector, and the last two are independent of one another. Expansion gives
\[
 \begin{aligned}
 \mathbb E[( (l_s')^2-a_s) B_{v',u}\mid Y]
   ={}&-8e_1^2(l_r^2+a_u-a_r)-16e_1d_1(l_r^2+e_2)-8d_1e_1^2 .
 \end{aligned}                                                      \tag{7}
\]
For example, with \(E_1=l_s'-l_r,\ E_2=l_u-l_r\), multiply the displayed polynomial by \(2l_r E_1+E_1^2-\mathbb E E_1^2\). The omitted term \(l_r^2-a_r\) pairs to zero. Gaussian integration by parts for \(E_1\) acts on the polynomial as \(e_1\partial_{D_1}+e_2\partial_{E_2}\), and the centered square acts by its square. This gives the three terms in (7), also for degenerate Gaussian vectors by continuity.

In the path calculation \(e_1,e_2\ge0\) by the covariance \(a_{\max(s,u)}\). In the projected calculation the relevant cross-covariances are
\[
 e_1=\operatorname{Cov}(\widehat l_s,\widehat l_{v'}-\widehat l_u),
 \qquad e_2=\operatorname{Cov}(\widehat l_s,\widehat l_u)-a_r .
\]
Equation (2) writes each interpolant as \(l_r\) plus a linear combination of the mutually orthogonal discrete increments \(l_i-l_{i+1}\), with coefficients in \([0,1]\) nonincreasing with time for each increment. Hence again \(e_1,e_2\ge0\). This separate check matters because the path observations have additional bridge variance.

For explicit lower margins note \(1\le v\le2\), \(a_r=v/\cosh^2(2\gamma)>1/4\) since \(\cosh\gamma=9/8,\ \cosh(2\gamma)=49/32\). Also \(a_0-a_1=4/9\) by the conditional precision of \(X\) given its two neighbors. On
\[
              s,v'\in[0,1/4],\qquad u\in[1,2]
\]
we have \(e_1>1/6\) in both versions. For the projected one, \(\beta\le9/32<1/3\) in the first quarter by (2), so the first increment contributes at least \((2/3)^2(4/9)\). For the path version use \(a_{\max(s,v')}\ge\mathbb E\widehat l_{\max(s,v')}^2\) and \(a_u\le a_1\). The mass of this rectangle for the three weights is at least \(1/8192\), since \(\int_0^{1/4}w=\sin^2(\pi/16)\ge1/64\).

All terms in the mean of (7) are nonpositive, and the coefficient of \(l_r^2\) is at most \(-8e_1^2\). Since \(\mathbb E\psi^2=2a_r^2>1/8\), integrating gives
\[
 \mathbb E[MB]<-2^{-19},\qquad
 \mathbb E[MB\psi]<-2^{-19},\qquad
 \mathbb E[B f_*]<-2^{-19} .                                      \tag{8}
\]
Use \(M,B\) from the respective version. For the first two estimates the rectangle suffices, giving absolute lower bounds \(8(1/36)(1/4)/8192\) and \(8(1/36)(1/8)/8192\). For the third take \(s=0\) in (7), since \(l_0=X\), and integrate only \(v',u\) with the same restrictions. The third pairing is unchanged by projection.

Now set
\[
      f(X)=\min(X^2,4096)-\mathbb E\min(X^2,4096),
                       \qquad \epsilon=2^{-100}.
\]
For these actual arguments each right side in (8) can be replaced by \(-2^{-20}\), keeping the fixed probes \(\psi,f_*\). Here are uniform error checks. Both sixth norms of \(f,f_*\) are at most 32 by Gaussian moments. Hölder and the Gaussian tail give
\[
 \|f-f_*\|_6
 \le2(\mathbb E|X|^{24})^{1/12}\Pr(X^2>4096)^{1/12}
 \le128 e^{-4096/48}<2^{-78}.
\]
Use \(v\le2\), \((\mathbb E|X|^{24})^{1/12}\le24v\) and the tail bound \(2e^{-4096/4}\). Conditional expectations contract the sixth norm. Hence for either version \(\|M\|_6\le32,\ \|B\|_3\le4\cdot32^2\). The changes have norms at most \(\|f-f_*\|_6\) and \(256\|f-f_*\|_6\), respectively, by factoring the difference of squares. The change of \(MB\) in second norm is at most \(2^{14}\|f-f_*\|_6\). The probes have second norms at most three. These estimates are uniform in the observation times and remain valid for the second independent set of bridges.

Here \(\delta\le2^{-88}\). Pairing \(L-1\) in (4) with \(f_*\) shows the field mixture already changes the \(X\) marginal. By (5), \(\mathbb E S_0>0\) even though the output must have mean zero for the prescribed prior. More strongly,
\[
     \mathbb E[(S_0-\epsilon m_r)\psi]>0,\qquad
     \mathbb E[(S_c-\epsilon m_r)\psi]>0 .
\]
Indeed the leading lower margin is \(2^{-21}\epsilon^3\), and the error is at most \(3(300\delta^4+128\delta^5)\) by (5)–(6) and centering of \(\psi\). Likewise \(100\delta^3\cdot3<2^{-21}\epsilon^2\) for the initial marginal check. This excludes restoration of the desired endpoint by the common normalization or by the additional constant chosen to fix the prior. An endpoint-dependent multiplier is a different operation.

### 5. An exact common lift by matching the missing covariance

Now allow an arbitrary finite-dimensional real vector at each site of the time cycle with action
\[
             \tfrac t2\sum_j \left(|x_{j+1}-x_j|^2+x_j^{\mathsf T}B x_j\right)
\]
for a positive definite real symmetric spatial matrix \(B\). In particular \(B\) may be the spatial lattice Laplacian plus any positive squared mass. Work in orthonormal eigen-coordinates of \(B\), with squared masses \(\kappa^2>0\). The modes are independent. Write \(L_i(U)=\mathbb E[X\mid C_i]\) for the vector prediction given the two arms at integer \(i\). Let
\[
         n=\lfloor r/2\rfloor,\qquad
         T U=\frac1n\sum_{i=\lceil r/2\rceil}^{r-1}L_i(U),\qquad
         R=\operatorname{Cov}(X)-\operatorname{Cov}(TU).
\]
The symbol \(T\) in this section denotes only a linear map. The matrix \(R\) is diagonal in the chosen coordinates and strictly positive by the bound below. Take \(N\) independent Gaussian of covariance \(R\). Then \(X'=TU+N\) and \(X\) have identical centered joint Gaussian laws with \(Y\), since for each \(i\) the prediction \(L_i\) pairs with \(Y\) exactly as \(X\) does. Thus the single Markov operator
\[
                       H(U)=\mathbb E_N h(TU+N)                     \tag{9}
\]
preserves the specified opposite prediction and preserves every pointwise prior mean one.

To bound its cost fix one mode with \(x=r^2\kappa^2\). The coefficient \(b_i=1/\cosh(i\gamma)\) in (1) is at most \((1+x/8)^{-1}\), since
\(\cosh(i\gamma)-1=2\sinh^2(i\gamma/2)\ge i^2\kappa^2/2\).
The \(n\) pairs of time sites are disjoint. Thus the squared row norm of \(T\) for this mode is at most
\(1/[2n(1+x/8)^2]\).
By Jensen the corresponding variance \(R_{jj}\) is at least the mean of the residual variances of \(X\) given the two endpoints at \(\pm i\). Each residual variance is at least
\[
                   \frac{r}{t(4+x)} .
\]
Indeed in the conditional precision form use the trial vector \(z_k=(1-|k|/i)_+\) with time representatives centered at zero. Its value there is one, it vanishes at the observed sites, its edge sum of squares of differences is \(2/i\), and its squared norm is \((2i^2+1)/(3i)\le i\). The precision cost is at most \(t(2/i+\kappa^2 i)\le t(4+x)/r\). Cauchy against the inverse precision proves the claim. Consequently
\[
                  \frac12\|T^{\mathsf T}R^{-1/2}\|^2
                 \le\frac{t}{4nr}\sup_{x\ge0}\frac{4+x}{(1+x/8)^2}
                 \le\frac{t}{nr} .
\]

For a normalized nonnegative \(h\) with finite entropy let \(D_0=\mathbb E h(X)\log h(X)\), \(D_r=\operatorname{Ent}(\mathbb E[h(X)\mid Y])\). First take \(h\) bounded above and away from zero. At fixed \(U\), tilt the Gaussian noise by \(h(TU+N)/H(U)\), calling its divergence \(D_U\). Differentiation of the Gaussian convolution gives the log gradient \(T^{\mathsf T} R^{-1/2}\) times the tilted mean of \(R^{-1/2}N\). The squared length of that mean is at most \(2D_U\) by testing the entropy variational formula on linear functions of the standard normal. Therefore
\[
 \mathcal E(\sqrt H)
    \le\tfrac12\|T^{\mathsf T} R^{-1/2}\|^2\,\mathbb E H D_U
    \le\frac{t}{nr}(D_0-\operatorname{Ent}_\mu H)
    \le\frac{t}{nr}(D_0-D_r).                                      \tag{10}
\]
Use the entropy chain rule and the exact joint Gaussian law. Truncation with a positive floor, normalization and first-norm convergence preserve (9). The square roots converge in second norm and lower semicontinuity gives (10) for arbitrary densities of finite entropy. Since \(r/n\le3\) and equals two at even \(r\), the asserted constants follow. The difference from Section 2 is in the construction. Here the average is taken on the linear predictors, and the extra Gaussian restores the full conditional distribution before any likelihood is applied.

More generally, a sufficient condition for the same argument on the Wilson field is a differentiable probability channel \(R(U,dx)\) with \((x,Y)\) under \(\mu R\) distributed as \((X,Y)\) and the following bound. For every unit tangent \(e\), the directional log score \(S_e\) of this channel, at a fixed field, should satisfy
\[
        \log\int e^{z S_e(U,x)}R(U,dx)\le c(t/r^2)z^2
                       \qquad(z\in\mathbb R).
\]
Assume differentiability against bounded tests with the score formula, and equivariance ensuring that invariant inputs give gauge-invariant reflection-even lifts. Then \(H(U)=\int h(x)R(U,dx)\) has \(\mathcal E(\sqrt H)\le c(t/r^2)(D_0-D_r)\). Indeed the entropy test on \(zS_e\) bounds the squared directional log derivative of \(H\) by \(4c(t/r^2)\) times the conditional divergence. Take the tangent supremum, integrate and truncate as in (10). This is a sufficient simulation problem. We have no such Wilson channel.

### 6. A tunable error with the original Wilson priors

Here return to the Wilson hypotheses of YM-R284, with a finite source label \(A\) drawn at \(X=C_0\), original priors \(\pi_j>0\), normalized invariant likelihoods and original field law \(\mu\). Write \(\mathcal D=I(A:X)-I(A:Y)\). Fix \(1\le N\le r/2\) integral. There is a label assignment on the original field with the exact original priors, field law, gauge and reflection invariances, satisfying
\[
 \begin{aligned}
      \sum_j\mathcal E(\sqrt{p''_j})&\le 2\pi^4Nt\mathcal D/r^2,\\
      D(P_{A,Y}\Vert P''_{A,Y})&\le\epsilon_0+\sqrt{\epsilon_0/2},
                           \qquad \epsilon_0=\pi^2\mathcal D/(4N) .
 \end{aligned}                                                       \tag{11}
\]
The \(p''_j(U)\) here are conditional probabilities summing to one and integrating to \(\pi_j\). In (11) and below the \(\pi\) without a subscript is the circle constant.

Split the \(r\) cuts into \(N\) consecutive segments differing by at most one in length. Their losses \(I(A:C_i)-I(A:C_{i+d})\) are nonnegative by the Markov property and sum to \(\mathcal D\). Choose a segment with loss at most \(\mathcal D/N\). Its length \(d\ge r/(2N)\) is at least two. Use the conditional label probabilities given \(C_i\) as the starting assignment. Their joint law with every later level remains the original one. They are invariant under the separate gauges of that level and even under arm exchange by invariance of the original label law.

Apply YM-R284 (11) only on this segment. The proof applies with \(r\) replaced by \(d\) in the schedule, using the same original ring law. The inner-outer separation occurs at each cut, the left endpoint is the full starting level, and the special first-cut frame is needed only at \(i=0\). No spatial tangent occurs more than twice. The resulting probabilities \(p'_j\) have pointwise sum one, energy sum at most the one in (11), and divergence from the old starting assignment averaged under \(\mu\) at most \(\epsilon_0\). In particular the divergence of the original label and \(Y\) law from the new one is at most \(\epsilon_0\). This is the construction for a specific source, whereas YM-R283 (1) optimizes a comparison with the priors fixed.

Write \(\alpha_j=\int p'_j d\mu>0\). To recover the original priors, keep fraction \(b_j=\min(1,\pi_j/\alpha_j)\) of label \(j\) and distribute the discarded mass according to the deficits \((\pi_k-\alpha_k)_+\), normalized to sum one. Take the identity when there is no discrepancy. This constant Markov relabeling gives \(p''\) and can only decrease the summed square-root energy. Indeed for each output component its square root is the Euclidean norm of the input square roots multiplied by the square roots of the corresponding transition probabilities. Sum the gradient bounds for the component norms and use the stochastic row sums.

The log cost of this last operation in the indicated divergence is at most
\[
  \sum_{\alpha_j>\pi_j}\pi_j\log(\alpha_j/\pi_j)
             \le\sum_{\alpha_j>\pi_j}(\alpha_j-\pi_j)
             \le\sqrt{\epsilon_0/2}.
\]
For the first step use \(p''_j\ge b_jp'_j\). The last step follows by data processing from the endpoint law to the prior and then the binary event \(\{\alpha_j>\pi_j\}\), since binary divergence is at least twice the squared probability difference by its second derivative. This proves (11). Increasing \(N\) pays in energy and at fixed ring length is restricted to the indicated finite range. It cannot be sent to infinity for free to impose a fixed exact endpoint.

## Not done / not checked

GAP: The step still missing for a simultaneous Wilson lift is a way to preserve both the label and endpoint law and the original field law with the uniform gradient price. Equality of conditional first and second moments is sufficient in Section 5 because the entire joint law there is Gaussian. The argument gives no such replacement for the non-Gaussian gauge law. The cubic calculation excludes the particular normalizations in Section 3. It does not exclude a correction with a genuinely variable multiplier at the endpoint. No physical trace seed or mass gap follows here.

## Resume here

Test a common conditional simulation of the starting slice from an interior statistic and additional noise. It would suffice to restore its exact joint law with the final slice and control the score of the simulation by its conditional entropy. For endpoint-dependent reweighting, bound the derivative of the multiplier in the original full gradient metric before using it as an energy estimate.
