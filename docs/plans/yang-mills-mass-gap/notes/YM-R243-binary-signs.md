# YM-R243 | Absolute binary covariance and the whole trace on one ring

## Result

Use opposite spatial slices \(X,Y\) of the ordinary periodic Wilson ring of length \(2r\) at fixed spatial size and coupling. Let
\[
 \beta=\sup_A {\rm Cov}(\mathbf1_A(X),\mathbf1_A(Y)),\qquad
 K_j=\log(Z_j^2/Z_{2j}),\qquad \tau=e^{K_r/2},
\]
where \(A\) ranges over site-gauge-invariant measurable events on one slice and \(Z_j\) is the partition function at period \(j\). The same event is used at both ends. There is no division by the variance of the indicator. For \(r\ge2\) the following sufficient test includes all multiplicities.
\[
                  \boxed{\quad \beta\tau\le 1/256
                                \ \Longrightarrow\ K_{2r}<1/20.\quad}  \tag{1}
\]
There is a second version. For the common marginal \(\mu\) write \(\ell\) for the continuous square root of the pair density against \(\mu\otimes\mu\). Then \(\tau=\int\ell(x,x)d\mu(x)\). For an invariant set \(E\), put \(\tau_E=\int_E\ell(x,x)d\mu(x)\). We obtain
\[
    \boxed{\quad\mu(E)\ge127/128,\quad \beta\tau_E\le1/512
                                \ \Longrightarrow\ K_{2r}<1/20.\quad}  \tag{2}
\]
Thus one may control just part of the diagonal integral. Conversely \(K_{2r}\ge-\log(1-8\beta^2)\) with equality possible. Abstract examples show why an upper estimate using only small \(\beta\) cannot suffice as the state space grows.

## Labels

**conjectured**. Paper derivation for review. The proof uses the Gaussian random hyperplane identity and the positive-coefficient series of the arcsine, both justified below, with the spectral decomposition of a positive semidefinite transfer. YM-R235 compares individual excited ratios with maximal correlation on one ring. Here the aim is the whole trace using absolute binary covariance and a shorter diagonal input. YM-R237 Section 5 gives the finite-ring conventions and a different route using level sets. No measurements, formal replay or assertion that the physical inputs hold.

## Evidence

### 1. Amplitude and covariance

Use a real symmetric positive semidefinite transfer \(T\) with continuous strictly positive kernel on a compact metric slice space with a reference probability \(dx\) of full support. Put \(Z_j={\rm Tr}\,T^j\), \(S_j=Z_j/\lambda_0^j\) for \(j\ge2\), with top eigenvalue \(\lambda_0\). These traces exist by the Hilbert–Schmidt property. The slice transfer in YM-R215 Section 1 has these properties. In a model with no gauge symmetry, allow all measurable events. Let
\[
 C(dx,dy)=T^r(x,y)^2\,dx\,dy/Z_{2r},\quad
 a(x)^2=T^{2r}(x,x)/Z_{2r},\quad
 d\mu(x)=a(x)^2dx,\quad
 \ell(x,y)=\frac{T^r(x,y)}{\sqrt{Z_{2r}}a(x)a(y)} .
\]
Use \(a>0\). The square in \(C\) is pointwise. The marginals are \(\mu\) and the density relative to their product is \(\ell^2\). In formulas with two unmarked integral variables below use \(d\mu(x)d\mu(y)\).

The operator \(A\) with kernel \(\ell\) in \(L^2(\mu)\) is unitarily equivalent to \(T^r/\sqrt{Z_{2r}}\) by multiplication by \(a\). It has squared Hilbert–Schmidt norm one. Write \(\lambda\) for its largest eigenvalue. Thus
\[
 \lambda=S_{2r}^{-1/2},\quad
 p=1-\lambda^2,\quad
 e^{-K_{2r}}={\rm Tr}\,A^4,\quad
 K_{2r}\le-2\log(1-p).
                                                                    \tag{3}
\]
Let \(d(x)=\ell(x,x)\). Its integral is \(Z_r/\sqrt{Z_{2r}}=\tau\) by kernel composition. More generally \(\tau_E=\tau\,\mathbb P_r(E)\), where \(\mathbb P_r\) is the one-slice marginal with density \(T^r(x,x)/Z_r\) on the shorter ring. The large-mass requirement in (2) is under \(\mu=\mathbb P_{2r}\). This \(d\) denotes the diagonal, distinct from the row mean in YM-R237.

The covariance kernel \(R(x,y)=\ell(x,y)^2-1\) is positive semidefinite. Indeed the pointwise square is a Gram kernel by tensoring feature vectors. Its rows have integral one, so subtraction of the constant projection preserves positivity. Equivalently, the positive semidefinite kernel of the pointwise square acts as a Markov operator and fixes the constants. In particular
\[
       0\le\iint R(x,y)\mathbf1_B(x)\mathbf1_B(y)\le\beta
                                                                    \tag{4}
\]
for all allowed \(B\). We write \(\langle R,F\rangle=\iint R(x,y)F(x,y)\) for a kernel pairing.

For clarity, positive operator inequalities here give positive semidefinite pointwise matrices of a continuous kernel by approximating finitely many point masses by normalized restrictions to small neighborhoods. Such a kernel has feature vectors obtained from the formal span of the points with that Gram matrix, after quotienting by zero norm and completing. The vectors depend continuously on the point in Hilbert norm, so their span is separable. In the projected Wilson case the kernel \(\ell\) is invariant under separate site gauges on either argument. The feature vectors of gauge-equivalent inputs are therefore identical. The same facts apply to the residual kernel below. The projected transfer keeps all spatial center characters. The allowed events are invariant under site gauges. They need not be invariant under spatial center transformations. Restricting to center-invariant events would leave out tests used below.

### 2. A bound from random signs

Let \(F\) be a Gram kernel of measurable vectors in a separable real Hilbert space. Assume they are invariant under the site gauges in the projected case and each has norm one or zero. Then
\[
                         0\le\langle R,F\rangle\le2\pi\beta .         \tag{5}
\]
To prove it, first work with finite-dimensional vectors \(v_x\). Draw a vector \(g\) of independent standard real Gaussians and take \(f(x)=\operatorname{sign}\langle g,v_x\rangle\) with value zero at zero. This is the difference of two indicators of invariant measurable events. By (4) and the seminorm triangle inequality of \(R\),
\(\iint R f(x)f(y)\le4\beta\). For two nonzero vectors at angle \(\alpha\), rotational symmetry in their plane gives opposite signs with probability \(\alpha/\pi\). The collinear cases follow directly. Thus
\[
              \mathbb E f(x)f(y)=\frac2\pi\arcsin F(x,y)
\]
also for zero vectors. Integrate against \(R\) using boundedness. In the series \(\arcsin v=v+\sum_{n\ge1}c_n v^{2n+1}\), all \(c_n>0\) by integration of the series for \((1-v^2)^{-1/2}\), and the coefficients are summable at one by monotone convergence. Every pointwise positive integer power of \(F\) is Gram by tensor products. Its pairing with \(R\) is nonnegative by summing the scalar quadratic forms of its coordinates. This proves (5).

For infinitely many coordinates, project on the first \(n\) in an orthonormal basis, normalize each nonzero projection to unit length and leave zero projections zero. The resulting measurable, invariant Gram kernels converge pointwise to \(F\), are bounded by one and satisfy (5). Dominated convergence proves the claim. There is no assumption of a Hilbert-space-valued standard Gaussian in infinite dimension. The uniform test (4) covers every finite projection and direction.

### 3. A first estimate without a known large eigenvalue

Take an invariant set \(E\), put \(\varepsilon=\mu(E^c)\), and apply (5) to \(F=\mathbf1_{E\times E}\ell/\sqrt{d(x)d(y)}\). These are the normalized feature vectors on \(E\), set to zero off \(E\). By positivity of \(R\) on \(\mathbf1_E/\sqrt d\),
\[
                 0\le
 \iint_{E\times E}\frac{R(x,y)(\ell(x,y)-1)}{\sqrt{d(x)d(y)}}
                         \le2\pi\beta .
\]
Pointwise \(R(\ell-1)=(\ell-1)^2(\ell+1)\ge0\). Hölder gives
\[
 \begin{split}
 \left(\iint_{E\times E}(\ell-1)^2\right)^3
 &\le(2\pi\beta)^2\iint_{E\times E}
          \frac{(\ell-1)^2}{(\ell+1)^2}\,d(x)d(y)\\
 &\le(2\pi\beta)^2\tau_E^2 .
 \end{split}
\]
The displayed \(d(x)d(y)\) inside the integral is the product of the two diagonal values. The omitted region costs at most \(4\varepsilon\), since \((\ell-1)^2\le\ell^2+1\) and both \(C\) and \(\mu\otimes\mu\) have the given marginals. The full squared difference equals \(2(1-\langle1,A1\rangle)\ge2(1-\lambda)\). Consequently
\[
               1-\lambda\le2\varepsilon+
                         \tfrac12(2\pi\beta\tau_E)^{2/3}.            \tag{6}
\]
Also \(\tau_E\ge\mu(E)\), since
\(\tau_E^2\ge\iint_{E\times E}\ell^2=C(E\times E)\ge\mu(E)^2\)
by the Gram bound and (4).

### 4. A linear estimate from the residual modes

If \(p=0\) the cost vanishes. Otherwise choose a normalized positive top eigenfunction \(v\) of \(A\), put \(u=\lambda v\), and write
\[
       \ell(x,y)=u(x)u(y)/\lambda+L(x,y),\qquad
       s(x)=\int L(x,y)^2d\mu(y)=1-u(x)^2 .
\]
Indeed \(L\) is a continuous positive semidefinite kernel annihilating \(u\) and the full row has second moment one. The top eigenfunction is positive by the strictly positive kernel, taking absolute values in the Rayleigh quotient. Its continuous representative is invariant by the eigenvalue equation. We have \(0\le s\le1,\ \int s\,d\mu=p\). Write \(l(x)=L(x,x)\), with \(\int l\,d\mu=\tau-\lambda\).

The pointwise square of \(L\) is positive semidefinite with row sums \(s\) and total mass \(p\). By Cauchy–Schwarz in its quadratic form this kernel dominates \(s\otimes s/p\) in operator order. Expanding the pointwise square of \(\ell\) now gives
\[
        R\succeq\frac{(s-p)\otimes(s-p)}{p\lambda^2}
                       +\frac2\lambda M_u L M_u ,                  \tag{7}
\]
where \(M_u\) is multiplication by \(u\). The first term equals
\((1-s)\otimes(1-s)/\lambda^2+s\otimes s/p-1\otimes1\).
Both terms are positive semidefinite. Testing the first term on \(\{s>p\}\) yields
\[
        \Delta=\int(s-p)_+d\mu=\int(p-s)_+d\mu
                    \le\sqrt{\beta p\lambda^2},
           \qquad q=\Delta/(p\lambda^2)\le1 .
\]
The bound \(q\le1\) follows separately from \((s-p)_+\le s(1-p)\).

Apply (5) to the normalized residual Gram kernel \(\mathbf1_{E\times E}L(x,y)/\sqrt{l(x)l(y)}\), using zero vectors where \(l=0\). Such rows of \(L\) vanish. Pair this Gram kernel with the second term of (7), which is legitimate by the finite projections from Section 2 and passage to the limit. It follows that
\[
 \begin{split}
 \pi\beta\lambda
 &\ge \iint_{E\times E}
        L(x,y)^2\frac{u(x)u(y)}{\sqrt{l(x)l(y)}}\\
 &\ge\frac1p\left(\int_E \frac{s u}{\sqrt l}\,d\mu\right)^2 .
 \end{split}
\]
The last line uses the same quadratic form bound on the pointwise square of \(L\), first with \(u/\sqrt l\) truncated and zero on zero rows. Nonnegativity permits monotone convergence. Hölder gives
\[
 \left(\int_E(su)^{2/3}d\mu\right)^3\le
                  \left(\int_E\frac{s u}{\sqrt l}d\mu\right)^2
                          \int_E l\,d\mu .
\]
The integrand \((su)^{2/3}/(p\lambda)^{2/3}\) is the weighted geometric mean of \(s/p\) and \((1-s)/\lambda^2\) with weights \(2/3,1/3\). Their minimum is at most one and has integral \(1-q\) on the full space, by the two expressions for \(\Delta\). Hence
\[
            \boxed{\displaystyle
       \pi\beta\int_E l\,d\mu\ge p\lambda(1-q-\varepsilon)_+^3,
           \qquad\beta\ge p\lambda^2 q^2.}                         \tag{8}
\]
This is where a binary test of the distribution of the residual energy helps. Bounding the second term of (7) alone would not control how closely it overlaps the top eigenfunction.

### 5. Explicit constants and a converse

On the whole space, divide the first bound in (8) by \(\pi\), substitute \(\int l\,d\mu=\tau-\lambda\), and add \(\lambda\) times the second bound. Dividing by \(p\) gives
\[
           \frac{\beta\tau}{p}
                  \ge\lambda\left(\lambda^2q^2+
                                           (1-q)^3/\pi\right).     \tag{9}
\]
We use \(\pi<10/3\), since the regular circumscribed octagon gives \(\pi<8(\sqrt2-1)<10/3\). In both tangent comparisons below first bound \((1-q)^3/\pi\) from below by \((3/10)(1-q)^3\) by nonnegativity. Only then use the tangent. If \(\lambda\le3/4\), (6) gives
\[
       \frac{p}{\beta\tau}
          \le\frac{\pi(1+\lambda)}{\sqrt{2(1-\lambda)}}
          \le\frac{7\pi}{2\sqrt2}<9 .
\]
For \(\lambda\ge3/4\), the tangent to \((1-q)^3\) at \(1/3\) gives
\[
 \lambda^2q^2+(1-q)^3/\pi\ge
                \tfrac9{16}q^2+\tfrac29-\tfrac25q
                         \ge34/225 .
\]
Multiplying by \(3/4\) gives \(17/150>1/9\). Thus \(p\le9\beta\tau\) always. If \(\lambda\ge19/20\), the tangent at \(1/4\) instead gives
\[
 \lambda^2q^2+(1-q)^3/\pi\ge
              \tfrac9{10}q^2+\tfrac{81}{320}-\tfrac{81}{160}q
                              \ge1863/10240 .
\]
Multiplication by \(19/20\) gives more than \(1/6\), so \(p\le6\beta\tau\) in this range. The premise of (1) gives \(p\le9/256\) first, hence \(\lambda>19/20\) and then \(p\le6/256\). By (3) this yields \(K_{2r}\le2p/(1-p)\le12/250<1/20\).

For (2), (6) gives \(1-\lambda<1/64+1/32=3/64<1/20\), using \(2\pi/512<1/64\). Also \(\tau_E\ge127/128\), hence \(\beta\le1/508\). If \(p\ge1/41\), (8) implies \(q^2\le410/4572<9/100\) because \(\lambda^2>9/10\). Thus \(1-q-\varepsilon>2/3\) and
\[
            \frac{10}{3\cdot512}>\pi\beta\tau_E
              \ge\pi\beta\int_E l\,d\mu
              >\frac1{41}\frac{19}{20}\frac8{27} .
\]
This is impossible. Consequently \(p<1/41\), so \(K_{2r}\le-2\log(1-p)<2\log(41/40)<1/20\) by (3). These two criteria use the same global event supremum. The localization in (2) concerns the diagonal integral only.

For the converse take an allowed event and its associated binary partition \(\{B,B^c\}\). Let \(P_{ij}\) be its two-end table under \(C\) and set \(H_{ij}=\sqrt{P_{ij}}\). The table is symmetric. Each entry of \(H\) is the Hilbert–Schmidt norm of the corresponding block of \(A\) between the two parts. Expand the trace of \(A^4\) over the four successive block indices. The absolute value of each trace is at most the product of the four Hilbert–Schmidt norms by Cauchy–Schwarz and the operator norm bound by the Hilbert–Schmidt norm. Hence
\[
    e^{-K_{2r}}\le{\rm Tr}\,H^4=1-2(\det H)^2 .
\]
Here \(H\) is real symmetric and \({\rm Tr}\,H^2=1\). The covariance of this event equals
\[
       \det P=(\det H)(\sqrt{P_{11}P_{22}}+P_{12})
                                             \le(\det H)/2 ,
\]
by (4) and the arithmetic-geometric mean inequality, including zero masses. Taking a supremum proves
\[
                      K_{2r}\ge-\log(1-8\beta^2).                    \tag{10}
\]
For a two-state symmetric Markov transfer with uniform marginal and second eigenvalue strictly between zero and one, the two singleton blocks give equality in both steps. Here the supremum is over all events on the two-state space.

### 6. Dependence on the diagonal and the absolute error

The following examples use abstract positive transfers. Their rules are allowed to vary with size. They test the strength of inferences from the proposed quantities.

**Retaining one coordinate.** Take the uniform product on \(b\) coordinates with \(n\) symbols each, \(b\) even. One step with probability \(2^{-1/r}\) retains a uniformly chosen coordinate and refreshes all others independently. Otherwise it refreshes all coordinates. This gives a strictly positive, reversible, positive semidefinite Markov transfer, a mixture of conditional expectation projections. For two states write
\[
  z_i=n\mathbf1_{\{x_i=y_i\}}-1,\qquad
  \sigma=1/(2b^r),\qquad D_1=b(n-1).
\]
The kernels \(z_i\) are orthogonal projections onto the centered one-coordinate spaces. The nonconstant part of \(T^r\) is \(\sigma\sum_i z_i\), and all higher interactions vanish. Thus
\[
  S_{2r}=1+D_1\sigma^2,\quad S_{4r}=1+D_1\sigma^4,\quad
  \tau=(1+D_1\sigma)/\sqrt{1+D_1\sigma^2}.
\]
The ring marginal is uniform. Using \(z_i^2=(n-2)z_i+n-1\) pointwise, the nonconstant eigenvalues of the squared pair density are
\[
       \rho_1=\frac{2\sigma+(n-2)\sigma^2}{1+D_1\sigma^2},
       \qquad
       \rho_2=\frac{2\sigma^2}{1+D_1\sigma^2}
\]
on one-coordinate and two-coordinate centered products, respectively, and zero elsewhere. The products \(z_i z_j\) with distinct indices are the projections onto those two-coordinate spaces by product measure. Since \(\rho_1\ge\rho_2\), any indicator covariance is at most \(\rho_1/4\). For even \(n\) a half-alphabet event on one coordinate attains it.

For \(b\to\infty\) and integer \(r\ge2\), even if \(r\) varies, three consequences follow by substitution.

- With \(n=b^{2r-1}\), \(\beta\sim1/(20b)\), \(\tau\sim b^r/\sqrt5\) and \(K_{2r}\to2\log(5/4)\). Small absolute binary covariance alone permits a fixed positive cost.
- With \(n=b^r\), \(\tau\sim b/2\), \(\beta\sim5/(16b^r)\) and \(K_{2r}\sim1/(2b^{r-1})\). Thus \(\beta\tau\to0\) and \(K_{2r}/(\beta\tau)\to16/5\). No uniform linear bound with a factor \(o(\tau)\) instead of \(\tau\) is possible even in this small-error regime.
- With \(n=b^{r-1}\), \(\tau\to3/2\), \(\beta\sim1/(4b^r)\) and \(K_{2r}\sim1/(2b^r)\). Hence at bounded diagonal mean one cannot generally replace the leading linear scale in \(\beta\) by \(o(\beta)\).

**A localized diagonal.** Use one common point of base probability \(1-v\) and \(N\) other points of total base probability \(v=N^{-2}\), equally divided. Let \(\Pi\) be averaging in this base measure and
\[
          T=\Pi+\sigma^{1/r}({\rm Id}-\Pi),\qquad \sigma=N^{-3/5}.
\]
Then \(S_{2r}=1+N\sigma^2,\ S_{4r}=1+N\sigma^4,\ \tau=(1+N\sigma)/\sqrt{1+N\sigma^2}\sim N^{2/5}\). Write \(E\) for the common point. For a point of base probability \(w\) the diagonal of \(T^{2r}\) in kernel convention is \(1-\sigma^2+\sigma^2/w\). Thus
\[
 \mu(E^c)=\frac{v(1-\sigma^2)+N\sigma^2}{1+N\sigma^2}\sim N^{-1/5},
 \qquad
 \tau_E=\frac{(1-v)(1-\sigma)+\sigma}{\sqrt{1+N\sigma^2}}\longrightarrow1 .
\]
Every event or its complement lies inside \(E^c\), so \(\beta\le\mu(E^c)\). The pair probability of \(E^c\times E\) is \(v(1-v)(1-\sigma)^2/S_{2r}\) since the two states differ. The covariance for \(E^c\) is therefore asymptotic to \(\mu(E^c)\), by subtracting that crossing probability and \(\mu(E^c)^2\). This gives \(\beta\tau\to\infty\) while \(\beta\tau_E\to0\) and \(K_{2r}\to0\). In this case (2) eventually applies and (1) does not.

### 7. Physical use and scope of the tests

In this section \(u\) denotes a reference width, independently of the function used in Section 4. For the projected Wilson case choose even \(m=LM=2r\), spatial sides \(2m\), and reference width \(u=b_0 M\ge2\) an integer, \(L\ge2b_0\). Suppose the cost of period \(u\) at spatial sides \(2u\) is at most \(B\) at the same coupling \(t\sim a_0\log M\), \(a_0>0\). Then YM-R165 (1) gives
\[
            K_r\le D=(2L/b_0-1)^3 B,\qquad \tau\le e^{D/2}.
\]
Thus \(\beta\le e^{-D/2}/256\) on this one opposite pair suffices. The alternative (2) needs no reference if its diagonal premise can be obtained directly. Either set of simultaneous hypotheses on arbitrarily fine meshes at one fixed multiplier gives \(K_m<1/20<\log(53/50)\) there. A sufficient asymptotic version uses fixed \(B,b_0\) and arbitrarily large fixed \(L\) with the common reference and \(\beta e^{D/2}\) tending to zero along their qualifying fine meshes in the successive limits.

At a fixed multiplier with the stated reference bound the sufficient covariance tolerance is independent of mesh. The sufficient tolerance can decrease exponentially in \(L^3\) as \(L\) grows. Even a decay estimate exponential in \(L\) would not in general suffice for this particular use of the global reference. The stated input is a **uniform** bound over measurable invariant events. An alternative proof can bound the required sign averages and the imbalance event directly, keeping the nonnegative covariance of each fixed indicator used elsewhere. A fixed collection of tested indicators does not supply it.

## Not done / not checked

GAP: No small covariance or diagonal estimate of the required strength is proved for the physical Wilson law. Binary tests use both opposite slices of the same ring. Changing the law to a stationary or open path, choosing the event after seeing a realization or retaining only selected smooth observables would require separate estimates. The abstract chains have no four-dimensional locality or gauge structure of the Wilson kind. No continuum construction or physical mass gap follows.

## Resume here

Look for a uniform bound on the binary covariance in an unconditioned periodic field. If estimating only the sign averages in the proof, keep the event \(\{s>p\}\) from (7), the two distinct Gram kernels and their finite projection limits. A localized application should track the diagonal integral specifically in the actual ring marginal.
