# YM-R228 | Calibrating the average log heat diagonal

## Result

For the free scalar field on the same rectangular tori as YM-R227, write \(D\) for the nonnegative generator of \(\int|\nabla f|^2\,d\mu\), and \(k_\beta\) for the kernel of \(e^{-\beta D}\) **relative to the probability law** \(\mu\). Put
\[
       H(\beta)=\int\log k_\beta(x,x)\,d\mu(x),\qquad
       T(\beta)=\log\operatorname{Tr}e^{-\beta D}.
\]
These are heat quantities on field configurations. We reserve \(T\) here for the log heat trace. The transfer operator advancing a lattice time slice plays no role in the calculation.

Use periods \(m,2m,2m,2m\), with even \(m=LM\ge8\) and positive integers \(L,M\). For the Gaussian with precision \(t(\Delta+M^{-2}I)\) put
\[
             s=t\beta,\qquad u=s/M^2,\qquad R=m/\sqrt s .
\]
For any fixed \(C>0\), uniformly on \(1\le s\le C m^2\),
\[
          H(\beta)\asymp_C T(\beta)\asymp_C R^4 e^{-u},
       \qquad T(\beta)-H(\beta)\asymp_C R^4 e^{-2u}.                 \tag{1}
\]
Here and below \(\asymp\) means upper and lower bounds by positive constant factors, with the indicated dependencies. For this scalar with the mass \(1/M\) put in by hand, the proposed budget with a bounded decaying function of \(u\) has the right powers at both ends of the range from a constant times \(m^2/\log^2 m\) to a constant times \(m^2\) in \(s\). For all nondegenerate finite Gaussians with the ordinary gradient, \(T/2\le H\le T\) with both factors sharp in limits.

Deleting the constant mode of the massless field still leaves an obstruction to decay in \(u\). Pinning just one site produces a different answer. For \(M\ge L\) the first local scalar example of YM-R221 also fails the budget as \(M\) increases at fixed \(L\), because of the number of low modes. A smooth compact product example satisfies the budget while \(T\) grows like the full number of sites at the upper time for every fixed \(L\). Its slow modes are concentrated in a set of small one-site probability.

## Labels

**conjectured**. Paper calibrations awaiting independent review. The gradients are ordinary Euclidean gradients or the intrinsic gradients on circles. No gauge restriction or Wilson estimate is inferred. No numerical measurements or formal replay.

## Evidence

### 1. One Gaussian coordinate and three heat quantities

In a Euclidean Gaussian of positive precision matrix \(Q\), an orthogonal change of coordinates preserves the energy. A coordinate of precision \(\lambda>0\) becomes standard normal after scaling by \(\sqrt\lambda\). The generator on that coordinate is \(\lambda(-\partial_z^2+z\partial_z)\), by integration by parts in standard normal probability \(\gamma\). Put \(q=\beta\lambda\) and \(r=e^{-q}\). The transition sends \(z\) to \(rz+\sqrt{1-r^2}\,G\) with \(G\) an independent standard normal, as follows by differentiating this Gaussian average in time. Its diagonal relative to \(\gamma\) is
\[
        k_\beta(z,z)=\frac1{\sqrt{1-r^2}}
                       \exp\!\left(\frac{r}{1+r}z^2\right).
\]
Consequently this coordinate contributes
\[
 \begin{aligned}
       h(q)&=-\tfrac12\log(1-r^2)+\frac{r}{1+r}
                &&\text{to }H(\beta),\\
       \ell(q)&=-\log(1-r)
                &&\text{to }T(\beta).
 \end{aligned}                                                        \tag{2}
\]
Indeed \(\mathbb E_\gamma z^2=1\) and the integral of the diagonal is \(1/(1-r)\) by the Gaussian square moment. This is the trace by the squared Hilbert–Schmidt norm of the reversible half-time transition. Equivalently, on the Hermite polynomials the eigenvalues are \(1,r,r^2,\ldots\), by averaging the generating function \(\exp(az-a^2/2)\). Products multiply the kernels and traces, so both expressions add over **all** coordinates with multiplicity. The zero eigenvalue of \(D\) on constants contributes one to the trace and is included throughout.

For comparison let \(I(\tau)\) denote the mutual information between a stationary sample and its heat output at elapsed time \(\tau\). On the same coordinate it is \(-\tfrac12\log(1-e^{-2\tau\lambda})\) by subtracting the conditional Gaussian entropy from the marginal entropy. Thus for this Gaussian \(I(\beta/2)=T(\beta)/2\), whereas \(I(\beta)\) omits the second term of \(h\). These time conventions matter when using a squared transition norm.

As \(r\) increases from zero, the derivative of \(h-\ell/2=r/(1+r)-\tfrac12\log(1+r)\) is \((1-r)/(2(1+r)^2)\). Also
\[
  \ell(q)-h(q)=\operatorname{artanh}r-\frac{r}{1+r},
  \qquad \frac{d}{dr}(\ell(q)-h(q))
                 =\frac{1}{1+r}\frac{d}{dr}\big(-\log(1-r^2)\big).
\]
Both differences start at zero. Thus
\[
      \tfrac12 T(\beta)\le H(\beta)\le T(\beta),\qquad
      \tfrac12 T(2\beta)\le T(\beta)-H(\beta)\le T(2\beta).          \tag{3}
\]
As \(q\downarrow0\), \(h(q)=\tfrac12\log(1/q)+(1-\log2)/2+O(q)\) and \(\ell(q)=\log(1/q)+O(q)\). As \(q\to\infty\), both are equivalent to \(e^{-q}\) and the difference is equivalent to \(e^{-2q}\). This verifies sharpness of the ratios for one coordinate. The general Jensen bound \(H\le T\) alone does not give the other inequalities in (3).

### 2. Uniform torus bounds with the constant field mode isolated

Use the positive nearest-neighbor Laplacian \(\Delta\) with quadratic form \(\sum_{x,i}(f(x+e_i)-f(x))^2\) on the lattice. For a general mass \(\eta>0\) put \(v=s\eta^2\). The dimension is \(N=8m^4\), and
\[
 \lambda_k=4\sin^2(\pi k_0/m)+4\sum_{i=1}^3\sin^2(\pi k_i/(2m)),
       \qquad 4|k|^2/m^2\le\lambda_k\le4\pi^2 |k|^2/m^2
\]
using integer representatives in the centered half-open period intervals. Counting both labels of a nonreal conjugate pair counts the real multiplicity correctly. Formula (2) gives \(T=\sum_k\ell(v+s\lambda_k)\) and \(H=\sum_k h(v+s\lambda_k)\). The Fourier index \(k=0\) is a fluctuating spatial-temporal constant **field** with precision \(t\eta^2\). It contributes \(\ell(v)\) and \(h(v)\), respectively, in addition to the other modes.

For \(1\le s\le C m^2\) the nonzero indices give
\[
 \begin{split}
      T(\beta)-\ell(v)&\asymp_C R^4 e^{-v},\\
      H(\beta)-h(v)&\asymp_C R^4 e^{-v}.
 \end{split}                                                        \tag{4}
\]
The sums over nonzero indices satisfy the same bounds at \(v=0\), with the constant coordinate first deleted and no infinite term subtracted. For the upper estimate, expand the positive series for \(\ell\) and use
\[
       \sum_{k\ne0} e^{-n s\lambda_k}
              \le\sum_{k\in\mathbb Z^4\setminus\{0\}}
                       e^{-4n|k|^2/R^2}
              \le C_1 R^4/n^2,\qquad n\ge1 .                       \tag{5}
\]
For \(n/R^2\le1\), bound each one-dimensional sum by one plus its Gaussian integral. For \(n/R^2\ge1\), extract \(e^{-2n/R^2}\) and sum \(e^{-2|k|^2}\). The expansion then costs at most \(C_1 R^4\sum_{n\ge1}e^{-nv}/n^3\). For the lower bound use \(h(q)\ge e^{-q}/2\). If \(R\ge8\), the cube \(|k_i|\le\lfloor R/4\rfloor\) contains at least a fixed positive multiple of \(R^4\) nonzero indices with \(s\lambda_k\) bounded. Here \(R\le m\). For \(C^{-1/2}\le R<8\), one spatial unit frequency suffices because \(s\lambda_k\le C\pi^2\) there. This proves (4).

For \(\eta=1/M\), \(v=u\) and \(R=L/\sqrt u\). For \(0<u\le1\), the zero term is at most \(C_2(1+\log(1/u))\), absorbed by \(R^4 e^{-u}\) since \(L\ge1\). For \(u\ge1\), it is at most \(C_3 e^{-u}\), and \(R\ge C^{-1/2}\) in the stated window. This proves (1) by (3), using \(2C\) for the doubled heat time. The upper bound even holds for every \(s>0\) in the form
\[
                 H(\beta)\le T(\beta)
                          \le C_4 R^4(1+u^2)e^{-u},
\]
by (5) and \(R^4 u^2=L^4\ge1\). A mass with \(M\eta\ge c_0>0\) has the analogous upper bound with constants depending on \(c_0\) and decay \(e^{-c_0^2u}\), by monotonicity.

### 3. The two ends of the heat window

For \(s=c m^2/\log^2 m\), \(c>0\) fixed, and \(M\to\infty\) at fixed \(L\), one has \(R=\log m/\sqrt c\to\infty,\ s\to\infty,\ u\to0\). At mass \(1/M\),
\[
 \begin{split}
      T(\beta)/R^4&\longrightarrow\frac{\zeta(3)}{2\pi^2},\\
      H(\beta)/R^4&\longrightarrow
           \frac1{2\pi^2}\left(\frac{\zeta(2)}2+\frac{\zeta(3)}8\right).
 \end{split}                                                        \tag{6}
\]
In particular \(H/T\to\zeta(2)/(2\zeta(3))+1/8\). The two leading terms are of order \((\log m)^4\) at this end of the window.

Indeed for each fixed positive integer \(n\),
\[
       R^{-4}\sum_{k\ne0}e^{-ns\lambda_k}
                  \longrightarrow
       \int_{\mathbb R^4}e^{-n\pi^2(4x_0^2+x_1^2+x_2^2+x_3^2)}\,dx
                  =\frac1{2\pi^2 n^2}.
\]
Use \(x=k/R\), the sine expansion uniformly on bounded \(x\) since \(R/m\to0\), and the Gaussian lower comparison on \(s\lambda_k\) for tails. The omitted single grid point has weight \(R^{-4}\). In (2) expand \(\ell(q)=\sum_{n\ge1}e^{-nq}/n\) and
\[
       h(q)=\sum_{n\ge1}(-1)^{n-1}e^{-nq}
                      +\tfrac12\sum_{n\ge1}e^{-2nq}/n .
\]
The nonzero-mode sums after division by \(R^4\) have a summable absolute majorant by (5). The zero terms divided by \(R^4\) vanish. Separating even and odd indices gives (6), with \(\zeta(p)=\sum_{n\ge1}n^{-p}\).

At \(s=c m^2\) instead, \(u=c L^2\). For either \(f=h\) or \(f=\ell\), the limit at fixed \(L\) is
\[
 \lim_{M\to\infty}\sum_k f(u+s\lambda_k)
   =\sum_{k\in\mathbb Z^4}
           f\!\left(cL^2+c\pi^2(4k_0^2+k_1^2+k_2^2+k_3^2)\right).     \tag{7}
\]
Extend the finite sums by zero and dominate by a constant depending on \(c\) times \(e^{-4c|k|^2}\). Then, sending \(L\to\infty\), both right sides are equivalent to \(e^{-c L^2}\) times the sum of \(e^{-c\pi^2(4k_0^2+k_1^2+k_2^2+k_3^2)}\) over \(\mathbb Z^4\). The order of the two limits is explicit.

### 4. Zero-mode choices and a family with too many low modes

The unmodified real massless Gaussian on the torus is not a probability law, since the integration over the constant field is infinite. Three modifications have different behavior.

* **Set the mean to zero.** Use the intrinsic Euclidean gradient on that subspace. Formula (4) at \(v=0\) gives \(H\asymp_C R^4\). At \(s=c m^2\) the ratio \(H/R^4\) has a positive lower bound independent of \(L\) although \(u=c L^2\to\infty\). This excludes a common decaying factor in that regime.
* **Keep a small positive mass.** If \(M\eta\to0\), then \(s=c m^2\) gives \(v=c L^2(M\eta)^2\to0\) for each fixed \(L\). The zero term alone diverges like \(\tfrac12\log(1/v)\) in \(H\) and \(\log(1/v)\) in \(T\). The other terms stay bounded by (4).
* **Fix one site to zero.** Use the gradient on the free sites and mass zero. The least eigenvalue of the restricted lattice Laplacian before the factor \(t\) is of order \(m^{-4}\). Indeed the test equal to one except at the pin has energy bounded by eight and squared norm \(N-1\). Conversely, for \(f(0)=0\), with spatial-temporal average \(\bar f\) and counting-measure Fourier normalization in an orthonormal basis, Cauchy–Schwarz gives
\[
      |\bar f|^2
        \le \left(\frac1N\sum_{k\ne0}\lambda_k^{-1}\right)
                            \langle f,\Delta f\rangle
        \le C_5\langle f,\Delta f\rangle .
\]
The last estimate uses \(\lambda_k\ge4|k|^2/m^2\) and \(\sum_{0<|k|\le2m}|k|^{-2}=O(m^2)\) in four dimensions by summing in shells. Also \(\|f-\bar f\|^2\le (m^2/4)\langle f,\Delta f\rangle\). Adding \(N|\bar f|^2\) gives the lower eigenvalue bound. By the min–max principle each ordered eigenvalue of the restriction is at least the corresponding unrestricted one, so after the first mode the remaining sum is at most the nonzero-mode sum in (4). Therefore at \(s=c m^2\) the pinned law gives
\[
                      H=\log m+O_c(1),\qquad
                      T=2\log m+O_c(1).
\]

A different obstruction occurs in the first scalar example of YM-R221, with precision
\[
     t\left(M^{-2}I+\frac{M^{-2}}4\sum_i\Delta_i+
                                   \frac1{64}\sum_{i<j}\Delta_i\Delta_j\right)
\]
on the same four-torus. Here \(\Delta_i\) is the positive Laplacian in direction \(i\). For \(1\le s\le C m^2\) and \(M\ge L\), one has
\[
              H\asymp_C T\asymp_C \frac{m^4}{s}e^{-u}.              \tag{8}
\]
In particular \(H\) grows like \(m^2\) at fixed \(L\) and \(s=c m^2\), despite the same least precision \(t/M^2\) as in the ordinary massive field.

To see (8), put \(P=m/s^{1/4}\) and let \(Q_k\) be the heat exponent on frequency \(k\), namely \(s\) times the symbol inside the parentheses. Throughout the cube \(|k_i|\le P/4\), the pair-product contribution is bounded by a constant. The first-difference contribution is at most a constant times \(\sqrt s/M^2\le\sqrt C\,L/M\). Hence \(Q_k\le u+O_C(1)\) there. The cube has at least a constant times \(P^4\) indices, giving the lower bound by (2).

For the upper bound, the axes, including the origin, cost at most \(O(m)\ell(u)\). This is \(O_C(P^4 e^{-u})\) since \(u\ge1/M^2\), \(P^4\ge m^2/C\) and \(\ell(u)\le C_6 e^{-u}(1+\log M)\) here. Off the axes, choose one index of maximal absolute value \(j\ge1\), with three remaining indices \(k'\ne0\). The mixed differences give \(Q_k-u\ge c_1 j^2|k'|^2/P^4\). In the \(n\)-th exponential of the logarithm series take \(P_n=P/n^{1/4}\). The contribution without \(e^{-nu}\) from \(j\le P_n\) is \(O(P_n^4)\) by counting the cube. For \(j>P_n\) the remaining three-dimensional Gaussian sum over \(k'\ne0\) is at most \(C_7(P_n^2/j)^3\), by the same comparison as (5) in three dimensions. The sum over \(j>P_n\) is \(O(P_n^4)\) also for \(P_n<1\), when \(P_n^6\le P_n^4\). The full series costs at most a constant times \(P^4\sum_{n\ge1}e^{-nu}/n^2\). This proves (8) without using a transfer estimate.

### 5. A compact smooth example with rare slow modes

The factor-two comparison for Gaussians can fail strongly for ordinary gradient forms with smooth positive densities. We give an example with one circle per site. The reference law is an independent product and has no Wilson interaction. The density prescribed below depends on \(M\) alone, hence on the coupling at \(t=a_0\log M\), and is the same at all volumes at that coupling. Use the same \(t=t(M)\sim a_0\log M\) independently of the multiplier in the uniform bounds below.

#### One-site geometry

Use the flat circle of length four, written \(-2\le x\le2\) with ends identified. For integer \(M\ge2\) set
\[
            \epsilon=M^{-20},\qquad \delta=\epsilon M^{-4}=M^{-24}.
\]
Take an even smooth positive weight \(w\) equal to one on \(A=\{|x|\le1/2\}\) and equal to \(\epsilon\) on \(B=\{|x|\ge3/2\}\). On each intervening unit interval, moving from \(A\) to \(B\), decrease from one to \(\delta\) in length \(\delta\), stay at \(\delta\) for length \(1-2\delta\), then increase from \(\delta\) to \(\epsilon\) in length \(\delta\). Use monotone smooth transitions flat at both ends, for example by rescaling an integrated smooth nonnegative bump of integral one supported inside \((0,1)\).

Let \(d\pi=w\,dx/Z\). Each neck has unnormalized mass at most \(\delta+\delta+\epsilon\delta\), and \(Z=1+\epsilon+O(\delta)\). Thus
\[
 \pi(B)=\epsilon/Z,\qquad
 p:=\pi(A^c)=(\epsilon+O(\delta))/Z\asymp\epsilon,\qquad
 \pi(A^c\setminus B)=O(\delta).
\]
Use \(\int|f'|^2\,d\pi\) and its generator \(D_1=-w^{-1}(w f')'\). In this example there is no extra factor \(t\) multiplying the energy. Order its eigenvalues as \(0=\lambda_0<\lambda_1\le\lambda_2\le\cdots\), with real orthonormal eigenfunctions \(\varphi_j\), \(\varphi_0=1\). At each fixed \(M\), positivity and smoothness on the circle give equivalent weighted and ordinary Sobolev norms, compact embedding into \(L^2\), and smooth eigenfunctions by the differential equation. We claim uniform bounds for large \(M\),
\[
     \lambda_1\asymp\delta/\epsilon=M^{-4},\qquad
     \lambda_j\ge c_2 j^2\quad(j\ge2),\qquad
     \int_A\varphi_1^2\,d\pi=O(\epsilon).                           \tag{9}
\]

#### Separation of the slow coordinate

Use a test zero on \(A\), one on \(B\), constant through the transitions and linear through each middle part of a neck. Its energy is \(O(\delta)\) since \(1-2\delta\ge1/2\), while its variance is at least \(\pi(A)\pi(B)\). This proves the upper bound on \(\lambda_1\). For a converse use the two-point integral for variance. If both points are in \(A\), Cauchy–Schwarz along \(A\) bounds the squared difference by a constant times the energy. Otherwise a circle path of length at most four gives at most \(C_8/\delta\) times the energy, by the global density lower bound. The latter cases have total probability at most \(2p\), proving a Poincaré coefficient \(O(\epsilon/\delta)\).

For higher eigenvalues split the circle into the four arcs from the centers \(0,2\) of \(A,B\) to the two points \(1,-1\) in the necks. Each arc has length one and the weight is nonincreasing in that orientation. Split each arc into \(n\) equal pieces and impose \(f=0\) at the starting point of each piece. These are at most \(4n-2\) scalar conditions since the two centers are each used twice. In oriented coordinates on a piece of length \(d=1/n\), Cauchy–Schwarz and monotonicity give
\[
        w(x)|f(x)|^2\le x\int_0^x w(y)|f'(y)|^2\,dy
                       \qquad (0\le x\le d).
\]
After integration and summation, the Rayleigh quotient on this subspace is at least \(n^2\). These are conditions on the form domain \(H^1\), where values are defined. The span of the first \(4n-1\) eigenfunctions contains a nonzero vector satisfying them, since there are at most \(4n-2\) conditions. Thus \(\lambda_{4n-2}\ge n^2\) by min–max. Choosing \(n=\lfloor(j+2)/4\rfloor\) proves the second bound in (9).

The slow eigenvalue is consequently simple for large \(M\). Reflection commutes with \(D_1\), so \(\varphi_1\) is even or odd. An odd eigenfunction vanishes at both centers, hence has energy at least one by the \(n=1\) estimate. The slow eigenfunction is even. On \(A\) the weight is constant, so the equation gives \(\varphi_1(x)=a\cos(\sqrt{\lambda_1}x)\), with the cosine at least \(1/2\) for large \(M\). By centering,
\[
       \left|\int_A\varphi_1\,d\pi\right|
           =\left|\int_{A^c}\varphi_1\,d\pi\right|
           \le\sqrt p .
\]
The coefficient \(a\) is therefore \(O(\sqrt\epsilon)\), proving (9).

For later use the mass of \(\varphi_1^2\,d\pi\) on \(B\) tends to one. Indeed the path difference estimate above and its norm one give \(\|\varphi_1\|_\infty\le1+C_9\sqrt{\lambda_1/\delta}=O(\epsilon^{-1/2})\). The two necks cost at most \(O(\delta/\epsilon)=o(1)\). On \(B\) the same even cosine argument centered at 2 now gives \(\varphi_1^2\asymp 1/\epsilon\) throughout \(B\).

#### Average logarithm and trace

For \(\beta\ge1\) write \(r=e^{-\beta\lambda_1}\) and \(J=\sum_{j\ge2}e^{-\beta\lambda_j}\le C_{10}e^{-c_3\beta}\). The one-site diagonal is
\[
        k_\beta(x,x)=1+r\varphi_1(x)^2+
                          \sum_{j\ge2}e^{-\beta\lambda_j}\varphi_j(x)^2.
\]
At fixed \(M\) the series converges uniformly by (9) and the path bound \(\|\varphi_j\|_\infty\le1+C_9\sqrt{\lambda_j/\delta}\), so this is indeed the heat kernel diagonal. Let \(H_1,T_1\) denote the one-site quantities. Jensen separately on \(A\) and \(A^c\) gives
\[
 \begin{split}
  H_1
   &\le (1-p)\log\!\left(1+\frac{O(\epsilon)r+J}{1-p}\right)
              +p\log\!\left(1+\frac{r+J}{p}\right)\\
   &\le C_{11}\big(\epsilon r+\epsilon\log(1+r/\epsilon)+J\big)
     \le C_{12}\big(\sqrt{\epsilon r}+e^{-c_3\beta}\big),\\
  T_1&=\log(1+r+J).
 \end{split}                                                        \tag{10}
\]
The middle inequality can be obtained by paying \(J\) separately on each set via \(\log(1+x+y)\le\log(1+x)+y\). For the last use \(\log(1+x)\le2\sqrt x\). Conversely the contribution from \(B\) alone is at least \(c_4\epsilon\log(1+c_5 r/\epsilon)\) since the diagonal is everywhere at least one.

On the product of \(N=8m^4\) circles, heat kernels factor and \(H=N H_1,\ T=N T_1\). At \(s=t\beta=c m^2\), fixed \(L\), and \(t\sim a_0\log M\) with \(a_0>0\), one has \(\beta\to\infty,\ \beta\lambda_1\to0\), and \(J=o(\epsilon)\). Use the middle upper bound in (10) together with the lower bound from \(B\). Consequently
\[
         H\asymp m^4\epsilon\log(1/\epsilon)\longrightarrow0,
           \qquad T/(8m^4)\longrightarrow\log2 .                   \tag{11}
\]
The gap on the product is \(\lambda_1\asymp M^{-4}\) by tensorization, and each site supplies a slow eigenfunction. This is much slower than \(t/M^2\). Here \(Np=O(L^4 M^{-16})\to0\) for fixed \(L\). The rare wells are unlikely even collectively on the whole torus. In this product calculation the relevant size in (11) is the total \(m^4\epsilon\log(1/\epsilon)\), and a small one-site probability alone would not suffice for decay. This is not a general necessary rarity threshold for correlated fields.

In fact a common decaying budget holds for this example throughout the proposed window. By (9)–(10),
\[
   H/R^4\le C_{13}s^2
      \left(M^{-10}e^{-c_6 s/(t M^4)}+e^{-c_3 s/t}\right).
\]
For large \(M\) and \(s\ge c m^2/\log^2 m\), \(s\ge t^2\) uniformly in \(L\ge1\), since \(m/\log m\) increases for \(m\ge M>e\) and \(M/\log M\) dominates \(\log M\). The second term is thus bounded by \(C_{14}e^{-c_7\sqrt u}\) after absorbing \(s^2\) into \(e^{-c_3\sqrt s}\). For the first term use \(t\le C_{15}M^{1/2}\). It is bounded by
\[
      C_{16}u^2 M^{-6}e^{-c_8 u/M^{5/2}}
           \le C_{17}\min\{u^2,u^{-2/5}\}.
\]
For the large-\(u\) bound use boundedness of \(v^{12/5}e^{-c_8 v}\) with \(v=u/M^{5/2}\). Thus a bounded function of \(u\) tending to zero suffices, even though the log trace violates such a budget by (11).

### 6. A test for concentration of a heat band

There is a general way to distinguish the behaviors above. Suppose the diagonal has an orthonormal spectral expansion
\[
           k_\beta(x,x)=1+Z(x)+Y(x),\qquad
           Z(x)=\sum_{j\in B}e^{-\beta\lambda_j}|f_j(x)|^2 ,
\]
where \(B\) is a finite selection of nonconstant modes and \(Y\) collects all remaining nonconstant terms. The underlying measure is a probability. This calculation also applies to the diagonal of heat restricted to an invariant subspace containing constants, whenever it has this expansion. Write \(S=\int Z>0,\ J=\int Y<\infty\) and assume \(V=\int Z^2<\infty\).

A lower bound follows by averaging with respect to the probability of density \(Z/S\). The function \(g(z)=\log(1+z)/z=\int_0^1(1+az)^{-1} da\), extended by one at zero, is convex and decreasing on \(z\ge0\). Thus
\[
              H\ge\int\log(1+Z)
                    \ge S g(V/S)=\frac{S^2}{V}\log(1+V/S).          \tag{12}
\]
If each normalized mode in the sum satisfies \(\|f_j\|_4^4\le C_*\), the \(L^2\) triangle inequality gives \(V\le C_* S^2\). Consequently
\[
       H\ge C_*^{-1}\log(1+C_* S),\qquad
       \# B\le e^{\beta\Lambda}
                    \frac{e^{C_*H}-1}{C_*}
                \quad\text{when }\lambda_j\le\Lambda\text{ on }B .
\]
This needs fourth moments of the field heat eigenfunctions. A bound on transfer eigenfunctions refers to a different operator.

Conversely, let \(E\) have probability \(0<p<1\) and put \(\eta=\int_{E^c}Z\). Since \(\log(1+Z+Y)\le\log(1+Z)+Y\), Jensen on \(E\) and the linear bound on \(E^c\) give
\[
                H\le J+\eta+p\log\big(1+(S-\eta)/p\big).           \tag{13}
\]
For the one-site circle take \(E=A^c\) and just the slow eigenfunction in the band. Then \(\eta=O(\epsilon r)\) by (9), giving the scale in (10). Moreover \(\|\varphi_1\|_4^4\asymp1/\epsilon\) by the estimate on the small plateau in Section 5 and the global supremum estimate. Thus no constant independent of the rarity parameter is available in the fourth-moment comparison there.

## Not done / not checked

GAP: the Gaussian and circle calculations give no estimate of the invariant Wilson heat diagonal. The smooth product example uses independent sites and a density with transitions on very small intervals. It has no interaction transmitting information between different sites. No physical Wilson transfer estimate, continuum construction or mass gap is deduced here.

## Resume here

Study whether a Wilson estimate can exploit the probability mass of regions supporting slow modes, as in the separate Jensen bounds of (10), while retaining control of the integrated diagonal in the rest of the field space. The Gaussian calculations identify a different obstruction when many slow directions are visible on typical configurations.
