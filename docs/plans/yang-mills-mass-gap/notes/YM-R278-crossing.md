# YM-R278 | A constant-precision crossing at bounded time lengths

## Result

Use a fundamental \(SU(2)\) Wilson box with even time period \(m=2r\ge4\), spatial periods \(2m\), \(V=(2m)^3\) spatial sites and common coupling \(t>0\). Write \(T\) for the positive projected transfer and \(Z_n={\rm Tr}\,T^n\) at that fixed spatial size. The target is
\[
                        K_m=\log(Z_m^2/Z_{2m})<1/20 .
\]
There is a sufficient test of **constant** precision at only two time lengths, \(m\) and \(3m\), using rings with a few modified layers. No upper cutoff on a relaxation time is required.

Let \(j=1\) for odd \(r\), \(j=2\) for even \(r\), \(a=(r-j)/2\). On every segment of length \(r\) change only the coupling of the electric plaquettes in its middle \(j\) steps to \(\lambda\in[0,t]\), retaining all magnetic weights. Write \(T_\lambda\) for that step, \(T_t=T\), and put
\[
 A_\lambda=T^a T_\lambda^j T^a,\quad
 F(\lambda)=\log{\rm Tr}\,A_\lambda^2,\quad
 K(\lambda)=\log\frac{({\rm Tr}\,A_\lambda^2)^2}{{\rm Tr}\,A_\lambda^4}.
\]
A fair bit selects the modified period \(m\) or \(3m\). Reveal the two opposite spatial slices at segment boundaries, starting at time zero. Write \(I_\lambda\) for the mutual information about the bit, in nats, and \(d_\lambda\) for the total variation distance of the two revealed laws.

Use either of these finite grids, including endpoints.

* A uniform grid of \(\lceil 3072 j V t\rceil\) equal intervals.
* Bisect an interval \([u,v]\) whenever
  \((v-u)(F'(v)-F'(u))>1/1024\), starting with \([0,t]\). This terminates with at most \(1+4\sqrt{6144 j V t}\) intervals. Derivative tests involve only mean sums of ordinary face prices in the modified \(m\)-ring.

For **either** grid the following spectral exclusion suffices. Write
\[
 \xi(\lambda)=\frac{{\rm Tr}\,A_\lambda^2}{\|A_\lambda\|_{\rm op}^2}-1 .
\]
If no grid value of \(\xi\) lies in \([1/50,1/40]\), then **every** grid value is below \(1/50\) and \(K_m<2\log(51/50)<1/20\). In what follows \(x\) is the scalar \(\xi\) when discussing excesses.

One way to achieve this exclusion without a top eigenvalue in the premise is to require at every grid point at least one of
\[
                     I_\lambda\le1/160,\qquad
                     d_\lambda\le 1/110 .
                                                                    \tag{1}
\]
Then \(K_m<1/20\). In fact it suffices to prove (1) at those grid points satisfying
\[
                         3/80<K(\lambda)<1/20 .                   \tag{2}
\]
The interval (2) contains the whole spectral window used in the argument. One may take every \(\lambda\) in the path instead. The premise must give a **strict improvement** in that window by ruling it out altogether. There is no reason for a general small trace defect to imply (1). In fact in the window the information exceeds \(K(\lambda)/8\). The advantage of (1), if it can be obtained by local estimates, is its formulation with normalized positive laws. It can be stronger than the desired endpoint bound.

There is a separate constant-precision test using only ordinary unmodified rings. A dyadic list of periods suffices with no summability of the error in the length bits. Its largest period can be exponentially large in \(tV\). The modified comparison avoids that tail at the price of varying the indicated electric couplings.

## Labels

**conjectured**. Finite paper comparisons for independent review. Uses the transfer convention of YM-R215 and the length-bit interpretation in YM-R263. The estimates on Wilson experiments in (1) are open. No numerical run, formal replay or construction of a limiting field.

## Evidence

### 1. The slice experiment and the rank parameter

The one-step kernel is
\[
 T_\lambda(x,y)
   =B_t(x)B_t(y)\int\exp[-\lambda(3V-x\cdot(g\cdot y))]\,dg .
\]
Here \(B_t\) is the exponential of minus \(t/2\) times the sum of magnetic prices \(1-\operatorname{ReTr}(U_p)/2\) on the slice. The dot product sums real quaternion products over spatial links, \(g\) acts by site gauges and all Haar measures are probabilities. The unprojected exponential is positive semidefinite by its tensor series with nonnegative coefficients. Simultaneous invariance gives commutation with the gauge projection. This proves positivity of the projected kernel as an operator as well as strict pointwise positivity. The sandwich \(A_\lambda\) is positive semidefinite, smooth with positive kernel and Hilbert–Schmidt. No commutation between \(T\) and \(T_\lambda\) is needed. At zero \(T_0=B_t\otimes B_t\) has rank one, hence so does \(A_0\). At the other endpoint \(A_t=T^r\).

Temporarily write \(A=A_\lambda\). The respective densities of the two revealed laws against product spatial Haar are
\[
                    P(x,y)=\frac{A(x,y)^2}{{\rm Tr}\,A^2},
      \qquad        Q(x,y)=\frac{A^3(x,y)^2}{{\rm Tr}\,A^6}.
\]
A power inside the parentheses denotes a transfer product, and the last square in each numerator is pointwise. In the longer ring each half contains **three** segments with the same modification in each. There are \(2j\) modified time steps in the first ring and \(6j\) in the second. At \(r=2\) this changes all electric layers. The normalization of a single segment cancels. Set
\[
 x=\frac{{\rm Tr}\,A^2}{\|A\|_{\rm op}^2}-1,\quad
 y=\frac{{\rm Tr}\,A^4}{\|A\|_{\rm op}^4}-1,\quad
 z=\frac{{\rm Tr}\,A^6}{\|A\|_{\rm op}^6}-1 .
\]
In scalar formulas \(x,y,z\) now denote excesses. They sum the squared, fourth and sixth normalized eigenvalues after removing one top eigenvalue. In particular \(y\le x^2\), \(z\ge0\) and
\[
 K=2\log(1+x)-\log(1+y),\qquad
 \rho=\int\sqrt{PQ}
       =\frac{{\rm Tr}\,A^4}{\sqrt{{\rm Tr}\,A^2\,{\rm Tr}\,A^6}}
       =\frac{1+y}{\sqrt{(1+x)(1+z)}} .
                                                                    \tag{3}
\]
As in YM-R263, \(d_\lambda\ge1-\rho\) and \(I_\lambda\ge(\log 2)(1-\rho)\). Indeed the common mass is at most the affinity. With respect to the mean law write \(u=|P-Q|/(P+Q)\). The information integrand is
\(\frac12[(1+u)\log(1+u)+(1-u)\log(1-u)]\).
Its derivative with respect to \(1-\sqrt{1-u^2}\) equals \(v/\sinh v\) for \(v=\operatorname{arctanh}u\), decreasing from one. Concavity gives the lower chord from zero to \(\log2\). The mean of \(1-\sqrt{1-u^2}\) is \(1-\rho\).

### 2. A narrow interval where both tests fail

Suppose
\[
                                1/50\le x\le1/40 .
\]
The function \((1+x^2)/\sqrt{1+x}\) decreases there, since \(4x+3x^2<1\). Hence
\[
              \rho\le\frac{1+1/2500}{\sqrt{51/50}}<109/110 .
\]
For example \(\sqrt{51/50}>1.0098\), and \(110(1.0004)<109(1.0098)\). Since \(\log 2>11/16\) by the first two terms of the series for \(2\operatorname{arctanh}(1/3)\), both upper bounds in (1) fail. On the same interval
\[
       K\ge 2x-2x^2>3/80,\qquad K\le2\log(1+x)<1/20 .
\]
The lower inequality uses \(\log(1+x)\ge x-x^2/2\) and \(y\le x^2\).

The continuous function \(x(\lambda)\) starts at zero. If \(K_m\ge1/20\), then \(x(t)\ge e^{1/40}-1>1/40\). Some parameter must therefore lie in this narrow interval. The only issue for a grid is jumping across it. No monotonicity of \(x\), \(K\) or \(I\) is used.

### 3. Grids without a spectral oracle

Each segment has price sum \(H\) over the \(3jV\) indicated electric faces, excluding the coupling factor. Thus \(0\le H\le6jV\). For \(v\ge u\),
\[
          e^{-6jV(v-u)} A_u(x,y)\le A_v(x,y)\le A_u(x,y).
\]
This comparison implies the same multiplicative bounds for both the Hilbert–Schmidt and operator norms. For the second, take absolute values in the bilinear test before invoking the pointwise order. It is not necessary to infer a quadratic-form order for the difference of the kernels. Explicitly put \(D=6jV(v-u)\), \(\Delta_H=\log(\|A_v\|_{\rm HS}/\|A_u\|_{\rm HS})\) and \(\Delta_O=\log(\|A_v\|_{\rm op}/\|A_u\|_{\rm op})\). Both increments belong to \([-D,0]\), so \(-D\le\Delta_H-\Delta_O\le D\). The desired increment is twice this difference. Thus
\[
      |\log(1+x(v))-\log(1+x(u))|
                               \le 12jV(v-u).
\]
On the uniform grid this is at most \(1/256\) for neighbors. At the first grid point with \(x\ge1/50\), the preceding value is smaller. The new \(1+x\) is strictly less than
\((51/50)e^{1/256}\le(51/50)(256/255)<41/40\).
This proves the spectral exclusion implication on that grid. If there is no such first point, every grid value is below \(1/50\). In particular \(K_m<2\log(51/50)\).

For the second grid set \(B_\lambda=A_\lambda/\|A_\lambda\|_{\rm HS}\). Let \(H,H'\) be the price sums in the two segments in the modified \(m\)-ring, and \(X,Y\) its boundary slices. Differentiating the bounded finite-volume integrals gives
\[
 \begin{split}
 F'&=-\mathbb E(H+H'),\qquad F''={\rm Var}(H+H'),\\
 \|B_\lambda'\|_{\rm HS}^2
     &={\rm Var}(\mathbb E[H\mid X,Y])\le F''/4 .
 \end{split}                                                       \tag{4}
\]
Indeed the log derivative of the unnormalized segment kernel is the negative conditional mean. Differentiating the normalization centers it. The two conditional means agree since the cuts are mirrored in each half. The variance of the conditional sum is therefore four times the displayed variance. At \(\lambda=0\) each indicated temporal link has independent Haar law and the two temporal links on each indicated face are distinct. Its mean face price is one, so \(F'(0)=-6jV\). In particular \(0\le F'(t)-F'(0)\le6jV\).

Write \(\vartheta(\lambda)=\arctan\sqrt{x(\lambda)}\). This is the angular distance of \(B_\lambda\) on the Hilbert–Schmidt unit sphere to the set of unit rank-one kernels. In fact the supremum of their inner products with \(B_\lambda\) is \(1/\sqrt{1+x(\lambda)}\). Distance to a set changes by at most the length of a path. Integrating (4) and using Cauchy gives
\[
  |\vartheta(v)-\vartheta(u)|
             \le\tfrac12\sqrt{(v-u)(F'(v)-F'(u))} .
\]
The angular separation of \(1/50\) and \(1/40\) is at least
\((\sqrt{1/40}-\sqrt{1/50})/(1+1/40)>1/64\), by integrating the derivative of arctangent. For example the two roots are respectively greater than \(0.1581\) and less than \(0.1415\). A terminal grid interval allows at most \(1/64\). The first grid point with \(x\ge1/50\) again lies in the required range.

To count the bisections put \(D=6144jVt\). At depth \(k\) a split needs an increase of \(F'\) greater than \(2^k/(1024t)\) on a disjoint interval of length \(2^{-k}t\). The number split is at most \(\min(2^k,D2^{-k})\). It vanishes eventually. For \(D\ge1\), sum the first bound through \(2^k\le\sqrt D\) and the second on the rest to get at most \(4\sqrt D\) splits. For \(D<1\) none is needed. The grid requires no knowledge of the top eigenvalue. The count assumes exact mean tests. With deterministic error bounds one can instead form an upper bound \(U\) on \((v-u)(F'(v)-F'(u))\) with overestimate at most \(1/2048\). For example absolute error \(1/(8192t)\) in each of two endpoint derivatives suffices after adding both error bounds to the measured difference. Split when \(U>1/1024\). Every split now requires true product greater than \(1/2048\), doubling \(D\) in the count only. This does not address statistical uncertainty or supply such estimates.

### 4. A constant threshold for ordinary lengths alone

For a fixed positive projected Wilson step let \(S_n=Z_n/\lambda_0^n\) with \(\lambda_0=\|T\|_{\rm op}\). At each \(n=m,2m,4m,\ldots\), compare the ordinary rings of lengths \(n\) and \(3n\) by their two opposite slices as in YM-R263, using \(A=T^{n/2}\). If \(K_m\ge1/20\), choose the last such \(n\) with \(x=S_n-1\ge1/40\). Such a last length exists since the leading eigenvalue is simple by strict kernel positivity and the square of the transfer is trace class. The other eigenvalue ratios are strictly below one, so dominated convergence gives \(S_n\to1\).

At the last length \(y=S_{2n}-1\le\min(x^2,1/40)\). Equation (3) gives
\[
                \rho\le\frac{1+\min(x^2,1/40)}{\sqrt{1+x}} .
\]
The bound decreases from \(x=1/40\) to \(x=\sqrt{1/40}\) by \(4x+3x^2<1\), then still decreases. In particular \(\rho\le(1+1/1600)/\sqrt{41/40}<87/88\), using \(\sqrt{41/40}>1.0123\). Thus the total variation is greater than \(1/88\), and the bit information is greater than \(1/128\). The contrapositive gives the ordinary-ring test. It is enough to have one of the two corresponding upper bounds at each length.

In other words, at each required \(n\) the ordinary comparison needs either information at most \(1/128\) or total variation at most \(1/88\). One can stop before the first dyadic time length \(Q=2^k m\) with
\(Q\ge2+e^{24tV}(24tV+\log 80)\).
Indeed \(e^{-12tV}\le T(x,y)\le1\). With \(b=e^{-12tV}\), the normalized positive top function \(\psi\) has \(\psi\le1/\lambda_0,\ \lambda_0\ge b\). The kernel \(T(x,y)/(\lambda_0\psi(x)\psi(y))\) against \(\psi^2dy\) dominates \(b^2\) times the constant kernel. Subtraction and normalization give a reversible Markov contraction, so every excited ratio is at most \(1-b^2\). Also \(S_2\le b^{-2}\). Therefore \(S_Q-1\le e^{24tV-(Q-2)e^{-24tV}}<1/40\), as needed. The number of dyadic comparisons is \(O(1+tV)\), even though their length can be very large.

### 5. Scope of the crossing and the physical test

A nearly conserved sign explains the difference between these two statements. On two equiprobable signs the transfer with kernel \(1+\alpha xy\), \(0<\alpha<1\), has eigenvalues \(1,\alpha\). If \((1-\alpha)m\to0\), the original \(K_m\) tends to \(\log2\). Every ordinary comparison at a fixed multiple of \(m\) has both pair laws tending to the same perfectly correlated law. Its bit information tends to zero by continuity of finite entropy. Thus the long dyadic tail cannot be dropped in a general argument using only those ordinary comparisons. A continuous positive-segment interpolation to rank one must still pass through the interval of Section 2.

Conversely even a rank-one endpoint does not control the middle of an arbitrary path. The sign kernel with continuous coefficient \(\alpha(\lambda)\) starting and ending at zero but reaching \(1/2\) in between gives an example for segment operators. It must violate (1) somewhere. This is a check on the abstract logic. It supplies no Wilson counterexample to monotonicity.

At \(m=LM\), \(t/\log M\to a_0>0\), the adaptive list has \(O_L(M^{3/2}\sqrt{\log M})\) intervals. One sufficient hypothesis is (1) at all required couplings on each of arbitrarily fine hits, meaning one sequence \(M\to\infty\) at a **single fixed** integer multiplier \(L\) with all \(m=LM\) even. The implication is pointwise on such a box. The resulting \(K_m<1/20<\log(53/50)\) concerns the unmodified ring. The proof never assumes a gap estimate for a modified law. Establishing (1) along a path whose endpoint is fixed by a running-coupling prescription remains an additional physical input. Bounds only at the endpoint or for each coupling on an unrelated mesh sequence need not control any whole path.

## Not done / not checked

GAP: no uniform bound on the information of the bit, or on the total variation between the two laws, has been shown in the range (2). The restriction to that range is a bootstrap premise. Knowing the modified ensemble has a small trace defect somewhere does not supply the strict improvement required here. No continuum existence, uniqueness or physical mass gap follows.

## Resume here

Seek an improvement of the small-defect estimate using reflection positivity or conditional response at the two distant modified bands. Any estimate of a sum of local responses must include possible accumulation across a whole spatial slice.
