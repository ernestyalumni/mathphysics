# YM-SEED71qvzxox. Recovering the absolute count from normalized odd states at two scales

## Result

Use the actual projected Wilson transfer T on the same spatial box throughout, with the unnormalized electric kernel of OW §2, \(V=(2m)^3\) and \(\log m\asymp t=\beta\to\infty\). Denote its norm by \(\lambda\) and its eigenvalue ratios by \(1=u_1>u_2\ge u_3\ge\cdots\). The desired count is \(S_m=\sum_{i>1}u_i^m\). For a positive trace-class operator A of rank at least three define
\[
 P(A)=\frac{\Pi_-(A\otimes A)}{\operatorname{Tr}(\Pi_-(A\otimes A))},
 \qquad a=\|P(A)\|,\qquad c\ge d\quad
        \text{the first two eigenvalues of }2\operatorname{Tr}_2 P(A).
\]
Here \(\Pi_-\) projects onto antisymmetric pairs. At \(A=T^m\) this is the square of the unit signed kernel of OW. These are operator statistics, not measurements of its pointwise square. All norms of operators with no subscript are spectral norms.

The following sufficient physical estimate uses only **normalized odd states**. Use \(c_m=c(T^m)\), and choose a shorter observation
\[
              A=T^k+e^b T^{k+1},\qquad
              1\le k<m,\qquad .45\le c(A)\le .55.                 \tag{1}
\]
A pure integer power at either endpoint is also allowed. The same coupling and spatial periods are essential. When \(c_m\ge .55\) such an observation exists for all large m and it has \(k\gtrsim\log V\). For \(z=(d(A)-a(A))/(c(A)-a(A))\),
\[
 \boxed{\quad S_m\le 2(1/c_m-1)+z^{m/(k+1)} .\quad}                \tag{2}
\]
In particular \(\liminf c_m\ge .99\) and
\(\limsup z^{m/(k+1)}\le .009\)
suffice for \(\limsup S_m\le 2/99+.009<.030\), hence \(\limsup K_m<.061\) by \(K_m\le 2\log(1+S_m)\).

A second version below recovers the count to \(o(1)\) uniformly whenever the first test does not already certify a large count. It uses \(O(\log m)\) calls for the indicated eigenvalues with additive precision \(m^{-1}\). This is a statement about requested precision and number of calls. The computation of a normalized odd state or of those eigenvalues is an unpaid input. In particular a small absolute error on an unnormalized operator need not suffice.

**Conjectured** paper argument under the program convention. **Source-claims** for the transfer and OW (5) at degree one only. The PI pointed out that rank three changes the identification question posed by the rank-two example of OW §5. Here the extra scale addresses conditioning.

**Evidence.**

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git ls-tree -r --name-only 35d548abe "$N" | grep -E 'SEED71qvzx(o[t-w]-)'
~~~

## 1. Three eigenvalues at a single scale

Divide the eigenvalues of A by the largest and write the result as
\(1,x_2,x_3,\ldots\). Set
\[
 S=\sum_{i>1}x_i,\qquad E=\sum_{i<j}x_i x_j,\qquad x_1=1.
\]
The eigenvalues upstairs are \(x_i x_j/E\) for \(i<j\), by using the orthonormal wedge basis. Twice the one-copy marginal has entries \(x_i(1+S-x_i)/E\) in the original eigenbasis. They are ordered since their differences for \(i<j\) are
\((x_i-x_j)\sum_{\ell\ne i,j}x_\ell/E\ge0\). Hence
\[
 c=S/E,\quad a=x_2/E,\quad d=x_2(1+S-x_2)/E,\quad
 \frac{d-a}{c-a}=x_2,\quad \frac ac=\frac{x_2}{S}.
\]
The division by \(c-a\) is valid because \(x_3>0\). In particular
\[
 S=\frac{c(d-a)}{a(c-a)},\qquad
        S\le\tau\ \Longleftrightarrow\
             d\le(1+\tau)a-\tau a^2/c.                            \tag{3}
\]
For \(0\le\tau\le1\) the right side is increasing in both a and c on \(0\le a\le c\). The estimate
\[
        B(c):=2(1/c-1)=S-\frac{\sum_{i>1}x_i^2}{S},
 \quad B(c)\le S\le B(c)+x_2,\quad
        2/(2+S)\le c\le 2/(1+S)                                  \tag{4}
\]
follows by expanding E and using \(x_i\le x_2\) in the square sum.

For \(A=T^m\), \(c_m<1/2\) already implies \(S_m>2\). Otherwise \(S_m\le3\), and with \(r=a/c=x_2/S\) the factor in (3) multiplying \(S-\tau\) in its signed difference is
\(a(1-a/c)=c r(1-r)\ge u_3^m/12\).
Indeed both r and \(1-r\) are at least \(u_3^m/S\), with one at least \(1/2\). Thus at a fixed positive count margin, additive precision \(o(u_3^m)\) suffices in (3). OW (5) gives \(u_3\ge c_0>0\), but this direct prescription can still ask for exponentially small errors. A trace norm error \(\eta\) on P moves a by at most \(\eta\) and c,d by at most \(2\eta\), by contraction of partial trace on Hermitian inputs and eigenvalue perturbation.

## 2. The second scale

Use integer powers from 1 to m. By OW (5) there are at least \(c_1 V\) excited eigenvalues with \(u_i\ge c_0\), taking \(0<c_0<1\). Thus \(c(T)\to0\) by (4). Between any two consecutive powers \(T^k,T^{k+1}\), the family (1) interpolates continuously up to a positive scalar, by taking b from \(-\infty\) to \(+\infty\). Continuity of P in trace norm follows by the tensor product and its nonzero normalization. This gives (1) by continuity if \(c_m\ge .55\).

In this family the ordered ratios are
\[
     x_i=u_i^k\frac{1+e^b\lambda u_i}{1+e^b\lambda},
       \qquad u_i^{k+1}\le x_i\le u_i^k .
\]
On the chosen band, (4) gives \(18/11\le S\le 2/.45-1<4\).
Thus \(c_1 V c_0^{k+1}\le4\), proving \(k\gtrsim\log V\).
Also \(a/c\le11/18\) and \(c-a\ge .45(7/18)>.17\).
The second ratio \(z=x_2\) is therefore stable, and
\[
         z^{m/k}\le u_2^m\le z^{m/(k+1)}.                          \tag{5}
\]
The width of this interval is at most \(1/(e k)\). Indeed put \(y=z^{m/(k+1)}\); the width \(y(1-y^{1/k})\le -y\log y/k\), including the limiting endpoints. Formula (2) follows from (4) at m. The interpolation uses no prior value of \(\lambda\).

## 3. Locating the observation with directed errors

Here are explicit costs in a scalar oracle model. Assume the normalized a,c,d are available to absolute error at most \(1/m\) per requested observation, with m sufficiently large. Use \(c(T^m)\) first. If the estimate is below .49, then the true value is below .50, which certifies \(S_m>2\). Otherwise it is above .48 in truth. Search for an observation with c in the band in (1) as follows.

At integer indices accept any estimate in \([.48,.52]\). Start with indices 1 and m. At 1 the estimate is eventually below .48. If neither endpoint was accepted, the right estimate exceeds .52. Bisect the integer interval until acceptance or until endpoints are consecutive, always retaining a low and a high endpoint. No monotonicity is required. An accepted integer \(j\ge2\) can be used as the right endpoint power with \(k=j-1\).

For consecutive endpoints interpolate in b. The finite limits \(\pm B_*= \pm100tmV\) suffice in place of infinities. To check the positive endpoint, write \(\mu_i=\lambda u_i\), scale A by \(e^{-B_*}\) and compare \(\mu_i^{k+1}+e^{-B_*}\mu_i^k\) to \(\mu_i^{k+1}\). In this scalar convention
\(\operatorname{Tr}T\le1\) by integrating the diagonal of the projected kernel and
\(\lambda\ge e^{-12tV}\) by testing the constant function against its minimum kernel. There are three spatial and three electric plaquettes per site per step, each costing at most \(2t\). The perturbation of the unnormalized eigenvalue list has first norm at most \(e^{-B_*}\). Both the numerator \(\mu_1^{k+1}\sum_{i>1}\mu_i^{k+1}\) and denominator \(\sum_{i<j}(\mu_i\mu_j)^{k+1}\) defining c for the pure power change by \(O(e^{-B_*})\). Each is at least \(\lambda^{2m} c_0^m\). The negative endpoint has the same proof interchanging the powers. Thus the finite endpoints change c by \(o(1)\) and still bracket \(1/2\).

The function c of b has absolute derivative at most 2. Indeed the logarithmic derivative of each positive eigenvalue of A is between zero and one, and both numerator and denominator of c are positive sums of products of degree two. Use \(c\le1\). Bisect b, accepting estimates in \([.48,.52]\). Without acceptance the true values at the two ends of the surviving interval differ by at least .02, so its length is at least .01. This proves the \(O(\log m)\) total call count since \(\log B_*=O(\log m)\). One may equivalently search powers of two as coefficients using the rescaled logarithmic coordinate. The large dynamic range and the work needed for the normalized operator are distinct from this scalar call count.

## 4. Uniform count enclosures

At the accepted observation, take the ratio for z in §2 with the measured a,c,d, clipping to \([0,1]\). The error on z is \(O(1/m)\) by the .17 lower denominator. Powers in (5) are Lipschitz on \([0,1]\) with constant at most \(m/k\). Thus one obtains an estimate \(\hat x\) of \(u_2^m\) with error \(O(1/k)\), including the width of (5). Equivalently use the lower and upper measured bounds for z in (5) with outward rounding. The scalar rounding tolerance can be taken to be \(1/m\).

For the count itself form \(\hat r\) from \(a(T^m)/c_m\) with the measured values, clipping to \([0,1]\). It has error \(O(1/m)\) because \(c_m\ge .48\) on the continuing branch. Here \(S_m<4\). If \(\hat r\le1/\sqrt{k}\), estimate \(S_m\) by \(B(\hat c_m)\). Its error is \(O(1/\sqrt{k})\) by (4) and \(u_2^m=r S_m\). Otherwise use \(\hat x/\hat r\). Its error is at most
\[
       \frac{|\hat x-u_2^m|+S_m|\hat r-r|}{\hat r}
                                 =O(1/\sqrt{k}).
\]
This tends to zero uniformly. Direct interval arithmetic also works. For positive \(r\) use (5) divided by r and intersect with \([B(c_m),B(c_m)+u_2^m]\), enclosing all input quantities. If the interval for r contains zero use just the latter interval. On the small-r branch one may replace the last upper summand by \(4r\).

## 5. Why the extra observation matters

For an exact conditioning example use the binary invariant signs of OW §5, choosing two independent fair signs by a four-way equal-mass partition. Let \(\phi_*,h_1\phi_*,h_2\phi_*\) be the resulting three orthonormal vectors. Use the three positive eigenvalues \(1,b,\epsilon\) on these vectors and zero on the complement. At \(b=e^{-5/m}\) or \(b=e^{-1/m^2}\), take \(\epsilon=m^{-3}\). The kernel is strictly positive for all large m since \(b+\epsilon<1\), and the one-slice ring marginal stays \(\pi_*\). At time m the exterior probabilities are proportional to
\[
                    b^m,\quad \epsilon^m,\quad b^m\epsilon^m.
\]
The normalized odd states have trace distance \(O(\epsilon^m)\) from the same projector, yet \(S_m\) tends to \(e^{-5}\) or to one. Taking \(\epsilon\) a fixed small constant instead would violate the elementary positivity test for these b's. The example is nonlocal and lacks OW (5). It illustrates loss of conditioning of the single-time reconstruction for general kernels.

The earlier observation uses actual shorter Wilson powers in the **same** spatial volume. It supplies no inference from information about a smaller spatial box. All estimates here concern the operator eigenvalues of the normalized exterior state and its one-copy marginal. In particular knowing the spatial face moments of OW, the diagonal of P in a configuration basis, or the cost of representing a local tensor does not evaluate the three scalar inputs. A verified physical bound on those inputs and the separate native return and continuum hypotheses are still required.

## 6. Arbitrary fixed inverse-power accuracy

The PI suggested using the lower integer endpoint at the interpolation step. This removes the \(O(1/k)\) uncertainty in (5) up to an arbitrary prescribed inverse power. For every fixed \(A_0>0\) one can reach count error \(O(m^{-A_0})\) on the continuing branch with the same \(O(\log m)\) calls and scalar error tolerance
\(\delta=m^{-4A_0-6}\). The bisection itself still uses the constant acceptance band. Set
\(\epsilon_0=m^{-2A_0-2}\).

If an integer observation \(T^j\) was accepted, use \(z=u_2^j\) from §1. The power estimate for \(u_2^m\) has error \(O(m\delta)\). Otherwise k and \(k+1\) are the consecutive bracketing indices from §3. Use the previously measured \(c(T^k)\).

* If its estimate is at least \(2\epsilon_0\), then \(c(T^k)\ge\epsilon_0\) and \(c(T^k)<1/2\). Thus \(S_k\ge2\) and \(c(T^k)-a(T^k)\ge c(T^k)/2\). Use \((d-a)/(c-a)\) at this integer endpoint. The ratio error is \(O(\delta/\epsilon_0)\) since its exact value lies in \([0,1]\). Clipping and raising to \(m/k\) gives error \(O(m\delta/\epsilon_0)\).
* Otherwise \(c(T^k)\le3\epsilon_0\), so \(S_k\ge 2/(3\epsilon_0)-2\). At the accepted interpolation let \(b'=e^b\lambda\). The ordered ratios give the exact identity
\[
         S(A)=\frac{S_k+b'S_{k+1}}{1+b'}\le4.
\]
  Hence \((1+b')^{-1}=O(\epsilon_0)\). The interpolated z differs from \(u_2^{k+1}\) by \(u_2^k(1-u_2)/(1+b')\), at most \(O(\epsilon_0)\). Its scalar recovery has error \(O(\delta)\). Clip and raise to \(m/(k+1)\) to obtain error \(O(m(\epsilon_0+\delta))\). No independent estimate of \(\lambda\) is needed.

The largest of these errors is \(O(m^{-2A_0-1})\). Use scalar rounding at tolerance \(\delta\). In the count recovery of §4 replace the split \(1/\sqrt{k}\) by \(m^{-A_0}\). Below this split \(u_2^m\le 4(m^{-A_0}+O(\delta))\) on the continuing branch, so (4) gives the desired accuracy. Above it, dividing the recovered \(u_2^m\) by the measured r costs at most a factor \(m^{A_0}\) on the numerator and ratio errors as in §4. This proves the claim. The result controls the dependence on errors in the **normalized** odd data. It supplies neither a bound on the numerical cost of acquiring those data nor the two physical inequalities in the result.
