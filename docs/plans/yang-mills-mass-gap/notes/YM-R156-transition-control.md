# YM-R156 | A finite transition compatible with the scalar growth theorem

## Result

There is an analytic family of strictly positive two-state transfer kernels with bounded nonnegative additive prices, the Wilson face count, a rank-one start, and the full integer growth inequality of YM-R134L. Individual prices have means of order \(1/t\) at large bare parameter \(t\). Nevertheless the first passages accumulate at a finite parameter, and the normalized active response is unbounded. No length \(b\ge512\) gives the seed above that parameter.

This control has nonlocal price correlations and lacks consistency under exchange of spatial and temporal sides. It is **not** a Wilson counterexample. It rules out arguments based solely on the scalar growth estimate, positive transfer, the action derivative, and individual price bounds.

## Labels

**conjectured** for this analytic paper control. No simulation, fitted constants, kernel computation or claim about a Wilson phase transition.

## Evidence

### 1. An additive, bounded layer

Label the transverse size by \(2b\) and put \(N=6(2b)^3\). At each step use two possible slice states with the uniform probability measure. Given the ordered endpoints of a step, use \(N\) fair bits \(X_i\) and independent uniform \([0,1]\) variables \(Y_i\), with one modification for **different** endpoints. In that case reweight the bit law by
\[
             h(\overline X)/F_N(1/2),\qquad
 h(z)=(z-q)_+^2,\quad q=1/8,\qquad
 F_N(p)=\mathbb E h(\operatorname{Bin}(N,p)/N).
\]
All hidden variables on different steps are conditionally independent before the tilt. These are fixed probability references, independent of \(t\). The prices are \(X_i+Y_i\in[0,2]\). Tilt by the exponential of \(-t\) times the sum of prices, \(t\ge0\).

Write \(p=e^{-t}/(1+e^{-t})\). The transfer including the endpoint weight is the matrix
\[
    T_b(t)=\frac{Q_b(t)}2
        \begin{pmatrix}1&f_b\\ f_b&1\end{pmatrix},\qquad
    Q_b(t)=\left(\frac{1+e^{-t}}2\int_0^1e^{-ty}dy\right)^N,\quad
    f_b=\frac{F_N(p)}{F_N(1/2)}.
\]
The entries are real analytic. For finite \(t\ge0\), \(0<f_b\le1\) since \(F_N(p)>0\) for \(p>0\) by the all-ones event, and \(F_N'(p)>0\) there by the formula in section 2. In particular \(f_b<1\) for \(t>0\). Thus the kernel is strictly positive and positive semidefinite, rank one at zero. It is the same for every temporal length at fixed \(b\). For the eigenvalue ratio and strip cost put
\[
  \eta_b=\frac{1-f_b}{1+f_b},\quad r_b=\eta_b^b,\qquad
  K_b=2\log\operatorname{Tr}T_b^b-\log\operatorname{Tr}T_b^{2b}
      =k(r_b),\qquad k(r)=2\log(1+r)-\log(1+r^2).                   \tag{1}
\]
All scalar normalizations cancel.

Here are the one-price bounds, on either time period \(m=b,2b\). For \(t\ge1\), the mean of \(tY_i\) is \(1-t/(e^t-1)\), between \(1-1/(e-1)>1/6\) and one. The probability of a changed state on a specified bond in the periodic law is
\[
     \frac{f_b}{1+f_b}\frac{1-\eta_b^{m-1}}{1+\eta_b^m}\le f_b,
\]
by taking the off-diagonal entries of \(T_b^{m-1}\) in the trace. On such a bond the conditional bit probability is at most \(p\max h/F_N(p)\), and on an unchanged bond it is \(p\). Jensen gives \(F_N(1/2)\ge9/64\), so the unconditional bit probability is at most \((1+49/9)e^{-t}\). Thus each price has mean between \(1/(6t)\) and \((1+58/9)/t\). For \(0\le\gamma<1\) the expectation of \(\exp(\gamma t(X_i+Y_i))\) is at most \((1+58/9)/(1-\gamma)\). Indeed the two factors are independent, and the continuous factor has expectation \((1-e^{-(1-\gamma)t})/[(1-\gamma)(1-e^{-t})]\).

### 2. Uniform estimates for changing the width

Put \(d_N(p)=F_N(p)-h(p)\). Jensen and the Lipschitz constant two of \(h'\) give \(0\le d_N(p)\le p(1-p)/N\). Differentiating the binomial polynomial and integrating the first difference of \(h\) gives
\[
   F_N'(p)=2\mathbb E(Z-q)_+,\qquad
   Z=(\operatorname{Bin}(N-1,p)+U)/N,\quad U\text{ independent uniform on }[0,1].
\]
On \(0\le p\le1/2\), \(\mathbb EZ=p+(1/2-p)/N\ge p\). Thus \(d_N'\ge0\). Also \(\mathbb E(Z-p)^2\le1/N\) by summing the variances and squared bias. Hence \(d_N'\le2/\sqrt N\). For \(p\ge3/8\) the inequality
\((q-Z)_+\le(p-Z)^2/[4(p-q)]\le(p-Z)^2\)
gives \(d_N'=2\mathbb E(Z-p)+2\mathbb E(q-Z)_+\le3/N\).

Write \(\eta_\infty=[h(1/2)-h(p)]/[h(1/2)+h(p)]\) for \(p<1/2\). Replacing \(h\) by \(F_N\) gives \(\eta_b\). In the numerator the ratio of new to old lies in \([1,1+6/N]\). Indeed for \(p\ge3/8\) integrate \(d_N'\le3/N\) and \(h'\ge1/2\) up to \(1/2\). For \(p\le3/8\) the old numerator is at least \(5/64\) and its increase at most \(1/(4N)\). In the denominator the ratio lies in \([1,1+4/N]\) by \(h(1/2)=9/64\). Consequently for every \(t>0\) and \(n>b\)
\[
                 \log\eta_n-\log\eta_b\le 10/b^3.                      \tag{2}
\]
This relative estimate handles the vanishing ratio as \(t\downarrow0\).

### 3. Exact integer growth with the same constant

Take \(n>b\ge512,\ a=n/b,\ c=1699/100,\ \delta=10(b+1)/b^2<1/50\). The integer step matters. The bound \(n/(n-b)\le b+1\) uses \(n-b\ge1\), with equality at \(n=b+1\). Thus (2) gives
\[
                   r_n\le y=r_b^a e^{\delta(a-1)} .
\]
On \([0,1]\), \(k'(r)=2(1-r)/[(1+r)(1+r^2)]\) is nonnegative and decreasing. By the chord of this concave function from zero to one, using \(\log 2>1/2\), and its tangent at zero,
\(r/2\le k(r)\le2r\). Suppose \(K_b\le1/17\) and \(t>0\). Then \(0<r=r_b\le2/17\) and \(0<y\le r\). Moreover
\[
 \frac{rk'(r)}{k(r)}\ge\frac{1-r}{(1+r)(1+r^2)}\ge1-2r.
\]
Integration and \(1-e^{-z}\le z\) for \(z\ge0\) yield
\[
 \log\frac{k(r_n)}{k(r)}
   \le\log(y/r)+2(r-y)
   \le(a-1)(\log r+\delta+2/e)
   \le(a-1)\log(c k(r)).
\]
Here \(r\log(1/r)\le1/e\), and \(\log(c/2)>\delta+2/e\), for example by \(2<e<3\), \(c/2>e^{3/2}\). Exponentiating gives
\[
                      cK_n\le(cK_b)^{n/b}.                             \tag{3}
\]
Equality is immediate for \(n=b\), and both sides vanish at \(t=0\). This gives the **conclusion** of wilson_growth_wide in YM-R134L/Realization lines 120–124 for all integer pairs in range. It also gives the conclusion for ratios. When \(K_b\le d\le1/17\),
\[
 e^{K_n}-1\le (17/16)K_n\le(425/6796)(cd)^{n/b},
\]
since \(K_n\le1/17\) and \(e^z\le1/(1-z)\) there. The Wilson hypotheses of the Lean theorems, including permutation symmetry, have not been established in this model.

### 4. Passage at a finite bare parameter

Let \(t_*=\log7\), so \(p(t_*)=1/8\). For \(t\ge t_*\),
\[
       f_b\le16/(9N)=1/(27b^3),\qquad
       r_b\ge 1-2/(27b^2),\qquad K_b\ge r_b/2>1/17\quad (b\ge512).
\]
The first bound uses \(h(p)=0\) and the estimate on \(d_N\). The second uses \(\eta_b\ge1-2f_b\). In contrast \(K_b(t)\to0\) uniformly on each compact subinterval of \([0,t_*)\), since \(h(p)\) there is bounded away from zero, making \(\eta_b\) uniformly below one. Thus the first passages of the upper threshold \(d_+=e^{-1}/c\) in YM-R154 converge to \(t_*\). Every endpoint family with \(t\to\infty\) fails the seed at all \(b\ge512\), while it satisfies the lower-length conclusion. This does not model the source assertions that led to the lower bound.

There is a sharper active response test. Take fixed \(x>0\) and \(t_b=t_*-x/\sqrt b\). Since \(p'(t_*)=-7/64\), the estimates on \(d_N,d_N'\) give
\[
 b f_b(t_b)\to49x^2/576,\quad
 \sqrt b\,f_b'(t_b)\to-49x/288,\quad
 r_b(t_b)\to r=\exp(-49x^2/288).
\]
For the second limit use \(h'(p)=2(p-q)\) on this side and \(N=48b^3\). The last follows by taking logs. Therefore
\[
  \frac{K_b'(t_b)}{\sqrt b}
   =-k'(r_b)r_b\,\frac{2\sqrt b\,f_b'(t_b)}{1-f_b(t_b)^2}
   \longrightarrow \frac{49x}{144}\, r k'(r)>0 .
\]
Choose \(x\) so \(e^{-2}/c<k(r)<e^{-1}/c\), possible by continuity and strict monotonicity. The active response is unbounded along these **moving** parameters. For dyadic \(b\ge512\), the marked matrix \(B\) for the average step price is symmetric and \(T'=-NB\). Since \(4\mid b\) and prices on distinct steps are independent conditional on their endpoints under the tilt, the opposite two-step trace identity applies. Indeed (1) of YM-R154 and (3) of YM-R155 apply directly to the symmetric marked matrix with the \(N\) prices per step, so
\[
       b^8 C_b^{\rm opt}\ \ge\
       \frac{K_b'(t_b)^2}{96^2(e^{K_b(t_b)/2}-1)} .
\]
One can realize the width-two price by averaging the two adjacent step averages. In particular
\[
 \liminf_{b\to\infty,\ b\ \mathrm{dyadic}}\frac{b^8 C_b^{\rm opt}(t_b)}{b}
 \ \ge\ \frac{[(49x/144)r k'(r)]^2}{96^2(e^{k(r)/2}-1)}>0.
\]
Pointwise growth at moving parameters alone gives no integral estimate. For each fixed admissible width and terminal \(\beta\ge t_*\), the single-width test (6a) of YM-R155 fails here by a separate argument. Passing it would force \(K_b(\beta)\le1/17\), contrary to the first display of this section. The same contradiction applies to a successful width path ending there. This is a finite-transition control for the insufficiency of these hypotheses. It neither tests the validity of the already rejected all-width maximum nor settles either proposed replacement in Wilson theory.

## Not done / not checked

GAP: the bit reference for a change of state depends on a whole layer. Neither a gauge law on links, nor plaquette locality, nor permutation symmetry of one partition function in all four side lengths is present. The example realizes the scalar consequence (3), not the full hypotheses from which the Wilson program derives it. Its behavior at fixed finite box for \(t\to\infty\) is also different from the Wilson fixed-box asymptotics. This does not refute any Wilson seed claim or imply a physical transition.

## Resume here

Identify a finite Wilson inequality that rules out the layer reweighting. A proof using only (3), positivity, the action derivative, and uniform bounds on individual mean prices cannot suffice. The distinction between an ordinary phase transition and a logarithmically moving crossover must be proved using more structure.
