# YM-SEED71qvzxj. Second integration by parts above the two-thirds scale

## Result

Use the smooth augmented Wilson chart of SEED71qvzxh §§1–3.
Write \(t\) for the coupling, \(L=\log t\),
\(\lambda=t^{-1/2}\), \(\tau=\lambda\sqrt L\).
For fixed \(0<\delta<1/24\), take
\[
    t^{33/50}\le b\le t^{3/4-\delta},\qquad
    b\le N_i\le2b,\qquad r=t^{1/2-\delta/4}/b .                    \tag{1}
\]
Here b and all four periods are integers. At every allowed
fixed angular tuple a and throughout the product domain specified
below, I obtain the **conditional** bounds
\[
 \begin{gathered}
    \partial_{yy}^2\mathcal V_a\succeq D/2,\qquad
    cD\preceq\Phi_a''\preceq CD,\qquad
    \Phi_a(z)=-\log\int e^{-\mathcal V_a(z,y)}dy ,\\
    \Pr\{\lambda\|z\|_\infty\ge\epsilon_*/(2b)
        \ \text{or}\ \lambda\|y\|_\infty\ge d_*r^2/2\}
                                                    \le C_k t^{-k} .\tag{2}
 \end{gathered}
\]
The probability is the normalized augmented chart at fixed a.
The two norm cutoffs have sufficiently small fixed constants
\(\epsilon_*,d_*>0\), and k is any fixed positive exponent.
In particular these inequalities permit \(r\) substantially
below \(t^{-1/6}\).

There are two improvements over R404 (23). Translation invariance
removes the bulk term from the high conditional mean. A second
integration by parts gains a power in the variance of the
quadratic test in the low Hessian. This latter step also has to
be applied to its covariance with the Taylor remainder. The
arguments still require the leading trace cancellation of R369.

## Labels and dependencies

**Conjectured** pending independent paper review. **Source-claims**
for the earlier chart calculus, its power counting at zero, the
log Jacobian estimates and the fixed-angle trace cancellation.
The probability in (2) does not address which fields lie in a
chart. Placement and use in thermal recursions are separate.

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git ls-tree -r --name-only 0917fb1a7 "$N" | grep -E '/YM-(R(351|369|373|375|404)-|SEED71qvzxh-)'
~~~

### 1. The conditional law

Use SEED71qvzxh (3)–(4) exactly. The physical array in the
coordinate gauge is \(e^{\lambda x_{u,i}}e^{a_i}\). The
angular tuple lies inside the cap of that note. On the
mean-zero co-closed space take \(D\) with symbol
\(\rho^2=\sum_i |1-e^{\mathrm i p_i}|^2\).
Use the cosine and sine multipliers \(A,B\) through the
transition band \(r<\rho<2r\), so \(A^2+B^2=I\).
Here B denotes the sine multiplier. Write
\[
 \begin{aligned}
       x&=Az+By,\qquad \lambda\|z\|_\infty<\epsilon_*/b,\qquad
                            \lambda\|y\|_\infty< d_* r^2,\\
       \mathcal V_a&=\tfrac12\langle z,Dz\rangle+
             \tfrac12\langle y,Dy\rangle+
                   V_a(x)-\tfrac12\langle x,Dx\rangle,\qquad
       V_a(x)=\lambda^{-2}[S_a(\lambda x)-S_a(0)]-j_a(\lambda x).
 \end{aligned}
\]
\(S_a\) is the plaquette action without t, \(j_a\) the
log Jacobian change of R373. Use ordinary counting norms,
with z on \(\rho<2r\) and y on \(\rho>r\). The high inverse
\(G=D^{-1}\) acts only in the latter space. All multiplier
maps include the appropriate slice projection on their spectral
space, except that A and B may act by scalar convolution on
an already co-closed input. Let \(R=B G^{1/2}\) as a map
from the high space to the physical coordinates,
\(\overline G=RR^*\), and
\[
 \begin{split}
   m_y&=Ey,\qquad \chi=G^{-1/2}(y-m_y),\qquad
   w=Az+B m_y,\qquad x=w+R\chi,\\
   \zeta&=\|w\|_\infty,\qquad
   \eta=\tau/r,\qquad \omega=1/(br)+\eta^2 .
 \end{split}
\]
Expectations through §6 are conditional on \(z,a\).

The deterministic hypotheses of SEED71qvzxh §§1–2 hold since
\[
 r\ge t^{-1/4+3\delta/4},\qquad
 br\to\infty,\quad b r^2\to\infty,\qquad
 \lambda/r^2\le t^{-3\delta/2}.
\]
In particular the complement, injectivity and determinant
estimates there are unchanged. The high Hessian dominates
\(D/2\) by the local bound
\(C(b^{-1}+d_*r^2+\lambda^2)\) on its error from D. We may
therefore use the following initial bounds of that note:
\[
 \begin{split}
 \|m_y\|_\infty&\le C\lambda/r^2=o(1),\qquad
 \zeta\le C[\epsilon_*/(\lambda b)+\lambda/r^2],\\
 (E\|x\|_\infty^k)^{1/k}&\le C_k\sqrt L,\qquad
 \operatorname{Var} A_0\le 2 E|\partial_\chi A_0|^2 .             \tag{3}
 \end{split}
\]
For dependence on the exponents, \(G B^*\) including projection
has maximum row sum at most \(C r^{-2}\) by smooth shells, and
the covariance diagonals of both G and \(\overline G\) are bounded.
During the continuation from \(z=0\), assuming
\(\|m_y\|_\infty\le1\) gives bounded fixed coordinate moments of
x from the tilted variance inequalities. The high residual gradient
before projection then has mean \(O(\lambda)\) coordinatewise
by the Taylor expansion in SEED71qvzxh §2. This proves the first
bound of (3) by integration by parts, closing the assumption.
The discarded cutoff terms in every integration by parts in this
note are smaller than every inverse power of t. As in R373 §2
insert a smooth cutoff between one half and three quarters
of the high maximum. The number of coordinates and suprema
of the tests and their derivatives on the domain are polynomial,
while the tail is a polynomial times
\(\exp(-c r^4/\lambda^2)\), where \(r^4/\lambda^2\ge t^{3\delta}\).
The proof uses at most two log Jacobian derivatives.

Put
\[
   \mathcal R
      =R^*\{\nabla(V_a-\tfrac12\langle x,Dx\rangle)
        - E\nabla(V_a-\tfrac12\langle x,Dx\rangle)\}
      =\mathcal R_S+\mathcal R_j .
\]
In this display the gradient is in x. The kinetic subtraction is
included in \(\mathcal R_S\), and the log Jacobian with its
minus sign in \(\mathcal R_j\). Both parts are centered separately.
By (4) of SEED71qvzxh the score for integration by parts in
\(\chi\) equals \(\chi+\mathcal R\) up to a constant of the
discarded order. In what follows \(\partial\) denotes derivative
in \(\chi\). All equalities using this score suppress only
the stated boundary errors.

Use the first-difference estimate of R404 (7) on two tests
\(R e,R e'\) for unit vectors. As in SEED71qvzxh §2,
\[
 \begin{split}
  (E\|\partial\mathcal R_S\|_{\rm op}^4)^{1/4}&\le C\eta,\qquad
  \|\partial\mathcal R_j\|_{\rm op}\le C\lambda^2/r^2,\\
  \operatorname{Cov}(\mathcal R)&\preceq C\eta^2 I,\qquad
                \|\operatorname{Cov}(\chi)-I\|\le C\eta.          \tag{4}
 \end{split}
\]
Indeed the action Hessian error in the whitened coordinates costs
\(C(q/r+q^2/r^2)\) for \(q=|a|+\lambda\|x\|_\infty\), and
R373 (5) bounds the determinant term. Apply (3) to each linear
test of the centered score. Then integrate a linear test of
\(\chi\) and use \(\operatorname{Cov}(\chi)\preceq2I\).
In particular each coordinate covariance of \(R\chi\) differs
from the corresponding entry of \(\overline G\) by \(O(\eta)\).

### 2. An improved high mean

The unprojected log Jacobian derivative has the useful bound
\[
       |(j_a'(v)-j_0'(0))_e|
                     \le C(\|v\|_\infty+|a|)                     \tag{5}
\]
at each real coordinate e. In R373 (4) a derivative of the
complement matrix is a sum of boundedly many rank-one terms
with column \(P_E e_i\) on the same link and bounded rows.
The row differences from zero are \(O(\|v\|_\infty+|a|)\)
in second norm. For the inverse in the trace derivative use
\((M_a^{-1}-I)P_E e_i=-M_a^{-1}(M_a-I)P_E e_i\) and the column
bound in R373 §1. The local exponential determinants have the
same bound by smoothness. This proves (5).

In the equation for \(m_y\) expand the ambient gradient before
the high projection. Its constant coefficient vanishes on
projection. Its linear coefficient at zero physical fluctuation
is \(Q_a-D\) on the slice with a bounded-incidence extension
of size \(O(b^{-1})\). For example use the difference of the
ambient action Hessians at angular a and at zero, since the latter
is D after restriction. For the quadratic coefficient use
\(\lambda S_0'''(0)/2\). Its contraction with
\(\overline G\) is translation invariant so the high
projection kills it as well. By (3)–(4), replacing
\(E[xx^*]\) by \(\overline G\) costs at most
\(C(\zeta^2+\eta)\) on each local entry. Changes in the
coefficient and higher-order terms cost \(C\lambda^2\)
per coordinate including the factor \(\lambda\) on the
quadratic term. For the Jacobian (5) costs \(C\lambda\tau\)
after scaling, since \(j_0'(0)\) is also translation invariant.
Combined with the row bound for \(G B^*\) this gives
\[
   \|m_y\|_\infty
            \le C r^{-2}\big[b^{-1}\zeta+
                                \lambda(\zeta^2+\eta+\tau)\big].
\]
Use the initial \(\zeta=o(1)\) and
\(\zeta\le C[\epsilon_*/(b\lambda)+\|m_y\|_\infty]\).
Both \(1/(br^2)\) and \(\lambda/r^2\) tend to zero, and
\(b\lambda^2\eta/r^2\le C t^{-13\delta/4}\sqrt L\). Hence
\[
       \|m_y\|_\infty=o(1/(b\lambda)),\qquad
             b\lambda\zeta\le C\epsilon_*+o(1).                   \tag{6}
\]
This gain uses centering of a translation-invariant tensor.
A sharp estimate on derivatives of \(m_y\) is unnecessary.

### 3. Second score identities

Taylor expansion at zero as in R404 (7), now **taking the
expectation before estimating the linear term**, gives
\[
   \|E\partial\mathcal R_S\|
       \le C\{(|a|+\lambda\zeta)/r+
                           (|a|^2+\tau^2)/r^2\}\le C\omega .
\]
Indeed the linear term uses the physical mean \(\lambda w\)
and the constant angular a. The Wilson cubic has a difference
on one of the two high tests after summation by parts. The
coefficient of every remaining quadratic error has fixed mean
bounded by \(C(|a|^2+\tau^2)\). Thus two integrations by parts
yield
\[
 \begin{split}
   E\chi\mathcal R_S^*&= E\partial\mathcal R_S^*
                                  -E\mathcal R\mathcal R_S^*,\\
   E\chi\chi^*&=I-E\partial\mathcal R+
                                      E\mathcal R\mathcal R^*,\\
 \|E\chi\mathcal R_S^*\|+\|E\chi\chi^*-I\|&\le C\omega .           \tag{7}
 \end{split}
\]
Each derivative matrix here is symmetric. Covariances on the
right use (4) also for the separate centered parts.

Let h be any real low test of counting norm one, \(l=A h\),
\(d_h=\|D^{1/2}h\|\), \(T_l=S_0'''(0)[l,\cdot,\cdot]\).
Set
\[
         F=R^* T_l R,\qquad J=\chi^*F\chi .
\]
We use \(\operatorname{Tr}F^2\le C\) as in R369 (8) and
SEED71qvzxh §2. This follows by summing the two inverse
squares from the cubic vertex. In particular
\(E\|F\chi\|^4\le C\) by sub-Gaussian linear tests in (3),
and \(\operatorname{Var}J\le C\).

The following two elementary estimates keep the dimension
out of the next integration by parts.

* For any centered vector Z satisfying
\((E\|\partial Z\|^4)^{1/4}\le a_0\), one has
\((E\|FZ\|^4)^{1/4}\le C a_0\). For a real unit vector p
apply (3) to \(p^*Z\) and then to its square. Cauchy bounds
the fourth moment by \(C a_0^4+C a_0^2(E|p^*Z|^4)^{1/2}\).
Apply this along the rows of F and sum by Minkowski on
the squared norm. In particular
\[
 \begin{split}
   \operatorname{sd}(\mathcal R^*F\chi)&\le C\eta,\qquad
   \operatorname{sd}(\mathcal R_j^*F\chi)\le C\lambda^2/r^2,\\
   \operatorname{sd}(\mathcal R^*F\mathcal R_S)&\le C\eta^2
 \end{split}                                                       \tag{8}
\]
by differentiating each product in (3) and using Cauchy on
the two factors of its gradient.
* A matrix C of bounded local incidence with entries given
by translates of a bounded list of coefficient arrays v
satisfies
\[
               \|R^* C R\|_{\rm HS}
                     \le C_1\sqrt L\,\|v\|_2 .                    \tag{9}
\]
Here the right side includes the second norms of all arrays
in the fixed list. It suffices to prove this for a single
pair of shifts of diagonal multiplication. In
\(\operatorname{Tr} C^*\overline G C\overline G\) the kernel
multiplying \(|v_i v_j|\) is bounded in both absolute row
and column sums by \(C_2 L\), by Cauchy applied to two
shifted rows or columns of \(\overline G\). These rows
and columns have squared norm at most \(C_2 L\) by the
normalized inverse fourth-power sum in four dimensions.

For later use one score integration gives
\[
 \operatorname{Cov}(J,H)=E\langle F\chi,\partial H\rangle
                       -\operatorname{Cov}(\mathcal R^*F\chi,H).
                                                                    \tag{10}
\]
In particular a linear test H with coefficient p in \(\chi\)
costs \(C\eta\|p\|\), since \(E\chi=0\).

### 4. Variance of the quadratic test

We claim
\[
                     \operatorname{Var}J
                          =2\operatorname{Tr}F^2+O(\omega).       \tag{11}
\]
Apply (10) at \(H=J\). By (7) the first term is the leading
term in (11) up to \(O(\omega)\). In the score term (8)
already pays the contribution from the Jacobian. For the
action part integrate the remaining \(\chi\) once more:
\[
 \begin{split}
 \operatorname{Cov}(\mathcal R_S^*F\chi,J)
     =&\ E\langle F\mathcal R_S,\partial J\rangle\\
      &+\operatorname{Cov}\!\left(
         \operatorname{Tr}(F\partial\mathcal R_S)
                   -\mathcal R^*F\mathcal R_S,\ J\right).
 \end{split}
\]
The first term costs \(C\omega\) by (7) and
\(\operatorname{Tr}F^2\le C\). Equation (8) pays the
quadratic score term. To treat the trace, split off the
linear function in \(\chi\)
\[
             H_0=\lambda\,\operatorname{Tr}
                    [F R^* S_0'''(0)[R\chi,\cdot,\cdot]R].
\]
Its coefficient norm is at most \(C\lambda\sqrt L/r\)
by (9), since \(\|R\|_{\rm op}\le1/r\). Hence the covariance
with J costs \(C\eta^2\) by (10).

In a unit direction q the derivative of the remaining trace
uses
\[
 \lambda\,[S_a'''(\lambda x)-S_0'''(0)][Rq,\cdot,\cdot]
\]
between \(R^*,R\). The local array norm in (9) costs at most
\(C\lambda(|a|+\lambda\|x\|_\infty)/r\), uniformly over q.
Thus by (3) its standard deviation as a trace remainder is
at most \(C\lambda^2 L/r\), which is \(O(\eta^2)\).
This proves (11) without differentiating the Jacobian Hessian.

### 5. Mixed score remainder

Write the fluctuating part of the low derivative as
\[
     \partial_h\mathcal V_a
       =\text{constant}
               +\langle p_0+\lambda p,\chi\rangle+\lambda J/2+H,
\quad
     p_0=R^*(Q_a-D)l,\qquad p=R^*T_l w .
\]
For this section constants in observables can be discarded.
SEED71qvzxh (9) and the first difference in R373 (10) give
\[
       \|p_0\|\le C e_h,\qquad e_h=d_h/(br^2),
       \qquad \|p\|\le C\zeta .
\]
Indeed the mixed linear term is confined to transition
frequencies by translation invariance, where the counting second norm of
h is at most \(d_h/r\). On the cubic with w move a difference
to l or to the high test. Both factors are bounded since
\(d_h\le2r\) and \(\|D^{1/2}R\|\le1\).

The standard deviation bound \(C\lambda^2/r\) on H
from SEED71qvzxh §3 is unchanged. We also need
\[
                |\operatorname{Cov}(J,H)|\le C\lambda^2 L .       \tag{12}
\]
Indeed for the action contribution \(H_S\) the centered gradient
estimate there is
\((E|\partial H_S|^2)^{1/2}\le C\lambda^2/r\)
for the whole gradient. This follows by Taylor expansion of
the action Hessian, subtracting its value at zero field at a
and the order-\(\lambda\) local term at zero angle. Applied
to l, the remaining local array has second probability norm of
its counting norm at most \(C(\lambda/b+\lambda^2)\) by bounded
fourth entry moments. Apply \(R^*\).
The next derivative is
\[
     \partial^2 H_S
       =\lambda R^*[ S_a'''(\lambda x)-S_0'''(0)]
                                [l,\cdot,\cdot]R .
\]
Equation (9) gives \(E\|\partial^2 H_S\|_{\rm HS}\le C\lambda^2 L\).
Consequently use (10) followed by
\[
 E\langle F\chi,\partial H_S\rangle
       = E\operatorname{Tr}(F\partial^2 H_S)
                          - E\langle F\mathcal R,\partial H_S\rangle.
\]
Both errors involving the score are bounded by
\(C\eta\lambda^2/r\) by (8) and the bound on
\(E\|F\mathcal R\|^2\). This is \(O(\lambda^2 L)\) since
\(\lambda/r^2\le1\).

For \(H_j=-\lambda j_a'(\lambda x)[l]\), R373 (5) bounds
the full gradient by \(C\lambda^2/r\). Subtract the linear
term \(-\lambda^2 j_0''(0)[R\chi,l]\), whose covariance
with J costs \(C\eta\lambda^2/r\) by (10). The rest has
gradient of second probability norm at most \(C\lambda^3 L/r\)
by the difference estimate in R373 (5) and (3). This is
\(O(\lambda^2 L)\) and completes (12).

Expand the variance. The linear square costs
\(C(e_h^2+\lambda^2\zeta^2)\), and its cross term with J
after scaling costs at most \(C\lambda\eta(e_h+\lambda\zeta)\).
The square of H costs \(C\lambda^4/r^2\), and its cross term
with the linear part is bounded by their two squares.
Using (11)–(12) gives
\[
 \operatorname{Var}(\partial_h\mathcal V_a)
     =\tfrac12\lambda^2\operatorname{Tr}F^2
       +O\big(e_h^2+\lambda^2(\zeta^2+\omega)+\lambda^3 L\big).    \tag{13}
\]

### 6. The conditional low Hessian

The expectation of the low second derivative has the same
expansion as SEED71qvzxh §3 with \(\omega\) in place of
\(\eta\) for the covariance error. In detail,
\[
 \begin{split}
 E\partial_h^2\mathcal V_a
   =&\ Q_L[h,h]
     +\lambda^2\left(\tfrac12\operatorname{Tr}
        (\overline G S_0''''(0)[l,l,\cdot,\cdot])
                           -j_0''(0)[l,l]\right)\\
    &+O\big(\lambda\zeta(d_h+b^{-1})
          +\lambda^2(\zeta^2+\omega)+\lambda^3 L\big),\\
 Q_L=&\ D+A(Q_a-D)A .
 \end{split}
\]
The cubic term uses the difference estimate on l, with
\(O(b^{-1})\) for angular changes. Every entry of the centered
covariance now differs from its reference by \(O(\omega)\)
by (7). Local products of two translates of l have absolute
sum bounded by one. The local Taylor remainder costs
\(O(\lambda^3)\), including the angular coefficient change
in the fourth derivative. R373 (5) bounds the determinant
error by \(C\lambda^2\tau\sqrt L\).
Subtract (13). As in SEED71qvzxh §3 the trace combination
left inside the factor \(\lambda^2\) costs
\(C(r^2+d_h+b^{-1})\) by R369 (8). Indeed the high cutoff
affects only loop terms with an internal frequency below
\(2r\), and the other frequency is then at most \(4r\) by
the support of l. The relevant normalized inverse-square sum
there is \(O(r^2)\).

Now \(d_h\ge c/b\), \(Q_L\succeq cD\) since \(Q_a\succeq cD\)
and \(A^2+B^2=I\), and \(Q_L\preceq CD\). On dividing the
errors by \(d_h^2\), the terms involving \(\zeta\) are bounded
by \(C\epsilon_*+o(1)\) by (6). The other terms vanish since
\[
 \begin{gathered}
       e_h/d_h=(b r^2)^{-1}=o(1),\qquad
       \lambda^2 b=o(1),\qquad (\lambda b r)^2=t^{-\delta/2},\\
       \lambda^2 b^2/(br)\le t^{-7\delta/4},\qquad
       \lambda^2 b^2\eta^2\le t^{-7\delta/2}L,\qquad
       b^2\lambda^3 L\le t^{-2\delta}L .
 \end{gathered}
\]
Choosing \(\epsilon_*\) small enough proves the low Hessian
bound. Both conditional potentials used for this conclusion
have domains independent of the integrated variable's companion.
In particular differentiating \(\Phi_a\) produces no moving
boundary term.

### 7. The tails and an additional estimate

At fixed angle the low mean is zero by translation invariance
and absence of the constant mode. The inverse on the low space
has diagonal bounded by \(Cr^2\) by the normalized inverse-square
sum. As in SEED71qvzxh §3 the two variance inequalities for
linear tilts, first on the marginal and then conditionally on z,
give the tail bound
\[
    C\,(\textstyle\prod_i N_i)\!
       \left(e^{-c/(\lambda^2 b^2 r^2)}+e^{-c r^4/\lambda^2}\right).
\]
The high mean (3) is \(o(r^2/\lambda)\). The first exponent is
of order \(t^{\delta/2}\), the second at least of order
\(t^{3\delta}\), proving (2).

A useful consequence on any such chart is
\[
 \|m_y\|_\infty\le C t^{-1/2+\delta/2},\qquad
 |\langle q,\lambda x\rangle|\le
   C_k\tau\|D^{-1/2}\Pi q\|_2+C t^{-1+\delta/2}\|q\|_1             \tag{14}
\]
with the second estimate holding off conditional probability
\(C_k t^{-k}\) under the chart at a fixed angle. Here q is
any one deterministic real array, which may depend on a, and
\(\Pi\) projects onto the mean-zero co-closed space. Indeed
repeat §2 with \(\omega\) in place of \(\eta\) in the covariance
error, using (7). By (6),
\[
 \|m_y\|_\infty\le C r^{-2}
     [(b^2\lambda)^{-1}+\lambda(\omega+\tau)]
           \le C t^{-1/2+\delta/2}.
\]
Apply the low and conditional high linear tails to
\(\lambda Az\) and \(\lambda B(y-m_y)\) separately.
The remaining term uses the bounded absolute row sums of B
on co-closed arrays. A polynomial list is allowed by increasing
k before taking a union bound.

## Not done

**GAP.** The conditional bounds concern a single chart at fixed
angle. Control of its placement under the original probability
and an estimate for the resulting absolute thermal count are
separate tasks. The method does not use or prove a small
physical seed. In particular it makes no statement that a
power of t is comparable to a fixed physical length.
