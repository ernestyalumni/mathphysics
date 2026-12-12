# YM-R209 | A bounded reference cost and a physical relaxation scale

## Result

Here is a sufficient test involving two estimates on ordinary periodic Wilson integrals at the **same** bare parameter.

1. At one fixed physical width \(r=bM\), require an absolute bound \(K_r\le B<\infty\). The bound may be arbitrarily large.
2. On longer rings \(m=LM\), require a Poincaré coefficient at most \(A M^2/t\) on gauge-invariant functions for the gauge-averaged observation laws in YM-R207. It suffices to check a one-time relaxation estimate for the particular regressions in Section 2. Exceptions are charged by their **information**, with a finite total budget controlled by the first input.

For common \(A,B\) and arbitrarily large fixed \(L\), if both estimates hold together at arbitrarily fine meshes for each such \(L\), they give a single fixed multiplier with six-percent hits at arbitrarily fine meshes. There is no logarithmic improvement of the natural coefficient in this test and no trace over all field modes. Both inputs are open. A bound only on the cost **per unit volume** at the reference width would be insufficient in this argument.

## Labels

**conjectured**. Paper argument using the comparison of spatial sizes in YM-R165 (1), the product majorant of YM-R173, the separated correlation estimate in YM-R198, the channel identity in YM-R202 and the gauge projection of YM-R207. The nonaveraged variant needs no orbit projection. No measurement or formal replay.

## Evidence

### 1. A finite amount of information on the screening pair

Use the periodic fundamental \(SU(2)\) Wilson field with normalized Haar, unit round link metrics and face factors \(e^{-t(1-\operatorname{ReTr}U_p/2)}\), \(t>0\). Time period \(m\ge8\) is even. Spatial periods are \(2m\), with \(V=(2m)^3\) sites. Take \(1\le r<m/2\) an integer. Let \(X,Y\) be the full spatial slices at zero and \(m/2\), and \(C=(C_+,C_-)\) the spatial slices at times \(r,-r\). We use the notation
\[
  S_j=\operatorname{Tr}(T/\lambda_0)^j,\qquad
  K(j;m)=2\log S_j-\log S_{2j},\qquad
  K_m=K(m;m)
\]
for the positive projected transfer \(T\) in this spatial volume, with top eigenvalue \(\lambda_0\). Thus \(K_r=K(r;r)\) uses the smaller spatial sides \(2r\).

By the spatial-slice Markov property, \(X\) and \(Y\) are independent given \(C\). By YM-R173 (5) and YM-R165 (1),
\[
   I(X;C)\le 2\log S_r-\log S_m
                  \le 2 K(r;m)\le 2(2m/r-1)^3 K_r .                 \tag{1}
\]
To recall the first bound, the joint density against slice Haar is
\[
     T^r(x,c_+)T^r(x,c_-)T^{m-2r}(c_+,c_-)/\operatorname{Tr}T^m .
\]
Bound each of the first two kernels by the geometric mean of its diagonal values, using operator positivity. This gives a product majorant between \(x\) and the pair. Its integral is at most \((\operatorname{Tr}T^r)^2\lambda_0^{m-2r}/\operatorname{Tr}T^m\), by the operator norm on the remaining kernel. The comparison from YM-R165 applies for all positive integers \(r\le m\). No divisibility condition on the two spatial sizes is used. Relative entropy to the normalized product majorant dominates mutual information and is at most the log of that integral. The second bound uses \(1\le S_{2r}\le S_r\) and \(S_m\ge1\).

Observe \(\Theta_u=uX+\sqrt u\,G\) using independent standard Gaussian noise on the \(12V\) real coordinates. For each \(u\) write \(p_u\) for its actual law. We give two options for the tilted law \(\nu_\theta\) and a vector \(F_\theta\).

* Use the ordinary posterior \(\mu_\theta\propto e^{\theta\cdot X}\mu\) and take \(F_\theta=X-a_\theta\), \(a_\theta=\mathbb E_{\mu_\theta}X\).
* Average over the time-zero site rotations \(g\) and take \(\nu_\theta=\bar\mu_\theta\propto Z_\theta(X)\mu\), \(F_\theta=\nabla_\theta\log Z_\theta(X)-a_\theta\), where \(Z_\theta(x)=\int e^{\theta\cdot gx}\,dg\). The integral here is a gauge orbit average.

The second option preserves full gauge invariance of the measure and of each component of \(F_\theta\). For both \(C\) and \(Y\) the joint pairing with \(F_\theta\) is the same under these two choices, as are their individual laws, by changing variables in the Haar integral as in YM-R207 (9). For either option set
\[
              f_\theta(C)=\mathbb E_{\nu_\theta}[F_\theta\mid C].
\]
This vector is centered and its components are gauge invariant on the two screening slices. Indeed rotations there preserve the tilted laws and leave \(F_\theta\) fixed. Also
\[
 \mathbb E_{\nu_\theta}[F_\theta\mid Y]
     =\mathbb E_{\nu_\theta}[f_\theta(C)\mid Y].                     \tag{2}
\]
Both tilts depend only on the inner slice, so they preserve the conditional independence used here.

By YM-R202 (1) applied with each of \(C,Y\) as the target,
\[
 \begin{split}
 d\Lambda(u,\theta)&=\|f_\theta\|^2_{L^2(\nu_\theta)}\,p_u(d\theta)\,du,\\
 \Lambda((0,\infty)\times\mathbb R^{12V})
       &=2I(X;C)\le4(2m/r-1)^3 K_r,\\
 2I(X;Y)&=\int_0^\infty\int
       \|\mathbb E_{\nu_\theta}[f_\theta\mid Y]\|_2^2\,p_u(d\theta)\,du .
 \end{split}                                                         \tag{3}
\]
The identity for \(C\) at infinite precision uses the same finite observation remainder as for \(Y\), since \(C\) is outside \(X\). For finite \(U\), the integral up to \(U\) in the second line equals \(2I(\Theta_U;C)\). The two sides of (2) are evaluated with the posterior at the observation value, including its normalization. The weight in (3) already sums the squared norms over all components.

### 2. Contracting the screened information

Let \(D=m/2-r>0\), \(C_*>0\), and put
\[
      \kappa=\operatorname{arcosh}(1+1/(3t C_*)),\quad
      x=\kappa D,\qquad \alpha(x)=\min\{1,5 e^{-x}\}.
\]
On a specified measurable good set of \((u,\theta)\), require a Poincaré coefficient \(C_*\) for \(\nu_\theta\). For the averaged version this need only hold on invariant functions. For the ordinary version one can use invariance under site rotations **off** time zero. Denote the complement by \(E\). Then
\[
 \boxed{\displaystyle
     K_m\ \le\ 4\alpha(x)(2m/r-1)^3 K_r+(1-\alpha(x))\Lambda(E).}      \tag{4}
\]
The comparison holds on the original ring. In particular no arbitrarily long time periods are required at the fixed spatial volume.

Here are details of the Poincaré input. If \(x\ge\log5\) put \(s_*=(C_*/2)\log(2\sinh x)\). It suffices to have
\[
      \|P_{s_*}^{\nu_\theta} f_\theta\|_2
                    \le e^{-s_*/C_*}\|f_\theta\|_2                   \tag{5}
\]
in the vector norm. Poincaré on the stated space implies (5) by heat dissipation, since the metric and measure preserve the same symmetries. The smaller \(x\) case needs no hypothesis. For a centered smooth scalar \(f\) of \(C\), the first term of YM-R198 (4) gives
\[
   \|\mathbb E_{\nu_\theta}[f\mid Y]\|_2
       \le \frac{e^{s_*/C_*}}{2\sinh x}\|f\|_2
                    +\|P_{s_*}^{\nu_\theta} f\|_2 .
\]
The proof uses the multiplier \(\sinh(\kappa\min(D,{\rm dist}(\cdot,\{-r,r\})))\) on all one-forms and the nonnegative Hodge form. The only error is from the mixed-time Hessian. Neither tilt changes these blocks, even if the orbit integral couples distant links **within** time zero. The mixed-time row bound \(3t(\cosh\kappa-1)=1/C_*\) therefore holds. The estimate needs no a priori derivative bound on \(f\), and passes to general \(L^2\) data by approximation. Apply it coordinate by coordinate and use the triangle inequality. Under (5) the square of the resulting factor is \(4e^{-x}/(1-e^{-2x})\le5e^{-x}\). Elsewhere use contractivity of conditional expectation. Integration in (3), with \(K_m\le 2 I(X;Y)\) from YM-R196 (1), proves (4).

If the test is used only for \(U_0\le u\le U_1\), the contribution to \(\Lambda(E)\) from outside that window is at most
\[
    C_1 V(U_0^4/t^2+U_0^5)+12000 V(1+t^2)/U_1                      \tag{6}
\]
when \(0<U_0\le1\), \(t\ge1\), \((\log t)/m\) bounded and the spatial periods at least six. The first term follows from YM-R207 Sections 1–3 using \(C\) in place of \(Y\), since these slices are also unchanged by time-zero rotations. The second follows from YM-R202 (4)–(5) since tests of \(C\) have zero derivative on \(X\). One may instead use \(2I(X;C\mid\Theta_{U_1})\le48\sqrt2\,tV/\sqrt{U_1}\) by YM-R202 (2). Inside the window, exceptions can be measured using (3). For example, \(\|f_\theta\|_2^2\le3V\) follows from the conditional variance and the fixed norm of \(X\). Hence \(3V\int_{U_0}^{U_1}p_u(E_u)\,du\) is a conservative upper bound for the interior charge. Simply discarding a small fixed fraction of the observations in ordinary probability is not justified. For the choice of \(U_1\) in Section 3 this crude bound with the supremum of the bad probabilities costs order \(m^7(1+t^2)\) times that supremum. The information estimate itself need not cost that much.

### 3. One physical reference

On a trajectory \(t\sim a\log M,\ a>0\), let the reference width be \(r=bM\) with \(b\) a fixed positive integer. Take \(m=LM\) even with integer \(L>2b\). Assume common finite constants \(B\ge0,A>0\). At each hit require
\[
 \begin{gathered}
     K_{bM}(t)\le B,\qquad C_* = A M^2/t,\\
     \text{condition (5) on the good set},\qquad
                     \Lambda(E)\le1/40 .                            \tag{7}
 \end{gathered}
\]
The first bound is in the reference spatial size \(2bM\). The second line concerns the larger spatial size \(2LM\). All comparisons use the same \(t\) and \(M\). The quantifiers are that for every lower bound on the integer \(L\), there is a fixed \(L\) at least that large such that for each mesh threshold \(M_0\) some integer \(M\ge M_0\) satisfies all of (7) and the size conditions simultaneously. Then (4) gives a first six-percent hit on arbitrarily fine meshes at one fixed \(L\). Indeed
\[
 \kappa D\longrightarrow (L/2-b)\sqrt{2/(3A)} .
\]
Thus the limsup of \(K_m\) along these hits at fixed \(L\) is at most
\[
        20 B(2L/b-1)^3
                 e^{-(L/2-b)\sqrt{2/(3A)}}+1/40 .
\]
Choose a single \(L\) large enough to make the first term strictly less than \(1/40\). Eventually \(K_m<1/20<\log(53/50)\). For \(U_0=1/m,\ U_1=(1+t^2)m^4\), (6) tends to zero at this multiplier. For a direct finite test, use the actual right side of (4) and compare with \(\log(53/50)\). No density of hits is asserted. The logarithmic trajectory enters the window estimate via the moment hypotheses of YM-R207, including the bound on \((\log t)/m\). It cancels from the rate product in (7).

The same proof permits \(A=A_L\) depending on the multiplier, provided
\[
              \limsup_{L\to\infty} A_L(\log L)^2/L^2<1/54
\]
on the eligible multipliers. Indeed for some \(c>54\) the limiting value of \(\kappa D\) at each such fixed \(L\) is at least \((1-2b/L)\sqrt{c/6}\log L\) eventually in \(L\). The resulting power of \(L\) beats the cubic cost. This observation from the Opus reading trades the logarithm of \(m\) in YM-R198 for the logarithm of \(L\). An upper bound growing in \(M\) in place of \(B\) would still leave an uncontrolled term at each fixed \(L\).

There is a variant without a reference width, with a stronger cost input on the larger torus. The second line of (3) can use \(4K(r;m)\) directly. Thus \(\limsup K(r;m)\le B_L\) with \(B_L e^{-(L/2-b)\sqrt{2/(3A)}}\to0\) along the same hits suffices. The spatial comparison is what permits an arbitrary common bound on a **smaller** torus instead. Even a polynomial growth bound in \(L\) is harmless here if it is uniform in \(M\).

A transfer gap alone would give
\[
      S_m-1\le e^{-(m-r)\gamma}(S_r-1)
                    \le e^{-(m-r)\gamma}\big(e^{K(r;m)}-1\big)
\]
on the large spatial torus if every \(\kappa_j\ge\gamma\). With only \(\gamma\asymp1/M\) and the cubic upper bound on \(K(r;m)\) from (1), this last estimate need not be small for any large \(L\). In (4) it is the information itself that is contracted, retaining a polynomial prefactor. The price is a hypothesis on posterior relaxation. The argument does not infer that hypothesis from an unconditioned transfer gap.

### 4. A scalar control and a limit on the inference

The ordinary version can be checked on the real scalar model of YM-R200 with precision \(t(\Delta+\mu^2 I)\) and \(\mu M\ge c>0\). The Gaussian posterior adds \(uP\) on the observed slice and therefore has Poincaré coefficient at most \(M^2/(tc^2)\) by the Hermite spectrum. The mixed-time precision entries are unchanged and their weighted row bound is \(2t(\cosh\kappa-1)\), within the allowance of Section 2. The separated estimate follows by the same proof on the scalar Gaussian space, with integration by parts on smooth tests, or directly on the linear observations. The channel identity uses the conditional Gaussian derivative as in Section 1 of YM-R202. For the Gaussian case the scores are affine and their integrability is immediate at positive precision. At zero the centered-noise predictor bound still tends to zero. At infinity the missing information tends to zero by continuity of finite nonsingular Gaussian covariances for \((X+G/\sqrt U,C)\) and \((X+G/\sqrt U,Y)\). Use the entire precision integral. The compact spin bounds in (6) are not needed for this check.

In this model use the first inequality of (1) and the actual transfer sum in the larger spatial volume. By YM-R204 Section 1, at \(\mu=c/M\) the frequencies have \(m\omega_k\ge d_c(c L+|k|)\) for a constant \(d_c>0\). Monotonicity extends this lower bound to \(\mu M\ge c\). At \(r=bM\), \(r\omega_k\ge d_c b(c+|k|/L)\), whence
\[
     \log S_r=\sum_k-\log(1-e^{-r\omega_k})
                         \le C_{b,c}(1+L^3)
\]
by summing the exponential over three-dimensional frequencies. This supplies the required polynomial bound, including a constant at the reference size. There is no need to transfer the Wilson spatial comparison to scalar fields. Conversely, at \(M\mu\to0\) the spatial zero mode alone makes \(K_{bM}\) diverge by the exact partition formula in YM-R200 (13). The full posterior gap bound also fails uniformly down to zero precision, since the unobserved constant spatial-temporal mode costs \(t\mu^2\) at \(u=0\) and the lowest eigenvalue is continuous. The collapse of the reference bound already defeats (7), independently of any exceptional set allowance.

The scalar example shows why a bounded reference can be a demanding infrared condition. Also, the posterior Poincaré hypothesis in (7), while strong in the long-box limit with uniform \(A\), permits nonvanishing correlations at separations proportional to \(M\). At fixed \(L\) the available exponential factor has a fixed limit. This avoids the specific obstruction to a logarithmically faster uniform rate discussed in YM-R199. It does not establish either physical input.

## Not done / not checked

GAP: no absolute upper bound \(B\) at a reference physical width has been derived for the running Wilson integral. The natural-scale posterior relaxation estimate and its exceptional information cost are also open. The reduction does not prove existence or uniqueness of the continuum theory or a mass gap.

## Resume here

Try to estimate the invariant regression \(f_\theta(C)\) directly. It is sufficient to prove the weighted contraction on those observations that carry most of \(I(X;C)\). The estimate of \(K_r\) needs a bound for the entire spatial volume at one physical length, with no requirement that this bound already certify a small strip.
