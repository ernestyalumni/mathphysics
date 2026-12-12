# YM-R341 | A volume-order remainder after the first Wilson bulk term

## Result

Use either of the two periodic fundamental \(SU(2)\) Wilson boxes of YM-R333, with periods \(N=(b,2b,2b,2b)\) or \((2b,2b,2b,2b)\), volume \(W\), \(q=9(W-1)\), and
\[
        L=\log t,\qquad \lambda=t^{-1/2},\qquad
                    \sqrt L\le b\le \frac{\sqrt t}{L^{3/2}} .
\]
All constants below are uniform for large \(t\) and fixed small chart parameters \(\epsilon,\kappa\). Work at **each fixed** constant tuple \(a\) in the angular chart of YM-R327 Section 1. The other coordinate is \(v\) in its ordinary mean-zero transverse slice \(\mathscr V\), restricted to \(\|v\|_\infty<\epsilon/b\). Write \(S_a(v)\) for the sum of plaquette prices, \(S_0=S_a(0)\), \(J(a,v)\) for the positive volume density, \(\mathcal R(v)=\log[J(a,v)/J(a,0)]\) and \(Q=S_a''(0)\). Define
\[
 \begin{split}
 Y&=\int_{\|v\|_\infty<\epsilon/b}
             e^{-t(S_a(v)-S_0)+\mathcal R(v)}\,dv,\qquad
       G_N=(2\pi/t)^{q/2}(\det Q)^{-1/2},\\
 F&=W L^3/t^2+t^{-10}, \qquad \beta_a=\beta_N(a)
                       \quad\text{from YM-R327 (19)} .
 \end{split}
\]
Use counting volume on this linear slice and denote the probability in \(Y\) by \(\nu\). Let \(w=w_a(v)\) be the smooth product cutoff of the four based handles of YM-R333 (5) and \(w_0=w_a(0)\). Our proposed estimates are
\[
 \boxed{\begin{aligned}
 \log(Y/G_N)&=\beta_a W/t+O(F),\\
 \mathbb E_\nu w&=w_0+O(b^2/t),\\
 \mathbb E_\nu\!\left[w\left(t(S_a-S_0)-q/2-\beta_a W/t\right)\right]
                  &=O(F+b^2/t).
 \end{aligned}}                                                       \tag{1}
\]
Thus the errors in (1) are \(O(L^{-3})\) even at the upper end. The coefficient can depend on the background and the periods. This calculation does not replace it by its infinite-volume value. It also makes no claim that an actual Wilson configuration is covered by this chart with high probability.

## Labels

**conjectured**. Paper argument using the chart differential and action derivative bounds of YM-R325, the Fourier and vector estimates of YM-R323, the setup and variance inequality of YM-R327, and the radial identity of YM-R333. The new bounds concern the fourth log determinant derivative, a second use of the cubic integration by parts, and the covariance with a translated handle average. No numerical or formal check.

## Evidence

We use the following conditional inputs with the **same** fixed angular domain \(\max_i N_i|a_i|<0.55\pi,\ b\,{\rm dist}(a,\mathcal C)<\kappa\) as in YM-R325, where \(\mathcal C\) is the collinear locus.

* Use only the deterministic chart differential and form bounds of YM-R325 (2)–(4), Sections 5–6. Their proofs use small \(\kappa,\epsilon\) and comparability of the periods, independently of the range for its probability assertion. The face terms have uniformly bounded derivatives through order six on this domain by smoothness on the compact set of local exponential coordinates and bounded incidence. The gauge matrix formula, the constant determinant factor from the pinned shear and the nonzero frequency coercivity are as in YM-R327 Section 5 and YM-R315 Section 2.
* YM-R327 (5)–(7), (16)–(19) supply the convex variance argument, cutoff construction and definitions of the Gaussian terms. We apply YM-R323 (2), (3), (16) and (18) only on translation-invariant laws. We check below the bounds needed on these larger domains.
* The weight is the product of four smooth class functions in YM-R333 (5), with values in \([0,1]\) on straight based handles. For its radial identity we use the cutoff estimate from that note after (7). Only the bound \(|X_*|\le CtW\) on the full chart is needed away from the small region. It follows by bounded local action derivatives and the uniform log Jacobian Hessian with vanishing first derivative at zero.

### 1. A kernel bound for the gauge determinant

Put \(j(z)=(1+d(z,0))^{-3}\) in the periodic site metric, for example maximum distance. Use counting convolution. The following estimates include coincident sites:
\[
 \|j\|_1\le C b,\qquad
 j*j\le C(1+d)^{-2}\le C b j,\qquad
 j^{*p}(0)\le
 \begin{cases}
 C & 1\le p\le3,\\
 C\log(2b)&p=4 .
 \end{cases}                                                        \tag{2}
\]
For \(R=1+d(z,0)\), sum \(j(y)j(z-y)\) first within distance \(R/3\) of either singularity, with contribution \(O(R^{-2})\) for \(R\ge4\). Where both distances are at least \(R/3\) and at most \(4R\), use the \(O(R^4)\) volume. Beyond this use dyadic shells with comparable distances. Bounded \(R\) follows by square summability. The diagonal statements follow by summing \(j(j*j)\) and \((j*j)^2\). Here \(d\le b\) in the maximum metric. All internal matrix sizes are fixed.

Use the gauge derivative \(M(v)\) with unscaled mean-zero vertex input, transverse input and constant array input, as in YM-R327 Section 5. The pinned-to-mean-zero factor is independent of \(v\). If \(M_0=M(0)\), each local evaluation needed from \(M_0^{-1}\), at an input vertex or an adjacent link or on the constant array, has a kernel bounded in norm by \(Cj\). Here and below distances for edges use their starting sites.

For details write \(z_i=1-e^{\mathrm i k_i}\), \(B_i=I-e^{\mathrm i k_i}{\rm Ad}(e^{a_i})\). The nonzero frequency multipliers for the vertex and transverse components are
\[
           (z^*B)^{-1}z^*,\qquad I-B(z^*B)^{-1}z^* .
\]
Use the Hermitian lower bound for \(z^*B\) from YM-R327 (23) and its proof at the discrete nonzero modes. For angles at distance \(r\ge C_0/b\) from zero, with \(C_0\) large, the same bound holds continuously by
\(\|z^*B-|z|^2 I\|\le C |z|/b\). The first multiplier has derivatives of order \(p\le 5\) bounded by \(C_p r^{-1-p}\), the second by \(C_p r^{-p}\). Indeed the derivatives of \(z^*B\) cost \(C_p r^{2-p}\) there and one differentiates the inverse by the product rule. Neighbor shifts preserve the weaker first bound. Away from zero use smooth periodic coordinates.

Cut the symbols smoothly into dyadic annuli of radii \(r\gtrsim C_0/b\), leaving \(O(1)\) low modes. These modes have size \(O(b)\), giving \(O(b^{-3})\) in the site kernel after division by \(W\), including the bounded constant-mode multiplier. On each remaining annulus the absolute sum divided by \(W\) costs \(C r^3\). A fifth difference in one angle at grid spacing \(2\pi/N_i\) costs an additional \(C(br)^{-5}\), including the smooth cutoff derivatives. The cutoffs may start at \(2C_0/b\), with \(C_0\ge10\pi\) large enough to contain the five shifts in the regular region when they meet the support. Sum by parts in a coordinate attaining the maximum site distance, where the phase difference has size at least \(c d/b\). The bound becomes \(C r^3(1+rd)^{-5}\). Summing the annuli gives \(Cj\). This proves the asserted kernel estimate without taking a continuous derivative through a shifted low mode.

For \(m=1,\dots,4\) each row at \(e\) of \((\partial^m M(v)[x_1,\ldots,x_m])M_0^{-1}\) is bounded entrywise in column \(f\) by
\[
                 C j(e-f)\prod_l |x_l(e)|.
\]
Only local smooth coefficients in the chart formula are differentiated. Likewise \((M(v)-M_0)M_0^{-1}\) has entries bounded by \(C\|v\|_\infty j(e-f)\). By (2) the Neumann series for the inverse of identity plus this last matrix converges in row norm for \(b\|v\|_\infty\le\epsilon\) small enough. For a product beginning with the differentiated row, each further convolution costs at most \(Cb\|v\|_\infty\) times its preceding bound. Consequently **the same differentiated row bound holds with \(M(v)^{-1}\)** in place of \(M_0^{-1}\).

A derivative of \(\mathcal R\) of order \(m\) is a fixed linear combination of traces with \(1\le p\le m\) such differentiated factors, each direction assigned to exactly one factor. In absolute value these are sums along closed walks with edge weight \(j\). Fixing the row of the factor carrying a specified input leaves total weight at most \(Cj^{*p}(0)\). With two distinguished directions, Cauchy on the walk sum gives the product of their counting norms, including when both occur at the same row. With one distinguished direction use its counting one-norm. Thus
\[
 \begin{split}
 |\partial^3\mathcal R(v)[p,q,x]|
        &\le C\|p\|_2\|q\|_2\|x\|_\infty,\\
 |\partial^4\mathcal R(v)[p,x,x,x]|
        &\le C\log(2b)\|p\|_1\|x\|_\infty^3 .
 \end{split}                                                         \tag{3}
\]
The first bound improves the estimate by one power of \(b\). In the second, the logarithm replaces a cost of order \(b^2\) when bounding a Taylor remainder per unit volume.

### 2. The scaled laws and the radial error

Use \(x=v/\lambda\), \(M=A\sqrt L\) with a sufficiently large fixed \(A\), and \(\mathcal H=\{\|x\|_\infty<M\}\) in the slice. The maximum is over the Euclidean lengths of the \(4W\) imaginary quaternion entries. Write \(S_j,J_j\) for the homogeneous Taylor terms of \(S_a,\mathcal R\) at zero including factorials, evaluated at \(x\). Both linear terms vanish by translation invariance. Set
\[
 \begin{aligned}
 V&=t(S_a(\lambda x)-S_0)-\mathcal R(\lambda x),\qquad
 C_3=S_3,\quad R=S_4-J_2,\quad T=S_5-J_3,\\
 \Phi&=\lambda C_3+\lambda^2 R+\lambda^3 T,\qquad
 U_s=\tfrac12\langle Qx,x\rangle+s\Phi,\qquad \Delta=V-U_1,\\
 X_*&=t(S_a(\lambda x)-S_0)-\tfrac12 x\cdot\nabla V,\qquad
 X=-\lambda C_3/2-\lambda^2 R-3\lambda^3 T/2 .
 \end{aligned}
\]
The sign on \(J_j\) in \(X\) comes from \(+\tfrac12 x\cdot\nabla\mathcal R(\lambda x)\). On \(\mathcal H\) bounded local sixth derivatives of \(S_a\), (3) and \(t\lambda^6=\lambda^4\) give
\[
 \|\nabla\Delta\|_2\le C\lambda^4\sqrt W(M^5+L M^3)
            \le C\lambda^4\sqrt W L^{5/2},\qquad
 |\Delta|+|X_*-X|\le C\lambda^4 W L^3 .                              \tag{4}
\]
Indeed for an input \(p\) use its one-norm in (3) and in the local gradient remainder, and then \(\|p\|_1\le2\sqrt W\|p\|_2\). Taking \(p=x\) controls the radial remainders. Integrating the gradient from zero controls the values. The \(R,T\) Hessians on this region obey
\[
                    \|R''\|\le C L,\qquad \|T''\|\le C L^{3/2}.     \tag{5}
\]
Here we used the first bound in (3) at zero, and YM-R325 (2).

Let \(D\) be the ordinary scalar Laplacian on the slice. Write
\(|f|_-=\|D^{-1/2}f\|_2,\ |u|_+=\|D^{1/2}u\|_2\).
The following probabilities have density proportional to the exponential of minus the named potential:
* \(V\) on the entire scaled chart,
* \(U_s\) on \(\mathcal H\) for \(0\le s\le1\),
* \(U_1+r\Delta\) on \(\mathcal H\) for \(0\le r\le1\).

They are translation invariant. Their Hessians of the potential are bounded below by \(cD\). For \(V\) this uses YM-R325 (2) and \(b^2/t=o(1)\). For \(U_s\), use \(Q\asymp D\), the bound \(CbM\) for \(D^{-1/2} C_3''(x) D^{-1/2}\) of YM-R325 (3), (5), and \(\lambda b\sqrt L=O(1/L)\). This also gives containment of \(\mathcal H\) in the full chart. The last family uses convex combination.

Hence for all these laws the variance bound of YM-R327 (5) holds:
\[
                 {\rm Var}\,f\le C\mathbb E|\nabla f|_-^2.          \tag{6}
\]
Both domains are convex in the slice, and the smooth convex exhaustion there still applies with either radius. Linear tilts preserve the curvature and therefore the same variance constant. For a scalar coordinate the second derivative of its log moment generating function is its variance in the tilted law, at most a uniform constant by (6) and the diagonal bound for \(D^{-1}\). Integrating twice gives the Gaussian moment generating function bound. Since the untilted means of \(x\) vanish, the same argument as in YM-R327 (6)–(7) gives uniformly sub-Gaussian component tails and all fixed component moments bounded by constants. The counting estimates used below include
\[
              \|D^{-1}\|\le Cb^2,\quad
  {\rm Tr}\,D^{-1}\le C W,\quad {\rm Tr}\,D^{-2}\le C W L .
\]
The union tail above \(M/2\) in maximum norm is at most \(t^{-300}\) for the three families and the unrestricted Gaussian of precision \(Q\). We use \(W\le t^2\), choose \(A\) after fixing a common curvature lower bound, and finally take \(t\) sufficiently large.

### 3. A variance table at the interacting laws

Write
\[
 \begin{gathered}
 G=Q^{-1},\qquad H=C_3''(x),\qquad u=G\nabla C_3,\\
 A_4=\langle\nabla C_3,u\rangle,\quad
 B_5=\langle\nabla A_4,u\rangle,\quad
 P_*=\langle\nabla R,u\rangle,\quad N_*=\langle\nabla T,u\rangle .
 \end{gathered}
\]
All gradients are in \(\mathscr V\). For either family on \(\mathcal H\) we use
\[
 \begin{array}{c|c}
 f&{\rm Var}\, f\ \text{at most}\\ \hline
 C_3&C W\\
 A_4,\ R&C W L^3\\
 T&C W L^4\\
 B_5,\ P_*&C W b^2 L^4\\
 N_*&C W b^2 L^5
 \end{array} \qquad
                  \mathbb E |N_*|\le C W L^2 .                     \tag{7}
\]
Here are the inputs and the extra estimates. By (6) on the entries of \(D^{-1/2}\nabla C_3\), with zero mean by translation and the slice constraint, YM-R323 (2) gives
\[
      \mathbb E|\nabla C_3|_-^2+\mathbb E|u|_+^2\le C W.
\]
Indeed \(Q\) is translation invariant and \(D\) is scalar on each frequency fiber. Hence \(G\) commutes with \(D\), \(0\prec G\preceq C D^{-1}\) and the cubic is a bounded-incidence translation-invariant restriction at each \(a\). The bounds on \(A_4,B_5\) are YM-R323 (3), and its (16), (18) give
\[
       \mathbb E\sum_i |u_i|^4\le C W L^4,\qquad
       \mathbb E\|u\|_2^2\le C W L^2,\qquad
       \mathbb E |H u|_-^2\le C W L^3 .                              \tag{8}
\]
We used fixed component count to pass between scalar and link norms. These estimates are for the unweighted laws before inserting the handle product.

For \(f=R,T\) apply (6) twice. Again the gradient mean vanishes by translations. Thus, with \(D^{-1}\) diagonalized and \(2r_i r_j\le r_i^2+r_j^2\) for its eigenvalues,
\[
 \mathbb E|\nabla f|_-^2
  \le C\mathbb E\,{\rm Tr}(D^{-1}f'' D^{-1} f'')
  \le C\,{\rm Tr}(D^{-2})\sup_{\mathcal H}\|f''\|^2.
\]
By (5) this costs \(C W L^3\) for \(R\) and \(C W L^4\) for \(T\). This also bounds \(\mathbb E |N_*|\) as claimed by Cauchy. The gradient of \(\langle\nabla f,u\rangle\) is \(f''u+H G\nabla f\). Its second moment in squared dual norm costs at most
\[
  C b^2\sup_{\mathcal H}\|f''\|^2\mathbb E\|u\|_2^2
                  +C b^2 L\mathbb E|\nabla f|_-^2
\]
using the relative cubic bound in Section 2. This proves the remaining entries in (7).

The following **directional means** will be important:
\[
 \mathbb E|\langle\nabla f,u\rangle|\le C W L^3
                            \qquad(f=B_5,\ P_*,\ T).                \tag{9}
\]
For \(T\) this is in (7). For \(P_*\) use \(\langle R''u,u\rangle+\langle\nabla R,G H u\rangle\), (5), (8) and the dual gradient estimate for \(R\). For \(B_5\) use
\[
             \langle\nabla B_5,u\rangle
               =2 C_3'''[u,u,u]+4\langle H u,G H u\rangle .
\]
The first term is bounded by \(C\sum_i |u_i|^3\) from bounded incidence, with expected value at most \(C W L^3\) by (8) and Hölder. The second costs \(C W L^3\) by (8). Directly using the square root of the variance of \(B_5\) in place of this computation would lose a power of \(b\).

### 4. Apply the cubic identity also to the odd tests

On the \(U_s\) law use a subscript \(s\). Let \(D_*=\lambda A_4+\lambda^2P_*+\lambda^3 N_*\). Uniformly on this interpolation,
\[
 \begin{aligned}
  3\mathbb E_s C_3&=-s\mathbb E_s D_*+O(t^{-20}),\\
  3{\rm Cov}_s(f,C_3)&=\mathbb E_s\langle\nabla f,u\rangle
                     -s\,{\rm Cov}_s(f,D_*)+O(t^{-20})
                  \qquad(f=A_4,R,B_5,P_*,T).
 \end{aligned}                                                       \tag{10}
\]
Indeed \({\rm div}\,u={\rm Tr}(G H(x))\) vanishes as a translation-invariant linear functional on the slice. Euler gives \(\langle Qx,u\rangle=3C_3\). Integrate the divergence of \(fu\) against the density with the cutoff of YM-R327 (16), subtracting the constant-test identity times \(\mathbb E_s f\). This extends YM-R327 (17) to the last three tests. For clarity, on \(\mathcal H\) we can use \(\|x\|_2\le t^2,\ \|G\|\le t^2\), Hessian norms of \(C_3,R,T\) at most \(t^3\) and \(\|C_3'''\|\le C\). Hence their gradients and values are bounded by \(t^6,t^9\) respectively, \(\|u\|\le t^9,\ \|u'\|\le t^6\). For all tests in (10) both values and gradient norms are at most \(t^{30}\), using \(B_5=2\langle u,H u\rangle\). All discarded terms, including the cutoff gradients of size \(O(\sqrt W/M)\) and the subtraction, are bounded by the \(t^{-300}\) tail times \(O(t^{100})\).

Write \(\sigma_s\) for standard deviation. From (7),
\[
 \begin{split}
 \sigma_s(D_*)&\le C\lambda\sqrt W L^{3/2},\\
 \sigma_s(\lambda^2 R+\lambda^3 T)&\le C\lambda^2\sqrt W L^{3/2},\\
 \sigma_s(f)&\le C b\sqrt W L^2\qquad(f=B_5,P_*,T).
 \end{split}                                                         \tag{11}
\]
The first line uses \(\lambda b\sqrt L\le L^{-1}\) and \(\lambda^2 b L=o(1)\). With (9), (10) this bounds \(|{\rm Cov}_s(f,C_3)|\) for the odd tests in (11) by
\[
        C W L^3+C\lambda W b L^{7/2}+O(t^{-20})\le C'W L^3 .
\]
Now \(d\mathbb E_s f/ds=-{\rm Cov}_s(f,\Phi)\). Using (11) again for the higher powers in \(\Phi\), and starting at the symmetric restricted Gaussian, gives
\[
             |\mathbb E_s f|\le C\lambda W L^3
                              \qquad(f=B_5,P_*,T).                  \tag{12}
\]
For \(f=A_4,R\) the directional term in (10) is a mean in (12). The covariance there costs at most \(C\lambda W L^3\) by (7), (11). Integrating \(d\mathbb E_s f/ds\) once more gives
\[
             \mathbb E_s f=\mathbb E_g f+
                          O(\lambda^2 W L^3+t^{-10})
                                 \qquad(f=A_4,R),                   \tag{13}
\]
where \(g\) is the full centered Gaussian of precision \(Q\). In passing to it at \(s=0\) use the same tail and polynomial bounds as in YM-R327 (18), which only require \(W\le t^2\) and \(\|G\|\le t^2\).

In the derivative of the log integral over \(\mathcal H\), insert the first line of (10):
\[
 \begin{aligned}
 -\mathbb E_s\Phi
   &=\tfrac{s\lambda}3\mathbb E_s D_*-\lambda^2\mathbb E_s R
                                      -\lambda^3\mathbb E_s T+O(t^{-20})\\
   &=\lambda^2\big(\tfrac{s}3\mathbb E_g A_4-\mathbb E_g R\big)+O(F).
 \end{aligned}
\]
Here (7), (12) and (13) were used. Integrating in \(s\), then using (4) and both restriction tails, proves the first line of (1), since
\[
                W\beta_a=\mathbb E_g A_4/6-\mathbb E_g R .
\]
The corresponding polynomial insertion has
\[
              \mathbb E_1 X
      =\tfrac\lambda6\mathbb E_1 D_*-\lambda^2\mathbb E_1 R
                               -\tfrac32\lambda^3\mathbb E_1 T+O(t^{-20})
      =\lambda^2 W\beta_a+O(F).                                      \tag{14}
\]

### 5. Return to the true potential and average the handle

Along \(U_1+r\Delta\), (4), (6) and (7) imply
\[
              \sigma(\Delta)\le C b\lambda^4\sqrt W L^{5/2},
                      \qquad \sigma(X)\le C\lambda\sqrt W .
\]
The cost of changing the mean of \(X\) is at most \(C b\lambda^5 W L^{5/2}\) by integrating its covariance with \(\Delta\). This fits in \(O(F)\). By (4), (14) and the tail bound,
\[
       \mathbb E_\nu X_*=\lambda^2 W\beta_a+O(F),\qquad
                     \sigma_\nu(X_*)\le C(\lambda\sqrt W+F).         \tag{15}
\]
Use the polynomial bound \(|X_*|\le CtW\) on the full scaled chart as in YM-R333 Section 2. This argument does not differentiate a remainder estimate.

For the translation \((\tau_y v)_{x,i}=v_{x+y,i}\) we have \(w\circ\tau_y=w_y\), since the constants do not change and the handle cutoff is independent of the gauge coordinates. The unweighted law \(\nu\) and \(X_*\) are translation invariant. Thus in a covariance with \(X_*\) we may replace \(w\) by \(\bar w=W^{-1}\sum_y w_y\), where \(w_y\) starts the same four straight handles at \(y\). This replacement uses the fixed \(a\) throughout. It does not require that a particular \(w_y\) be invariant under translations. Because \(\bar w'(0)\) annihilates the slice, the ordinary slice gradient in \(x\) is the projection of the average of
\(\nabla_x w_y(\lambda x)-\nabla_x w_y(0)\), where gradients here mean derivatives of the compositions \(x\mapsto w_y(\lambda x)\).

Let \(\mathcal P_y\) denote the link list in these four handles. The mixed second derivatives with respect to two \(v\) links are bounded uniformly in their positions by the product rule, smooth cutoff and the unit norms of the intervening quaternions. Thus each link gradient difference is bounded by
\[
            C\lambda^2\,{\bf1}_{e\in\mathcal P_y}
                                       \sum_{f\in\mathcal P_y}|x_f|.
\]
The list length is \(O(b)\), and a fixed link occurs in \(O(b)\) of the translated lists, also when the handle winds. Bounded second moments and the triangle inequality in \(L^2(\nu)\) therefore give
\[
        \mathbb E_\nu\|\nabla_x\bar w\|_2^2
               \le C\lambda^4 b^4/W,\qquad
        \sigma_\nu(\bar w)\le C\lambda^2 b^3/\sqrt W                \tag{16}
\]
by (6) and the counting orthogonal projection. From (15)–(16),
\[
 |{\rm Cov}_\nu(w,X_*)|
     \le C\big(\lambda^3 b^3+\lambda^2 b^3 F/\sqrt W\big)
                                      \le C'(b^2/t+F).
\]
This step keeps the volume out of the error even if the unweighted standard deviation in (15) grows.

Finally \(\mathbb E_\nu v=0\). The same second derivative bound on one list gives
\(\mathbb E_\nu w=w_0+O(b^2/t)\) and
\(\mathbb E_\nu[x\cdot\nabla_x w]=O(b^2/t)\). Integrate the radial divergence of \(xw\) with the cutoff used in (10). The bounds after YM-R333 (7) are unchanged since \(b\le\sqrt t,\ W\le t^2\), and the tail is uniform. This yields
\[
 \mathbb E_\nu[w(t(S_a-S_0)-q/2)]
     =\mathbb E_\nu[w X_*]+\tfrac12\mathbb E_\nu[x\cdot\nabla_x w]
                                                        +O(t^{-20}).
\]
Subtract \(\lambda^2 W\beta_a\mathbb E_\nu w\) using the actual mean. Equations (15)–(16) prove the last part of (1), including when \(w_0=0\).

## Not done / not checked

GAP: These are estimates on a single restricted transverse integral. Extending to the ordinary periodic law requires the coverage and injectivity estimates, angular integration and control of the dependence of \(\beta_N(a)\) on the lattice and the background. No physical transfer bound, continuum construction or mass gap follows from the restricted calculation alone.

## Resume here

Check the low-frequency part of (2)–(3), the odd covariance estimate (10)–(12) on the interacting interpolants, and the translation average in (16). In applications use the angular integral to compare the varying \(\beta_N(a)\) to a common coefficient before subtracting different volumes.
