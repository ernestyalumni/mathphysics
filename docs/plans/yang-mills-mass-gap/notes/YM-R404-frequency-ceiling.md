# YM-R404 | Extending the two-frequency entropy and transfer window

## Result

Use the ordinary four-dimensional periodic fundamental \(SU(2)\) Wilson probability with unit quaternion links, product probability Haar, price \(1-\operatorname{Re}U_p\) per elementary face and common coupling \(t\). Put \(W=\prod_i N_i\). Use integer periods and an integer width \(b\), with \(t\) sufficiently large and
\[
 L=\log t,\qquad \lambda=t^{-1/2},\qquad \tau=\lambda\sqrt L,\qquad
 r=t^{-1/6}L,\qquad s_0=r^2,\qquad
             \sqrt t\le b\le t^{2/3}/L^7 .                         \tag{1}
\]
On \(b\le N_i\le 2b\), under the ensemble hypotheses of YM-R397, we propose
\[
 \boxed{\displaystyle
 I(A:U)\le C\big(L+(b/s)^4\big)+C_E(s^2/t)\bar E,\qquad 1\le s\le b .} \tag{2}
\]
Here \(A\) is a finite label with positive priors \(\pi_i\), smooth positive site-gauge-invariant likelihoods \(f_i\) of unit integral and \(\sum_i\pi_i f_i=1\) everywhere. The field \(U\) includes all links, the energy \(\bar E=\sum_i\pi_i\int |d\sqrt{f_i}|^2d\mu\) uses the unit round metric on every original link, and information is in nats. In particular the single-slice cost of YM-R388 is at most \(C(L+(b/s)^4)\) for \(\theta\ge C_E s^2/t\) on these boxes.

Use \(g(N)\) for the log integral, \(B\) for a triple of transverse periods, \(V_B\) for their product, \(p_B\) for the log top transfer eigenvalue and \(p_\infty(t)\) for the limiting log integral per site. Define \(z_B(h)=g(h,B)-h p_B\), \(K(h;B)=2g(h,B)-g(2h,B)\), and \(s_b=2\lceil 3b/4\rceil\). On the same input chain we propose
\[
 \boxed{\begin{aligned}
 0\le z_B(h)\le K(h;B)&\le C L V_B/b^3 &&(h,B_i\ge s_b),\\
 0\le g(N)/W-p_\infty(t)&\le C L/b^4 &&(N_i\ge s_b).
 \end{aligned}}                                                     \tag{3}
\]
At the largest integer \(b\) in (1), these are \(C L^{22}t^{-2}\) per transverse site and \(C L^{29}t^{-8/3}\) per four-dimensional site. The longest comparison scale \(s=b\) in (2) has \(s^2/t\) of order \(t^{1/3}/L^{14}\).

Two changes are needed. A difference in the Wilson cubic saves one inverse frequency in the relative high covariance and its quadratic variance. A separate long-rectangle estimate uses a bounded-jump transfer and the smaller-width trace estimate. We give an induction for the latter dependency. This procedure needs no transverse pressure expansion on the enlarged boxes.

## Labels

**conjectured**. Conditional paper argument for independent review. The chart, determinant and Fourier inputs are YM-R351, YM-R369, YM-R373 and YM-R375. The coverage inputs are the width-one strip bound YM-R330 or YM-R338, the one-crossing bound YM-R350, the ordered midpoint identities YM-R355, the local tests YM-R374 with their own short-box inputs, and the deterministic constructions of YM-R379 and YM-R380. We use the entropy argument of YM-R397, including YM-R343, and the transfer argument of YM-R398, including YM-R388 and YM-R370. Only the scale extensions described here are claimed. No measurement or formal verification.

## Evidence

### 1. The local coordinates and the high law

Take \(b\le N_i\le2b\). Use exactly the product chart, ordinary co-closed mean-zero slice and sharp frequency split of YM-R373 (1)–(2), now with (1) above. Thus
\[
  U_{x,i}=g_x e^{v_{x,i}}e^{a_i}g_{x+i}^{-1},\qquad g_0=1,\qquad
  \max_i N_i|a_i|<0.55\pi,\qquad b\,{\rm dist}(a,\mathcal C)<\kappa
\]
where \(\mathcal C\) is the cone of collinear tuples. Use counting norms, ordinary positive scalar Laplacian \(D\) and low and high projectors \(\Pi_L,\Pi_H\) on the slice according as \(\rho_\infty(p)=\max_i |1-e^{\mathrm i p_i}|<r\) or \(\ge r\). Use scaled coordinates \(v=\lambda(z+y)\) with \(z\) low, \(y\) high,
\[
       \lambda\|z\|_\infty<\epsilon_*/b,\qquad
                       \lambda\|y\|_\infty<d_* r^2 .               \tag{4}
\]
All three small constants \(\kappa,\epsilon_*,d_*\) are fixed. Write \(x=z+y\) also for the scaled array when no site index is meant. At fixed \(a\), write
\[
 V_a(x)=\lambda^{-2}(S_a(\lambda x)-S_a(0))-j_a(\lambda x),\qquad
 \Phi_a(z)=-\log\int e^{-V_a(z+y)}\,dy
\]
on (4), using the original action \(S_a\) and log Jacobian ratio \(j_a\) including the angular columns. The high domain does not depend on \(z\). Let \(Q_a=S_a''(0)\) on the slice and \(G=D^{-1}\) on the high sector, extended by zero when needed.

The deterministic bounds of YM-R373 Section 1 apply with this split. Indeed \(b^{-1}\le\lambda=o(r^2)\), \(br\to\infty\) and \(b\|v_L\|_\infty+r^{-1}\|v_H\|_\infty\le\epsilon_*+d_*r\). The high co-closed pairing in the complement matrix needs only this last smallness, as does YM-R375 injectivity. The inverse bound retains all twelve angular columns. The Hilbert–Schmidt and nuclear estimates for the Jacobian derivatives use \(W^{-1}\sum_{p\ne0}\rho_p^{-4}=O(L)\), where \(\rho_p^2=\sum_i|1-e^{\mathrm i p_i}|^2\). Hence
\[
 \begin{aligned}
 \|j_a''(v)\|&\le C,\qquad
 \|j_a''(v)-j_0''(0)\|\le C(\|v\|_\infty+|a|)\sqrt L,\\
 V_a''(x)|_H&\succeq D/2,\qquad cD\preceq Q_a\preceq CD .          \tag{5}
 \end{aligned}
\]
For high positivity the pointwise Hessian error from \(D\) is at most \(C(b^{-1}+d_*r^2+\epsilon_*/b+\lambda^2)\). Here and below the subscript \(H\) indicates restriction to the high subspace.

At fixed \(a,z\), let \(m_y=\mathbb E y,\ u=y-m_y\) under the normalized high law. YM-R373 Section 2 gives
\[
 \begin{aligned}
 {\rm Var}(f)&\le 2\mathbb E\|G^{1/2}\nabla_H f\|^2,\qquad
 \mathbb E e^{\langle p,u\rangle}\le e^{\langle p,Gp\rangle},\\
 \|m_y\|_\infty&\le C\lambda r^{-2} L^4,\qquad
 (\mathbb E\|x\|_\infty^j)^{1/j}\le C_j\sqrt L                     \tag{6}
 \end{aligned}
\]
for every fixed \(j\ge1\). To check the change of scale, the smooth shells and rectangular cut of \(G\) still give kernel first norm \(C r^{-2} L^4\). With the assumption \(\|m_y\|_\infty\le1\), the centered tails give bounded fixed entry moments and the expected ambient score residual has entries \(O(\lambda)\), since \(|a|\le C/b\le C\lambda\). Its projection followed by the inverse gives the displayed mean bound by integration by parts. The transition of the cutoff used for integration by parts has cost at most a polynomial times \(W\exp(-c r^4/\lambda^2)\), smaller than every inverse power of \(t\) as \(W\le16t^{8/3}\) and \(r^4/\lambda^2=t^{1/3} L^4\). This also handles the polynomial tests below. The mean bound is \(O(t^{-1/6}L^2)=o(1)\), so continuation from \(m_y=0\) at \(z=0\) closes the assumption. We do not need \(o(r)\) for this mean.

### 2. One fewer inverse frequency in the fluctuation calculation

Write \(\nabla_H V_a=Dy+R\), so \(R'\) on the high space is its symmetric Hessian residual. Put \(q=|a|+\lambda\|x\|_\infty\). We have
\[
 \begin{aligned}
 \|G^{1/2}R'G^{1/2}\|&\le C\big(q/r+(q^2+\lambda^2)/r^2\big),\\
 \left(\mathbb E\|G^{1/2}R'G^{1/2}\|^4\right)^{1/4}
          &\le C\eta,\qquad \eta=\lambda\sqrt L/r .                \tag{7}
 \end{aligned}
\]
Indeed Taylor expand the local action simultaneously in \(v,a\) at zero. For each plaquette the imaginary logarithm of its product has linear part the first curl of \(v\). The constant entries \(a_i\) cancel at first order. Its quadratic part is a bounded local bilinear expression. Expanding \(1-\cos|\log U_p|\) gives a cubic with one first curl and two local entries. Evaluated on \(v,a\) and two link tests \(g,h\), the curl can always be placed on a test by summation by parts on the torus and the discrete product rule. Translations preserve both second norms. Thus the cubic Hessian contribution is bounded by
\[
 C q\big(\|D^{1/2}g\|_2\|h\|_2+\|g\|_2\|D^{1/2}h\|_2\big).
\]
Higher action contributions cost \(C q^2\|g\|_2\|h\|_2\) by bounded incidence and bounded fourth derivatives. The remaining Hessian costs \(C\lambda^2\) by (5). Tests of the form \(G^{1/2}f\) for unit \(f\) have first-difference norm one and second norm at most \(r^{-1}\). This proves the first line. Apply (6) through the eighth moment and use \(\eta=o(1)\) for the second. A direct unweighted Lipschitz comparison would pay \(r^{-2}\) on the term linear in \(q\).

Use the standardized variable \(\xi=G^{-1/2}u\) on the high sector and \(\mathcal R=G^{1/2}(R-\mathbb E R)\). These have mean zero. The score in this variable is \(\xi+\mathcal R\) up to a constant smaller than every inverse power, and \(\partial_\xi\mathcal R=G^{1/2}R'G^{1/2}\). By (6) the variance inequality has constant two in this variable. It follows from (7), first on fixed linear tests of \(\mathcal R\), then by integrating the derivative of linear tests of \(\xi\), that
\[
 {\rm Cov}(\mathcal R)\preceq C\eta^2 I,\qquad
                 \|{\rm Cov}(\xi)-I\|\le C\eta .                    \tag{8}
\]
Indeed \({\rm Cov}(\xi)\preceq2I\) and its error is the negative cross covariance with \(\mathcal R\) up to the boundary term of Section 1.

For a real unit low \(h\) let \(T\) be \(S_0'''(0)[h,\cdot,\cdot]\) restricted to high tests, \(F=G^{1/2} T G^{1/2}\), and \(J=\xi^* F\xi\). YM-R369 (8) gives \({\rm Tr}(F^2)\le C\). That count works for every \(br\to\infty,\ r\to0\) here. The two high frequencies differ by a low frequency of length at most \(2r\), the cubic numerator costs their summed lengths, and the normalized inverse-square sum is bounded. By the linear exponential bound in (6), \(\mathbb E\|F\xi\|^4\le C({\rm Tr}(F^2))^2\) by rowwise Cauchy. Thus \({\rm Var}(J)\le C\) by (6). Integrate the divergence of \(F\xi(J-\mathbb E J)\). For arbitrary fixed \(M\) this gives
\[
  {\rm Var}(J)=2\mathbb E\|F\xi\|^2
       -{\rm Cov}(J,\langle\mathcal R,F\xi\rangle)+O_M(t^{-M}).
\]
The first term is \(2{\rm Tr}(F^2)+O(\eta)\) by (8). The second observable has gradient
\[
      (G^{1/2}R'G^{1/2}) F\xi+F\mathcal R .
\]
Its squared norm has expectation \(O(\eta^2)\) by (7), the fourth moment just proved and the covariance of \(\mathcal R\) in (8). This step allows the input to the residual derivative to be random. The variance inequality bounds the covariance error by \(C\eta\). Integrating the first derivative of the centered \(J\) in a fixed unit direction gives zero on the differentiated side. On the score side use (8) again. Consequently
\[
 {\rm Var}(J)=2{\rm Tr}(F^2)+O(\eta),\qquad
       |{\rm Cov}(J,\langle p,u\rangle)|\le C\eta\|G^{1/2}p\|_2 .   \tag{9}
\]

### 3. Marginal curvature and both tails

Put \(d_h=\|D^{1/2}h\|_2\), \(w=z+m_y,\ \zeta=\|w\|_\infty\). In the notation of Section 2,
\[
 \boxed{\displaystyle
 |\Phi_a''(z)[h,h]-Q_a[h,h]|
 \le C\big\{\lambda\zeta(d_h+b^{-1})+
       \lambda^2(\zeta^2+\eta+r^2+d_h+b^{-1})\big\}.}               \tag{10}
\]
Here are the terms in the calculation. The identity is
\(\Phi_a''[h,h]=\mathbb E V_a''[h,h]-{\rm Var}(\partial_h V_a)\).
In the expectation keep \(Q_a\) unchanged. The linear action term costs \(C\lambda\zeta(d_h+|a|)\) by the difference argument at zero and bounded local coefficient changes. The quadratic action and Jacobian terms are
\[
 \lambda^2\left(\tfrac12{\rm Tr}(G S_0''''(0)[h,h,\cdot,\cdot])
                                      -j_0''(0)[h,h]\right)
              +O(\lambda^2(\zeta^2+\eta)).
\]
Indeed every fixed two-entry covariance error from replacing \(u\) by the centered Gaussian of covariance \(G\) is \(O(\eta)\) by (8) and the bounded diagonal of \(G\). The two external entries of \(h\) have summed absolute product \(O(1)\) on translated local lists. The local fifth-order remainder uses bounded third entry moments. The Jacobian change inside the parentheses is \(O(\lambda L)=O(\eta)\) by (5)–(6).

Use \(p=\Pi_H S_0'''(0)[h,w,\cdot]\). By YM-R373 (10), \(\|G^{1/2}p\|\le C\zeta(1+d_h/r)\le C'\zeta\). The high gradient of \(\partial_h V_a-\lambda(J/2+\langle p,u\rangle)\) has expected squared norm at most \(C\lambda^4\). The constant Hessian has zero mixed block by translation invariance. The derivative of the subtracted polynomial cancels the term linear in \(x\) at zero angle. The angle change costs \(O(\lambda |a|)\) in second probability norm, the next local terms cost \(O(\lambda^2)\) by the entry fourth moments, and (5) gives the same latter bound for the Jacobian. As in YM-R373 (13), the difference of observables has standard deviation \(O(\lambda^2/r)\) by (6), so the variance replacement costs \(O(\lambda^3/r)\). Now (9) yields
\[
             {\rm Var}(\partial_h V_a)
       =\tfrac12\lambda^2{\rm Tr}(F^2)+O(\lambda^2(\zeta^2+\eta)).
\]
The factor \(1/2\) comes from the quadratic variance. The combined traces and the Jacobian in YM-R369 (8) cost \(O(r^2+d_h+b^{-1})\) before multiplication by \(\lambda^2\). The omitted internal lines there have length at most \(2r\) on one leg and \(4r\) on both, with normalized inverse-square cost \(O(r^2)\). Its full-slice comparison is independent of \(r\). This proves (10).

Since \(c/b\le d_h\le 2r\), after dividing by \(d_h^2\) the required estimates are
\[
 \begin{aligned}
 \lambda b\zeta&\le\epsilon_*+C b\lambda^2 r^{-2}L^4
                               \le\epsilon_*+C L^{-5},\\
 \lambda^2 b^2 r^2&\le L^{-12},\qquad
 \lambda^2 b^2\eta\le L^{-29/2},\qquad \lambda^2 b=o(1).
 \end{aligned}                                                     \tag{11}
\]
Choose \(\epsilon_*\) sufficiently small in (5). Thus \(c'D\preceq\Phi_a''\preceq C'D\) on the low domain. The centered low marginal has inverse diagonal bounded by \(Cr^2\) in the variance inequality for every linear tilt. The mean at zero tilt vanishes by translation invariance. As in YM-R373 Section 5, the normalized fixed-angle probability of exceeding half either cutoff in (4) is at most
\[
     C W\left(e^{-c/(\lambda^2 b^2 r^2)}+e^{-c r^4/\lambda^2}\right).
                                                                    \tag{12}
\]
This is \(O_M(t^{-M})\) for every fixed \(M\). It is only a statement under the chart integral to this point.

### 4. A long rectangle from smaller-width traces

We show that the following bound on all straight coordinate rectangles of the original field, including lifted wraps, holds off an event of probability at most \(t^{-P}\) for any fixed \(P\). Use \(n\) for the larger side, with each side at most its period. The claimed bound is
\[
      |U_{\partial\mathcal R}-1|
                  \le C_P\tau(\sqrt n+n r/L).                       \tag{13}
\]
For \(b\ge5\sqrt t\) we assume here only the following smaller-width trace bound. At \(b'=\lfloor b/4\rfloor\), suppose
\[
                 z_B(h)\le L^2 V_B/(b')^3
                             \quad(h,B_i\ge s_{b'}).                \tag{14}
\]
We will close this by induction. No trace premise is needed at \(b<5\sqrt t\).

Fix an even \(m=2\lfloor c\sqrt t/2\rfloor\) with small fixed \(c>0\) as in YM-R380 Section 1. Use YM-R374 (4) to bound every rectangle with \(n\le m\) by \(C_P\tau\sqrt n\). Take the exponent large enough for a union bound, here and in all the following uses. The torus size is polynomial and all lists of placements, paths, consecutive subpaths, crossings and rectangles are polynomial in \(t\). For \(b<5\sqrt t\), subdivision into at most a fixed number of sides of length at most \(m\) proves (13) at once, since the chord of a subdivided rectangle is bounded by the sum of the subrectangle chords. This operation is valid on the lift by conjugating the shorter boundary products to cancel their common edges.

Suppose then \(b\ge5\sqrt t\) and \(m\le n\le2b\). Choose one axis as time, of period \(N\), leaving the transverse periods \(B\). Split the time run if necessary into at most three lengths \(\ell\le\lfloor N/2\rfloor\), and split a full transverse run into two to ensure distinct ends. Use positive lengths, write \(p\) for the transverse length of a piece, and retain \(n\) for the original larger side. We need a bound for each piece. Start its temporal run at zero by translation. In the temporal gauge of YM-R350 Section 1 the chord is the norm of the difference of two parallel straight transverse transports at layers \(0,\ell\). The required estimate on these two transports will use a fixed function of one layer.

#### 4.1 Averages over nearby paths

Set \(D_*=\lceil\sqrt b\rceil\), less than \(m/4\) for large \(t\). For each offset \((u_1,u_2)\) with \(1\le u_i\le D_*\) on the other two transverse axes, connect the start to its offset, run parallel for length \(p\), then return by the translated reverse connector. Use the monotone path whose position at step \(j=0,\dots,q_*\), with \(q_*=u_1+u_2\), is
\[
          \left(\lfloor j u_1/q_*\rfloor,\ j-\lfloor j u_1/q_*\rfloor\right).
\]
Each path uses distinct unoriented links. The connectors are in disjoint planes since \(p\) is strictly less than its period. The parallel links are in a different direction. Let \(f\) denote one real component of the uniform average of the path products. Extend to ambient real quaternion coordinates by replacing each input by \(p_0(z)=2z/(1+|z|^2)\), followed by conjugation for reversed edges. This agrees on unit links and has norm at most one with bounded first and second derivatives.

The two gradient estimates needed for YM-R350 (2) are
\[
          \sup\|\nabla f\|^2\le C L,\qquad
                            \sup\|f''\|_{\rm HS}^2\le C b .          \tag{15}
\]
To see the first, the probability a random connector visits any particular vertex at depth \(j\ge1\) is at most \(C/j\). At a fixed \(q_*\le2D_*\) there are at most \(q_*/j+1\) possibilities for \(u_1\) with a given first coordinate, and we sum over \(q_*\) and divide by \(D_*^2\). Hence the sum of squared edge loads at that depth is \(O(1/j)\), since the total load is at most one. The first step costs at most one. For the parallel part the sum of squares is \(p/D_*^2\le C\). Each component derivative is bounded by a constant times the load of its link. For the second estimate the mixed derivative is bounded by a constant times the joint load of the two links, including equality. The sum of squared joint loads is the expected square of the number of links common to two independently chosen paths. The connectors contribute at most \(4D_*\) common links. The parallel runs intersect only for identical offsets, with probability \(1/D_*^2\). Thus this second moment is at most \(C(D_*^2+p^2/D_*^2)\le C b\), proving (15).

#### 4.2 The size of a single jump

Write \(X,Y\) for two successive aligned layers in the first \(\ell\) crossings. With \(G_0\) a standard ambient Gaussian, write
\[
 B_f(X,Y)=\mathbb E_{G_0}\left\langle\nabla f\big((X+Y)/2+
                                  G_0/(2\sqrt t)\big),X-Y\right\rangle .
\]
By YM-R350 (2) with both parameters \(\pm\sqrt t\), (15) gives
\(\mathbb E_t\exp(\pm\sqrt t B_f)\le\exp(C L)\), since \(\sqrt{b/t}=o(1)\). Hence simultaneously \(|B_f|\le C_P\lambda L\) except at the prescribed polynomial failure. This uses a single marked crossing in each exponential estimate.

To compare with the actual jump, give every connector step weight \(D_*\) and every parallel step weight one. Write \(w_I\) for the summed weight on an interval \(I\) of path steps. Each path has weight \(O(b)\). For every interval, on the simultaneous width-one strip event of YM-R330 or YM-R338,
\[
                 |C_I|=\left|\prod_I X_i-\prod_I Y_i\right|
                                      \le C_P\tau\sqrt{w_I},         \tag{16}
\]
where each entry is oriented as traversed. Indeed the straight parallel subrun satisfies the square-root bound there, and each connector entry costs \(C_P\tau\). If \(k\) connector entries occur, \(k\le4D_*\) implies \(k\le 2\sqrt{D_* k}\). Telescope the pieces by multiplication by unit factors. In particular every individual entry difference is at most \(C_P\tau\) even on connectors.

Here are details for the ordered midpoint comparison. Set \(A_i=(X_i+Y_i)/2,\ D_i=X_i-Y_i\), \(M_I\) the mean of the two ordered products, \(A_I=\prod_I A_i\), and \(L_I=\sum_{i\in I}A_{I_{<i}}D_i A_{I_{>i}}\). Write \(E_I=M_I-A_I,\ F_I=C_I-L_I\), using \(C_I\) for the signed product difference before taking its norm in (16). For consecutive children \(I=J K'\), YM-R355 Section 2 gives
\[
 \begin{aligned}
 E_I&=E_J M_{K'}+A_J E_{K'}+\tfrac14 C_J C_{K'},\\
 F_I&=F_J A_{K'}+A_J F_{K'}+C_J E_{K'}+E_J C_{K'} .
 \end{aligned}
\]
Split into halves by number of steps. Both errors vanish on singletons. There are \(O(L)\) depths, and total descendant weight at each depth is at most \(w_I\). Thus \(|E_I|\le C_P w_I\tau^2 L\) by (16) and \(|F_I|\le C_P w_I^{3/2}\tau^3 L^2\) by summing the second recurrence. The second bound uses \(\sum w_J^{3/2}\le w_I^{3/2}\) at each depth. We have \(|L_I|\le C_P\tau\sqrt{w_I}\) since \(b\tau^2 L^2=o(1)\).

The Gaussian smoothing of \(p_0\) on one link at \(A_i\) is \(\kappa_t(|A_i|)A_i\) by orthogonal symmetry, with \(\kappa_t=1+O(|D_i|^2+t^{-1})\) since \(|A_i|^2=1-|D_i|^2/4\) and the second derivative is bounded. Its derivative on \(D_i\perp A_i\) is exactly \(\kappa_t D_i\). Independent perturbations of the distinct links multiply \(L_I\) by \(\prod_I\kappa_t=1+O_P(b\tau^2)\) for the whole path, also with the reversed-link conjugations. Averaging proves
\[
 |f(X)-f(Y)-B_f(X,Y)|\le C_P b^{3/2}\tau^3 L^2 .
\]
Consequently for all considered crossings and functions, off a combined event of arbitrarily small polynomial probability,
\[
                |f(X)-f(Y)|\le d=C_P\lambda L^4 .                  \tag{17}
\]
The right side is adequate because \(b^{3/2}\le t\). These are probability estimates on actual aligned layers. No conditioning on previous successful crossings has been used.

#### 4.3 Propagating the jump bound

Use the cross-layer operator and site average of YM-R350,
\[
  K_0(X,Y)=\exp[-t(M(X)+M(Y))/2-t\|X-Y\|^2/2],\qquad
  T=K_0 P_{\rm site},\qquad \Lambda=\|T\|,
\]
with magnetic action \(M\). The positive trace-class operator \(K_0\) commutes with the gauge average. It has norm \(\Lambda\), since a top eigenfunction can be taken nonnegative by the variational principle and pointwise kernel positivity, and its gauge average is then a nonzero top eigenfunction. Normalize by \(Z_N={\rm Tr}(T^N)\). The law on \(Y_0,\ldots,Y_\ell\) is proportional to
\[
             T^{N-\ell}(Y_\ell,Y_0)
                       \prod_{j<\ell} K_0(Y_j,Y_{j+1}) .           \tag{18}
\]
In particular the closing gauge projection remains on the unobserved part, even though \(f\) can be gauge dependent.

Delete from \(K_0\) exactly the pairs violating (17), getting a symmetric kernel \(\bar K_0\). The operator \(H=\bar K_0/\Lambda\) is a self-adjoint contraction by pointwise domination applied to absolute values. It need not be positive semidefinite. If two intervals \(I,J\) of values of \(f\) have separation at least \(q/2>0\), every polynomial of degree strictly less than \(q/(2d)\) in \(H\) vanishes between the two multiplication operators \(\mathbf1_{\{f\in I\}},\mathbf1_{\{f\in J\}}\). This is the support property of the retained jumps, including degree zero. For the Chebyshev polynomials \(\mathcal T_j(\cos a)=\cos(ja)\), and a sum \(S_\ell\) of \(\ell\) independent equiprobable signs,
\[
                  H^\ell=\mathbb E\mathcal T_{|S_\ell|}(H) .
\]
The scalar identity follows by averaging \(\exp(\mathrm i a S_\ell)\) and the operator identity by the spectral theorem. Each polynomial in the average has operator norm at most one. Thus the corresponding restricted operator norm is at most \(2\exp[-q^2/(8\ell d^2)]\) by the sign-sum tail from \(\cosh v\le e^{v^2/2}\).

Let \(D_j(X)=T^j(X,X)\). The kernel \(T^j\) is nonnegative and bounded above by \(\sqrt{D_j(X)D_j(Y)}\) by positive definiteness, with \(\int D_j=Z_j\) for \(j\ge2\). For example factor the continuous positive kernel using the two outer factors of \(T\) and the positive operator \(T^{j-2}\). Thus for \(j=N-\ell\ge2\), using (18), the probability of no deleted jump and these two endpoint bins is bounded above by
\[
 \frac{\Lambda^\ell}{Z_N}
 \left\langle \mathbf1_{\{f\in I\}}\sqrt{D_j},
              H^\ell \mathbf1_{\{f\in J\}}\sqrt{D_j}\right\rangle
 \ \le\ 2\exp\big(z_B(j)-z_B(N)-q^2/(8\ell d^2)\big) .              \tag{19}
\]
The first inequality uses entrywise positivity of the retained kernel. The operator estimate only enters the second one. This argument retains \(Z_N\) of the original law, with no normalization of the deleted paths.

Partition \([-1,1]\) into bins of width at most \(d\), with \(O(1/d)\) bins. For endpoint difference larger than \(q\ge4d\) their separation is at least \(q/2\). We have \(j\ge b/2\ge s_{b'}\) for large \(b\), and \(B_i\in[b,2b]\), so (14) gives \(z_B(j)\le C L^2\) with an absolute constant. Also \(z_B(N)\ge0\). Taking \(q=C_0 d L\sqrt n\) with \(C_0\) sufficiently large in (19) makes the total over all bin pairs, pieces and placements smaller than every fixed inverse power of \(t\). Deleted jumps were already paid for in (17). This gives the same endpoint bound for the averaged quaternion product, up to the fixed component factor. Uniformly for \(n\ge m\),
\[
        d L\sqrt n=O_P(\lambda L^5\sqrt n)
                       =o(\tau n r/L)
\]
since the ratio costs \(C_P t^{-1/12}L^{9/2}\).

#### 4.4 Returning to the straight path

In each of the two endpoint layers, sort a monotone connector into its first-axis run followed by its second-axis run. Sorting the two halves and then exchanging their two middle runs costs one rectangle of maximum side at most the number of steps at that node. All sides are at most \(2D_*\le m\). At depth \(j\) the sum of square roots of lengths is at most \(\sqrt{2^j\,2D_*}\), and summing through the last level costs \(C D_*\). The discrepancy in each product thus costs \(C_P\tau D_*\) by the small-rectangle event. Use the same comparison at the far end in reverse. Sliding the parallel run across each of the two sorted directions uses a rectangle of side at most \(D_*\) by \(p\). Split only the long side into pieces at most \(m\), at total chord cost \(C_P\tau(1+n/m)\sqrt m\). These comparisons are between paths with the same endpoints and so have gauge-invariant norm. They hold also in the aligned layers of (18).

For \(n\ge m\), the total discrepancy divided by \(\tau n\) is
\[
          O_P(D_*/m+m^{-1/2})
            =O_P(t^{-1/6}L^{-7/2}+t^{-1/4})=o(r/L) .
\]
This bounds the difference from the straight transport after averaging as well. Combining the endpoints, then the bounded number of original pieces, proves (13). Throughout this section subscripts \(P\) on constants and on \(O\) denote dependence on a prescribed polynomial failure exponent. Taking the individual exponents larger than \(P\) by a fixed amount covers the union over the polynomial lists. No independence is required between the lists or between the different choices of time direction.

### 5. Placement and the two smoothing scales

We verify the adjustments to YM-R380. Work on the simultaneous rectangle event (13). Choose wrapping signs so each based handle has angle at most \(0.53\pi\), keeping the identity signs if already admissible. The rectangle tests do not change under these signs. For \(a_i^0=N_i^{-1}\log H_i\) and \(\gamma=b^{-1}\max_{i<j}|H_iH_j-H_jH_i|\), the full-period rectangles give
\[
 \gamma\le C_P\tau(b^{-1/2}+r/L),\quad b\gamma=o(1),\quad
                  b\,{\rm dist}(a^0,\mathcal C)=o(1).
\]
The last implication is YM-R379 (4). The corresponding constant-field rectangles cost \(C n^2\gamma/b\), bounded by (13) since \(n\le2b\).

In the nested periodic frame construction of YM-R379 Section 2, let \(R_k=2b/2^k\) and use its maximum discrepancy per unit length \(d_k\). Now the per-level numerator increment is at most \(C_P\tau(R_k^{-1/2}+r/L)\) by (13). There are \(O(L)\) levels. Consequently
\[
       d_k\le C_P'\tau(R_k^{-1/2}+r),\qquad
       C\tau^2\sum_k R_k^2(R_k^{-1/2}+r)^2
               \le C'\tau^2(b+b^2 r^2)=o(1) .                     \tag{20}
\]
The second bound controls the denominator losses in YM-R379 (5), closing the first by induction from \(d_0=0\) with twice the summed increment constant. The factor \(1/L\) on the second term in (13) pays for all levels.

Write the final frame as \(P_x\) and its field as \(P_xU_{x,i}P_{x+i}^{-1}=e^{u_{x,i}} e^{a_i^0}\). For \(n\le n_0=\lceil 1/s_0\rceil\), \(r\le C n^{-1/2}\) and \(n_0=o(m)\). The short segment argument of YM-R380 (5) applies to (20) with numerator bounded by \(C_P\tau\sqrt{R_k}\) at scales \(R_k\le C n_0\). Its successive corner paths and sorting costs have geometric sum \(C_P\tau\sqrt n\). Hence \(\|u\|_\infty\le C_P\tau\). The ordered-product linearization still works since
\(n_0^{3/2}(\tau+b^{-1})=O(L^{-5/2})\). Thus every line partial sum through \(n_0\) is bounded by \(C_P\tau\sqrt n\). The same partial summation as YM-R380 (6) gives
\[
                    \|C_{s_0}u\|_\infty\le C_P\tau r,
\]
where \(C_s\) is its smooth scalar multiplier with passband through \(2s\) and zero from \(4s\) on.

The additional local transverse test in YM-R380 Sections 3–4 is required. For \(K_*=(C_r-C_{s_0})\Pi\), with \(\Pi\) the ordinary mean-zero co-closed projection, the same shell argument and cube comparison give
\[
                     \|K_* u\|_\infty\le C_P'\tau r .              \tag{21}
\]
Here \(b s_0\to\infty,\ m s_0\to\infty\) and the kernel tail at \(m/3\) is bounded by \(C(s_0m)^{-4}=O(t^{-2/3}L^{-8})=o(\tau r)\). On the smaller comparison torus of periods \(2m\) a restricted row of a shell of radius \(s\) still has first norm \(O(1)\) and second norm \(O(s^2)\). The inverse Laplacian norm squared of the linear test in YM-R380 (11) therefore costs \(O(s^2)\). The geometric sum of standard deviations gives \(C r/\sqrt t\) before taking a tail. The small-chart expansion error is \(O(L\tau^2)=o(\tau r)\). Thus YM-R374 (2)–(3) supply the same local event (9) of YM-R380, on all \(W\le16t^{8/3}\) cubes after increasing the fixed moment exponent there. The overlap error of the two frames costs at most \(C\tau^2(L+s_0^{-1})=o(\tau r)\) and the omitted links use the kernel tail above. This proves (21) at the required joint probability. The comparison uses only the original small torus of side \(2m\) and the local test, independently of (14).

For clarity, the continuation in YM-R380 (14)–(19) uses the low velocity scale \(\tau r\), the full scale \(\tau\) and the unsmoothed gauge velocity factor \(b r+s_0^{-1}\) after division by \(\tau\). The required coefficient now satisfies
\[
 L^2\tau\big(1+(r s_0)^{-1}+b r+s_0^{-1}\big)=o(1),
 \qquad
 L^2\tau/(r s_0)=L^{-1/2},\qquad L^2\tau b r\le L^{-7/2}.
\]
In particular the inhomogeneous frame commutator is covered and the homogeneous differential stays invertible. We obtain \(\|v\|_\infty\le C_P L\tau\), \(\|C_r v\|_\infty+|a-a^0|\le C_P L\tau r\). The final pin preserves the conjugation-invariant norms. The sharp projection then gives
\[
 b\|\Pi_L v\|_\infty\le C_P bL^5\tau r=O_P(L^{-1/2}),\qquad
 r^{-2}\|\Pi_H v\|_\infty\le C_P r^{-2} L\tau(1+L^4r)=o(1).        \tag{22}
\]
Thus the original Wilson field lies in at least one sign image with strict margins as in YM-R397 (8) except for probability \(O_P(t^{-P})\) for every fixed \(P\). The estimates in this section require (14) only via (13).

### 6. Entropy, transfer and induction

Use the unscaled coordinates \(v\) in YM-R397. The two distinct hypotheses there are now supplied by (12) for each fixed-angle chart and (22) for actual coverage. In extending that argument we check the following bounds.

* Sign selection uses the same sixteen amplitudes and fallback, with the four interior cutoffs of YM-R397. The angular derivative costs \(C b/\sqrt W\le C/b\). The other derivatives cost \(C(b+r^{-2})(1+b)\) only where the chart tails in (12) apply. Taking failure exponent at least \(60\) gives the same \(O(b^{-2})\) bound on integrated squared amplitude derivatives. The chart maps are injective on each image by Section 1. Selection retains all overlap weights.
* The angular bins of side \(\ell_0=t^{-6}\) satisfy \(b\ell_0=o(1)\) and \(\ell_0 W(t+b)=o(1)\) by (1). The original density variation on a bin is still controlled by YM-R397 (7), with bounded density ratio for every history since the observation likelihood at fixed \(v\) is independent of the angle. Also \(W\ell_0^2=o(1/t)\). The entropy of the sign and angle record is \(O(L)\).
* In unscaled variables the high Hessian is at least \(ct r^2 I\) and the low marginal Hessian at least \(ct D\). On the whole product the mixed block has norm at most \(Ct r^2\) and the full lower bound is \(ctD-Ct(d_* r^2+\epsilon_*/b+t^{-1})I\). The constant action Hessian has zero mixed block and the nonlinear error follows by bounded incidence and (5). For observation scales \(u\ge r^{-1}\) the observed frequencies are entirely low. The conditional high log-Sobolev cost is \(C/(tr^2)\), and the Lipschitz mixed derivative times this cost is \(O(1)\), just as in YM-R397 Section 3. For \(u\le r^{-1}\) the last observation penalty has precision \(t/u^2\) on \(\rho_\infty<1/u\), while \(D\ge u^{-2}\) on the other frequencies. Since \(1/b=o(r^2)\), taking \(d_*\) sufficiently small gives full curvature \(c't/u^2\) on this branch. At \(u=b\) the no-observation case uses the nonconstant low spectral minimum \(c/b^2\).
* The total number of dyadic Gaussian rows through \(s\) is \(O((b/s)^4)\). No new power enters the shared prior divergence and posterior estimate in YM-R397 Sections 4–5. The exceptional contribution \(C W(t+L)P_\perp\) is \(o(1)\) with the chosen failure exponent, and its energy term retains the full ensemble energy. This checks (2) assuming (14) where indicated.

Here is the closure of the argument. Prove the statements at integer \(b\) in increasing order from \(\lceil\sqrt t\rceil\), with \(t\) fixed sufficiently large. For \(b<5\sqrt t\) the proof above used no induction hypothesis. Otherwise \(b'=\lfloor b/4\rfloor\) is in the already covered interval and (14) follows from the weaker envelope maintained below. The constant in (2) is independent of the induction depth. In (19) the positive trace term was bounded by a fixed absolute multiple of \(L^2\), and the ensuing estimates used this fixed bound only.

For any \(B_i\in[b,2b]\), YM-R398 Section 1 now gives \(z_B(h)\le C L\) for \(h\ge s_b\). In detail, the YM-R388 recurrence with \(\alpha=3/4\) uses even lengths \(m_0=s_b,\ m_{j+1}=m_j-2k_j\), with
\[
        J=\lceil8L/|\log\alpha|\rceil,\qquad
        k_j=\lfloor\delta b\alpha^{j/32}\rfloor,\qquad
                      \delta=(1-\alpha^{1/32})/8 .
\]
The sum of removed lengths is at most \(b/4\). Each \(k_j\) is at least \((\delta/2)b\alpha^{j/32}\) for large \(t\) because \(b t^{-1/4}\ge t^{1/4}\). Thus (2) applies on each longer ring at \(s=k_j/\sqrt{1440\sinh(2) C_E}\), enlarging \(C_E\) to at least one. The weighted fourth powers sum to \(O(\sum_j\alpha^{7j/8})\). The crude initial \(z_B(m_J)\le C t b^4\le C t^{11/3}\) is suppressed by \(\alpha^J\le t^{-8}\). This yields the claimed short-geometry bound, extending to odd \(h\) by monotonicity. The all-axes argument of YM-R398 Section 2 uses only that bound, positivity of the transfer, axis symmetry and \(2b-s_b\ge b/3\). It yields (3) with a uniform constant. Taking \(t\) large enough once, the first line of (3) implies \(z_B(h)\le L^2 V_B/b^3\) for \(h,B_i\ge s_b\), exactly the weaker envelope needed at the next application of (14). This completes the conditional induction.

### 7. What the optimization does and does not limit

First, there is room in the high cutoff. In (4) one can replace \(d_* r^2\) by \(d_* r\) for sufficiently small \(d_*\), with the same conclusions, provided the mixed derivative is estimated in the high inverse metric. Here are the changes to the local argument.

* The injectivity and complement bounds now use \(\epsilon_*+d_*\) and remain uniform. The first line of (7) proves high positivity directly because \(q/r\le d_*+o(1)\). In establishing (7) its first line used only the local action and the deterministic Jacobian bound, so there is no appeal to (6) for this pointwise step. The high cutoff error has exponent \(c r^2/\lambda^2\) in place of \(c r^4/\lambda^2\). The centered moment, integration by parts and marginal estimates follow as before. Coverage was already obtained on the smaller domain.
* Let \(V^{\rm un}\) be the potential in unscaled link variables. The same cubic derivative bound with arbitrary slice tests and Young's inequality gives
\[
 (V^{\rm un})''\succeq c t D-Ct(q^2+\lambda^2)I .
\]
For one unit low test \(h\) and one high test \(G^{1/2}f\), \(\|f\|_2=1\), the cubic term costs \(C q(1+d_h/r)\), the other errors cost \(C(q^2+\lambda^2)/r\) before the factor \(t\), and the mixed block of \(D\) vanishes. Consequently
\[
        \|G^{1/2}\partial_H\partial_L V^{\rm un}\|\le C t r .
\]
The small-scale branch \(u\le r^{-1}\) of the posterior proof still absorbs the full Hessian loss. For \(u\ge r^{-1}\), apply high log-Sobolev in the metric of \(D\) by the linear change of high variables. The energy bound is \(C/t\) times the expected squared \(G^{1/2}\)-weighted gradient. The centered mixed score in a unit low direction has log moment generating function at parameter \(v_0\) at most \(C v_0^2 t r^2\) by the weighted bound just proved. This is exactly the variance proxy used in YM-R397 Section 3, while the high entropy bound in ordinary gradients remains \(C/(t r^2)\). The sign cutoffs now require only the corresponding reciprocal width \(r^{-1}/d_*\). Using an unweighted mixed operator estimate of order \(tr\) in place of this weighted one would lose the needed factor.

For a power count write \(b=t^\alpha,\ r=t^{-\beta}\), ignoring logarithms and considering the endpoint \(\alpha\ge1/2\). Use low and high cutoff widths \(t^{-a_l}\) and \(t^{-a_h}\) in unscaled links. Small determinant and injectivity as used here require \(a_l\ge\alpha,\ a_h\ge\beta\). The elementary unweighted mixed estimate of Section 6 uses \(a_h\ge2\beta\). The refinement above permits \(a_h\ge\beta\). The high tail bound asks for \(a_h\le1/2\). Low tails ask for \(a_l\le1/2+\beta\), with logarithmic slack at equality. The leading comparisons of (10)–(11) therefore ask for
\[
 \begin{array}{lll}
       \alpha\le 1/2+\beta &\quad& \text{low tail and omitted traces},\\
       \alpha\le 1-2\beta && \text{high mean bound in the low test},\\
       \alpha\le 3/4-\beta/2 && \text{relative fluctuation error in (9)} .
 \end{array}                                                       \tag{23}
\]
All three meet at \(\beta=1/6,\ \alpha=2/3\). With the earlier relative error \(\lambda r^{-2}\), the last inequality is \(\alpha\le3/4-\beta\), meeting the first at \(\beta=1/8,\ \alpha=5/8\). Merely enlarging the high cutoff supplies no extra power in (23).

The transport to the actual chart has its own restriction. Even allowing a weaker low velocity target of size \(\tau t^{-\delta}\) and \(s_0=t^{-\gamma}\), the estimates of Section 5 require, at power level,
\[
   \alpha\le1/2+\delta,\quad \delta\le\beta,\quad
   2\delta\le\gamma,\quad 3\gamma/2\le1/2,\quad
                              \gamma+\delta\le1/2 .                 \tag{24}
\]
The respective costs are the final low size, the band test, short sums of order \(\tau\sqrt{s_0}\), the ordered-product linearization, and the overlap or moving-frame term of order \(\tau^2/s_0\). These again give \(\alpha\le2/3\). In the earlier subdivision of long rectangles the extra requirement \(b/m^{3/2}\lesssim t^{-\delta}\) would give \(\alpha\le3/4-\delta\). Estimate (13) removes this additional restriction.

One can use \(r=t^{-1/6}L^p,\ s_0=r^2,\ b\le t^{2/3}/L^q\) for fixed \(p>5/6,\ q>11/2+p\) throughout. For the first three error terms in (11) the log exponents are \(4-2p-q,\ 2p-2q,\ 1/2-p-2q\). The two critical continuation factors are \(L^{5/2-3p}\) and \(L^{11/2+p-q}\). The kernel tail is \(O(t^{-2/3}L^{-8p})\). In (13), \(D_*/m=O(t^{-1/6}L^{-q/2}+t^{-1/2})=o(r/L)\), and the diffusive term in (19) still has a polynomial margin. Thus every fixed \(q>19/3\) is possible by choosing \(p\) in the stated interval. Formula (1) uses simpler integer powers.

## Not done / not checked

GAP: The input notes and the new arguments require independent review. The smaller-width premise is used only for a normalized trace on an unobserved interval in (19). In particular, the single crossing estimate and the short-cube comparison do not by themselves establish that endpoint estimate. The removal of jumps, the uniformity of the constants in the width induction, and the two possible high cutoffs should be checked separately.

GAP: Inequalities (23)–(24) describe sufficient estimates in this proof. They impose no upper limit on other possible methods. Further growth would need improvements on both the integrated curvature and the low-frequency placement sides. No higher pressure coefficient, fixed physical-scale seed, continuum uniqueness or mass gap is obtained.

## Resume here

Check (7) and (9) with two arbitrary high test vectors, then (19) with the site projection retained on the unobserved arc. Revisit the first-order use of the standardized score and the conditional high mean, and seek local gauges that control low velocities without the short-run linearization of (24).
