# YM-R327 | The first extensive correction on a periodic Wilson box

## Result

Take the ordinary fundamental \(SU(2)\) Wilson integral on the two periodic boxes
\[
 B=(b,2b,2b,2b),\qquad C=(2b,2b,2b,2b),\qquad
         b=\lfloor t^\alpha\rfloor,\quad 0<\alpha<1/3
\]
for any fixed \(\alpha\). The same large bare parameter \(t\) is used throughout each comparison. For \(N=B,C\), write \(W=\prod_i N_i\) and
\[
 I_N(t)=\int e^{-t\sum_F(1-\operatorname{Re} U_F)}\,dU,\qquad
 j(t)=\int e^{-t(1-\operatorname{Re} u)}\,du,\qquad
 Z_N(t)=I_N(t)/j(t)^{3W}.
\]
Use probability Haar and unit quaternions. Let \(D_N\) denote the product of all nonzero eigenvalues of the ordinary scalar lattice Laplacian. For a real constant \(\beta\) independent of \(N,t\) we propose
\[
 \begin{aligned}
    B_*(t)&=3\log\!\left(\frac{c_H(2\pi/t)^{3/2}}{j(t)}\right)
                                      +\frac{\beta}{t},
                        \qquad c_H=(2\pi^2)^{-1},\\
    \log Z_N(t)&=W B_*(t)+\tfrac32\log(Wt)-3\log D_N
                                      +\log\log t+O_\alpha(1).
 \end{aligned}                                                       \tag{1}
\]
In particular, with \(K_b=2\log Z_B-\log Z_C\),
\[
 \boxed{\begin{aligned}
      K_b(t)&=\tfrac32\log t+\log\log t+O_\alpha(1),\\
    0\le \frac{K(h,n,t)}{(2n)^3}
             &\le C_\alpha\frac{\log t}{t^{3\alpha}}
                    \qquad\text{for every integer }h,n\ge b .
 \end{aligned}}                                                      \tag{2}
\]
Here \(K(h,n,t)\) compares two time-\(h\) rings with one time-\(2h\) ring, all on spatial side \(2n\) at the same \(t\). This is a density estimate on the unsmoothed Wilson field. The first line is a **large** absolute cost at the reference width. The second line does not give a small total cost on the physical logarithmic trajectory.

The new integral estimate below identifies the first correction common to the two volumes even when \(W/t\) diverges. A bound of size \(O(W/t)\) with no common coefficient would leave that loss in the difference. An action insertion requires its own argument.

## Labels

**conjectured**. Paper calculation using the periodic chart and derivative bounds of YM-R325, the angular comparison of YM-R326, and the finite spatial inequality of YM-R165. The local chart probabilities and these new estimates require independent review. The convex variance argument uses the same finite-dimensional input as YM-R316. The third-order integration by parts and comparison of the bulk coefficients are given here. No simulations or formal replay.

## Evidence

### 1. Conditional inputs and the transverse integral

Use the chart
\[
 U_{x,i}=g_x e^{v_{x,i}}e^{a_i}g_{x+i}^{-1},\qquad
    g_0=1,\qquad v\in\mathscr V
      =\{v:\ D_1^* v=0,\ \sum_x v_{x,i}=0\},
\]
with \(D_1\xi=(\xi_x-\xi_{x+i})_{x,i}\). Use counting norms, the ordinary scalar Laplacian \(D\) on \(\mathscr V\), \(q=\dim\mathscr V=9(W-1)\), and the metric \(\sqrt W\,|da|\) on the four constants. The slice is the same at all backgrounds \(a\). Write \(S_a(v)\) for the action, \(S_0(a)=S_a(0)\), \(Q=Q_a=S_a''(0)\) and \(J(a,v)\) for the absolute chart Jacobian. Denote by \(\mathcal C\) the collinear tuples. Take
\[
     a\in\mathcal A=\{\max_i N_i|a_i|<0.55\pi,\quad
                           b\,{\rm dist}(a,\mathcal C)<\kappa\},
     \qquad
     v\in\mathcal B=\{\|v\|_\infty<\epsilon/b\}\subset\mathscr V
\]
with the small fixed constants of YM-R325 and YM-R326. The maximum norm uses Euclidean link lengths. The coverage and injectivity in YM-R325 give \(I_N(t)\asymp I_{\rm chart}\) with the measure in its (14). For the angular integral use YM-R326 (10). Neither comparison by itself estimates the transverse integral.

Here is the estimate at **every fixed** \(a\in\mathcal A\). Set \(L=\log t\),
\[
   Y_N(t,a)=\int_{\mathcal B}
        e^{-t(S_a(v)-S_0(a))}\frac{J(a,v)}{J(a,0)}\,dv,\qquad
                 G_N=(2\pi/t)^{q/2}(\det Q)^{-1/2} .
\]
We claim, uniformly on the angular domain,
\[
 \boxed{\quad
      \log\frac{Y_N(t,a)}{G_N}
           =\frac{\beta W}{t}
            +O_\alpha\left(\frac{W}{bt}
                       +\frac{W b^2 L^2}{t^2}+t^{-10}\right).
        \quad}                                                       \tag{3}
\]
Both volume-dependent errors go to zero since \(W\asymp b^4\) and \(\alpha<1/3\). No claim of a bound uniform as \(\alpha\) increases to \(1/3\) will be needed. The proof of (3) uses the chart derivative estimates but does not use chart coverage.

### 2. Scaling and a convex restriction

Write \(x=\sqrt t\,v,\ \lambda=t^{-1/2}\) and let \(S_j(x)\) and \(J_j(x)\) be the respective homogeneous terms of degree \(j\) of \(S_a\) and \(\log J(a,\cdot)\) at zero on the slice, with factorials included. Their dependence on \(a\) is implicit. The linear terms vanish by translation invariance and mean zero. Define
\[
 \begin{aligned}
   E_0(x)&=\tfrac12\langle x,Qx\rangle,\qquad G=Q^{-1},\\
   C_3(x)&=S_3(x),\qquad R(x)=S_4(x)-J_2(x),\qquad T(x)=S_5(x)-J_3(x),\\
   \Phi(x)&=\lambda C_3(x)+\lambda^2 R(x)+\lambda^3 T(x).
 \end{aligned}
\]
In particular \(T\) has odd parity. Write \(H(x)=C_3''(x)\) and \(|u|_+=\|D^{1/2}u\|_2,\ |f|_-=\|D^{-1/2}f\|_2\) for the primal and dual norms. All gradients are on \(\mathscr V\). Extend \(G\) by zero on the orthogonal complement when using ambient coordinates.

On the scaled full domain \(\lambda x\in\mathcal B\), the true potential is
\[
          V(x)=t(S_a(\lambda x)-S_0(a))
                 -\log J(a,\lambda x)+\log J(a,0).
\]
By YM-R325 (2), \(cD\preceq Q\preceq CD\) and \(V''\succeq c'D\) at large \(t\), since the log Jacobian costs \(C/t\) in operator norm and \(\|D^{-1}\|\le C b^2\). The last estimate follows by ordinary Fourier expansion. On the smaller region
\[
           \mathcal H=\{x\in\mathscr V:\ \|x\|_\infty<M\},
                     \qquad M=A\sqrt L
\]
with fixed sufficiently large \(A\), we have
\[
 \begin{aligned}
   \|D^{-1/2} H(x)D^{-1/2}\|&\le C b M,\qquad
        \|R''(x)\|\le C M^2,\qquad \|T''(x)\|\le C b M^3,\\
   |V(x)-E_0(x)-\Phi(x)|
       &\le C\lambda^4 W(M^6+b^2 M^4)
                          \le C_A\lambda^4 W b^2 L^2 .            \tag{4}
 \end{aligned}
\]
The first line uses YM-R325 (3)–(4) for the Wilson cubic and the log Jacobian, and bounded incidence and derivatives of the local face terms. The second line uses the sixth-order action remainder and the fourth-order log-Jacobian remainder, with \(\|x\|_2^2\le4WM^2\). We used \(L\le b^2\) eventually. Also \(\lambda b M\to0\), so the smaller region lies inside the scaled full domain. The potentials
\[
                   U_s(x)=E_0(x)+s\Phi(x),\qquad 0\le s\le1 ,
\]
have \(U_s''\succeq c''D\) throughout \(\mathcal H\). Indeed the three perturbations in \(D\) form norm cost \(O(\lambda b M+(\lambda b M)^2+(\lambda b M)^3)\). Here \(s\) is a scalar interpolation parameter. No heat evolution is involved.

For any of these densities on their indicated domains the variance bound is
\[
                 {\rm Var}\,f\le C\mathbb E|\nabla f|_-^2 .         \tag{5}
\]
It holds with the same constant after adding any real linear tilt. To see the boundary condition, exhaust a maximum norm domain of radius \(m_0\) on the slice by the smooth convex sets
\(\sum_e |x_e/m_0|^{2j}<1,\ j=1,2,\dots\).
The radial derivative does not vanish at their boundaries. Apply the linear change \(x\mapsto D^{1/2}x\), which preserves convexity. On each resulting bounded smooth domain the proof in YM-R316 Section 1 for a Neumann eigenfunction applies. The integrated weighted Laplacian of half its squared gradient has boundary term minus the second fundamental form on the tangential gradient, hence is nonpositive by convexity. The interior Hessian is bounded below by a positive multiple of the identity. This gives the uniform spectral inequality, and exhaustion gives (5) for smooth tests by bounded convergence at each fixed lattice. This use of (5) is only on the finite-dimensional transverse slice. For the full unconstrained Gaussian with precision \(Q\), the corresponding linear moment bounds follow directly from its covariance.

We use the estimates
\[
 \|D^{-1}\|\le C b^2,\quad
      {\rm Tr}\,D^{-1}\le C W,\quad
      {\rm Tr}\,D^{-2}\le C W\log(2b).                             \tag{6}
\]
Each diagonal entry of the extended inverses of orders one and two is bounded by \(C\) and \(C\log(2b)\), respectively. These follow by summing the ordinary Fourier reciprocals, using \((\sum_i |1-e^{2\pi {\rm i}k_i/N_i}|^2)^{1/2}\ge c|k|/b\) for centered nonzero integer indices and at most \(C(1+j)^3\) frequencies on shell \(j\). Restriction to the translation-invariant slice only reduces the corresponding positive operators.

For an untilted law, translation invariance forces the mean of \(x\) to be zero. Apply (5) to linear observables in the tilted law and integrate the second derivative of their log generating function. For any deterministic \(w\in\mathscr V\),
\[
        \mathbb E e^{s'\langle w,x\rangle}
                  \le e^{C(s')^2 |w|_-^2},\qquad s'\in\mathbb R.   \tag{7}
\]
For ambient tests use orthogonal projection onto the slice. Thus \(\mathbb E\|x\|_2^2\le C W\), and the maximum of all \(12W\) ambient scalar entries has a Gaussian union tail, by (6). We can choose \(A\) above so that the probability of \(\|x\|_\infty>M/2\) is at most \(t^{-300}\) under the full Gaussian, the normalized true law on its full chart, and every normalized \(U_s\) on \(\mathcal H\), all at large \(t\). The bound is uniform at fixed \(a\), with no union over backgrounds. The constants in the curvature lower bounds can be chosen before \(A\), by adjusting the starting \(t\) afterwards.

Consequently restricting the true integral to \(\mathcal H\) costs \(O(t^{-300})\) in log. There we can replace the potential by \(U_1\) at the log cost in (4). The Gaussian integral restricted to the same set differs from its full value by a relative \(O(t^{-300})\). Denoting
\[
       \mathcal L(s)=\log\int_{\mathcal H} e^{-U_s(x)}\,dx ,
\]
we have reduced the computation of the left side of (3) to \(\mathcal L(1)-\mathcal L(0)\) up to \(O(\lambda^4 W b^2 L^2+t^{-10})\). The common Jacobian from scaling \(x=\sqrt t\,v\) cancels.

### 3. Variance estimates for the interpolation

Denote expectation at \(U_s\) by \(\mathbb E_s\). Define on the slice
\[
   u=G\nabla C_3,\quad A_4=\langle\nabla C_3,u\rangle,\quad
   B_5=\langle\nabla A_4,u\rangle,\quad
   P_*=\langle\nabla R,u\rangle,\quad
   N_*=\langle\nabla T,u\rangle .
\]
The vector \(u\) has even parity. The observables \(B_5,P_*,T\) are odd. With constants uniform in \(s,a\), we will use
\[
 \begin{array}{c|c}
 f&\text{upper bound for }{\rm Var}_s f\\ \hline
 C_3 & C W L\\
 R,\ A_4 & C W b^2 L^2\\
 T,\ B_5,\ P_* & C W b^4 L^3\\
 N_* & C W b^6 L^4
 \end{array}
 \qquad
 \mathbb E_s|N_*|\le C W b^2 L^2 .                                  \tag{8}
\]

Here are detailed bounds. The gradient of \(C_3\) on the slice has zero mean since it is a translation-equivariant vector in a mean-zero space. The local cubic coefficients are uniformly bounded with bounded incidence. Thus \(\mathbb E_s H(x)^2\preceq C I\) by (7). In fact for each deterministic test \(w\), before projection the squared norm of the local Hessian product is bounded by \(C\sum_e |w_e|^2\sum_{f\ {\rm near}\ e}|x_f|^2\), with boundedly many links in each neighborhood. Its orthogonal compression can only decrease this norm. Apply (5) to the scalar coordinates of \(D^{-1/2}\nabla C_3\). Diagonalizing \(D^{-1}\) with positive eigenvalues \(r_i\) and using \(2r_i r_j\le r_i^2+r_j^2\) gives
\[
 \begin{aligned}
   \mathbb E_s|\nabla C_3|_-^2
      &\le C\mathbb E_s{\rm Tr}(D^{-1}H D^{-1}H)
       \le C{\rm Tr}(D^{-2}\mathbb E_s H^2)\le C W L,\\
   \mathbb E_s|u|_+^2&\le C W L .
 \end{aligned}                                                       \tag{9}
\]
For the second line use \(\|D^{1/2}G D^{1/2}\|\le C\). The first line of (8) follows again by (5). The bounds for \(R,T\) follow by integrating their Hessian estimates from zero and using \(\|D^{-1/2}\|\le Cb\) and \(\mathbb E_s\|x\|_2^2\le C W\). In particular
\[
    \mathbb E_s|\nabla R|_-^2\le C W b^2 L^2,\qquad
                   \mathbb E_s|\nabla T|_-^2\le C W b^4 L^3.        \tag{10}
\]

For the cubic replacement we also need a fourth moment on each coordinate of \(u\). For an ambient scalar coordinate \(i\) set \(w=G e_i\), so \(u_i=\langle w,\nabla C_3\rangle\) and
\[
      \nabla u_i=H(x)w=H(w)x,\qquad
                       \|w\|_2^2\le C\log(2b).
\]
The last estimate uses translation invariance of \(G\), the matrix bound \(G(k)\preceq C |z(k)|^{-2} I\) on each nonzero frequency with \(|z|^2\) the scalar Laplacian symbol, and (6). This avoids any squaring of an operator inequality between noncommuting matrices. By (7) for each linear coordinate, and the triangle inequality in second norm applied to the sum of their squares,
\[
  \left(\mathbb E_s|\nabla u_i|_-^4\right)^{1/2}
      \le C\,{\rm Tr}(D^{-1}H(w)D^{-1}H(w))
      \le C\log(2b)\|w\|_2^2\le C L^2 .                            \tag{11}
\]
For the trace inequality use the same eigenvalue argument as in (9). In bounding \({\rm Tr}(D^{-2}H(w)^2)\) use the ambient diagonal of \(D^{-2}\) from (6) and the bounded-incidence estimate with \(w\) as the coefficient. As \(\mathbb E_s u_i=0\), (5) gives \(\mathbb E_s u_i^2\le C L^2\). Applying (5) to \(u_i^2\) now gives for \(m_i=(\mathbb E_s u_i^4)^{1/2}\)
\[
                    m_i^2\le C L^4+C L^2 m_i ,
         \qquad \mathbb E_s u_i^4\le C L^4 .                       \tag{12}
\]

Finally,
\[
 \begin{aligned}
    \nabla A_4&=2Hu,\qquad
       \nabla B_5=2 C_3'''[u,u,\cdot]+4H G H u,\\
    \nabla P_*&=R''u+H G\nabla R,\qquad
       \nabla N_*=T''u+H G\nabla T .
 \end{aligned}
\]
Identify each linear functional with its gradient. The first formula and (4), (9) give \(\mathbb E_s|\nabla A_4|_-^2\le C W b^2 L^2\). For \(B_5\) the local third derivative costs at most \(C b^2\sum_i\mathbb E_s u_i^4\) in expected squared dual norm, using bounded incidence and ordinary projection. This is at most \(C W b^4 L^3\) since \(L\le b^2\) eventually. The second term costs at most \(C(bM)^4\mathbb E_s|u|_+^2\le C W b^4 L^3\), using the special first bound in (4) twice. For \(P_*,N_*\), the squared dual norm estimates follow from (9)–(10), using \(R''\) and \(T''\) from primal to dual at cost \(C b^2 L\) and \(C b^3 L^{3/2}\) respectively, and \(HG\) on the dual space at cost \(C b\sqrt L\). For example
\[
        \mathbb E_s|\nabla P_*|_-^2
             \le C b^4 L^2\,\mathbb E_s|u|_+^2+
                     C b^2 L\,\mathbb E_s|\nabla R|_-^2
             \le C W b^4 L^3.
\]
This proves the variance bounds in (8) by (5). Cauchy applied to \(|\nabla T|_-|u|_+\) gives the stated absolute first moment bound for \(N_*\).

### 4. A cubic integration by parts and the parity gain

All differentiations in \(s\) use a single compact closure. We have
\[
   \frac{d}{ds}\mathbb E_s f=-{\rm Cov}_s(f,\Phi),\qquad
            {\rm Var}_s\Phi\le C\lambda^2 W L                       \tag{13}
\]
for the fixed tests here, by (8) and \(\lambda b\sqrt L\to0\). At \(s=0\) the restricted Gaussian is centrally symmetric. Thus
\[
          |\mathbb E_s f|\le C\lambda W b^2 L^2
                         \quad(f=T,\ B_5,\ P_*)                   \tag{14}
\]
by integrating (13) with Cauchy and their zero means at \(s=0\).

Translation symmetry of the fixed slice and homogeneity give
\[
          {\rm div}\,u={\rm Tr}(G H(x))=0,\qquad
                          \langle Qx,u\rangle=3C_3(x).             \tag{15}
\]
Indeed the first expression is a translation-invariant linear functional on arrays with no constant component. The second is Euler's identity. Consequently for \(f=1,\ A_4,\ R\),
\[
  3\mathbb E_s[f C_3]=
     \mathbb E_s\langle\nabla f,u\rangle
        -s\,\mathbb E_s[f(\lambda A_4+\lambda^2 P_*+\lambda^3 N_*)]
        +O(t^{-20}).                                                \tag{16}
\]
The boundary is handled by multiplying \(fu\) by a smooth cutoff equal to one for \(\|x\|_\infty\le M/2\) and zero for \(\|x\|_\infty\ge3M/4\) before integration by parts on the linear space. Use the product of fixed smooth functions of \(|x_e|^2/M^2\), with values in \([0,1]\), so the gradient has norm at most \(C\sqrt W/M\). Integrating the divergence with density \(e^{-U_s}\) gives (16) by (15). All errors contain the event estimated after (7). For explicit rough size bounds, at large \(t\), \(W\le t^2,\ \|x\|_2\le t^2,\ \|G\|\le t^2\) on this region. The Hessian norms of \(C_3,R,T\) are at most \(t^3\) by locality and (4). Their gradients and values are at most \(t^6,t^9\), respectively, by integration from zero. Hence \(u\), \(A_4,P_*,N_*\), and \(\nabla A_4\) have norms or magnitudes at most \(t^9,t^{16},t^{13}\), respectively. These bounds are more than sufficient with the probability \(t^{-300}\), including the derivative of the cutoff. No zero-flux assertion at the boundary is used.

Subtract the case \(f=1\) in (16), multiplied by \(\mathbb E_s f\), from the formula for \(f=A_4,R\). The same cutoff estimate allows this subtraction with error \(O(t^{-20})\), since the pre-subtraction cutoff errors are smaller than \(t^{-100}\). This gives
\[
 \begin{aligned}
   3{\rm Cov}_s(f,C_3)
      &=\mathbb E_s\langle\nabla f,u\rangle\\
      &\quad -s\,{\rm Cov}_s(f,\lambda A_4+
                             \lambda^2 P_*+\lambda^3 N_*)+O(t^{-20}).
 \end{aligned}                                                       \tag{17}
\]
The first term is \(\mathbb E_s B_5\) or \(\mathbb E_s P_*\), both covered by (14). The three weighted covariances are bounded in sum by
\[
     C\lambda W b^2 L^2
          (1+\lambda b\sqrt L+\lambda^2 b^2 L)
\]
by (8). Thus (17) bounds \({\rm Cov}_s(f,C_3)\) by \(C\lambda W b^2 L^2+O(t^{-20})\). Apply (13) now to these two **even** \(f\)'s. Using also (8) for the remaining covariance terms gives
\[
 \mathbb E_s f=\mathbb E_g f+O(\lambda^2 W b^2 L^2+t^{-10}),
                     \qquad f=A_4,R ,                              \tag{18}
\]
where \(g\) is the unrestricted centered Gaussian of precision \(Q\) on \(\mathscr V\). Passing from the cutoff Gaussian to \(g\) uses (7) and Cauchy. For example in full space \(R\) is bounded in absolute value by \(C(\|x\|_2^4+\|x\|_2^2)\) and \(A_4\) by \(C b^2\|x\|_2^4\) by incidence and (6). Gaussian eighth moments of \(\|x\|_2\) are \(O(W^4)\), enough for this step.

For \(\mathcal L'(s)=-\mathbb E_s\Phi\), apply (16) at \(f=1\) to obtain
\[
 \begin{aligned}
 \mathcal L'(s)
   &=\frac s3\left(\lambda^2\mathbb E_s A_4+
            \lambda^3\mathbb E_s P_*+\lambda^4\mathbb E_s N_*\right)
                   -\lambda^2\mathbb E_s R-\lambda^3\mathbb E_s T
                    +O(t^{-20})\\
   &=\lambda^2\left(\tfrac s3\mathbb E_g A_4-\mathbb E_g R\right)
                      +O(\lambda^4 W b^2 L^2+t^{-10}).
 \end{aligned}
\]
Use (8), (14) and (18) for the second equality. Integrate over \(0\le s\le1\) and include (4). Thus (3) holds with the term \(\beta W/t\) replaced for now by \(\beta_N(a)W/t\), where
\[
     \beta_N(a)=\frac1W\left(\tfrac16\mathbb E_g
                  \langle\nabla C_3,G\nabla C_3\rangle
                                -\mathbb E_g S_4+\mathbb E_g J_2\right).
                                                                    \tag{19}
\]
The sign on \(J_2\) comes from the Jacobian in the numerator. The factor \(1/6\) is the product of \(1/3\) in (16) and the integral of \(s\). Parity at \(s=0\) alone would not permit setting the odd means at positive \(s\) to zero.

### 5. Frequencies for the Gaussian coefficient

We prove that for the same real number \(\beta\) in both geometries and all allowed backgrounds,
\[
                          |\beta_N(a)-\beta|\le C/b .              \tag{20}
\]
In particular it is insufficient just to bound every \(\beta_N(a)\). Use angles \(k_i=2\pi j_i/N_i\) modulo \(2\pi\) and let \(d(k)\) be torus distance to zero. Write \(z_i=1-e^{{\rm i}k_i}\), so \(|z|\asymp d(k)\). Use the unitary Fourier transform on site arrays, keeping direction and color as a fixed number of internal indices.

First consider the Gaussian symbol \(G_a(k)\), extended by zero at the ordinary zero frequency and on the longitudinal subspace. The ordinary slice projection at \(k\ne0\) is
\[
         P(k)= (I-zz^*/|z|^2)\otimes I_3 .
\]
At zero background \(G_0(k)=P(k)/|z|^2\). For \(k\ne0\) we have
\[
 \begin{aligned}
     \|G_a(k)\|&\le C d(k)^{-2},&
     \|G_a(k)-G_0(k)\|&\le (C/b)d(k)^{-3},\\
                 \|\partial_k G_0(k)\|&\le C d(k)^{-3}.
 \end{aligned}                                                       \tag{21}
\]
The \(a\)-comparison uses \(\|\partial_a Q_a(k)\|\le C|z|\) from the face derivatives in YM-R326 (4), the inverse bound on the fixed slice and \(|a|\le C/b\). The \(k\)-derivative is on the ordinary continuous angle torus away from zero at \(a=0\). Estimates for derivatives in \(k\) at nonzero \(a\) are unnecessary.

We also need symbols from the actual chart Jacobian. At fixed \(a,v\) use the mean-zero gauge matrix in YM-R325 (10), now with unscaled vertex input. Write \(A_i=e^{a_i}\). For this display only \(x\) indexes a lattice site. At a link \((x,i)\) the output is
\[
    \xi_x-{\rm Ad}(e^{v_{x,i}}A_i)\xi_{x+i}
       +L_{v_{x,i}}w_{x,i}+{\rm Ad}(e^{v_{x,i}})L_{a_i}h_i ,
\]
where \(L\) with a subscript denotes the right-trivialized exponential differential. The inputs \(\xi,w,h\) are a mean-zero vertex tangent, an ordinary slice tangent and a constant field tangent, respectively. The pinned determinant differs by a constant factor independent of \(v\). The \(v\)-dependent triangular shear that absorbs the missing gauge constant does not change this assertion. Expand the matrix in \(v\) as \(M_0+M_1(v)+M_2(v)+\cdots\), using homogeneous terms. Put \(K_j(x)=M_j(x)M_0^{-1}\) for \(j=1,2\), with \(x\) here the scaled field. Then
\[
             J_2(x)={\rm Tr}\,K_2(x)
                                -\tfrac12{\rm Tr}(K_1(x)^2) .       \tag{22}
\]
This identity uses the log of an absolute determinant near a nonzero value. The input metrics cancel from the products \(K_j\).

At \(k\ne0\) the inverse of \(M_0\) on an output \(Y\) is
\[
 \begin{aligned}
   B_i(k)&=I-e^{{\rm i}k_i}{\rm Ad}(A_i),\qquad
               B(k)\xi=(B_i(k)\xi)_i,\\
   \widehat\xi(k)&=(z^*B(k))^{-1}z^*\widehat Y(k),\\
   \widehat w(k)&=\widehat Y(k)-B(k)\widehat\xi(k) .
 \end{aligned}
\]
Here \(z^*\) sums the directional entries with conjugate coefficients and is the identity on color. The constant tangent contributes only at zero frequency. There the map on constant arrays sends \(h_i\) to \(L_{a_i}h_i\), with uniformly bounded inverse. Using constant **arrays** for this last multiplier includes the factor from averaging all \(W\) entries. Indeed \(h_i=L_{a_i}^{-1}W^{-1}\sum_x Y_{x,i}\). On each nonzero frequency the Hermitian part bound \((z^*B(k)+B(k)^*z)/2\succeq c |z|^2 I\) follows from YM-R315 Section 2. Also \(\|B(k)\|\le C|z|\), since \(|a|\le C/b\) and \(|z|\ge c/b\).

It follows that \(K_j\) is a finite sum of products of two types of operators. The left factor is pointwise multiplication by a monomial of degree \(j\) in the local field entries. The right factor is a convolution matrix with symbol \(F_a(k)\) satisfying for \(k\ne0\)
\[
 \|F_a(k)\|\le C d(k)^{-1},\qquad
 \|F_a(k)-F_0(k)\|\le (C/b)d(k)^{-2},\qquad
                \|\partial_k F_0(k)\|\le C d(k)^{-2}.               \tag{23}
\]
At \(k=0\) such a symbol is bounded uniformly. To see the decomposition, take the homogeneous terms of the output formula on each link. The \(v\) factors are at that link. They multiply linear combinations of inverse outputs \(w_{x,i},\xi_{x+i},h_i\), with bounded constant coefficients smooth in \(a\). The shift by one site is a bounded phase. In the inverse formula the \(\xi\) multiplier costs \(C/|z|\) and its \(a\)-derivative \(C/|z|^2\), since the derivative of \(z^*B\) costs \(C|z|\). The \(w\) multiplier costs \(C\) and its derivative \(C/|z|\). At \(a=0\) the \(\xi\) multiplier is \(z^*/|z|^2\) and the \(w\) multiplier is \(P(k)\). This gives (23). A multiplier supported solely at zero has limiting symbol zero off that point and satisfies the same bounds.

### 6. Reduction to two normalized frequency sums

Use the Gaussian covariances
\[
       \mathbb E_g[\widehat x_i(k)\widehat x_j(p)]
                         ={\bf1}_{k+p=0}\,(G_a(k))_{ij}.
\]
This formula for real fields uses a transpose in the second array, with no complex conjugation. In a squared norm the equivalent conjugated formula matches equal frequencies. All real multiplicities are included.

Each expectation in (19), divided by \(W\), is a finite sum of normalized two-frequency sums \(W^{-2}\sum_{k,p}\) with fixed contractions of the internal indices. The products have the following forms
\[
\begin{array}{c|l}
  \mathbb E_g S_4 & G_a(k)G_a(p)\\
  \mathbb E_g A_4 & G_a(k)G_a(p)G_a(k-p)\\
  \mathbb E_g{\rm Tr}\,K_2 & G_a(k)F_a(p)\\
  \mathbb E_g{\rm Tr}(K_1^2) & G_a(k)F_a(p)\widetilde F_a(p+k).
\end{array}                                                         \tag{24}
\]
The list allows signs on frequency arguments, bounded phases from fixed offsets and smooth coefficients with bounded derivatives in \(a\), all independent of the periods at zero background. At the zero grid point the definitions in Section 5 are used.

For the first row, each translated local quartic gives a sum of the three products of two Gaussian covariances, each covariance a normalized Fourier sum. For the next row take the ordinary ambient gradient of the homogeneous local cubic before restriction. The slice projections on the two gradients can be omitted in the pairing since \(G\) has already been extended by zero. Each ambient component is a finite sum of products \(x_{l,i} x_{l+d,j}\) with fixed offsets and possible common translations. Its unitary Fourier transform is \(W^{-1/2}\sum_p\) of products at \(p,k-p\) times the corresponding phases. Pairing two gradients through \(G_a(k)\) imposes the same frequency \(k\). An internal contraction within one gradient has \(k=0\) and vanishes after multiplication by \(G_a(0)=0\). The other two pairings each leave just one free \(p\), counted separately even when the two indices coincide. This gives the second row with the indicated normalization.

In the third row the diagonal of the convolution in \(K_2\) is its frequency average. The mean of the pointwise quadratic factor is a second frequency average. In the fourth row, after the trace and division by \(W\), translation invariance leaves a displacement sum of a covariance times the first convolution kernel at that displacement times the next kernel at its negative, with the appropriate internal indices. Expanding the three kernels contributes \(W^{-3}\). Summing over the displacement supplies the factor \(W\) and enforces the last frequency \(p+k\). This includes the constant-array multipliers as well.

To estimate each sum, replace the two grid indices by the centers of their respective rectangular cells of the angle torus. With normalized Haar measure on this torus the cells have mass \(1/W\). The sum is exactly the continuous double integral of the resulting piecewise constant function. Each of \(k,p,k+p,k-p\), when present, changes by torus distance \(O(1/b)\) under this replacement.

Let \(d=d(\theta)>0\) for a continuous argument of one factor, and set \(P_{\rm sing}(\theta)=1+d^{-1}\). For a symbol of order \(m=2\) in (21) or order \(m=1\) in (23), both its grid value at \(a\) and its continuous value at zero background are bounded by \(C P_{\rm sing}(\theta)^m\). Their difference is at most \(C b^{-1}P_{\rm sing}(\theta)^{m+1}\). For \(d\) larger than a fixed sufficiently large multiple of \(1/b\), these follow from (21) or (23) on the grid and the derivative estimate in the continuous variable at zero background. For smaller \(d\), the grid value is \(O(b^m)\) even for a zero grid point by the stated conventions. This gives the two bounds directly. The argument applies also when the sum of two grid centers is not itself the nearest grid point to the continuous sum.

Telescope each product. The fixed offset phases and the other smooth coefficients have error \(O(1/b)\). With \(P=P_{\rm sing}\) and up to a permutation and signs of the arguments, the worst integral for a symbol error is bounded by
\[
            \frac C b \iint P(k)^3 P(p)^2 P(k-p)^2\,dk\,dp
                        \le C'/b .                                \tag{25}
\]
Indeed the three factors belong separately to \(L^{5/4},L^{5/3},L^{5/3}\) in dimension four. For functions of \(k,p,k-p\), each pair of arguments is independent under the product Haar measure. Apply Hölder with powers \(2/5,2/5,1/5\) to the respective pair products of the three factors raised first to \(5/4,5/3,5/3\). More explicitly, with \(f,g,h\) denoting the three factors, multiply
\[
       (f^{5/4}g^{5/3})^{2/5}
       (f^{5/4}h^{5/3})^{2/5}
       (g^{5/3}h^{5/3})^{1/5}=fgh .
\]
The sums with just two factors are covered by the corresponding single-variable integrals. This proves (25) including translated or reversed frequency arguments. The resulting continuous integrals in (24), with the constants, contractions, signs and multiplicities from (19), are absolutely convergent. They define one real \(\beta\) independent of \(N\) and \(a\). This proves (20), and therefore (3).

### 7. Use the same bulk term in the two periodic boxes

Equation (3) is uniform on the prescribed angular domain. Inserting it in YM-R325 (14) gives, up to fixed multiplicative factors,
\[
 \begin{aligned}
 I_N(t)\asymp{}&
   c_H^{3W+1} W^6 (2\pi/t)^{9(W-1)/2}
                      e^{\beta W/t}
        \int_{\mathcal A}e^{-tS_0(a)}
                  \frac{J(a,0)}{\sqrt{\det Q_a}}\,da\\
 \asymp{}& c_H^{3W+1} W^{3/2} (2\pi/t)^{9(W-1)/2}
                      e^{\beta W/t}D_N^{-3}\,t^{-3}\log t .
 \end{aligned}
\]
For the second comparison use YM-R326 (10). Its requirement \(t\ge\log^2(2b)\) holds here, and its angular error depends on \(\sqrt{S_0(a)}\log(2b)\), which the angular weight absorbs. A bound involving \(\sqrt{W S_0(a)}\) in that exponent would instead cost \(O(W/t)\) in the log and would not suffice. We need no joint event across different angular backgrounds or different periodic geometries. The coverage probability was taken for each actual law. All the subsequent estimates are uniform at fixed \(a\).

Taking logs and subtracting \(3W\log j(t)\) proves (1). We kept the same **exact** kinetic normalizer in each volume. Replacing its one-link asymptotic by \(1+O(1/t)\) without a common coefficient would again lose \(O(W/t)\).

The factor \(W B_*(t)\) cancels exactly between \(2\log Z_B\) and \(\log Z_C\). As in YM-R314 Section 8,
\[
      D_C/D_B^2=\frac{4}{b^2}\prod_{k\ne0}\coth^2(b\omega_k/2),
     \qquad \cosh\omega_k=1+2\sum_{i=1}^3\sin^2(\pi k_i/(2b)).
\]
For clarity, the scalar periodic time determinant for fixed nonzero spatial momentum has the form \(4\sinh^2(d\omega_k/2)\) at period \(d\), by the roots of unity product. At zero spatial momentum the determinant omitting the constant is \(d^2\). Taking the ratio at \(2b\) and two copies of \(b\) gives the displayed formula. Its log product apart from \(4/b^2\) is bounded by the exponential tail since \(b\omega_k\ge c|k|\) for centered representatives. The determinant contribution is \(-6\log b+O(1)\), and the \(W^{3/2}\) term supplies \(6\log b+O(1)\). This proves the first line of (2). At the actual bare coupling, YM-R165 (1) gives
\[
  0\le K(h,n,t)\le(2n/b-1)^3 K_b(t)\qquad(h,n\ge b).
\]
After dividing by \((2n)^3\), the coefficient is at most \(1/b^3\). On \(t\asymp\log M,\ h=n=L_0M\) with fixed positive multiplier and integral periods this gives a density of order at most
\[
                   C_\alpha\frac{\log\log M}{(\log M)^{3\alpha}} .
\]
Here \(L_0\) is the physical multiplier.

### 8. Where logarithms enter

There are two distinct uses in the local integral. The union bound after (7) over the \(12W\) scaled entries uses a radius \(O(\sqrt{\log t})\). The trace of \(D^{-2}\) in four dimensions incurs \(\log(2b)\) in (6), (9) and (11). The bound in (3) charges both using \(L=\log t\), with \(L\le b^2\) eventually for each fixed positive \(\alpha\). The two-frequency comparison (25) has no logarithmic loss. The separate angular \(\log t\) in the original integral comes from the nearly collinear sector in YM-R326 (10), and its logarithm contributes \(\log\log t\) to (1). The logarithms and the fixed power slack in the coverage theorem of YM-R325 are a separate matter. This proof does not set \(\alpha=1/3\) or choose it as a function of \(t\).

## Not done / not checked

GAP: These paper arguments require independent checks of the periodic coverage, the determinant cancellation and the common nonlinear coefficient. They do not compare different bare couplings, remove the remaining volume factor in a physical cost estimate or establish a uniform transfer gap. There is no continuum construction or mass-gap theorem here.

## Resume here

Check (16)–(18) first, keeping the parity of the odd means and the sign of the normalization subtraction. Check the zero-frequency inverse and the shifted pair of symbols in the last row of (24). Compare both lattice sums to the same angle integral before returning to (1). Any extension to larger exponents also needs a new argument for the global chart probability.
