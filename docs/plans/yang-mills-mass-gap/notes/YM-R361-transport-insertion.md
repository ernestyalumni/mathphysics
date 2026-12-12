# YM-R361 | Direct action insertion under the quadratic transport

## Result

Use the four-dimensional periodic fundamental \(SU(2)\) Wilson chart of YM-R351 (1), with \(b\le N_i\le2b,\ W=\prod_i N_i,\ q=9(W-1)\). Fix an allowed angular tuple \(a\) and write \(S_0=S_a(0)\), \(v=\lambda x,\ \lambda=t^{-1/2}\). Write \(\nu\) for the exact unweighted transverse probability of YM-R359, normalized on the whole fifth-norm domain \(b[v]_5<\epsilon\), with potential
\[
 V(x)=t(S_a(\lambda x)-S_0)-\mathcal R(\lambda x),\qquad
                 \mathcal R(v)=\log J(a,v)-\log J(a,0).
\]
Here \(S_a\) is the sum of elementary prices \(1-\operatorname{Re}U_p\) in unit quaternions. For sufficiently large \(t\) and all integers \(b_*\le b\le c_0\sqrt t\), with small enough fixed \(c_0>0\), we propose the uniform bound
\[
 \boxed{\displaystyle
   \mathbb E_\nu\, t(S_a-S_0)=q/2+ W\beta_N(a)/t+O(W/t^2).}         \tag{1}
\]
The coefficient is the finite-volume, fixed-angle coefficient of YM-R327 (19). There is no derivative of a real log error in this assertion.

Let \(H_i\) be the four straight winding holonomies based at the origin, evaluated in the chart with the based frame fixed, and \(w=w_a(\lambda x)=\omega(H_1,\ldots,H_4)\) with a fixed smooth weight valued in \([0,1]\). Set \(w_0=w_a(0)\) and \(L=\log(2b)\). This includes the product of the four smooth handle cutoffs in YM-R333. We also propose
\[
 \boxed{\begin{aligned}
          \mathbb E_\nu w &= w_0 + O(bL/t),\\
  \mathbb E_\nu\!\left[w\left(t(S_a-S_0)-q/2-W\beta_N(a)/t\right)\right]
                               &=O(W/t^2+bL/t).
 \end{aligned}}                                                       \tag{2}
\]
The error is additive at every angle, including \(w_0=0\). In particular the extensive coefficient inside the second expectation is multiplied by the actual mean weight. The angular integral and its constant-field action are separate.

## Labels

**conjectured**. Paper calculation conditional on the deterministic chart of YM-R351, the cancellation and Gaussian symbol estimates of YM-R358, and the entropy and transport estimates of YM-R359. A fixed-degree polynomial comparison below transfers the signed moments without a pointwise density-ratio bound. No measurements or formal replay.

## Evidence

### 1. Uniform probability bounds and a polynomial comparison

Use the ordinary transverse mean-zero slice \(\mathscr V\), ordinary Laplacian \(D\), precision \(Q=S_a''(0)\), \(G=Q^{-1}\), centered Gaussian \(g\) of covariance \(G\), \(B=G D\), and \(C_3,S_j,J_j\) of YM-R359. The Taylor conventions include the factorials, \(C_3=S_3\), and \(J_j\) is the term of order \(j\) in \(\mathcal R\). Recall
\[
 \begin{aligned}
 U(y)&=B\int_0^\infty e^{-sD}\nabla C_3(e^{-sD}y)\,ds,\qquad
       Y(y)=U'(y),\qquad \mathcal T(y)=y-\lambda U(y),\\
 \mu&=\mathcal T_\# g_\chi,\qquad
       dg_\chi=\chi^2\,dg/\mathbb E_g\chi^2.
 \end{aligned}
\]
Here \(\chi\) is the even radial cutoff in the scaled fifth norm of YM-R359 Section 3. Here \(0\le\chi\le1\) and \(\Pr_g\{\chi<1\}=O_m(t^{-m})\) for every fixed \(m\). The full transport polynomial \(\mathcal T\) is defined on all of \(\mathscr V\). Only its restriction to the cutoff support is used as a change of variables. On that support we use the injectivity, image in \(\Omega\) and \(\|M_1\|\le C,\ \|M_1^{-1}\|\le2\) from YM-R359, with \(M_1\) as below.

The true law satisfies the variance inequality
\[
                 {\rm Var}_\nu f\le C\mathbb E_\nu
                                        \|D^{-1/2}\nabla f\|_2^2.    \tag{3}
\]
This follows from \(V''\succeq cD\) on a bounded convex domain as in YM-R327 (5), after changing coordinates by \(D^{1/2}\). For smooth boundary exhaustion here, one may replace \(|x_e|^5\) in the domain inequality by \((|x_e|^2+\xi)^{5/2}\) and let \(\xi\downarrow0\). Each nonempty domain is smooth and convex with nonzero radial derivative on its boundary. The integrated gradient identity for a Neumann eigenfunction has nonpositive boundary term by convexity and lower interior curvature \(c\), as in that proof. Taking limits of integrals gives (3). As in YM-R354 Section 2, a pinned infinitesimal gauge array can be written as its mean-zero part plus a common infinitesimal gauge. The latter's link column is a simultaneous color conjugation, a combination of the angle and transverse columns since the slice is invariant under common rotations. Subtracting this combination and changing from pinned to mean-zero arrays costs only a constant linear determinant, independent of the field. On the mean-zero arrays translations act by orthogonal permutations. Thus the absolute Jacobian has the same translation invariance as the action and cutoff. This invariance and the mean-zero slice give \(\mathbb E_\nu x=0\). Every individual coordinate thus has bounded fixed moments by (3), the bounded diagonal of \(D^{-1}\) in four dimensions and iteration on powers as in YM-R359 (7). The same argument, with Lipschitz constant \(C\lambda bW^{-1/5}\le C t^{-2/5}\) in the \(D^{1/2}\) metric and mean bounded by \(C c_0\), gives
\[
             \Pr_\nu\{\lambda b[x]_5>\epsilon/2\}\le C_m t^{-m}
                                                       \quad(m>0). \tag{4}
\]
Throughout, \(c_0\) may be decreased after fixing the chart and cutoff constants.

For every real polynomial \(P\) of degree at most \(d\), put
\[
                  \sigma_P^2={\rm Var}_g(P\circ\mathcal T).
\]
We claim
\[
 \boxed{\begin{aligned}
           {\rm sd}_\nu P&\le C_d\sigma_P,\\
  |\mathbb E_\nu P-\mathbb E_g(P\circ\mathcal T)|
                              &\le C_d\lambda^2\sqrt W\,\sigma_P .
 \end{aligned}}                                                       \tag{5}
\]
All constants are uniform in the coefficients and number of variables for fixed \(d\). The same proof uses Hilbert-valued polynomials with centered second norms replacing standard deviations, or one may square the scalar bounds and sum in any orthonormal output basis.

Here is a proof. Write \(A_jP=(D^{-1/2})^{\otimes j}\nabla^j P\) for the derivative with a factor on every input slot, measured in the Hilbert–Schmidt norm. For \(j\ge1\),
\[
                   \|A_j(P\circ\mathcal T)\|_{L^2(g)}
                                                     \le C_d\sigma_P .
\]
Whiten by \(Q^{1/2}\) and expand the polynomial of degree at most \(2d\) in orthogonal Hermite terms. For the degree-\(l\) part its squared \(j\)-th derivative norm integrated under standard Gaussian is \(l(l-1)\cdots(l-j+1)\) times its squared norm, with value zero for \(l<j\). This follows by the one-variable derivative rule in each coordinate. Derivatives of distinct degrees remain orthogonal, and \(Q\asymp D\) changes norms by at most a fixed factor per slot.

In these \(D\)-weighted coordinates the linear and bilinear derivatives of \(\mathcal T\) are
\[
       M_1=D^{1/2}(I-\lambda Y)D^{-1/2},\qquad
       M_2=-\lambda D^{1/2}U''[D^{-1/2},D^{-1/2}].
\]
The inverse of \(M_1\) has norm at most two on the cutoff support by YM-R359 (4). The tensor \(M_2\) is bounded as an operator from the **Hilbert tensor product of two input spaces** to the output space. Indeed by YM-R359 (11) its Fourier block from \(p,q'\) to \(k=p+q'\) has size at most
\[
           C\lambda W^{-1/2}
                \frac{\rho_k}{(\rho_k+\rho_p+\rho_{q'})\rho_p\rho_{q'}},
             \qquad \rho_k^2=\sum_i|1-e^{\mathrm i k_i}|^2 .
\]
All slots are nonzero. For fixed \(k\) the squared row sum is at most \(C\lambda^2 W^{-1}\sum_{p+q'=k}\rho_p^{-2}\rho_{q'}^{-2}\le C'\lambda^2 L\) by Cauchy and the inverse-fourth sum. Distinct output frequencies use disjoint pairs, and the color and direction multiplicities are bounded. This proves the operator bound.

In the \(j\)-th chain rule, the term with \(A_j P(\mathcal T y)\) uses \(M_1\) on each slot. Every other term uses a lower derivative evaluated at \(\mathcal T y\) with a product of \(M_1,M_2\) on disjoint groups of one or two inputs. Precomposing the Hilbert–Schmidt tensor with this tensor product multiplies its norm by at most the product of the operator norms, including for \(M_2\) by the two-input bound. The number of partitions depends only on \(j\). Invert the term with all singletons and induct upward in \(j\), using \(dg_\chi\le 2 dg\). We get
\[
              \|A_j P\|_{L^2(\mu)}\le C_d\sigma_P\qquad(1\le j\le d).
\]

Next let \(\delta=\|\sqrt\mu-\sqrt\nu\|_2\), using densities relative to common Lebesgue measure. Jensen applied under \(\mu\) to the square root of the density quotient on \(\{\mu>0\}\) gives
\(\delta^2\le {\rm Ent}(\mu\mid\nu)\le C\lambda^4 W\)
by YM-R359 (9)–(10). In the Jensen step the affinity is \(\int\sqrt{\mu\nu}\) even if \(\nu\) has more support. Choose \(c_0\) so that \(\delta\le1/4\). For every tensor-valued test \(A\),
\[
          \|\mathbb E_\nu A-\mathbb E_\mu A\|
                 \le\delta(\|A\|_{L^2(\nu)}+\|A\|_{L^2(\mu)})
\]
by Cauchy. Using (3) on the entries of \(A_j P\), we find
\[
 (1-\delta)\|A_j P\|_{L^2(\nu)}
    \le (1+\delta)\|A_j P\|_{L^2(\mu)}
                                   + C\|A_{j+1} P\|_{L^2(\nu)} .
\]
Descend from \(A_{d+1}=0\) to \(j=1\), then use (3) once more. This proves the first bound of (5). Apply the same Cauchy inequality to \(A=P-\mathbb E_g(P\circ\mathcal T)\), absorbing the mean discrepancy inside \(\|A\|_{L^2(\nu)}\). We have \(\|A\|_{L^2(\mu)}\le\sqrt2\,\sigma_P\), and
\[
    |\mathbb E_\mu A|\le
    \left\|\frac{\chi^2}{\mathbb E_g\chi^2}-1\right\|_{L^2(g)}
                                                \sigma_P\le C t^{-2}\sigma_P
\]
by the cutoff tail. This gives the second bound of (5), including when \(\sigma_P=0\).

### 2. The quartic combination

Put
\[
 \begin{gathered}
         H=C_3'',\qquad R=S_4-J_2,\qquad T=S_5-J_3,\qquad
         A=\langle\nabla C_3,U\rangle,\qquad
         F=R-\tfrac12 A,\qquad P=\langle\nabla R,U\rangle .
 \end{gathered}
\]
The Gaussian estimates needed for \(F\) at the original point are
\[
             \mathbb E_g F=-W\beta_N(a),\qquad
                            {\rm Var}_g F\le C W .                  \tag{6}
\]
The first follows from \(\langle Qy,U(y)\rangle=C_3(y)\) and \({\rm div}\,U=0\), which give \(\mathbb E_g A=\mathbb E_g C_3^2\) by integrating the divergence of \(C_3 U\) against the Gaussian. The coefficient of YM-R327 (19) is \((\tfrac12\mathbb E_g C_3^2-\mathbb E_g R)/W\).

For the variance, we specify the change needed in the proof of YM-R358 (2). With the same extended test \(h\), its ordinary cubic operator \(T_h=C_3'''[h,\cdot,\cdot]\) and divided operator \(Y_h\) from that note, the mean Hessian is
\[
   \mathbb E_g F''[h,h]
        =\tfrac12 {\rm Tr}(G S_a''''(0)[h,h,\cdot,\cdot])
              -(\log J)''[h,h]-\mathbb E_g\langle T_h y,Y_h y\rangle
\]
for real tests. The two quadratic-vector means vanish by translation invariance on the slice. Use polarization for complex waves, retaining the real part in the last term for a conjugate pair. At \(a=0\) and a constant external \(h\), all internal modes remain nonzero and
\(Q=D,\ G=D^{-1},\ Y_h=\tfrac12 G T_h\),
since the two internal squared frequencies coincide. Thus the last term is \(-\tfrac12{\rm Tr}(G T_h G T_h)\). This is exactly the sum of the last three terms of YM-R358 (3) at that comparison point, with multipliers \(-1,+1/4,+1/4\) on the same trace. The flat-background estimate in YM-R358 (6) is unchanged, including the constant-column adjustment. The frequency and background comparison in its Section 4 holds term by term, also for the single pairing above. Hence the mean Hessian multiplier has norm at most \(C(\rho_k+b^{-1})\). Its fourth tensor satisfies YM-R358 (9) by just the local \(S_4\) term and the \(A\) term in that proof. Applying the Gaussian variance inequality successively to the polynomial and its weighted derivatives as there proves (6). A uniform bound on the mean Hessian without its low-frequency cancellation would be insufficient here.

### 3. Gaussian products used after substitution

All moments in this section are under the full \(g\), and all random polynomials have fixed degree. We use the coordinate moment estimates, Wick contractions and heat products of YM-R359 Sections 4–5. To make the bounds on the substitutions explicit, call a translation-equivariant slice polynomial \(X\) admissible in this section if
\[
                      \mathbb E_g|\widehat X(k)|^2\le C\rho_k^{-2}
                                                      \quad(k\ne0). \tag{7}
\]
Its mean is zero on the slice by translations. For any fixed finite probability norm its heat-smoothed coordinates have size at most \(C(1+s)^{-1/2}e^{-c s/b^2}\), and one spatial difference costs an additional factor \(C(1+s)^{-1/2}\), by YM-R359 (16). This property also holds for \(BX\). For two such inputs \(X,Z\), each of
\[
                      Y(X)Z,\qquad Y(X)^* Z                       \tag{8}
\]
has bounded coordinate moments of all fixed orders. Indeed write either integral as in YM-R359 (14), placing \(B\) on the output in the first case or on the \(Z\) input in the second. The local terms have one difference or a \(C/b\) coefficient. The same heat product proof gives second norm \(C\sqrt W\) in the joint Gaussian and counting norms. Translation equivariance gives bounded coordinate second moments, and the fixed-degree Wick inequality gives the other moments. No claim of (7) for a general output in (8) is needed.

In addition to \(y,\nabla R(y)\) and \(H(y)U(y)\), which satisfy (7) by YM-R359, the following inputs satisfy it:
\[
                     U(y),\qquad \nabla C_3(y),\qquad
                                  Y(y)^*\nabla C_3(y).              \tag{9}
\]
For \(U\), its squared mode at \(k\ne0\) has expectation bounded by
\[
              \frac C W\sum_{p+q'=k}
                  \frac{\rho_p^{-2}\rho_{q'}^{-2}}{(\rho_p+\rho_{q'})^2}.
\]
Nonzero input modes are understood throughout. On \(\rho_p\le2\rho_k\) both lengths are at most \(3\rho_k\), and one is at least \(\rho_k/2\). Remove the large length and the denominator at cost \(C\rho_k^{-4}\), then sum the other inverse square in the ball at normalized cost \(C\rho_k^2\). On \(\rho_p>2\rho_k\) both lengths are comparable to \(\rho_p\), and the normalized inverse-sixth sum there costs \(C\rho_k^{-2}\). This proves (7). The quadratic gradient with bounded ordinary vertex is covered by the same bound after increasing \(C\).

For \(Y(y)^*\nabla C_3(y)\), use three input frequencies \(p,q',l\) adding to \(k\), with \(p\) the linear input of \(Y\). After removing \(W^{-1}\), the bound retaining the gradient vertex is
\[
     C\,\frac{\rho_{q'}+\rho_l}{\rho_k+\rho_p+\rho_{q'+l}}.
\]
The possible background term \(C/b\) in the vertex is absorbed by the nonzero frequencies. The numerator is bounded by a fixed constant since \(\rho_j\le4\) on this lattice. In particular we may use \(C'/(\rho_k+\rho_p+\rho_{q'+l})\), which is allowed to be large at small total frequencies. No bound of the numerator by \(\rho_{q'+l}\) is used. In a Wick pairing internal to the triple, \(q',l\) cannot pair together since their intermediate gradient mode would be zero. Thus \(p\) is paired and the remaining linear coefficient is bounded by \(C W^{-1}\sum_{p\ne0}\rho_p^{-3}\). For the fully crossing contractions use \(C/\rho_k\) for the coefficient and symmetrize, leaving the bound
\[
                   C\rho_k^{-2}W^{-2}\sum_{p+q'+l=k}
                               \rho_p^{-2}\rho_{q'}^{-2}\rho_l^{-2}
                            \le C'\rho_k^{-2}.
\]
Indeed the product is the geometric mean of the three products of two distinct inverse cubes. Apply Hölder and use the free choice of any two frequencies. This proves (9).

We record two consequences. First, \(U,\,Y(y)U,\,U(U)=Y(U)U/2\) have uniformly bounded coordinate moments, as do all local products of these and \(y\) of fixed degree. Second, with
\[
      P_5(y)=\langle\nabla F(y),U\rangle
           =P(y)-\tfrac12 H(y)[U,U]
                     -\tfrac12\langle\nabla C_3(y),Y(y)U\rangle ,
\]
we have
\[
         {\rm sd}_g P_5+{\rm sd}_g P+{\rm sd}_g T\le C b\sqrt W .
                                                                    \tag{10}
\]
All three polynomials are odd. It suffices by the Gaussian variance bound and \(\|D^{-1/2}\|\le C b\) to bound each gradient in joint second norm by \(C\sqrt W\). For \(T\) use locality and the order-three row walk bound in YM-R359 (18) at zero. For \(P\), use
\[
             \nabla P=R''U+Y^*\nabla R .
\]
The local quartic products and bounded linear multiplier \(J_2''\) handle \(R''U\). Use (8) for the second term. For \(H(y)[U,U]\) use the local cubic tensor on \(U,U\) and twice \(Y^*H(y)U\), controlled by (8). Finally,
\[
 \nabla\langle\nabla C_3,Y U\rangle
      =H(y)Y U + Y(U)^*\nabla C_3+(Y^*)^2\nabla C_3 .
\]
Here \(Y(h)U=Y(U)h\) by symmetry in the two input slots of \(U''\). For the first term use locality before projection and the coordinate moments of \(Y U\). For the last two apply (8)–(9). This proves (10).

### 4. Signed estimates in the true law

In this section write \(x=\mathcal T(y)\) when evaluating a polynomial under the full \(g\), with no domain restriction. The quadratic identity
\[
                      U(x)=U(y)-\lambda Y(y)U(y)+\lambda^2 U(U(y))
\]
gives bounded fixed coordinate moments for \(U(x)\) and \(x\). Using (5) for the vector \(U\) gives
\[
                              \mathbb E_\nu\|U\|_2^2\le C W .       \tag{11}
\]
For the scalar polynomials we have
\[
 \begin{aligned}
   \|F(x)-F(y)+\lambda P_5(y)\|_{L^2(g)}&\le C\lambda^2 W,\\
   \|P(x)-P(y)\|_{L^2(g)}+\|T(x)-T(y)\|_{L^2(g)}
                                             &\le C\lambda W,\\
   \|J_4(x)-J_4(y)\|_{L^2(g)}&\le C\lambda W L.                    \tag{12}
 \end{aligned}
\]
For the \(A\) in \(F\), multiply the exact expansion of \(U(x)\) by
\(\nabla C_3(x)=\nabla C_3(y)-\lambda H(y)U+\lambda^2\nabla C_3(U)\).
The projected local gradients in these inner products can be evaluated before projection since the vector on the other side belongs to the slice. After the linear variation at \(y\), every remaining term has coefficient \(O(\lambda^2)\) times a sum of \(O(W)\) products with bounded second moments. This proves the required estimate for \(A\). The local action terms of \(R,P,T\) use the same argument and the ordinary finite Taylor expansions. For \(J_2\) use its bounded Hessian with Cauchy in the counting norm and the bounded coordinate fourth moments. For \(J_3,J_4\) expand the multilinear terms around \(y\), using the fixed-row weights in YM-R359 (18) at zero with factors \(1,L\), respectively. Apply Hölder to each product in second probability norm and sum rows. These arguments prove (12) on the full Gaussian space because only coefficients at zero and polynomials occur.

We also have \(|\mathbb E_g J_4|\le C W\) by YM-R359 (20), and \({\rm sd}_g J_4\le C b\sqrt W L\) by its gradient estimate from the same order-four row bound and the Gaussian variance inequality. By (6), (10), (12) and oddness,
\[
 \begin{array}{c|c|c}
    \text{polynomial }A_0&\mathbb E_g(A_0\circ\mathcal T)
                                     &\sigma_{A_0}\\ \hline
      F&-W\beta_N(a)+O(\lambda^2 W)&O(\sqrt W)\\
      P,\ T&O(\lambda W)&O(b\sqrt W)\\
      J_4&O(W)&O(b\sqrt W L).
 \end{array}
\]
Here \(\lambda b=O(1)\), \(\lambda^2\sqrt W=O(1)\), \(\lambda W\le C b\sqrt W\) and \(\lambda L\le C\). The entry for \(F\) uses both the odd mean and the centered bound on \(P_5\). Applying (5) gives
\[
 \begin{aligned}
 \mathbb E_\nu F&=-W\beta_N(a)+O(\lambda^2 W),
                                    &{\rm sd}_\nu F&\le C\sqrt W,\\
 |\mathbb E_\nu P|+|\mathbb E_\nu T|&\le C\lambda W,
                    &{\rm sd}_\nu P+{\rm sd}_\nu T&\le C b\sqrt W,\\
                      \mathbb E_\nu|J_4|&\le C W .                  \tag{13}
 \end{aligned}
\]
The last line uses \(bL\sqrt W\le C W\) and \(\lambda^2 bL=O(1)\). Thus the signed contraction for \(J_4\) in the Gaussian law suffices for an absolute bound on this scalar polynomial in the true law. No absolute sum over all fourth-order walks without contraction is asserted.

### 5. Two integrations by parts

Work in the true law and set \(\mathcal D=x\cdot\nabla_x\). Let
\[
 \begin{aligned}
        X_* &=t(S_a(\lambda x)-S_0)-\tfrac12\mathcal D V(x),\\
        \Delta_*&= V(x)-\tfrac12\langle x,Qx\rangle
                              -\lambda C_3(x)-\lambda^2 R(x)-\lambda^3 T(x).
 \end{aligned}
\]
Using (4) and the true coordinate moments of Section 1, the Taylor estimates on the full domain (the deterministic differentiated row bounds hold along every segment from zero in the convex \(\Omega\)) give
\[
 \begin{aligned}
   \mathbb E_\nu\|\nabla\Delta_*\|_2^2
                                  &\le C\lambda^8 W L^2,
        &\mathbb E_\nu\|\nabla T\|_2^2&\le C W,\\
   \mathbb E_\nu\left|X_*+
            \tfrac12\lambda C_3+\lambda^2 R+\tfrac32\lambda^3 T\right|
                                  &\le C\lambda^4 W.                \tag{14}
 \end{aligned}
\]
For the first line use the local sixth-order action remainder and the log Jacobian derivatives of orders three and four as in YM-R359 (17)–(19), now evaluated directly at a true-law point. Their bounds use only the uniformly bounded coordinate moments and the deterministic kernels on the Taylor segment. For the second line, \(\mathcal D\) multiplies a degree-\(j\) term by \(j\). The action factor is \(1-j/2\) and the log Jacobian factor is \(+j/2\). The first omitted Jacobian term is therefore \(+2\lambda^4 J_4\), bounded by (13). The remainder in the radial derivative uses the order-five row estimate of YM-R359 (18) with all five inputs \(x\), at cost \(C\lambda^5 W b\le C'\lambda^4 W\). Both the scalar and radial action remainders cost \(C\lambda^4 W\) by bounded local sixth derivatives. This proves (14).

Use first the vector field \(x w\) and then \(U(x)w\) in the density \(e^{-V}\). Both integrations can be performed with an additional smooth cutoff of \(\lambda b[x]_5\), equal to one through \(\epsilon/2\) and zero from \(3\epsilon/4\). All quantities involved, including the cutoff derivative, have at most polynomial growth in \(t\) on the domain. Indeed \(W=O(t^2)\), the coordinates have the deterministic bound \(C W^{1/5}/(\lambda b)\), the Fourier sums have bounded depth and inverse frequencies at most \(C b\), and the action, log Jacobian derivatives and the \(O(b)\) handle derivatives have the preceding deterministic bounds. Thus (4) allows removal of this extra cutoff with error \(O(t^{-10})\). We use \(w=1\) or the weight of (2). This gives
\[
 \begin{aligned}
 \mathbb E_\nu\!\left[w(t(S_a-S_0)-q/2)\right]
          &=\mathbb E_\nu[w X_*]+\tfrac12\mathbb E_\nu\mathcal D w+O(t^{-10}),\\
 \mathbb E_\nu[w C_3]
          &=\mathbb E_\nu\langle\nabla w,U\rangle
              -\mathbb E_\nu\!\left[w\left(
                     \lambda A+\lambda^2 P+\lambda^3\langle\nabla T,U\rangle
                                   +\langle\nabla\Delta_*,U\rangle\right)\right]
                       +O(t^{-10}).
 \end{aligned}
\]
The second identity uses \({\rm div}\,U=0,\ \langle Qx,U\rangle=C_3(x)\). By Cauchy, (11) and (14), the last two pairings on its right cost \(O(\lambda^3 W+\lambda^4 W L)\). Substitute in the first identity to get
\[
 \begin{aligned}
 \mathbb E_\nu\!\left[w(t(S_a-S_0)-q/2)\right]
  ={}&-\lambda^2\mathbb E_\nu(w F)
          +\lambda^3\mathbb E_\nu\!\left[w(P/2-3T/2)\right]\\
     &+\tfrac12\mathbb E_\nu\mathcal D w
          -\tfrac{\lambda}2\mathbb E_\nu\langle\nabla w,U\rangle
                                      +O(\lambda^4 W).               \tag{15}
 \end{aligned}
\]
In particular (13) and \(w=1\) prove (1).

### 6. A line estimate for the weight

For a vector \(p\) on ambient links supported on a single straight line in direction \(i\), let \(\Pi\) be the ordinary orthogonal projection onto the slice. Then
\[
                        \|D^{-1/2}\Pi p\|_2^2\le C\|p\|_2^2 .       \tag{16}
\]
Indeed the projection is a contraction at each nonzero frequency. Extend the line by zeros to a full period. At fixed longitudinal frequency, the Fourier amplitude of a single component is the one-dimensional unitary transform times a phase and the reciprocal square root of the transverse volume. Thus it suffices to bound
\[
             \frac{1}{\prod_{j\ne i}N_j}
                 \sum_{k_\perp:\ (k_i,k_\perp)\ne0}
                                 \rho_{(k_i,k_\perp)}^{-2}
\]
uniformly in \(k_i\). The nonzero transverse modes use the inverse-square sum in dimension three. The zero transverse mode costs at most \(C b^2/b^3\). This proves (16), and the triangle inequality handles any fixed number of lines.

For an interval \(I\) of length \(n\) in one of the four handles, let \(H_I\) denote its ordered product of \(e^{\lambda x_e}e^{a_i}\) and \(D_I=\mathcal D H_I\). Treat quaternions as four real coordinates. Their norms satisfy
\[
        \|H_I\|=1,\qquad \|D_I\|\le C\lambda\sum_{e\in I}|x_e|.
\]
The first derivatives in any one ambient coordinate of \(x_e,\ e\in I\), have bounds \(C\lambda\) for \(H_I\) and \(C\lambda(1+\lambda\sum_{f\in I}|x_f|)\) for \(D_I\) by the first and second product rules. The fixed exponents \(a_i\) are held constant. Since \(\lambda n\le 2c_0\) and coordinates have bounded second moments, (3) and (16) yield
\[
                      {\rm sd}_\nu H_I+{\rm sd}_\nu D_I
                                              \le C\lambda\sqrt n . \tag{17}
\]
These vector standard deviations use the norm of the centered vector in second probability norm.

For a single edge, Taylor expansion and \(\mathbb E_\nu x=0\) show
\(\|\mathbb E_\nu H_I-H_I(0)\|+\|\mathbb E_\nu D_I\|\le C\lambda^2\).
For \(I=I_1 I_2\) split into two balanced nonempty intervals. By quaternion norm multiplicativity, Cauchy and (17), the expectation of \(H_{I_1}H_{I_2}\) differs from the ordered product of expectations by at most \(C\lambda^2 n\). The same bound holds with either one factor replaced by \(D_{I_j}\). Since \(\|\mathbb E_\nu H_{I_j}\|\le1\), both the error of \(\mathbb E_\nu H_I\) from \(H_I(0)\) and the norm of \(\mathbb E_\nu D_I\) are bounded by the corresponding two child errors plus \(C\lambda^2 n\). For the latter use \(D_I=D_{I_1}H_{I_2}+H_{I_1}D_{I_2}\). Sum over the levels of the balanced split to get
\[
       \|\mathbb E_\nu H_I-H_I(0)\|+\|\mathbb E_\nu D_I\|
                                              \le C\lambda^2 n\log(2n).
\]
No independence along the line or commutation between factors is assumed.

Apply these estimates to all four periods. Since \(\lambda\sqrt b L\) is bounded in the proposed range, the second norms of \(H_i-H_i(0)\) and \(\mathcal D H_i\) are \(O(\lambda\sqrt b)\). Use a smooth extension of the weight with bounded first two derivatives to a neighborhood of the four closed unit balls, for example by radial projection near each sphere and a cutoff away from it. Taylor expansion of \(\omega\) and the chain rule give
\[
 \begin{aligned}
     |\mathbb E_\nu w-w_0|+|\mathbb E_\nu\mathcal D w|
                  &\le C\lambda^2 b L,
           &{\rm sd}_\nu w&\le C\lambda\sqrt b.
 \end{aligned}                                                       \tag{18}
\]
In the radial derivative, the constant differential of \(\omega\) at the unperturbed holonomies multiplies the means of \(\mathcal D H_i\). The change of that differential is bounded by the product estimate from the two second norms. Also
\[
               |\mathbb E_\nu\langle\nabla w,U\rangle|\le C\lambda b .
\]
Indeed \(\nabla w\) can be evaluated before projection against \(U\). The ambient coefficients are supported on the handles and bounded by \(C\lambda\). By (11) and translation invariance of the unweighted true law, each \(U_e\) has bounded second moment.

Finally the covariance errors from the first line of (15), by (13) and (18), are at most
\[
         C(\lambda^2\sqrt W+\lambda^3 b\sqrt W)\lambda\sqrt b
                                 \le C'(\lambda^4 W+\lambda^2 b)
\]
by \(\lambda b=O(1)\) and the arithmetic-geometric mean inequality. The signed means in that line give \(\lambda^2 W\beta_N(a)\mathbb E_\nu w+O(\lambda^4 W)\). Substitute these bounds in (15) to prove (2). All estimates use the unweighted transverse law throughout.

## Not done / not checked

GAP: The result depends on the uniform relative entropy bound and derivative control for the quadratic transport, and on the zero-frequency cancellation of YM-R358. These paper arguments require independent review. In particular the comparison (5) uses a Hilbert tensor norm on the two inputs of the second derivative. A bound only on decomposable pairs does not supply that step.

GAP: The constant tuple and the period lengths were fixed when inserting the action. No integration in \(a\), replacement of \(\beta_N(a)\) by a common coefficient, or control of configurations outside the chart is included. The width range remains microscopic relative to the proposed physical scales. No physical mass gap is inferred.

## Resume here

Audit the weighted chain rule in (5), the sole surviving mean-Hessian trace at zero in (6), the odd polynomial in (12), and the line restriction (16). For angular integration first center the action by the extensive term inside each weighted transverse expectation, then estimate the residual constant-field action with its own angular measure.
