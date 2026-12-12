# YM-R333 | The first bulk correction in the signed Wilson insertion

## Result

Take the ordinary periodic fundamental \(SU(2)\) Wilson law with probability Haar and price \(1-\operatorname{Re}U_p\) per elementary face, using unit quaternions. Write \(S\) for the sum of prices. At a common bare parameter \(t\) use either box
\[
 B=(b,2b,2b,2b),\qquad C=(2b,2b,2b,2b),\qquad N\in\{B,C\}.
\]
For sufficiently large \(t\) and a sufficiently small **fixed absolute** \(c_0>0\), the proposed range of integers is
\[
   L=\log t,\qquad \sqrt L\le b\le c_0\,t^{1/3}/L .                 \tag{1}
\]
In particular it includes \(b=\lfloor t^\alpha\rfloor\) eventually for each fixed \(0<\alpha<1/3\). Put \(W=\prod_i N_i,\ q=9(W-1)\), and define
\[
 \begin{aligned}
 I_N&=\int e^{-tS}\,dU,\qquad j(t)=\int e^{-t(1-\operatorname{Re}u)}\,du,
                  \qquad Z_N=I_N/j(t)^{3W},\\
 B_*(t)&=3\log\!\left(\frac{c_H(2\pi/t)^{3/2}}{j(t)}\right)
                       +\frac{\beta}{t},\qquad c_H=(2\pi^2)^{-1},\\
 E_N&=\frac{W}{bt}+\frac{Wb^2 L^2}{t^2}+t^{-10},\qquad
                    \eta_N=E_N+\frac{t^{-1/4}}L .
 \end{aligned}
\]
Here \(\beta\) is the common real coefficient of YM-R327 (19)–(25), \(D_N\) is the ordinary scalar Laplacian determinant with the constant omitted and \(\gamma_N\) is the same bounded angular constant as in YM-R162 Section 6. Uniformly in (1) we obtain
\[
 \boxed{\begin{aligned}
 Z_N(t)&=e^{WB_*(t)}\frac{W^{3/2}t^{3/2}}{2^{9/2}\sqrt\pi\,D_N^3}
                    \big(L+\gamma_N+O(L\eta_N)\big),\\
 t\mathbb E_N S&=\frac q2+3+\frac{\beta W}{t}
                         -\frac1{L+\gamma_N}+O(\eta_N).
 \end{aligned}}                                                       \tag{2}
\]
In the second line use the expectation in the original Wilson probability. The extensive correction can grow even as \(\eta_N\) vanishes.

For the cost \(K_b=2\log Z_B-\log Z_C\), with \(\Phi_b(2b)\) as in YM-R162 Section 7, this gives
\[
 \begin{aligned}
 K_b(t)&=\tfrac32 L+\log(2^{9/2}/\sqrt\pi)-3\log\Phi_b(2b)
             +2\log(L+\gamma_B)-\log(L+\gamma_C)+O(\eta_C),\\
 tK'_b(t)&=\tfrac32+\frac2{L+\gamma_B}-\frac1{L+\gamma_C}+O(\eta_C)\\
          &=\tfrac32+\frac1L+\frac{\gamma_C-2\gamma_B}{L^2}
                                                        +O(L^{-3}).
 \end{aligned}                                                        \tag{3}
\]
Differentiation is at **fixed periods**. The second line follows by inserting the action directly. We take no derivative of an asymptotic error or of a choice of integer \(b\).

Set \(b_0=\lfloor c_0 t^{1/3}/L\rfloor\). For all integers \(h,n\ge b_0\), the cost \(K(h,n,t)\) compares two time-\(h\) rings to a time-\(2h\) ring, all on spatial side \(2n\). We obtain
\[
            0\le\frac{K(h,n,t)}{(2n)^3}\le C\,\frac{L^4}{t}.       \tag{4}
\]
This last conclusion concerns a spatial density at unchanged coupling. The reference cost in (3) grows logarithmically.

## Labels

**conjectured**. Paper argument conditional on the deterministic parts of YM-R325, the determinant comparison of YM-R326, the transverse expansion of YM-R327, the straight-rectangle estimate of YM-R330 and the twisted determinant and angular integral of YM-R162. Section 1 checks how the parameter range enters these inputs. The handle weights and radial integration follow the setup of YM-R320 and YM-R321. The last step uses YM-R165 (1). No simulation, formal replay or continuum claim.

## Evidence

### 1. Uniform range and one sector of the chart

Use the periodic transverse chart
\[
 U_{x,i}=g_x e^{v_{x,i}} e^{a_i} g_{x+i}^{-1},\qquad g_0=1,\qquad
 \mathscr V=\{v:\ D_1^*v=0,\ \sum_x v_{x,i}=0\},
 \qquad (D_1\xi)_{x,i}=\xi_x-\xi_{x+i}.
\]
All constant and link coordinates in the exponent are imaginary quaternions. Work on
\[
 \mathcal A=\{a:\ \max_i N_i |a_i|<0.55\pi,\quad
                      b\,{\rm dist}(a,\mathcal C)<\kappa\},\qquad
 \mathcal B=\{v\in\mathscr V:\ b\|v\|_\infty<\epsilon\},
\]
where \(\mathcal C\) consists of collinear tuples, the norm is the largest link length and \(\kappa,\epsilon\) are the small fixed constants of YM-R325 and YM-R326. Use counting metrics and \(\sqrt W\,|da|\) on the constants. Write \(S_a(v)\) for the action, \(S_0=S_a(0)\), \(Q=S_a''(0)\) on \(\mathscr V\), \(D\) for the ordinary scalar Laplacian on that slice acting componentwise and \(J(a,v)\) for the absolute Jacobian.

For the four straight handles \(H_i\) at zero take the same smooth class function as in YM-R162 Section 1, with \(0\le\chi\le1\), \(\chi(h)+\chi(-h)=1\) and support in the angle cap \(0.53\pi\). Put \(w(U)=\prod_i\chi(H_i)\). Sign changes of all wrapping links in any selected directions preserve every price and Haar. Averaging over the sixteen choices gives
\[
             \int f(S)e^{-tS}\,dU=16\int w(U)f(S)e^{-tS}\,dU         \tag{5}
\]
for any integrable test of the total action. On the chart write \(w_a(v)\) for this weight, independent of the frame.

The following are the uniformity checks for the use of YM-R325.

* Replace the entire probabilistic induction in its Section 1 by YM-R330 (3). For the \(O(W b)\) straight rectangles of width one and length at most \(2b\), cut any run longer than its period into at most two runs. Their conjugated boundaries multiply to the original holonomy, so the chords add as an upper bound. All starts, axes, lengths and signs are on a deterministic list of size \(O(W b)\). It is polynomial in \(t\) on (1). Thus with failure at most \(t^{-100}\), all the chords are at most \(\delta=C_1\sqrt{bL/t}\). Here \(C_1\) can be fixed before \(c_0\le1\). This uses a single event in each original Wilson law. In particular the powers and the finite list of intermediate exponents in the former induction are unnecessary.
* The two bounds used in Sections 2 and 3 of YM-R325 are
\[
               b\delta\le C_1 c_0^{3/2}/L,\qquad
       b\delta\log(2b)\le C_2 c_0^{3/2}.
\]
The first tends to zero. The second only needs a sufficiently small constant. With \(w>0\) choose **no** wrapping sign change in the construction. All starting angles are at most \(0.53\pi\), with a positive lower bound on sinc and a fixed buffer inside \(0.55\pi\). Exchanging two runs costs \(O(b\delta)\), and the discrepancies in the periodic average cost \(O(b\delta)\), giving a frame with \(O(\delta)\) link errors as in (8)–(9) there. For \(a_i^0=N_i^{-1}\log H_i\) we have \(b\,{\rm dist}(a^0,\mathcal C)\le C\sqrt{b\delta}\) by the same cross-product estimate. Continuation by (10)–(12) there costs \(O(b\delta)\) in the scaled angles and \(O(b\delta\log(2b))\) in \(b\|v\|_\infty\). The absorption of \(C\log(2b)/b\) in that argument is uniform since \(b\ge\sqrt L\to\infty\). Choose \(c_0\) so the last coordinate cost is strictly below both \(\epsilon/2\) and \(1/400\). The flow stays inside its domain and ends in the required chart after pinning. No higher power of \(\log b\) in the earlier probability statement is used.
* Injectivity on the whole chart in YM-R325 Section 4 and estimates (2)–(4) there depend only on the fixed small constants and sufficiently large \(b\). Their proofs use the deterministic Fourier, summation by parts and Jacobian estimates on that domain. They require neither a small unscaled norm \(\|v\|_2\) nor any strict power of \(t\).

Thus (5) with chart integration in place of the right-hand integral has absolute error at most \(16 t^{-100}I_N\sup|f|\). This will suffice even for a signed insertion of size \(O(tW)\). There is no need to separate different translates of the chart.

For clarity, the estimates of YM-R327 used below extend to (1) by the following checks. They refer to its **transverse** computation, prior to its factor comparison for the whole integral. Put \(\lambda=t^{-1/2}\).

1. We have \(L\le b^2,\ \log(2b)\le C L,\ W\le t^2,\ \lambda b\sqrt L=o(1)\) uniformly. The full scaled Hessian absorbs \(C b^2/t\). For each fixed \(A\) the cutoff radius \(M=A\sqrt L\) satisfies \(\lambda b M=o(1)\). This ensures containment, convexity for the interpolations and absorption of the three perturbations in YM-R327 (4). Also \(M^6\le C_A b^2 L^2\). The union bound following (7) there needs only \(W\le t^2\) and uniform curvature. Choose \(A\) once for the indicated tail and then increase the threshold on \(t\).
2. In its Section 3, the trace losses are bounded by \(C L\). The term \(W b^2 L^4\) from the local third derivative in the estimate for \(B_5\) is at most \(W b^4 L^3\) by \(L\le b^2\). Its Section 4 absorbs \(\lambda b\sqrt L\) and \(\lambda^2 b^2 L\) in the variance and covariance estimates. The cutoff errors use the polynomial bounds \(W,\|x\|_2,\|Q^{-1}\|\le t^2\) on the restricted box, valid here with \(x=\sqrt t\,v\). The full Gaussian comparison uses the same polynomial moments.
3. The comparison of the Gaussian coefficients in its Sections 5 and 6 is entirely at fixed \(b\), with grid error \(C/b\) independent of \(t\). Conversion from log to relative error uses
\[
      W/(bt)\le16c_0^3 L^{-3},\qquad
                     W b^2 L^2/t^2\le16c_0^6 L^{-4} .
\]
These bounds give \(E_N=O(L^{-3})\) throughout (1). The angular condition of YM-R326 is met since \(\log^2(2b)=o(t)\). The proof below replaces the final unweighted factor comparison in YM-R327 by (5).

In particular the conclusion we use from YM-R327 (3) is
\[
 \begin{aligned}
 \mathcal R(v)&=\log J(a,v)-\log J(a,0),\qquad
            G_N=(2\pi/t)^{q/2}(\det Q)^{-1/2},\\
 Y_N&=\int_{\mathcal B} e^{-t(S_a(v)-S_0)+\mathcal R(v)}\,dv
                     =G_N e^{\beta W/t}\big(1+O(E_N)\big).           \tag{6}
 \end{aligned}
\]
All estimates at fixed \(a\in\mathcal A\) are uniform. No probability over a continuum of backgrounds is taken.

### 2. Center the insertion before taking errors

Fix \(a\in\mathcal A\) and write \(\nu\) for the probability normalized by \(Y_N\), **before** inserting \(w_a\). In the scaled variable \(x=\sqrt t\,v\) its potential is
\[
              V(x)=t(S_a(\lambda x)-S_0)-\mathcal R(\lambda x).
\]
Use the same symbol for expectation in either coordinate. Write \(\mathcal D=v\cdot\nabla_v=x\cdot\nabla_x\) for the radial derivative on \(\mathscr V\). Define
\[
 X_*(x)=t\left(S_a(v)-S_0-\tfrac12\mathcal D S_a(v)\right)
                                     +\tfrac12\mathcal D\mathcal R(v).
\]
The log Jacobian enters with a plus sign in this observable. For \(w=w_a(v)\) we have
\[
 \mathbb E_\nu\!\left[w\big(t(S_a-S_0)-q/2\big)\right]
       =\mathbb E_\nu[w X_*]+\tfrac12\mathbb E_\nu\mathcal D w
                                                     +O(t^{-20}).   \tag{7}
\]
Indeed the curvature estimate of YM-R325, the linear tilt argument of YM-R327 (5)–(7) and the choice of \(M\) give
\[
 \Pr_\nu(\|x\|_\infty>M/2)\le t^{-300},\qquad
                          \sup_e\mathbb E_\nu|x_e|^4\le C .
\]
Use a smooth cutoff \(\psi\) equal to one below \(M/2\) and zero above \(3M/4\) in maximum link norm, obtained by a product of functions of \(|x_e|^2/M^2\) as in YM-R327 (16). Integrate the divergence of \(x\psi w e^{-V}\) on the linear space. One obtains
\[
       \mathbb E_\nu[\psi w(\mathcal D V-q)]
                                 =\mathbb E_\nu[\mathcal D(\psi w)] .
\]
The product rule gives \(|\mathcal D\psi|\le C W\). On the full chart \(S_a\le12W\) and \(|\mathcal D S_a|\le C W\) by bounded local derivatives. Also \(|\mathcal D\mathcal R|\le C\|v\|_2^2\) by YM-R325 (2) and the zero first derivative at zero. Differentiating the handle products gives \(|\mathcal D w|\le C b\|v\|_\infty\). These polynomial bounds allow removal of \(\psi\) at the stated error. Rearrangement gives (7) without any assertion of vanishing boundary flux on the chart.

The required transverse estimate is
\[
             \mathbb E_\nu X_*=\beta W/t+O(E_N),\qquad
    \sqrt{{\rm Var}_\nu X_*}\le C\big(\lambda\sqrt{W L}+E_N\big).   \tag{8}
\]
A direct signed differentiation estimate is useful here. For example, if two tilted log integrals at steps \(\pm h\) have known errors of size \(E_N\) and the quadratic term costs \(O((W/t) h^2)\), a convex difference bound could charge \(E_N/h+(W/t)h\). Its optimized upper estimate need not tend to zero, since \((W/t)E_N\ge W^2/(bt^2)\) can grow on (1). This observation concerns the resolution of that estimate alone. We prove (8) at the actual Wilson parameter.

### 3. Compare the mean with the polynomial interpolation

Let \(S_j\) and \(J_j\) denote the homogeneous Taylor polynomials of degree \(j\) at zero of \(S_a\) and \(\mathcal R\), with factorials included. The linear terms vanish since both scalar functionals are translation invariant on the mean-zero slice. Put
\[
 \begin{aligned}
 C_3&=S_3,\qquad R=S_4-J_2,\qquad T=S_5-J_3,\qquad
   \Phi=\lambda C_3+\lambda^2 R+\lambda^3 T,\\
 U_s(x)&=\tfrac12\langle x,Qx\rangle+s\Phi(x),\qquad
 \mathcal H=\{x\in\mathscr V:\ \|x\|_\infty<M\},\\
 X(x)&=-\tfrac12\lambda C_3(x)-\lambda^2 R(x)-\tfrac32\lambda^3 T(x),
                       \qquad \Delta=V-U_1 .
 \end{aligned}
\]
On \(\mathcal H\) the Taylor estimates are
\[
 \begin{aligned}
 \|\nabla_x\Delta\|_2
    &\le C\lambda^4(M^4+b^2 M^2)\|x\|_2
                 \le C\lambda^4 b^2 L\|x\|_2,\\
 |X_*-X|&\le C\lambda^4 W b^2 L^2 .                                \tag{9}
 \end{aligned}
\]
For the action gradient use bounded sixth derivatives of the face terms. The remainder tested against a unit vector \(p\) costs \(C\lambda^4 M^4\|x\|_2\), since \(t\lambda^6=\lambda^4\) and four entries are bounded in maximum norm while \(p\) and one \(x\) are summed by Cauchy and bounded incidence. For the log Jacobian use its fourth derivative at points of the segment, with \(p,x,x,x\) in YM-R325 (4), at cost \(C\lambda^4 b^2 M^2\|x\|_2\). This proves the first bound. For the second, \(\mathcal D\) multiplies each homogeneous term by its degree. On \(S_j\) the combination in \(X_*\) has factor \(1-j/2\), and on \(J_j\) it has factor \(j/2\). Thus the quadratic action cancels and the \(J_2,J_3\) terms have the signs in \(X\). The two radial derivative remainders are bounded by the first estimate times \(\|x\|_2\), applied separately. The action value remainder has the same bound by integration from zero. Use \(\|x\|_2^2\le4W M^2\).

For \(0\le r\le1\) take the probability with potential \(U_1+r\Delta\) on \(\mathcal H\), writing expectation as \(\mathbb E^{[r]}\). These potentials all have Hessian at least \(cD\) by convex combination, and are translation invariant. Thus the same linear tilt estimates apply, including zero mean before tilting and \(\mathbb E^{[r]}\|x\|_2^2\le C W\). The variance inequality of YM-R327 (5) and (9) give
\[
 {\rm Var}^{[r]}\Delta\le C\lambda^8 b^6 L^2 W,\qquad
                  {\rm Var}^{[r]} X\le C\lambda^2 W L.             \tag{10}
\]
For the first use \(\|D^{-1/2}\|\le Cb\). For the second, the bounds on \(C_3,R,T\) in YM-R327 (8) use only the variance inequality, translation symmetry, the linear second moments and the deterministic Taylor bounds on \(\mathcal H\). In detail the gradient of \(C_3\) has zero mean by translation. Applying the variance inequality to the entries of \(D^{-1/2}\nabla C_3\) and using \(\mathbb E^{[r]}(C_3''(x))^2\preceq C I\) from bounded incidence gives
\[
  \mathbb E^{[r]}\|D^{-1/2}\nabla C_3\|_2^2\le C\,{\rm Tr}\,D^{-2}
                                                         \le C W L .
\]
Here use \(2r_i r_j\le r_i^2+r_j^2\) in an eigenbasis of \(D^{-1}\) with eigenvalues \(r_i\). For \(R,T\), integrate their respective Hessian norm bounds \(C M^2,C b M^3\) from zero and use \(\|D^{-1/2}\|\le C b\). The expected squared dual gradient norms are at most \(C W b^2 L^2,C W b^4 L^3\), respectively. Apply the variance inequality to the three terms of \(X\) with their displayed coefficients. Since \(\lambda b\sqrt L=o(1)\), this proves (10).

The derivative of \(\mathbb E^{[r]}X\) is \(-{\rm Cov}^{[r]}(X,\Delta)\) on this fixed bounded domain. Thus the discrepancy between its endpoint means is at most
\[
         C\lambda^5 b^3 W L^{3/2}\le C\lambda^4 W b^2 L^2.          \tag{11}
\]
This controls a signed mean even when the observable has a growing standard deviation. Merely bounding the density ratio by the uniform log error in YM-R327 (4) would require an additional estimate on the centered observable.

Write \(\mathbb E_s\) for the law of \(U_s\) on \(\mathcal H\). Equations (9)–(11) and the true-law tail bound in Section 2 imply
\[
 \mathbb E_\nu X_*=\mathbb E_1 X+O(E_N),\qquad
   \sqrt{{\rm Var}_\nu X_*}\le C(\lambda\sqrt{W L}+E_N).
\]
In the variance estimate use (10) at \(r=1\) on the restricted law and the uniform discrepancy (9). For the extension to the full chart use \(|X_*|\le C tW\) there and probability at most \(t^{-300}\) on the omitted set. This argument bounds the centered second moment by testing at the restricted mean.

### 4. Evaluate the signed term at the final parameter

Set \(G=Q^{-1}\) on the slice and write
\[
 u=G\nabla C_3,\qquad A_4=\langle\nabla C_3,u\rangle,\qquad
   P_*=\langle\nabla R,u\rangle,\qquad N_*=\langle\nabla T,u\rangle .
\]
Then \({\rm div}\,u={\rm Tr}(G C_3''(x))=0\) since this is a translation-invariant linear functional on the mean-zero arrays. Also \(\langle Qx,u\rangle=3C_3(x)\). Integrating the divergence of \(u\) with potential \(U_1\) and the same cutoff as in YM-R327 (16) gives
\[
       3\mathbb E_1 C_3
          =-\mathbb E_1(\lambda A_4+\lambda^2 P_*+\lambda^3 N_*)
                                                          +O(t^{-20}).
\]
Consequently
\[
 \begin{aligned}
 \mathbb E_1 X
   &=\lambda^2\mathbb E_1(A_4/6-R)
             +\lambda^3\mathbb E_1(P_*/6-3T/2)
             +\lambda^4\mathbb E_1 N_*/6+O(t^{-20})\\
   &=\lambda^2\mathbb E_g(A_4/6-R)+O(\lambda^4 W b^2 L^2+t^{-10})\\
   &=\beta W/t+O(E_N).                                             \tag{12}
 \end{aligned}
\]
Here \(g\) is the unrestricted centered Gaussian of precision \(Q\). For the second line the required inputs at \(s=1\) from YM-R327 (8), (14), (18) are
\[
 \begin{gathered}
   \mathbb E_1 |N_*|\le C W b^2 L^2,\qquad
               |\mathbb E_1P_*|+|\mathbb E_1T|\le C\lambda W b^2 L^2,\\
  |\mathbb E_1 f-\mathbb E_g f|\le C(\lambda^2 W b^2 L^2+t^{-10})
                              \qquad(f=A_4,R).
 \end{gathered}
\]
The estimate for the odd means is obtained by interpolation from the symmetric Gaussian. They need not vanish at \(s=1\). The last line of (12) uses the coefficient comparison in YM-R327 (19)–(20). The factor \(1/6\) here comes from the factor \(1/2\) of the radial cubic times \(1/3\) in its integration by parts. It matches the coefficient computed by integrating in \(s\) for the log volume. This proves (8).

### 5. Weighting by the four based handles

At each \(a\) set \(w_0=w_a(0)\), \(\ell_a(v)=w_a'(0)[v]\) and let \(\mathcal P\) be the list of links along the four based paths. Differentiating the unit-quaternion products twice as in YM-R320 Section 3 gives
\[
 |w_a(v)-w_0-\ell_a(v)|+|\mathcal D w_a(v)-\ell_a(v)|
                  \le C\left(\sum_{e\in\mathcal P}|v_e|\right)^2.
\]
Indeed the second derivative of \(s\mapsto w_a(sv)\) on \(0\le s\le1\) has this bound, and its first derivative at one is \(\mathcal D w_a(v)\). The second norm of the right-hand side is \(O(b^2/t)\) by the fourth moments in Section 2 and the triangle inequality over \(O(b)\) links.

The handle cutoff need not be translation invariant. However \(X_*\) and the unweighted \(\nu\) are translation invariant at fixed \(a\). Both \(\mathbb E_\nu v\) and \(\mathbb E_\nu[v X_*]\) are therefore invariant arrays in the mean-zero slice and vanish. This kills the linear term **also in the covariance**. Hence
\[
 \begin{aligned}
 \mathbb E_\nu w_a &=w_0+O(b^2/t),\qquad
                       \mathbb E_\nu\mathcal D w_a=O(b^2/t),\\
 |{\rm Cov}_\nu(w_a,X_*)|
                 &\le C(b^2/t)(\lambda\sqrt{W L}+E_N)
                                                        \le C E_N .
 \end{aligned}
\]
For the last bound divide the first product by \(W/(bt)\), obtaining at most \(C b\sqrt{L/t}\), and use \(b^2/t\le C\). Also \(b^2/t\le W/(bt)\). Applying (7)–(8) yields the additive estimate
\[
    \boxed{\displaystyle
       \mathbb E_\nu\!\left[
          w_a\left(t(S_a-S_0)-q/2-\beta W/t\right)\right]=O(E_N).}    \tag{13}
\]
In forming this expression subtract \((\beta W/t)\mathbb E_\nu w_a\) with the **actual** expectation. The estimates do not divide by \(w_0\) or a mean cutoff and include \(w_0=0\).

### 6. The determinant and the centered angular integral

Use the angular variables and determinants
\[
 \begin{aligned}
 y_i&=W^{1/4}\operatorname{Im} e^{a_i},\qquad
 f(y)=\sum_{i<j}|y_i\times y_j|^2,\qquad S_0=2f(y),\\
 L_a&=W^{3/2}D_N^3 J(a,0)/\sqrt{\det Q},\\
 L_{*,a}&=\left(\prod_i{\rm sinc}^2 |a_i|\right)
                    (D_N(\theta)/D_N)^{-2},\qquad \theta_i=2N_i|a_i|.
 \end{aligned}
\]
The scalar twisted product \(D_N(\theta)\) uses the shifts \(\theta_i/N_i\) in the lattice momenta and omits the ordinary zero index. The determinant ratio occurs once in \(L_{*,a}\).

On the full angle caps \(c\le L_{*,a}\le C\) by YM-R162 (7). Let \(\tilde a\) be the orthogonal projection onto a best common line, \(d=|a-\tilde a|\). On \(\mathcal A\), YM-R326 (2) gives
\[
 |\log L_a-\log L_{*,a}|\le C b^2\log(2b)d^2
                             \le C'\log(2b)\sqrt{S_0}.               \tag{14}
\]
Indeed the collinear formula is \(L_{\tilde a}=L_{*,\tilde a}\). Changing \(\tilde a\) to \(a\) in the explicit comparison function costs \(O(b^2d^2)\) in log by YM-R162 (7) as in YM-R320 (9). One integrates the bound \(C|\theta_i|\) on each partial derivative of the log scalar determinant ratio, and uses \(\sum_i(|a_i|^2-|\tilde a_i|^2)=d^2\). The sinc terms cost \(O(d^2)\). The bound \(b^2d^2\le C\sqrt{S_0}\) uses only the angle caps, so outside \(\mathcal A\) within those caps one has \(S_0\ge c\kappa^4\).

Set \(z=tS_0\). By (14) and absorption of \(C\log(2b)\sqrt{z/t}\) into \(z/4+C'\log^2(2b)/t\),
\[
 \begin{aligned}
 (1+z)e^{-z} L_a&\le C e^{-z/2},\\
 (1+z)e^{-z}|L_a-L_{*,a}|
              &\le C t^{-1/2}\log(2b)\,e^{-z/2}.
 \end{aligned}
\]
For the second use \(|e^s-1|\le |s|e^{|s|}\) and absorb the remaining polynomial in \(\sqrt z\). In \(dy\) the integral of \(e^{-z/2}\) over any fixed containing ball is \(O(t^{-3}L)\) by YM-R162 Section 6. Thus the integrated determinant replacement costs \(O(t^{-3}t^{-1/4})\), using \(t^{-1/2}L\log(2b)=O(t^{-1/4})\). The comparison integral extends outside \(\mathcal A\) to the full caps at exponentially small cost. The Jacobian of \(y\) satisfies
\[
     W^3\prod_i{\rm sinc}^2 |a_i|\,da
                 =\prod_i(1-|y_i|^2/\sqrt W)^{-1/2}\,dy ,
\]
with \(W^3 da/dy\) bounded on the caps.

Set
\[
 P_N=16 c_H^{3W+1}W^{3/2}(2\pi/t)^{q/2}D_N^{-3} e^{\beta W/t},
           \qquad F_N=tS-q/2-3-\beta W/t .
\]
The gauge and link metric conversion contributes \(c_H^{3W+1}\), the scaled constants contribute \(W^6\), the determinant contributes \(W^{-3/2}D_N^{-3}\) and the angular variables another \(W^{-3}\). On the chart use (6) and (13), splitting \(F_N\) into the centered transverse insertion and \(z-3\). After division by \(P_N\) the respective factors multiplying \(W^3 e^{-z} L_a\,da\) are respectively
\[
               w_0+O(E_N),\qquad
                    (z-3)w_0+O((1+z)E_N).
\]
Crucially the factor \(1+O(E_N)\) in (6) multiplies a centered quantity of size \(O(1+z)\) here. From (5) the remaining error in either integral before division is at most \(C t^{-100}(1+tW)I_N\). For the first integral absorb its relative error, which gives \(I_N/P_N=O(t^{-3}L)\) by the preceding angular estimates. Use this bound on the error of the signed integral.

The resulting amplitude on the caps is
\[
 A_N(y)=(D_N(\theta)/D_N)^{-2}\,w_0
                        \prod_i(1-|y_i|^2/\sqrt W)^{-1/2},
\]
extended by zero. Since \(w_0=\prod_i\chi(e^{N_i a_i})\), this is exactly YM-R162 (13). Its support lies in a fixed ball, it equals one at zero and it has uniformly bounded Lipschitz norm by the angle buffer and the twist derivative bound. Thus
\[
 \begin{aligned}
 \frac{I_N}{P_N}
   &=\int e^{-2tf(y)} A_N(y)\,dy+O(t^{-3}L\eta_N),\\
 \frac{I_N}{P_N}\mathbb E_N F_N
   &=\int (2tf(y)-3)e^{-2tf(y)} A_N(y)\,dy+O(t^{-3}L\eta_N).
 \end{aligned}                                                       \tag{15}
\]
The angular calculation in YM-R162 Section 6 uses fixed dimension and these uniform amplitude bounds. It is independent of the earlier chart-size restriction in that note. With \(x_0=(2t)^{-1/2}\), the two leading integrals in (15) are
\[
       \pi^6 x_0^6\big(L+\gamma_N+O(t^{-1/4})\big),\qquad
                     \pi^6 x_0^6\big(-1+O(t^{-1/4})\big).
\]
In particular the second has a negative constant. The unit-ball amplitude yields the radial endpoint \(-\tfrac14\int_{S^{11}}e^{-2t f(\Omega)}\,d\Omega\), and the remaining Lipschitz correction has zero leading normal integral. Their ratio with the errors of (15) gives the second line of (2). For the first divide by the exact \(j(t)^{3W}\) and use
\[
      16 c_H(t/(2\pi))^{9/2}\pi^6 (2t)^{-3}
                          =t^{3/2}/(2^{9/2}\sqrt\pi).
\]
This keeps all powers with a volume multiplier inside the common \(B_*(t)\).

### 7. Subtraction at the same coupling

The determinant ratio from YM-R162 Section 7 is
\[
   D_C/D_B^2=4/(b^2\Phi_b(2b)),\qquad
     \Phi_b(2b)=\prod_{k\ne0}\tanh^2(b\omega_k/2),\qquad
       \cosh\omega_k=1+2\sum_{i=1}^3\sin^2(\pi k_i/(2b)).
\]
The product is over nonzero spatial momenta on the torus of side \(2b\) and is bounded below by a positive constant. Since \(W_C=2W_B=16 b^4\), the bulk term in the first line of (2) cancels. The power \(W_B^3/W_C^{3/2}=8 b^6\) combines with the cube of the determinant ratio to give \(2^9\Phi_b(2b)^{-3}\). Taking logs gives the first line of (3).

Differentiating the exact finite integrals at fixed \(b\) gives \(tK_b'=t\mathbb E_C S-2t\mathbb E_B S\). The kinetic normalizers have canceled identically. The \(\beta W/t\) terms in the signed estimate cancel as well, and \((q_C-2q_B)/2-3=3/2\). This proves the remaining lines of (3) using bounded \(\gamma_N\) and \(\eta_N=O(L^{-3})\).

Finally \(K_{b_0}=O(L)\). YM-R165 (1) gives
\[
        0\le K(h,n,t)\le (2n/b_0-1)^3 K_{b_0}
                                      \qquad(h,n\ge b_0).
\]
After division by \((2n)^3\) use \(b_0^3\ge c t/L^3\) for a fixed \(c>0\) and sufficiently large \(t\). This proves (4). There is no passage of derivative inequalities through the spatial comparison.

## Not done / not checked

GAP: The cited analytic inputs and their use at the uniform endpoint need independent review. The endpoint retains a logarithmic loss in the side length and uses a small absolute multiplier. For \(t\asymp\log M,\ h=n=L_0 M\) with any fixed positive \(L_0\), the total upper bound from (4) still grows like a constant times \(M^3(\log\log M)^4/\log M\). Neither (3) nor (4) establishes a physical seed, a continuum limit or a mass gap.

## Resume here

Check the replacement of the strip event and the absolute constants for continuation in Section 1. In (7)–(13) check the sign of the radial Jacobian, the derivative bound for the remainder, the factor \(1/6\) and the use of translation before the handle weighting. In (15) check both the angular normalization and the signed error after centering.
