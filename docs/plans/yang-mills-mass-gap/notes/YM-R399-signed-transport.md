# YM-R399 | Signed action insertion after the two transports

## Result

Use the periodic four-dimensional fundamental \(SU(2)\) Wilson action \(S=\sum_p(1-\operatorname{Re}U_p)\), with normalized Haar measure. In the chart \(U_{z,i}=g_z e^{v_{z,i}}e^{a_i}g_{z+i}^{-1}\), \(g_0=1\), fix \(a\) with
\[
     \max_i N_i |a_i|<0.55\pi,\qquad b\,{\rm dist}(a,\mathcal C)<\kappa ,
\]
where \(\mathcal C\) is the set of collinear tuples and \(\kappa\) is as in YM-R373. Use integer periods \(b\le N_i\le2b\) and put
\[
 W=\prod_i N_i,\quad q=9(W-1),\quad
 \lambda=t^{-1/2},\quad L=\log t,\quad r=\lambda^{1/4},\qquad
                 \sqrt t\le b\le t^{5/8}/L^6 .                      \tag{1}
\]
Use counting norms on the ordinary transverse slice \(\mathscr V\) of mean-zero imaginary quaternion link arrays with \(d^*v=0\), \(d f(z,i)= f(z)-f(z+i)\). Its dimension is \(q\). The scalar positive Laplacian \(D\) has symbol \(\rho_p^2=\sum_i|1-e^{\mathrm i p_i}|^2\). Split into low and high subspaces at \(\max_i|1-e^{\mathrm i p_i}|<r\) and \(\ge r\), always omitting zero. At \(x=v/\lambda\) let \(\nu_0\) be the probability with density proportional to \(e^{-V_\lambda(x)}\) in the product domain
\[
 \begin{aligned}
 V_\lambda(x)&=\lambda^{-2}\left(S_a(\lambda x)-S_a(0)\right)-j_a(\lambda x),
 &j_a(v)&=\log(J(a,v)/J(a,0)),\\
        \|\lambda x_L\|_\infty&<\epsilon_*/b,
 & \|\lambda x_H\|_\infty&<d_*r^2 .
 \end{aligned}
\]
Here \(S_a\) is the Wilson action in the displayed frame, \(J\) the absolute full chart Jacobian and \(\epsilon_*,d_*\) the constants of YM-R373.

Let \(h(x)=\omega(H_1,\ldots,H_4)\), where \(H_i\) is the ordered product of \(e^{\lambda x_{z,i}}e^{a_i}\) along the based straight period in direction \(i\), and \(\omega\) is a fixed smooth real function on four copies of \(SU(2)\) with \(0\le\omega\le1\). This includes \(h=1\). Write \(h_0=h(0)\). Use \(\lesssim_*\) for a multiplicative \(C L^C\), with uniform constants that can depend on the weight and any fixed moment orders. Powers of \(L\) can change between occurrences.

With the actual finite-period coefficients of YM-R390, our proposed estimate is
\[
 \boxed{\displaystyle
 \left|\mathbb E_{\nu_0}\!\left[
 h\left(t(S_a(\lambda x)-S_a(0))-\frac q2
                 -\lambda^2W\beta_N(a)-2\lambda^4W\delta_N(a)\right)\right]\right|
                                                \lesssim_* \lambda^{1/8}.}       \tag{2}
\]
Also \(\|h-h_0\|_{L^2(\nu_0)}\lesssim_* \lambda^{1/4}\). The extensive centering in (2) is inside the weighted expectation. There is no division by the mean weight. In particular all error bounds are absolute.

## Labels

**conjectured**. Paper argument conditional on the local chart estimates in YM-R373 and the Gaussian, shell and relative entropy estimates in YM-R390, with the cancellation input of YM-R358. The result concerns a fixed angular tuple and a finite chart. No measurement, formal verification or independent review is included.

## Evidence

### 1. Coefficients, notation and inputs

Write \(S_j,J_j\) for homogeneous Taylor terms of \(S_a,j_a\) at zero on the slice, with factorials. The linear terms vanish by translation symmetry. Define
\[
 \begin{gathered}
 Q=S_a''(0)|_{\mathscr V},\qquad G=Q^{-1},\qquad g=N(0,G),\qquad B=GD,\\
 C_3=S_3,\qquad H=C_3'',\qquad R=S_4-J_2,\qquad T=S_5-J_3,\\
 U(w)=B\int_0^\infty e^{-sD}\nabla C_3(e^{-sD}w)\,ds,\qquad Y=U',\\
 \Theta=R-\langle\nabla C_3,U\rangle+\tfrac12\langle U,QU\rangle
                                        +\tfrac12{\rm Tr}(Y^2),\qquad
 M=\mathbb E_g\Theta'',\\
 P_5=T-\langle\nabla R,U\rangle+\tfrac12 H[U,U]+\tfrac13{\rm Tr}(Y^3),\\
 P_6=S_6-J_4-\langle\nabla T,U\rangle+\tfrac12R''[U,U]-C_3(U)
                                                    +\tfrac14{\rm Tr}(Y^4),\\
         W\beta_N(a)=-\mathbb E_g\Theta,\qquad
         W\delta_N(a)=-\mathbb E_g P_6+\tfrac12{\rm Var}_g\Theta .
 \end{gathered}                                                        \tag{3}
\]
The last line uses the reduced second coefficient of YM-R390 (23). All scalar products and transposes use the real slice. Use the homogeneous fourth term \(\Theta_4\) and Wick ordering with the covariance \(G\) in the unheated argument \(w\) to set
\[
 K(w)=B\int_0^\infty e^{-sD}:\nabla\Theta_4(e^{-sD}w):_g\,ds,
 \quad Z=K',\quad F(w)=2K(w)+GMw,\quad
                 A_6^*=4P_6-\langle\nabla\Theta,F\rangle .
\]
The gradients inside the integrals are taken before substituting the heat evolution. By YM-R390 (3), (6),
\[
 \begin{aligned}
 cD\preceq Q\preceq CD,\quad &\|M(p)\|\le C\rho_p\quad(p\ne0),\\
 \langle Qw,U\rangle=C_3,\quad &{\rm div}\,U=0,\\
           \langle Qw,F\rangle-{\rm div}\,F&=2(\Theta-\mathbb E_g\Theta).
 \end{aligned}                                                        \tag{4}
\]
Indeed the divergence adjoint on \(K\) gives precisely the pure Wick fourth term, and on \(GMw\) it gives \(\langle w,Mw\rangle-{\rm Tr}(GM)\). Gaussian integration by parts then gives
\[
                   \mathbb E_g A_6^*=-4W\delta_N(a).                  \tag{5}
\]

Here are the further inputs we use.

* Shrink the high domain to \(\|x_H\|_\infty<L^2\) and write \(\nu\) for the resulting probability. YM-R373 (3), (6) and YM-R390 Section 2 give a discarded mass \(O_m(t^{-m})\) for every fixed \(m\), positive high conditional Hessian \(\succeq cD_H\), and positive low marginal Hessian \(\succeq cD_L\). We use the corresponding Poincaré inequalities and linear subgaussian bounds in their own metrics. All functions of the original variables that occur in (2) grow at most polynomially on the original domain. This follows for the coefficients in (3) by finite Fourier sums with a fixed number of denominators bounded by powers of \(b\).
* Use the smooth even dyadic partition \(P_R\) of YM-R390 Section 3, with radii from order \(1/b\) to order one, and \(\mathcal N(f)=\max_R R^{-1}\|P_R f\|_\infty\). The letter \(R\) as a radius will be clear from the subscript. An order-zero shell multiplier there has bounded first kernel norm and row second norm \(O(R^2)\). A smooth shell enlargement has the same bounds. Use YM-R390 (11)–(16) for the polynomial estimates stated below. In particular if \(\mathcal N(f)\lesssim_*1\), then
\[
 \|f\|_\infty+\|U(f)\|_\infty+\|Y(f)\|_{2\to2}
         +\|Y(f)\|_{\infty\to\infty}+\|K(f)\|_\infty\lesssim_*1,
         \qquad \|Y(p)\|_{\rm HS}\le C\|p\|_2.                       \tag{6}
\]
* Let \(g'=N(0,(Q+\lambda^2 M)^{-1})\). Use its even cutoff \(g'_\chi\) of YM-R390 Section 6, equal before normalization to \(\chi^2 dg'\), with \(\chi=1\) except on a superpolynomially small tail and \(\mathcal N(y)\le C L\) on its support. Write \(\sigma\) for its image under
\[
                w=y-\lambda^2K(y),\qquad x=T_\lambda(w)=w-\lambda U(w).
\]
The support lies in the shrunk product. The input from YM-R390 (22) yields, with a common dominating measure,
\[
   d_{\rm H}^2:=\int(\sqrt{d\sigma}-\sqrt{d\nu})^2
           \le {\rm Ent}(\sigma\mid\nu)
            \lesssim_* W(\lambda^6+\lambda^8 b^2)\lesssim_* \lambda^{1/2}.     \tag{7}
\]
The first inequality follows by integrating \(-\log u\ge1-u\) at \(u=\sqrt{d\nu/d\sigma}\) on the positive test density. None of the following arguments differentiates (7) or the error of any log integral.

### 2. Two variance estimates for the true law

Put
\[
       \Gamma=1+\lambda^2 b^2 L^4,\qquad
       \mathcal W^2=D_L^{-1}\oplus\Gamma D_H^{-1}.
\]
Thus \(\sqrt\Gamma\lesssim_*\lambda^{-1/4}\) and \(\|\mathcal W\|\le C b\). For an ordinary unit low test \(p\),
\[
            {\rm sd}_H(\partial_p V_\lambda)\le C\lambda L^2.        \tag{8}
\]
Here the subscript \(H\) denotes the conditional high law at any fixed low point. To prove this apply its Poincaré inequality. Pair the mixed Hessian with \(p\) and \(D_H^{-1/2}q'\) for a unit high test \(q'\). The constant Hessian \(Q\) has zero mixed block. The cubic term has one first difference or an \(O(1/b)\) coefficient by the Wilson expansion used in YM-R373 (10). A difference on the field can be moved onto the two tests by summation by parts. The low test has first difference of second norm at most \(2r\), and the high test after the multiplier has second norm at most \(1/r\) and first difference of bounded second norm. Since \(\|x\|_\infty\le C L^2\), the result for the cubic term is \(C\lambda L^2\). The remaining local Hessian costs \(C\lambda^2L^4/r\) and the log Jacobian costs \(C\lambda^2/r\) by YM-R373 (5). This proves (8). In particular the low test in (8) has no inverse-gradient weight.

For a smooth scalar function \(f\), at fixed high-domain boundary we have
\[
     \nabla_L\mathbb E_H f=\mathbb E_H\nabla_L f-
                            {\rm Cov}_H(f,\nabla_L V_\lambda).
\]
Apply total variance, the low marginal inequality to this expression, (8) to the covariance as a linear functional, and the conditional high inequality to \(f\). This proves
\[
             {\rm Var}_\nu f\le C\mathbb E_\nu\|\mathcal W\nabla f\|_2^2.       \tag{9}
\]
For a fixed power of two \(p\ge2\), the \(p\)-th probability norm of \(f-\mathbb E_\nu f\) is bounded by \(C_p\) times that of \(\|\mathcal W\nabla f\|_2\). To see this apply (9) to the absolute centered power \(p/2\), bound the derivative square by Hölder, and induct from the previous power. All applications are to smooth bounded functions at each fixed box.

A separate vector estimate saves the factor \(\Gamma\). If \(X(x)\) is a translation-equivariant function with values in \(\mathscr V\) and \(\mathbb E_\nu\|X'(x)\|_{2\to2}^2\lesssim_*1\), then
\[
                       \mathbb E_\nu\|D^{-1/2}X\|_2^2\lesssim_* W.             \tag{10}
\]
The mean vanishes by equivariance and removal of the constant mode. Apply total variance to each component of \(D^{-1/2}X\). The terms from the direct derivatives are bounded by a constant times
\[
 \mathbb E_\nu\|D^{-1/2}X'D^{-1/2}\|_{\rm HS}^2
       \le {\rm Tr}(D^{-2})\mathbb E_\nu\|X'\|^2\lesssim_* W
\]
by Schatten Hölder and the four-dimensional sum \({\rm Tr}(D^{-2})\le C W L\). For the derivative of the conditional mean, the covariance matrix \(C_X={\rm Cov}_H(X,\nabla_L V_\lambda)\) has
\[
       \|C_X\|_{2\to2}^2
         \le C r^{-2}\mathbb E_H\|X'\|^2\,\lambda^2 L^4 .
\]
Indeed take unit tests on both sides and use conditional high Poincaré for the scalar component of \(X\) and (8) for the other component. The same Schatten bound applies to the low columns of \(C_X\), extended by zero, since \(\lambda/r\le1\). This gives (10) without an assumption of pointwise positive curvature for the joint law.

### 3. Inverting just the first map on the true law

We use nested smooth translation-invariant cutoffs on the shrunk product. For any required fixed tail power \(A>0\) the inner cutoff \(\psi\) equals one on
\[
            \mathcal N(x)\le C_A\sqrt L,\qquad \lambda\mathcal N(U(x))\le1
                                                                         \tag{11}
\]
and is supported on the same conditions with both right sides doubled up to fixed component factors. Form products of smooth scalar cutoffs on every real entry of \(P_R x\) and \(P_R U(x)\). Take a fixed finite number of enlargements with each next cutoff equal to one on a neighborhood of the previous support. Their derivatives are supported in the exceptional set and are polynomially bounded in \(t\). These supports lie strictly inside the shrunk product for large \(t\). Indeed the sharp low projector has first kernel norm \(O(L^4)\) on the ordinary slice by the product of the one-dimensional Dirichlet kernel bounds. Only shells with \(R\le C r\) enter it. Hence \(\|x_L\|_\infty\le C_A L^{9/2} r\), with \(b\lambda r\le L^{-6}\), and \(\|x_H\|_\infty\le C_A\sqrt L+C_A L^{9/2}r=o(L^2)\).

Here is a verification of the cutoff tails under \(\nu\).

* The low marginal has mean zero by translation symmetry. A scalar entry of a smooth shell applied to \(x_L\) has centered subgaussian scale \(C R\), by summing the squared row coefficients with the inverse Laplacian. The same bound holds conditionally for the centered high law. The conditional high mean has maximum norm \(O_*(\lambda r^{-2})=o(r)\) by YM-R373 (6) and the negligible effect of shrinking, and its shell projection vanishes for \(R\ll r\). On the other shells use the bounded first kernel norm. A union bound proves the first condition of (11) except on mass \(O(t^{-A})\) by taking \(C_A\) sufficiently large. It also gives \(\mathcal N(x)\lesssim_*1\) in every fixed probability norm.
* It follows from (6) and its polynomial dependence on \(\mathcal N(x)\) that \(\|U(x)\|_\infty+\|Y(x)\|\lesssim_*1\) in those norms. For a scalar coordinate of \(P_R U(x)\) the mean is zero by translation invariance, and its unweighted gradient costs at most \(C R^2\|Y(x)\|\). Apply (9) and its fixed moment version with \(\|\mathcal W\|\le C b\), also using the direct maximum-norm bound. The \(p\)-th norm of this scalar is \(\lesssim_* \min(1,b R^2)\). After the union bound over shells and entries, the \(p\)-th norm of \(\lambda\mathcal N(U(x))\) is at most \(C_p L^{C_p} W^{1/p}\lambda\sqrt b\). Since \(W\le16\lambda^{-5}\) and \(\lambda\sqrt b\le\lambda^{3/8}\), taking \(p\) large gives the second condition with the same tail power. This estimate precedes any localization of the inverse.

On an open enlargement of these supports invert \(x=T_\lambda(w)\) by solving \(w=x+\lambda U(w)\). Start at \(w_0=x+\lambda U(x)\), so \(\mathcal N(w_0)\lesssim_*1\). In a maximum-norm ball of radius \(\lambda^2 L^J\) about \(w_0\), \(\mathcal N(w-w_0)\le C b\lambda^2 L^J=o(1)\) for any fixed \(J\). Bound (6) applies there and along the segment from \(x\) to \(w_0\). The first displacement from \(w_0\) is \(O_*(\lambda^2)\) and the map contracts by \(O_*(\lambda)\) in maximum norm. Choose \(J\) large and fixed. The solution is unique even in any prescribed convex set \(\mathcal N(w)\le C L\) containing it, since (6) gives the same small derivative there. It is smooth, translation equivariant and satisfies
\[
                  \mathcal J=\frac{dw}{dx}=(I-\lambda Y(w))^{-1},
                 \qquad \|\mathcal J-I\|\lesssim_* \lambda .                    \tag{12}
\]
Functions defined through this inverse and multiplied by the cutoffs are smoothly extended by zero. Such products are understood below. In moment and variance calculations involving a cutoff, use a further enlargement for any intermediate quantity whose gradient is required. Cutoff derivatives always contribute arbitrarily small inverse powers of \(t\) by first choosing the fixed moment orders and then choosing \(A\) large enough. All expressions on these enlarged supports have polynomial bounds with fixed powers independent of \(A\), by the finite sums, (6), (12) and the polynomial derivative bounds of the cutoffs.

On the trial law, \(w=y-\lambda^2K(y)\) already lies in \(\mathcal N(w)\le C L\), so the two meanings of \(w\) agree wherever the inverse is used. The exceptional set of (11) under \(\sigma\) also has mass \(O(t^{-A})\), with \(C_A\) increased if needed. Indeed \(y\) has the desired shell tail and \(\mathcal N(w-y)\lesssim_* b\lambda^2\) deterministically on its cutoff. By YM-R390 Sections 3–5, \(\mathcal N(U(w))\lesssim_*1\) in every fixed moment. Thus \(\mathcal N(x-w)=\lambda\mathcal N(U(w))\) is at most one with any required polynomial tail. On this event (6) along the segment gives \(\|U(x)-U(w)\|_\infty\lesssim_*\lambda\), so \(\lambda\mathcal N(U(x)-U(w))\lesssim_* b\lambda^2\). This proves the claim. The two tail arguments are separate because (7) alone supplies only a fixed power.

### 4. Differentiation at a fixed point and the signed residual

Let
\[
 \widehat V_\lambda(w)=V_\lambda(T_\lambda(w))-\log\det(I-\lambda Y(w)),
 \qquad
 \mathfrak d_{\widehat V}p=\nabla_w\widehat V_\lambda\cdot p-{\rm div}_w p.
\]
The symbol \(\lambda\partial_\lambda\) acts only on the smooth integrand indicated, holding the unscaled background \(a\), the periods, all the operators and the argument of that integrand fixed. The domain and its cutoffs are never differentiated. In particular in \((\lambda\partial_\lambda V_\lambda)(T_\lambda(w))\) the derivative is taken before substitution. Define the two velocities
\[
               p_\lambda=(DT_\lambda)^{-1}(-\lambda U(w)),\qquad
               s_\lambda=-\lambda^2F(w),
\]
where \(DT_\lambda\) denotes the differential \(I-\lambda Y(w)\). Then
\[
 (\lambda\partial_\lambda V_\lambda)(T_\lambda(w))
     =(\lambda\partial_\lambda\widehat V_\lambda)(w)
            +\mathfrak d_{\widehat V}s_\lambda
            -\mathfrak d_{\widehat V}(p_\lambda+s_\lambda).                     \tag{13}
\]
For the chain rule, differentiate \(DT_\lambda\,p_\lambda=-\lambda U\) in \(w\), multiply by \((DT_\lambda)^{-1}\) and take the trace. Symmetry of the second derivative of \(T_\lambda\) gives
\[
 {\rm div}\,p_\lambda+p_\lambda\cdot\nabla\log\det DT_\lambda
         ={\rm Tr}((DT_\lambda)^{-1}\lambda\partial_\lambda DT_\lambda).
\]
This verifies (13), including the determinant sign.

On the enlarged cutoff supports we have the deterministic expansions
\[
 \begin{aligned}
 \lambda\partial_\lambda \widehat V_\lambda
       &=2\lambda^2\Theta+3\lambda^3P_5+4\lambda^4P_6
                           +5\lambda^5P_7+O_*(\lambda^6W),\\
 \|\nabla\widehat V_\lambda-Qw-\lambda^2\nabla\Theta-\lambda^3\nabla P_5\|_2
                           &\lesssim_*\lambda^4\sqrt W,\qquad |P_7|\lesssim_* W .
 \end{aligned}                                                        \tag{14}
\]
Here \(P_7\) is the coefficient of \(\alpha^5\) in \(\widehat V_\alpha(w)\). It is odd in \(w\) since \(\widehat V_{-\alpha}(-w)=\widehat V_\alpha(w)\). The lower coefficients follow by substituting \(v_\alpha=\alpha w-\alpha^2 U(w)\) in the action and \(j_a\), and expanding the transport log determinant. The order-one terms cancel by (4). This gives exactly (3), as in YM-R390 (18).

We justify the deterministic remainder since the true inverse need not have a good deterministic shell bound for \(U(w)\). For the local action, the local exponential determinants and the transport determinant the proof uses (6). Local Taylor derivatives cost \(O_*(W)\), or \(O_*(\sqrt W)\) with one free unit \(w\) direction by bounded incidence and (6). In the action one can subtract its ambient linear functional on \(v_\alpha\), which vanishes on the slice, and use the second derivative integral remainder before dividing by \(\alpha^2\). The transport log determinant uses the convergent trace series, the operator bound on \(Y(w)\), and the Hilbert–Schmidt bound on \(Y(p)\) for a free test \(p\).

For clarity, consider the remaining complement determinant in YM-R373 (4) and YM-R390 Section 7. Its matrix is
\[
  M_a(v)=I_E+P_E\big(C(v)-I+A(v)B_0+(C(v)+A(v)/2)B_{\rm ang}\big)|_E .
\]
Here \(E\) is the ordinary orthogonal complement including constant columns, \(P_E\) its projection, \(A(v)={\rm ad}(v)\) locally, and \(C(v)=({\rm ad}(v)/2)\coth({\rm ad}(v)/2)\) the even local analytic factor. For \(f=d\xi+c'\in E\) with \(\xi\) mean zero, \(c'\) constant, and \(L_a=(e^{{\rm ad}(a)}-I)/{\rm ad}(a)\) by analytic extension, the matrices act by
\[
 \begin{aligned}
 (B_0 f)_{z,i}&=\tfrac12(-\xi_z-\xi_{z+i}+c_i'),\\
 (B_{\rm ang} f)_{z,i}&=-({\rm Ad}(e^{a_i})-I)\xi_{z+i}+(L_{a_i}-I)c_i' .
 \end{aligned}
\]
Use the bounds \(\|M_a(0)^{-1}\|+\|B_{\rm ang}\|\le C\), bounded row second norms of \(B_0P_E,B_{\rm ang}P_E\), and \(\|B_0P_E\|_{S_4}\le C(WL)^{1/4}\) in Schatten norm. The last estimate follows by summing the fourth powers of the order \(1/\rho_p\) site symbol, with bounded constant block. Form
\[
  E_\alpha=M_a(0)^{-1}\big(M_a(v_\alpha)-M_a(0)\big)
                    =\sum_{j\ge1}\alpha^j E_j .
\]
Up to fixed sign the only potentially large coefficient in operator norm comes from the term
\[
                E_{\rm bad}=M_a(0)^{-1}P_E A(U(w))B_0|_E
\]
in degree two. In degree one the co-closed estimate YM-R390 (19) costs \(C L\mathcal N(w)\) for the analogous term. All the other coefficients have operator norms bounded by \((C L^C)^j\), since the remaining factors are local analytic functions and bounded matrices. With one additional unit \(w\) derivative all coefficients, including the exceptional one, have Hilbert–Schmidt norms bounded by \((C L^C)^j\). Indeed the derivative of the local coefficient contains the test or its image under \(Y(w)\), and each differentiated row multiplies a fixed matrix of bounded row second norm. Finally
\[
                  \|E_{\rm bad}\|\lesssim_* b,\qquad
                  \|E_{\rm bad}\|_{S_4}\lesssim_* W^{1/4}.
\]
In particular \(\|E_\alpha\|\lesssim_* \lambda+\lambda^2 b=o(1)\) for \(|\alpha|\le\lambda\).

In the trace series of \(\log\det(I+E_\alpha)\), consider a word of total degree \(j\) containing \(k\) exceptional factors. If \(k\le4\), apply Schatten Hölder on those factors and the identity as needed, and operator norms on the others. Its trace costs at most \(W(C L^C)^j\) before the power of \(\alpha\). For \(k>4\) use four exceptional factors in Schatten norm and the others in operator norm. Including the power, the bound is
\[
                W(C L^C)^j\lambda^{j-2k}\lambda^8(\lambda^2 b)^{k-4}.
\]
The number of words is at most exponential in \(j\), and \(\lambda\partial_\lambda\) adds only \(j\). Both bounds sum over \(j\ge6\) to \(O_*(W\lambda^6)\). This proves the scalar assertion as well as the fifth coefficient bound.

For the gradient write \({\rm Tr}((I+E_\alpha)^{-1}\partial_w E_\alpha[p])\) on a unit test. In the inverse use \(I-E_\alpha+E_\alpha^2-(I+E_\alpha)^{-1}E_\alpha^3\). The last term costs \(O_*(\lambda^4\sqrt W)\) in the trace, since
\[
       \|E_\alpha^3\|_{\rm HS}
          \le \|E_\alpha\|_{S_6}^3
          \le \|E_\alpha\|\,\|E_\alpha\|_{S_4}^2 .
\]
The direct last bound would allow \(\lambda^4 b\) in the cube before multiplying the differentiated factor. To see the needed improvement, expand \(E_\alpha=A_\alpha\pm\alpha^2 E_{\rm bad}\) with \(\|A_\alpha\|\lesssim_*\lambda\). Zero, one or two exceptional entries in a cube cost \(O_*(\sqrt W\lambda^3)\) in Hilbert–Schmidt norm by their Schatten-four bounds and dimension. Three cost \(O_*(\sqrt W\lambda^6 b)\), also sufficient. The differentiated factor costs \(O_*(\lambda)\) in Hilbert–Schmidt norm. In the first three inverse terms there are at most two undifferentiated entries, with the same Schatten bounds, so the degree-four and higher tails cost \(O_*(\sqrt W\lambda^4)\) by the convergent series. This proves (14).

Since \(\|(GM)(p)\|\le C/\rho_p\), dyadic summation on (11)–(12) gives \(\|GMw\|_2\lesssim_*\sqrt W\). Together with (6) this gives \(\|F(w)\|_2\lesssim_*\sqrt W\). Consequently (4), (13), (14) yield
\[
 \begin{aligned}
 (\lambda\partial_\lambda\widehat V_\lambda)(w)+\mathfrak d_{\widehat V}s_\lambda
       &=2\lambda^2\mathbb E_g\Theta
         +3\lambda^3P_5(w)+\lambda^4 A_6^*(w)+\lambda^5 A_7^*(w)
         +O_*(\lambda^6 W),\\
                 A_7^*&=5P_7-\langle\nabla P_5,F\rangle .
 \end{aligned}                                                        \tag{15}
\]
The last polynomial is odd and \(O_*(W)\) on the cutoff. In fact the first derivatives of \(\Theta,P_5,P_6\) have ordinary second norm \(O_*(\sqrt W)\) there by the local, row and trace bounds of YM-R390 Section 5. This first derivative assertion only needs (6). The next section treats second derivatives, where a simple deterministic bound by powers of \(L\) would require more.

### 5. True-law fluctuations of the signed terms

We claim, for \(\eta=1/32\),
\[
 \begin{aligned}
  {\rm sd}_\nu(\psi P_5(w))&\lesssim_* \lambda^{-1/2}\sqrt W,\\
  {\rm sd}_\nu(\psi A_6^*(w))&\lesssim_* b\lambda^{-1/4-\eta}\sqrt W .
 \end{aligned}                                                        \tag{16}
\]
All bounds using a true-law inverse below are on a cutoff or an enlargement as in Section 3.

For \(J_0=\Theta,P_5\), its Hessian is a bounded part of operator norm \(O_*(1)\) plus the bilinear form \(\mathcal B_X(p,q')=\langle X,U''[p,q']\rangle\), where respectively
\[
                  X=Q U-\nabla C_3,\qquad X=H U-\nabla R .
\]
Indeed the exceptional term is exactly where both derivatives land on a single \(U\). For the remaining terms use (6), locality, the two-test bounds of YM-R390 Section 5 on \(J_j\), and Hilbert–Schmidt Cauchy on the two differentiated \(Y\) factors in a trace. The relevant \(X(w(x))\) is translation equivariant, has \(\|X\|_2\lesssim_*\sqrt W\), and its first derivative in \(x\) has operator norm \(O_*(1)\) by (6), (12), locality and the bound on \(J_2''\). In the \(H U\) term a derivative of \(H\) is tested against a bounded \(U\). After multiplying \(X\) by an enlarged cutoff, (10) therefore gives
\[
                 \mathbb E_\nu {\bf1}_{\operatorname{supp}\psi}
                         \|D^{-1/2}X\|_2^2\lesssim_* W .                         \tag{17}
\]
We may replace \(\psi\) here by any of the interior enlargements.

For this bilinear form on the slice we have
\[
 \begin{aligned}
     \|D^{-1/2}\mathcal B_X\|_{\rm HS}^2 &\le C L\|X\|_2^2,\\
     \|D^{-1/2}\mathcal B_X D^{-1/2}\|_{\rm HS}^2
                                          &\le C L\|D^{-1/2}X\|_2^2,\\
           \|\mathcal B_X p\|_2&\lesssim_* \|D^{-1/2}X\|_2\|p\|_\infty .
 \end{aligned}                                                        \tag{18}
\]
For the first two, the divided cubic vertex in unitary Fourier variables has size at most \(C W^{-1/2}/(\rho_p+\rho_{q'})\) with the two input frequencies \(p,q'\), by the heat integral and the ordinary Wilson derivative. At fixed nonzero output \(k=p+q'\), the one-sided sum without the \(X\) factor is bounded by \(C W^{-1}\sum_p\rho_p^{-4}\le C L\). For the two-sided sum use \(\rho_p+\rho_{q'}\ge\rho_k\) and Cauchy on \(\rho_p^{-2}\rho_{q'}^{-2}\), giving \(C L/\rho_k^2\). All frequencies zero on any slice slot are omitted. For the last bound use \(\|D^{1/2}U''[p,q']\|_2\lesssim_*\|p\|_\infty\|q'\|_2\). The output difference pays the inverse of the maximal radius in the divided trilinear estimate of YM-R390 (12), and the third slot is in second norm. Sum over shells and pair with \(D^{-1/2}X\).

Apply (9) componentwise to a cutoff times \(D^{-1/2}\nabla J_0(w)\), of zero mean by translation equivariance. Its squared gradient cost, ignoring negligible cutoff derivatives, is
\[
       \mathbb E_\nu\big[\psi^2
              \|D^{-1/2}J_0''(w)\mathcal J\mathcal W\|_{\rm HS}^2\big]
                                                    \lesssim_* \lambda^{-1/2} W.
\]
For \(\mathcal J=I\) inside this expression the bounded part costs \(O_*(\Gamma W)\) by Schatten Hölder, and the exceptional part has the same bound by (17)–(18). The correction has \(\|(\mathcal J-I)\mathcal W\|\lesssim_*\lambda b\lesssim_*\lambda^{-1/4}\). Use the first bound of (18) and the corresponding immediate one-sided Hilbert–Schmidt estimate on the bounded part. Thus
\[
          \big\|\psi D^{-1/2}\nabla J_0(w)\big\|_{L^2(\nu,\ell^2)}
                                              \lesssim_* \lambda^{-1/4}\sqrt W . \tag{19}
\]
For the scalar \(\psi P_5(w)\) apply (9) once more using
\[
            \|\mathcal W\mathcal J^* p\|_2
                \le\sqrt\Gamma\|D^{-1/2}p\|_2+O_*(\lambda b)\|p\|_2.
\]
This proves the first line of (16).

For the second line note the deterministic estimate
\[
                          \|D^{1/2}F'(w)\|\lesssim_*1.                          \tag{20}
\]
It holds for \(GM\) by (4). For \(Z=K'\), use the four-slot estimate of YM-R390 (14). Denote the largest and third largest radii by \(H_0,A_0\). For the two field slots use their maximum norms bounded by \(O_*(1)\) times their radii, and take input and output tests in second norm. Multiplication by the output radius leaves the product of three radii divided by \(H_0 A_0\). This is bounded because at least one of the three is at most \(A_0\) and all are bounded. The Wick linear correction uses a Gaussian pair in the field slots with the same shell bounds in moments. Summation proves (20).

We also need a true-law bound on the maximum norm of \(GMw\). For each scalar coordinate of a cutoff times \(GMw\) the mean is zero by equivariance. The weighted gradient in (9) costs \(O_*(\lambda^{-1/4})\) away from cutoff derivatives. Indeed a row of \(GM D^{-1/2}\) has second norm \(O(\sqrt L)\) by the normalized inverse-fourth sum, a row of \(GM\) has bounded second norm, and the correction from \(\mathcal J-I\) costs \(O_*(\lambda b)\). The fixed \(p\) inequality after (9), Markov and the union bound therefore give
\[
                       \|GMw\|_\infty\le \lambda^{-1/4-\eta}
\]
on the working support except for any required fixed polynomial tail, by choosing \(p\) sufficiently large and then the cutoff tail power \(A\) larger still. For use with (17) it suffices to choose a tail power dominating the polynomial deterministic bounds of \(\|GMw\|_\infty\) and \(\|D^{-1/2}X\|_2\) on the support. These bounds precede the choice of \(p\).

Now the derivative of \(A_6^*\) consists of \(4\nabla P_6\), \(-F'^*\nabla\Theta\) and \(-\Theta''F\). The first has norm \(O_*(\sqrt W)\). For the second use (19)–(20). For the third use \(\|F\|_2\lesssim_*\sqrt W\) in the bounded part, and the last inequality of (18), (17) and the maximum estimate on \(F=2K+GMw\) in the exceptional part. We obtain
\[
               \|\psi\nabla A_6^*(w)\|_{L^2(\nu,\ell^2)}
                                        \lesssim_* \lambda^{-1/4-\eta}\sqrt W .
\]
Apply (9) with \(\|\mathcal J\mathcal W\|\le C b\) to finish (16). Using only a joint Poincaré bound with coefficient \(C b^2\) in all preceding steps would lose the needed power.

### 6. Trial moments and mean comparison

On the trial use \(w_\theta=y-\theta\lambda^2 K(y)\), \(0\le\theta\le1\), so \(w=w_1\). For \(y\) centered translation-invariant Gaussian with covariance at most \(C\rho_p^{-2}I\) on each nonzero frequency, YM-R390 (11)–(16) give in fixed probability norms
\[
 \begin{aligned}
   &\mathcal N(w_\theta)+\|\Theta''(w_\theta)\|+\|P_5''(w_\theta)\|
                                               \lesssim_*1,\\
   &\|\nabla\Theta(w_\theta)\|_2+\|\nabla P_5(w_\theta)\|_2+
                     \|\nabla P_6(w_\theta)\|_2\lesssim_*\sqrt W .
 \end{aligned}
\]
At \(y\) itself Gaussian Poincaré for the zero-mean equivariant weighted gradients yields
\[
     \mathbb E\|D^{-1/2}\nabla J_0(y)\|_2^2
        \le C\mathbb E\|D^{-1/2}J_0''(y) D^{-1/2}\|_{\rm HS}^2
                 \lesssim_* W,\qquad J_0=\Theta,P_5.
\]
This uses \({\rm Tr}(D^{-2})\le C W L\). The same second moment bound holds at \(w_\theta\) by integrating the Hessian and using \(\lambda^2 b\ll1\). It holds in higher fixed moments after taking the square root by the fixed-degree Gaussian moment bound of YM-R390 Section 3 and summing the squares of components. Thus (20) and the bounds on \(F\) give
\[
                 \|\nabla A_6^*(w_\theta)\|_2\lesssim_*\sqrt W
\]
in all fixed probability norms. The ordinary Hessian \(\Theta''(w_\theta)\) here has its Gaussian bound, so no maximum estimate on \(GMw_\theta\) is needed.

By Gaussian Poincaré applied at \(y\), the standard deviations of \(P_5(y), A_6^*(y)\) are at most \(O_*(\sqrt W)\) and \(O_*(b\sqrt W)\), respectively. Integration to \(w_1\) changes either polynomial by \(O_*(\lambda^2 W)\) in second probability norm. For the mean of \(A_6^*(y)\) one may replace \(g'\) by \(g\) with the same error. Indeed couple the inverse square roots on each frequency as in YM-R390 (20). The operator difference is \(O(\lambda^2/\rho_p^2)\) by the resolvent formula and (4), hence the mean squared displacement is \(O(\lambda^4 W L)\). Each coupled intermediate Gaussian has the stated covariance bound, so integration of the gradient suffices. The even Gaussian cutoff and the inverse cutoff have negligible effect on polynomial moments by Section 3, Cauchy and fixed polynomial growth. For the odd polynomials \(P_5,A_7^*\) use parity at the trial \(w\), before the inverse cutoff. The map \(y\mapsto w\) is odd even though \(w\mapsto x\) need not be odd.

For any scalar \(f\) with both second moments finite, the centered Hellinger estimate at small \(d_{\rm H}\) gives
\[
        |\mathbb E_\nu f-\mathbb E_\sigma f|
           \le C d_{\rm H}({\rm sd}_\nu f+{\rm sd}_\sigma f).
\]
Subtract the midpoint of its two means and factor the difference of densities into the sum and difference of square roots. Cauchy gives the displayed bound after absorbing \(O(d_{\rm H})\) times the absolute mean difference.

Apply this with
\[
    f_5=\psi\lambda^3P_5(w),\qquad f_6=\psi\lambda^4 A_6^*(w),
                         \qquad f_7=\psi\lambda^5 A_7^*(w).
\]
For \(f_5\), the true standard deviation is \(O_*(\lambda^{5/2}\sqrt W)\) and the trial one \(O_*(\lambda^3\sqrt W+\lambda^5 W)\), both \(O_*(1)\). For \(f_6\) the true standard deviation is \(O_*(\lambda^{4-1/4-\eta} b\sqrt W)\lesssim_*\lambda^{-\eta}\) and the trial one \(O_*(\lambda^4 b\sqrt W+\lambda^6 W)\lesssim_*1\). For \(f_7\) both bounds \(O_*(1)\) follow from (15) and \(\lambda^5 W\le16\). In particular the fifth-order scalar remainder is transferred by parity and (7) even at the limiting power in (1). We obtain
\[
       |\mathbb E_\nu f_5|+|\mathbb E_\nu f_7|
          +|\mathbb E_\nu f_6+4\lambda^4 W\delta_N(a)|
                                          \lesssim_*\lambda^{1/4-\eta}.         \tag{21}
\]
Here the trial mean error of \(f_6\) after (5) is \(O_*(\lambda^6W)\lesssim_*\lambda\). The covariance with \(h\) in each term of (21) costs at most \(O_*(\lambda^{-\eta})\,{\rm sd}_\nu h\), and does not multiply the extensive centering.

### 7. Line weights at the large endpoint

Write \(\mathcal D h(x)=x\cdot\nabla_x h(x)\), keeping \(a,\lambda\) fixed. We show
\[
        \|h-h_0\|_{L^2(\nu)}\lesssim_*\lambda^{1/4},
                \qquad \mathbb E_\nu|\mathcal D h|\lesssim_*\lambda^{1/8}.      \tag{22}
\]
First use \(y\sim g'\) in the straight periods. For a test \(u\) supported on one line and the ordinary slice projection \(\Pi\), one has \(\|D^{-1/2}\Pi u\|_2^2\le C\|u\|_2^2\) as in YM-R361 (16). At a fixed longitudinal frequency the transverse average of \(\rho_p^{-2}\), omitting zero, is bounded by the three-dimensional inverse-square sum and a possible \(C b^2/b^3\) from transverse frequency zero. Apply the one-dimensional Parseval identity and the contraction of \(\Pi\) on each frequency.

For an interval \(I\) of \(n\le 2b\) edges in a straight period, use the ordered product \(H_I(y)\) and let \(D_I=\mathcal D H_I(y)\), with radial derivative in \(y\). Bound the partial derivative at one edge by \(C\lambda\) for \(H_I\), and by \(C\lambda(1+\lambda\sum_{e\in I}|y_e|)\) for \(D_I\), using the first and second product rules and unit quaternions. The exponential on imaginary quaternions has bounded derivatives through order two by its integral differentiation formula. Gaussian Poincaré, the line estimate and bounded coordinate second moments give
\[
        {\rm sd}_{g'} H_I\le C\lambda\sqrt n,\qquad
        {\rm sd}_{g'} D_I\le C\lambda\sqrt n(1+\lambda n).
\]
These vector standard deviations are second norms about the means. On a single edge Taylor expansion and centering give mean errors \(O(\lambda^2)\) from \(H_I(0)\) and zero, respectively. Split each longer interval into balanced halves. For a product of two subinterval holonomies, its expectation differs from the ordered product of expectations by at most \(C\lambda^2 n\) by Cauchy. For either term in the radial product rule the corresponding error is \(C\lambda^2 n(1+\lambda n)\). Since the mean holonomies have norm at most one, the parent mean errors are bounded by the sum of the child errors and these covariance costs. Summing over levels gives
\[
       |\mathbb E_{g'} H_I-H_I(0)|\le C\lambda^2 n\log(2n),\qquad
       |\mathbb E_{g'} D_I|\le C\lambda^2 n(1+\lambda n)\log(2n).
\]
The order of multiplication is preserved. Thus for a full period the second norms of \(H_i-H_i(0)\) and \(D_i\) are \(O_*(\lambda^{3/8})\) and \(O_*(\lambda^{1/8})\), since \(b\le\lambda^{-5/4}\). Bounded first derivatives of a smooth extension of \(\omega\) give the same bounds for \(h-h_0,\mathcal D h\).

On the trial cutoff, \(\|x-y\|_\infty\lesssim_*\lambda\) and both fields have maximum norm \(O_*(1)\) by (6). The mean value bound for the weight over the \(O(b)\) relevant edges gives
\[
        |h(x)-h(y)|\lesssim_*\lambda^2 b,\qquad
        |\mathcal D h(x)-\mathcal D h(y)|\lesssim_*\lambda^2 b(1+\lambda b).
\]
The second estimate uses the same edge derivative bound as for the product and bounded second derivatives of the extension. Here \(\mathcal D h(y)\) means evaluation of the original radial observable at \(y\). It involves no derivative of the maps. The extra costs are \(O_*(\lambda^{3/4})\) and \(O_*(\lambda^{1/2})\), respectively.

On the shrunk true domain \(\sup|\mathcal D h|\lesssim_*\lambda b\), since \(\|x\|_\infty\le C L^2\). For each bounded nonnegative \(f\),
\[
                   \mathbb E_\nu f\le2\mathbb E_\sigma f
                                         +2\|f\|_\infty d_{\rm H}^2 .
\]
This is the pointwise square inequality on the square roots of the densities. Use \(f=|h-h_0|^2,|\mathcal D h|\) and (7). The extra derivative cost is \(O_*(\lambda b\lambda^{1/2})\lesssim_*\lambda^{1/4}\). This proves (22) without assuming that \(\lambda b\) is bounded.

### 8. The radial identity and its sign

The identity
\[
   \mathcal D V_\lambda(x)=(\lambda\partial_\lambda V_\lambda)(x)
                          +2t(S_a(\lambda x)-S_a(0))
\]
holds pointwise, with \(x\) fixed in the parameter derivative. Integrate the radial field against \(\psi h e^{-V_\lambda}\) in the shrunk product. By compact support and the cutoff tail estimates,
\[
 \mathbb E_\nu[h(t(S_a(\lambda x)-S_a(0))-q/2)]
     =\tfrac12\mathbb E_\nu\mathcal D h
        -\tfrac12\mathbb E_\nu[\psi h(\lambda\partial_\lambda V_\lambda)(x)]
        +O(t^{-10}).                                                  \tag{23}
\]
There is no parameter derivative of \(h\) on the right. The separate radial derivative of \(h\) comes from integration by parts. All discarded expressions here are polynomially bounded, using YM-R373 (4)–(5) for the chart derivatives.

Apply (13). In the last term there, integrate the divergence adjoint against \((\psi h)\circ T_\lambda\) in \(w\). This is legitimate on the open inverse chart from Section 3 since the pulled-back test has compact support there and the Jacobian is positive. In \(x\) variables the result is
\[
         \mathbb E_\nu\left\langle\nabla_x(\psi h),
                      -\lambda U(w)-\lambda^2 DT_\lambda F(w)\right\rangle .
\]
The terms with \(\nabla\psi\) are negligible. The rest costs \(O_*(\lambda^2 b)\). Indeed the ambient gradient of \(h\) is bounded by \(C\lambda\) on \(O(b)\) link entries and vanishes off the lines. Each of \(U\) and \(DT_\lambda F\), multiplied by the translation-invariant cutoff, is translation equivariant with second norm \(O_*(\sqrt W)\) on the support. Its individual entries therefore have \(O_*(1)\) second probability norms under the unweighted law, by summing squares and translating in the four coordinates at fixed link direction. Both fields take values in the slice, so the ambient gradient can be used directly.

Now substitute (15) in (23). By (21), (22) the mean of \(h(3f_5+f_6+f_7)\) is
\[
         -4\lambda^4 W\delta_N(a)\,\mathbb E_\nu h
                                         +O_*(\lambda^{1/4-\eta}).
\]
The constant term from \(\Theta\) is \(-2\lambda^2W\beta_N(a)\,\mathbb E_\nu h\) up to negligible cutoff error. The remainder \(\lambda^6 W\lesssim\lambda\), the divergence cost \(\lambda^2 b\lesssim\lambda^{3/4}\), and \(1/4-\eta>1/8\). The factor \(-1/2\) in (23), (22), and restoration of the high-domain tail give (2). In the unweighted case the line and covariance terms vanish and the same proof gives \(O_*(\lambda^{1/4-\eta})\).

As a sign and multiplicity check, take an unrestricted Gaussian algebra model with \(S(v)=\langle v,Qv\rangle/2\) and \(j(v)=\langle v,Jv\rangle/2\) for a symmetric matrix \(J\). Then \(U=K=P_6=0\), \(\Theta=-\langle w,Jw\rangle/2\), and \(W\beta_N={\rm Tr}(GJ)/2,\ W\delta_N={\rm Tr}((GJ)^2)/4\). The exact unweighted action mean is \({\rm Tr}(Q(Q-\lambda^2J)^{-1})/2\) when the precision is positive. Expansion agrees through order four with \(q/2+\lambda^2 W\beta_N+2\lambda^4W\delta_N\). This checks the sign and the factor two independently of the Wilson estimates.

## Not done / not checked

GAP: The argument depends on the stated Hessian, trace cancellation, dyadic and relative entropy inputs. The vector conditional variance estimate (10), the exceptional complement words in (14), and the two distinct inverse cutoff tails in Section 3 merit independent review. The proof transfers expectations using actual centered fluctuations. Small relative entropy by itself would allow errors larger than the target for the extensive insertion.

GAP: All periods and angular coordinates are fixed within each application. No comparison of the coefficients in (3) between different periods, integration over the constant tuple, or conversion of the local chart into a global Wilson probability is supplied here. The assumed width range is microscopic compared with a physical-scale seed. No mass gap follows from (2) alone.

## Resume here

Verify the fixed-point derivative (13) and the cancellation of the random order-two term in (15). Check that the unweighted low test in (8) is used before the second Schatten estimate in (10). In a later comparison of boxes keep the actual mean weight multiplying both extensive coefficients until their common terms have canceled.
