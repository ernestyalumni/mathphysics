# YM-R323 | Fourier variance bounds for local cubics on a four-dimensional slice

## Result

On a discrete four-torus with integer sides \(b\le N_i\le2b,\ b\ge3\), put \(W=\prod_i N_i\) and \(J=\log(2b)\). Use the real counting inner product with a fixed number of components per site. Let \(\mathscr V\) be a translation-invariant linear subspace of arrays with zero mean per component, \(D\) the ordinary positive scalar Laplacian on it and \(R=D^{-1}\). Extend \(R\) by zero off the slice. Let \(P_3\) be a translation-invariant cubic homogeneous polynomial on the slice obtained by restricting an ambient sum of local cubics with uniformly bounded coefficients, size and incidence. The symmetric Hessian \(H(x)=P_3''(x)\) is linear in \(x\). Put
\[
                         K(x)=R^{1/2}H(x)R^{1/2}.
\]

Let \(x\) have a translation-invariant law on \(\mathscr V\) with the variance bound
\[
               {\rm Var}\,f\le C_P\,\mathbb E
                             \|R^{1/2}\nabla f\|^2.                  \tag{1}
\]
Assume finiteness of the moments used below, automatic for the bounded convex domains in the application. All gradients are on the slice. The zero-dimensional case is immediate. There is no assumption of independent Fourier coefficients. The proposed estimates are
\[
 \boxed{\begin{aligned}
        \mathbb E\,{\rm Tr}\,K(x)^2&\le C W,\\
        \mathbb E\,{\rm Tr}\,K(x)^4&\le C W J^3,\\
        \mathbb E\,{\rm Tr}\,K(x)^6&\le C W b^2 J^4 .
 \end{aligned}}                                                      \tag{2}
\]
Constants depend only on the component count, local bounds and the constant in (1). The first line needs only centering and \({\rm Cov}(x)\preceq C_P R\).

For the interpolation of YM-R316, the first line removes the logarithm in its variance estimate. Section 3 proves an integrated log error \(O(W/t)\) relative to the Gaussian on the **same** convex domain already at \(t\ge A b^2\), including the two domains of YM-R319 and suitable cubes. Passing to the full Gaussian separately charges the restriction. An additional small Hessian variation gives two-sided chi-squared bounds.

For a deterministic translation-invariant symmetric operator \(0\preceq G\preceq C_G R\) on the slice, put
\[
                  u=G\nabla P_3(x),\qquad
                  A_3=\langle\nabla P_3(x),u\rangle,\qquad
                  B_3=\langle\nabla A_3,u\rangle.
\]
Section 4 uses the higher traces to give
\[
              {\rm Var}\,A_3\le C W J^3,\qquad
              {\rm Var}\,B_3\le C W b^2 J^4 .                        \tag{3}
\]
The constants here may also depend on \(C_G\). These bounds apply to scaled variables \(x=\sqrt t\,v\) under the interpolated laws when the stated assumptions hold.

## Labels

**conjectured**. Paper argument for independent review. The method applies the variance inequality on the interacting slice, with the three Green factors as in the Gaussian calculation YM-R319. The log comparison independently recovers the \(O(W/t)\) error of that note on the ellipsoid for \(t\ge A W\). No measurement or formal replay.

## Evidence

### 1. The Fourier matrix of the linear Hessian

For centered Fourier representatives \(k\) define
\[
       \lambda_k=4\sum_i\sin^2(\pi k_i/N_i),\qquad
            r_k=\lambda_k^{-1}\quad(k\ne0),\qquad r_0=0 .
\]
The complexified slice is a direct sum of subspaces at these frequencies. Their dimensions are bounded by the fixed component count. The multiplier of \(R\) on each such subspace is \(r_k\). By \(\lambda_k\ge c|k|^2/b^2\) for \(k\ne0\), with \(O((1+j)^3)\) frequencies in shell \(j\le|k|<j+1\),
\[
 \begin{aligned}
       \max r_k&\le C b^2,\qquad
       \sum_k r_k+\sum_k r_k^{3/2}\le C W,\\
       \sum_k r_k^2&\le C W J,\qquad
       \sum_k r_k^4\le C W b^4 .                                    \tag{4}
 \end{aligned}
\]
In particular the ambient diagonals of the extended \(R,R^2,R^4\) are bounded by \(C,CJ,Cb^4\) respectively, since each frequency projection on components is bounded by identity and the Fourier transform is unitary.

For any real orthonormal basis \(e_j\) of the slice put
\[
          A_j=K(R^{1/2}e_j),\qquad M=\sum_j A_j^2 .
\]
The sum is independent of this basis by linearity of \(K\). Translation equivariance of \(K\) implies that \(M\) commutes with translations, hence is block diagonal in frequency. For its block at \(k\) we claim
\[
              0\preceq M_k\preceq
               \frac{C r_k}{W}\sum_\ell r_\ell r_{k-\ell}\,I.       \tag{5}
\]
Indeed for unit Fourier columns \(f_k,g_\ell\) on the slice, the functional \(z\mapsto \langle g_\ell,H(z) f_k\rangle\), complex-linear in \(z\) after complexification, is supported at frequency \(\ell-k\). This follows by translating all three inputs of the cubic tensor. Its norm is at most \(C/\sqrt W\). Each unit Fourier column has ambient entries at most \(1/\sqrt W\) in modulus. In the ambient linear functional the coefficient of each scalar of \(z\) is therefore at most \(C/W\) by bounded incidence and local size, and restricting to the slice contracts the norm. Applying Parseval in the input \(e_j\) gives
\[
       \sum_j|\langle g_\ell,A_j f_k\rangle|^2
                     \le C W^{-1}r_\ell r_k r_{\ell-k}.
\]
The real orthonormal basis is also an orthonormal basis after complexification, with the usual complex inner product. Summing over the output columns gives (5), including the zero contribution for \(k=\ell\) since there is no constant input mode.

By Hölder,
\[
       \sum_{k,\ell}r_k r_\ell r_{k-\ell}
          \le\left(\sum_k r_k^{3/2}\right)^2 .
\]
For example apply exponent three to each of the factors \((r_k r_\ell)^{1/2},(r_\ell r_{k-\ell})^{1/2},(r_{k-\ell}r_k)^{1/2}\) on the frequency pair group. For a single \(k\), Cauchy gives \(\sum_\ell r_\ell r_{k-\ell}\le\sum_\ell r_\ell^2\). Together with (4)–(5) these yield
\[
 \begin{aligned}
       {\rm Tr}\,M&\le C W,\qquad M\preceq C J R,\\
       \|M\|_{\rm op}&\le C b^2 J,\qquad {\rm Tr}\,M^2\le C W J^3 . \tag{6}
 \end{aligned}
\]
In the trace-square bound use the positive order and \({\rm Tr}\,R^2\le C W J\). The first estimate of (6) uses the frequency sum **before** the pointwise bound by \(C J\).

### 2. From a covariance bound to the higher traces

By translation invariance the slice vector \(x\) has mean zero. By (1) its covariance is bounded by \(C_P R\). Since \(K(x)y\) is a linear function of \(x\) for each fixed \(y\), application of that covariance bound to all its coordinates gives
\[
                  \mathbb E K(x)^2\preceq C_P M .                   \tag{7}
\]
This and (6) prove the first line of (2). Write \(K=K(x)\) in this section.

Apply (1) to the real matrix entries of \(K^2\) in a real orthonormal basis and sum. The weighted directional derivatives are \(A_j K+K A_j\). Thus
\[
 \begin{aligned}
   \mathbb E\,{\rm Tr}\,K^4
    &\le \|\mathbb E K^2\|_{\rm HS}^2+
            C_P\sum_j\mathbb E\|A_j K+K A_j\|_{\rm HS}^2\\
    &\le C\,{\rm Tr}\,M^2+C\,{\rm Tr}(M\mathbb E K^2)
     \le C\,{\rm Tr}\,M^2.
 \end{aligned}
\]
Here \(\|A_j K\|_{\rm HS}^2=\|K A_j\|_{\rm HS}^2={\rm Tr}(A_j^2 K^2)\). For positive matrices \(0\preceq X\preceq Y\), \({\rm Tr}\,X^2\le{\rm Tr}\,Y^2\) follows by taking the trace of \((Y-X)(Y+X)\).

For the sixth trace apply (1) to \(K^3\). Its derivative in the \(j\)-th weighted direction is
\(A_j K^2+K A_j K+K^2 A_j\).
All three squared Hilbert–Schmidt norms are bounded by \({\rm Tr}(A_j^2 K^4)\), using \(2r^2s^2\le r^4+s^4\) in an eigenbasis of \(K\) for the middle term. The mean need not vanish. For unit \(y\) and arbitrary \(z\),
\[
  |\langle y,\mathbb E K^3 z\rangle|^2
        \le \mathbb E\|K y\|^2\,\mathbb E\|K^2 z\|^2
        \le \|\mathbb E K^2\|_{\rm op}\,\mathbb E\|K^2 z\|^2 .
\]
Take the supremum in \(y\) before summing over orthonormal \(z\). It follows that
\[
          \mathbb E\,{\rm Tr}\,K^6
             \le C\|M\|_{\rm op}\,\mathbb E\,{\rm Tr}\,K^4 .
\]
This completes (2). In particular none of these arguments replaces the interacting field by a Gaussian with the same covariance.

### 3. Restricted partition functions and the variance of the remainder

Let \(\Omega\) be a bounded convex domain in \(\mathscr V\) of positive relative volume, centrally symmetric about zero and invariant under lattice translations. All following integrals use Lebesgue measure in the counting metric on the slice. Assume \(S(v)\) is smooth up to the boundary, translation invariant, and the restriction of a sum of local terms as in YM-R316, with uniformly bounded third and fourth derivatives of those terms in ambient coordinates on the segments from zero. Suppose
\[
                  Q=S''(0),\qquad S''(v)\succeq cD
                            \quad(v\in\Omega),\qquad c>0 .
\]
The gradient at zero vanishes since it is a translation-fixed vector of \(\mathscr V\). Take a measurable real correction \(\mathcal R(v)\) satisfying \(|\mathcal R(v)|\le B\|v\|^2\) for fixed \(B\ge0\). Write
\[
     Z_\Omega=\int_\Omega e^{-t(S(v)-S(0))+\mathcal R(v)}\,dv,\qquad
     G_\Omega=\int_\Omega e^{-t\langle v,Qv\rangle/2}\,dv .
\]
For \(t\ge A b^2\), with \(A\) sufficiently large in terms of the uniform bounds,
\[
                 \boxed{\displaystyle
                  |\log(Z_\Omega/G_\Omega)|\le C W/t.}              \tag{8}
\]
The comparison is to the restricted Gaussian. No uniform bound on the unrestricted Gaussian mass of \(\Omega\) is needed for (8).

#### 3.1. Two applications of the variance inequality

Put
\[
              F(v)=S(v)-S(0)-\tfrac12\langle v,Qv\rangle,
       \qquad P_3(v)=\tfrac16 S'''(0)[v,v,v].
\]
For \(-B\le h\le B,\ 0\le s\le1\) use potential
\[
          U_{h,s}(v)=\tfrac t2\langle v,Qv\rangle
                                 +s t F(v)-h\|v\|^2
\]
and normalized law on \(\Omega\) proportional to \(e^{-U_{h,s}}\). Denote expectation by \(\mathbb E_{h,s}\). The Hessian is bounded below by \(ctD/2\) since \(2B\|R\|_{\rm op}\le ct/2\) for \(t\ge A b^2\). The scaled field \(x=\sqrt t\,v\) thus satisfies (1) uniformly. To see this, change variables by \(D^{1/2}\) on the scaled field. The transformed convex domain has a potential with Hessian at least \(cI/2\). The Neumann variance bound of YM-R316 (4) applies with the same constant on smooth convex domains, since differentiating the Neumann condition gives the outward second fundamental form with a nonpositive boundary sign. For a bounded convex domain exhaust its interior up to a null boundary by inscribed full-dimensional polytopes, using convex hulls of a growing dense subset. Approximate each polytope from inside by the smooth convex domains of YM-R318 (20). The integrals for smooth test functions converge at each fixed finite dimension. This proves the stated variance bound independently of the shape.

For each ambient scalar \(x_i\), (1), centering and (4) give \(\mathbb E x_i^2\le C\). Applying (1) again to \(x_i^2\) gives \(\mathbb E x_i^4\le C\). These expectations refer to any of the interpolated laws. Write
\[
                F''(v)=t^{-1/2}H(x)+E(v)
\]
where \(H=P_3''\). In quadratic form on the slice,
\[
                        \mathbb E_{h,s} E(v)^2\preceq C t^{-2} I.    \tag{9}
\]
Indeed the local Hessian error after subtraction of its linear term has norm bounded by \(C\|v\|_{\rm loc}^2\) by the fourth derivative bound. Applying the sum to a fixed vector, squaring, and summing over the output coordinates costs at most \(C\sum_{\rm terms}\|v\|_{\rm loc}^4\|y\|_{\rm loc}^2\) for input \(y\). This uses bounded incidence before the final projection, which contracts norm. Take expectation with the coordinate fourth moments. For any symmetric matrix \(E\),
\[
                   {\rm Tr}(R E R E)\le{\rm Tr}(R^2 E^2)
\]
by diagonalizing \(R\) and pairing entries symmetrically. Thus (2), (4) and (9) give
\[
   \mathbb E_{h,s}\|R^{1/2}F''(v)R^{1/2}\|_{\rm HS}^2
                   \le C\left(\frac Wt+\frac{WJ}{t^2}\right)
                   \le C W/t .                                       \tag{10}
\]

The vector \(\mathbb E_{h,s}\nabla F(v)\) lies in the slice and is translation-fixed, hence zero. Applying (1) in the unscaled variables, first to \(F\) and then to each component of \(R^{1/2}\nabla F\), proves
\[
 \begin{aligned}
      {\rm Var}_{h,s} F
       &\le \frac Ct \mathbb E_{h,s}\|R^{1/2}\nabla F\|^2\\
       &\le \frac C{t^2}\mathbb E_{h,s}
                      \|R^{1/2}F'' R^{1/2}\|_{\rm HS}^2
        \le C W/t^3 .                                                 \tag{11}
 \end{aligned}
\]
The frequency argument is needed only for the linear part of this Hessian. The rough diagonal estimate on the remainder in (9) costs one extra inverse power of \(t\), which absorbs the logarithm.

#### 3.2. Integrating the estimates

Write \(L(h,s)=\log\int_\Omega e^{-U_{h,s}}\). At \(s=0\) the derivative in \(h\) is \(\mathbb E_{h,0}\|v\|^2\le C W/t\) by (1) and the trace bound on \(R\). Thus \(|L(h,0)-\log G_\Omega|\le C W/t\). The law at \(s=0\) is centrally symmetric, so its mean of \(P_3\) is zero. The local Taylor error is bounded by \(C\sum_i|v_i|^4\). Hence
\[
       |\partial_s L(h,0)|=t|\mathbb E_{h,0} F|\le C W/t,\qquad
       0\le\partial_s^2 L(h,s)=t^2{\rm Var}_{h,s} F\le C W/t .
\]
Integrate in \(s\) and use the two values \(h=\pm B\) to enclose \(Z_\Omega\). This proves (8), including for a correction that breaks translation invariance. The correction itself was never differentiated.

#### 3.3. Gaussian restrictions

Let \(G_{\rm full}=(2\pi/t)^{q/2}(\det Q)^{-1/2}\), \(q=\dim\mathscr V\). Passing from (8) to the full Gaussian adds the cost
\(-\log(G_\Omega/G_{\rm full})\).

* On the ellipsoid \(\langle v,Dv\rangle\le e^2\) or its intersection with \(\|v\|\le a\), for fixed \(e,a>0\), take \(t\ge A W\). Both quadratic quantities have unrestricted Gaussian expectation at most \(C W/t\) by \(Q\succeq cD\) and (4). Thus the discarded probability is at most \(C W/t\le1/2\), giving the same order in log. This recovers the log estimate of YM-R319 (1).
* On a cube \(\max_i|v_i|\le\epsilon/b\) in ambient scalar coordinates restricted to the slice, with fixed \(\epsilon>0\), every unrestricted Gaussian scalar variance is at most \(C/t\). The discarded probability is at most \(C W \exp(-c'\epsilon^2 t/b^2)\). For \(t\ge A_\epsilon b^2\log(2b)\) this is at most \(C W/t^3\le1/2\) by increasing \(A_\epsilon\). Indeed \(t/\log t\) increases in this range and \(W\le16b^4\). A maximum of fixed-dimensional Euclidean site or link norms uses the same estimate after decreasing \(\epsilon\) by a fixed factor for the coordinate tails. Consequently the full log estimate on such a cube is \(O(W/t)\), assuming its action and correction obey the stated uniform bounds.

A Wilson application on a larger cube requires the corresponding chart, Hessian and Jacobian arguments, as investigated in YM-R325. Neither (8) nor a Gaussian restriction probability bounds the probability that the physical measure admits that chart. The size \(O(W/t)\) may itself grow on the cube range.

#### 3.4. Two directions of chi-squared comparison

Suppose additionally that
\[
             Q+\sigma(S''(v)-Q)\succeq c_1 D
                        \quad(\sigma=-1,2,\ v\in\Omega) .           \tag{12}
\]
For example this holds if \(|(S''(v)-Q)[y,y]|\le\langle y,Qy\rangle/4\) throughout \(\Omega\). Such a relative bound can be imposed by taking the parameters small in the fixed-angle ellipsoid estimates of YM-R314 Section 5, conditional on those estimates. Write \(g\) for the normalized restricted Gaussian, \(\nu\) for the normalized integrand of \(Z_\Omega\), and \(p=-tF+\mathcal R\). By (8) for the action with remainder \(\sigma F\) and correction \(\sigma\mathcal R\), increasing the constant in the threshold on \(t\) if necessary,
\[
             |\log a_\sigma|\le C W/t,\qquad
                a_\sigma=\mathbb E_g e^{\sigma p},
                         \quad \sigma=-1,1,2 .
\]
As \(d\nu/dg=e^p/a_1\), the two orders give
\[
 \begin{aligned}
           1+\chi^2(\nu\Vert g)&=a_2/a_1^2\le e^{C W/t},\\
           1+\chi^2(g\Vert\nu)&=a_{-1}a_1\le e^{C W/t}.
 \end{aligned}                                                       \tag{13}
\]
Here \(\chi^2(P\Vert Q)=\int(dP/dQ-1)^2\,dQ\). In particular both divergences are \(O(W/t)\) when \(t\ge A W\). In that range every \(Y\in L^2(g)\) satisfies
\[
          |\mathbb E_\nu Y-\mathbb E_g Y|
                      \le C\sqrt{W/t}\,({\rm Var}_g Y)^{1/2}
\]
by Cauchy, and the reverse estimate holds with \(\nu\) as reference. The exponential in (13) cannot be expanded uniformly when \(W/t\) is large.

### 4. Two nonlinear contractions of the cubic gradient

Return to the law in (1) and the definitions of \(u,A_3,B_3\). The following bounds use no derivative structure particular to a Wilson cubic.

#### 4.1. Deterministic trace bounds at arbitrary input

For \(z\in\mathscr V\) the ambient bounded-incidence representation gives a nonnegative diagonal matrix \(T_z\) with entries bounded by a constant times local sums of \(|z_i|^2\), so that
\[
  \|H(z)y\|^2\le\langle y,T_z y\rangle,\qquad
  {\rm Tr}\,T_z\le C\|z\|^2,\qquad
  {\rm Tr}\,T_z^2\le C\sum_i|z_i|^4 .                              \tag{14}
\]
Indeed apply each term of the Hessian to the corresponding restriction of \(y\), use linearity in local \(z\), square using bounded overlap, and then project onto the slice. This yields
\[
         {\rm Tr}\,K(z)^2\le C J\|z\|^2,\qquad
         {\rm Tr}\,K(z)^4\le C b^4\sum_i|z_i|^4 .                   \tag{15}
\]
The first follows by \({\rm Tr}(R H R H)\le{\rm Tr}(R^2 H^2)\) and the ambient diagonal of \(R^2\). For the second, \(H(z)R\) on the slice is similar to \(K(z)\). For any square matrix \(B\) the sum of fourth powers of the moduli of its eigenvalues is at most \({\rm Tr}((B^*B)^2)\). To see this, put it in unitary triangular form. Each squared eigenvalue modulus is bounded by the corresponding squared column norm and the sum of the squared diagonal entries of \(B^*B\) is at most its squared Hilbert–Schmidt norm. Therefore
\[
 \begin{aligned}
           {\rm Tr}\,K(z)^4
            &\le {\rm Tr}\big((R H(z)^2 R)^2\big)
             \le {\rm Tr}\big((R T_z R)^2\big)\\
            &={\rm Tr}(R^2 T_z R^2 T_z)
             \le {\rm Tr}(R^4 T_z^2)
             \le C b^4\sum_i|z_i|^4 .
 \end{aligned}
\]
The second comparison uses (14) between the two \(R\)'s, extended by zero off the slice, and monotonicity of the trace square on positive matrices. This avoids treating the projected Hessian as a local ambient matrix.

#### 4.2. Fourth moments of \(u\)

Each scalar \(u_i\) is a quadratic \(Y=\langle w,\nabla P_3(x)\rangle\), \(w=G e_i\) with \(e_i\) now an ambient scalar basis vector and \(G\) extended by zero. It is centered since \(\mathbb E\nabla P_3=0\) by translation invariance and mean zero of the slice. The tensor symmetry gives \(\nabla Y=H(w)x\). Also
\[
                    \|w\|^2\le C (R^2)_{ii}\le C J
\]
since \(G\) preserves the frequency blocks, commutes with \(R\) and satisfies \(0\preceq G\preceq C_G R\).

For each real linear form \(\ell(x)\), (1) applied to \(\ell\) and \(\ell^2\) gives
\(\mathbb E\ell^4\le C\|R^{1/2}\nabla\ell\|^4\).
Applying this to the coordinates of \(R^{1/2}H(w)x\) and using the triangle inequality in the second norm of the squared length gives
\[
      \left(\mathbb E\|R^{1/2}\nabla Y\|^4\right)^{1/2}
                \le C\,{\rm Tr}\,K(w)^2\le C J^2
\]
by (15). Applying (1) to \(Y\) and \(Y^2\) gives
\[
 \mathbb E Y^2\le C J^2,\qquad
 \mathbb E Y^4\le(\mathbb E Y^2)^2+
             C(\mathbb E Y^4)^{1/2}
                      \left(\mathbb E\|R^{1/2}\nabla Y\|^4\right)^{1/2}.
\]
Absorption proves
\[
            \sup_i\mathbb E |u_i|^4\le C J^4,\quad
            \mathbb E\|u\|^2\le C W J^2,\quad
            \mathbb E\,{\rm Tr}\,K(u)^4\le C W b^4 J^4 .             \tag{16}
\]
The last estimate uses (15) pointwise at \(z=u\), with no independence between \(u\) and the Hessian.

#### 4.3. Vector variance bounds

For any translation-equivariant differentiable slice vector \(Y=Y(x)\), the expected vector is zero. Summing (1) over the coordinates of \(R^{1/2}Y\) therefore yields
\[
           \mathbb E\|R^{1/2}Y\|^2
             \le C_P\,\mathbb E
                    \|R^{1/2}Y'(x)R^{1/2}\|_{\rm HS}^2 .             \tag{17}
\]
Write \(H=H(x)\), \(K=K(x)\) and \(\Lambda=R^{-1/2}G R^{-1/2}\) on the slice, so \(\|\Lambda\|\le C_G\). As \(u'=G H\), the derivative of \(Y=H u\) is \(H(u)+H G H\). The weighted matrix in (17) is \(K(u)+K\Lambda K\). Its expected squared Hilbert–Schmidt norm is bounded by \(C W J^3\) using (15)–(16) and
\[
              \|K\Lambda K\|_{\rm HS}^2
                              \le C_G^2\,{\rm Tr}\, K^4
\]
by Schatten Hölder and (2). Thus
\[
  \mathbb E\|R^{1/2}H u\|^2\le C W J^3,\qquad
      \mathbb E\|G H u\|^2\le C W b^2 J^3 .                         \tag{18}
\]
For the latter use \(G=R^{1/2}\Lambda R^{1/2}\) and (4). Since \(\nabla A_3=2H u\), this proves the first inequality of (3).

Next apply (17) to \(Y=H G H u\), again equivariant. Its derivative is
\[
                      H(G H u)+H G H(u)+H G H G H.
\]
Bound the three weighted terms separately.

1. By (15) and (18), \(\mathbb E\,{\rm Tr}\,K(G H u)^2\le C W b^2 J^4\).
2. For \(K\Lambda K(u)\), Schatten Hölder and Cauchy give
\[
  \mathbb E\|K\Lambda K(u)\|_{\rm HS}^2
     \le C_G^2(\mathbb E\,{\rm Tr}\,K^4)^{1/2}
                     (\mathbb E\,{\rm Tr}\,K(u)^4)^{1/2}
     \le C W b^2 J^{7/2}
\]
by (2) and (16).
3. For \(K\Lambda K\Lambda K\) the squared Hilbert–Schmidt norm is at most \(C_G^4\,{\rm Tr}\,K^6\) by Schatten Hölder with exponent six on the three \(K\)'s. Its expectation is at most \(C W b^2 J^4\) by (2).

Consequently
\[
                     \mathbb E\|R^{1/2} H G H u\|^2
                                          \le C W b^2 J^4 .          \tag{19}
\]
Finally \(B_3=2\langle u,H u\rangle\), so
\[
                      \nabla B_3=2H(u)u+4H G H u .
\]
For the first term \(\|H(u)u\|^2\le C\sum_i|u_i|^4\) by (14) and bounded incidence, and \(\|R\|\le C b^2\). Use (1), (16) and (19) to prove the second inequality of (3).

## Not done / not checked

GAP: Independent review of the frequency count, the compressed fourth trace and the law on which each variance inequality is used remains necessary. These are bounds on a fixed linear slice and its restricted integrals. Any Wilson application requires the actual chart and its uniform geometric and measure estimates. There is no statement of physical concentration on a single chart, unconditioned continuum control or mass gap.

## Resume here

Check the projection before the matrix estimates in (5) and (14), the nonzero mean allowed in the sixth-trace proof, and the exact centering used in (11) and (17). Conditioning on an arbitrary subset or on angular labels that break translation invariance can invalidate those centering steps. The \(O(W/t)\) restricted log estimate does not control the error to bounded absolute order if \(W/t\) diverges. A bulk subtraction would require separate control of the next coefficient and of the support outside the chart.
