# YM-R203 | Spectral response to continuous slice observations

## Result

Consider the integrated posterior heat variance of YM-R202 on a finite Wilson box. There are two nonlinear comparisons.

* For any fixed finite family of smooth trial functions, an expected log determinant difference bounds the part detected by the family. The remaining error is a heat approximation error. There is no likelihood divisor or sign assumption in this estimate.
* A changing family with at most as many entries as observed real coordinates gives an exact sum of nonnegative expected prediction gains. The sum equals an endpoint difference **plus** a term from changing the functions. We identify that term and explain why it cannot simply be omitted.

The proposed extension using the excited spectral trace of \(E_1(2sL)\) fails. In the Gaussian calculation the trace is on the space of linear functions, which the heat flow preserves. We test the full excited trace here since such a subspace is generally unavailable for a nonlinear posterior. In its drift the terms connecting the ground state to the other eigenfunctions pay exactly the required heat variance. Transitions among excited states give further terms. Already on an independent unit quaternion, the integrated variance can exceed the entire initial excited trace. The obstruction extends to the ordinary Wilson product at zero coupling and to sufficiently small positive coupling on a fixed box. A circle example rules out a universal multiplicative repair for general compact spins.

## Labels

**conjectured**. Paper argument for the finite observation process. The counterexamples concern a proposed spectral comparison. They do not refute the physical heat profile of YM-R202. No measurement or formal replay.

## Evidence

### 1. The posterior and the quantity to estimate

Take the product of unit quaternion spheres for the links with the smooth strictly positive Wilson density \(\mu\) against product Haar. Write \(X\in\mathbb R^p\) for all real coordinates of the observed spatial links on one time slice, \(N\) for the number of these links, \(p=4N\). Then \(|X|^2=N\). Let \(X_*\) denote their actual random values under \(\mu\), and observe \(\theta_u=uX_*+B_u\) for \(0\le u\le U<\infty\), with \(B\) independent standard Brownian motion. At \(\theta=\theta_u\) the posterior and its mean are
\[
       d\mu_\theta=\frac{e^{\theta\cdot X}\,d\mu}
                              {\int e^{\theta\cdot X}\,d\mu},
              \qquad m=m_\theta=\mathbb E_\theta X.
\]
Indeed the product of increment likelihoods has exponent \(\theta_u\cdot X-u|X|^2/2\), and the second term is constant. Write \(dW_u=d\theta_u-m_{\theta_u}\,du\). In the observation filtration this is a martingale differential with identity quadratic variation per unit time, by conditional expectation of the drift and independence of future Brownian increments. The drift operator on functions of the parameter is
\[
              \mathcal D=\tfrac12\Delta_\theta+m_\theta\cdot\nabla_\theta .
\]
For every fixed bounded function \(g\), differentiating its posterior expectation or using the conditional expectation martingale gives
\[
        d\mathbb E_{\theta_u}g=\operatorname{Cov}_{\theta_u}(g,X)\,dW_u .
                                                                    \tag{1}
\]

Use \(L=L_\theta=d^*d\ge0\) with the ordinary gradient and the posterior adjoint, \(P_s^\theta=e^{-sL_\theta}\), \(s>0\). In sections at a fixed posterior omit \(\theta\) from the notation. Our target is
\[
 B_\theta(s)=\sum_{a=1}^p\|P_s(X_a-m_a)\|_2^2,\qquad
 \mathcal B_U(s)=\int_0^U\mathbb E\,B_{\theta_u}(s)\,du .           \tag{2}
\]
The outside expectation always uses the actual observation law. All results through section 4 also hold for the compact spin examples below.

### 2. A fixed trial family with a nonnegative price

Fix a column \(\phi\) of \(d\) real smooth functions, linearly independent modulo constants. With \(\Gamma(\phi)_{jk}=\nabla\phi_j\cdot\nabla\phi_k\), set
\[
 \begin{aligned}
 A&=\operatorname{Cov}_\theta\phi+2s\,\mathbb E_\theta\Gamma(\phi),
 & C&=\operatorname{Cov}_\theta(\phi,X),\\
 D_a&=\mathbb E_\theta\left[(X_a-m_a)
   \big((\phi-\mathbb E_\theta\phi)(\phi-\mathbb E_\theta\phi)^*
                                     +2s\,\Gamma(\phi)\big)\right],
 & J_\theta&=\operatorname{Tr}(C^* A^{-1}C).
 \end{aligned}
\]
The matrix \(A\) is positive definite by full support. Equation (1) and the product rule give
\(dA=\sum_a D_a\,dW_a-CC^*du\). Thus
\[
 \begin{aligned}
 \Delta_\phi
 &:=\log\det A_0-\mathbb E\log\det A_{\theta_U}\\
 &=\int_0^U \mathbb E\left[
           J_{\theta_u}+\tfrac12\sum_a
                 \|A^{-1/2}D_a A^{-1/2}\|_{\rm F}^2\right]du .
 \end{aligned}                                                      \tag{3}
\]
Here the subscript zero means zero tilt. The log determinant gradient in direction \(D\) is \(\operatorname{Tr}(A^{-1}D)\), with second derivative \(-\operatorname{Tr}(A^{-1}D A^{-1}D)\), giving (3) by Itô's formula. The normalized \(D_a\) have operator norm at most two since \(|X_a-m_a|\le2\). Also \(0\le J_\theta\le\operatorname{Tr}\operatorname{Cov}_\theta X\le N\) by the covariance projection inequality, or the dual formula below. These bounds justify taking expectations in the finite-dimensional identity.

Give scalar functions the energy norm
\[
             \|g\|_s^2=\|g\|_2^2+2s\,\|\nabla g\|_2^2 .
\]
Write \(\Pi_\theta\) for orthogonal projection in this norm onto the span of \(1,\phi_1,\ldots,\phi_d\). Put
\[
                 \eta_\theta=\|(I-\Pi_\theta)P_s^\theta\|_{2\to2}.
\]
Then
\[
 \boxed{\displaystyle
 \sqrt{\mathcal B_U(s)}
       \le \sqrt{\Delta_\phi}
           +\left[\int_0^U\mathbb E\big[
                \eta_{\theta_u}^2\operatorname{Tr}
                      \operatorname{Cov}_{\theta_u}X\big]\,du\right]^{1/2}.}
                                                                    \tag{4}
\]
To prove it, the squared dual norm of \(g\mapsto\langle X_a-m_a,g\rangle\) on the trial span is \(C_{\cdot a}^* A^{-1} C_{\cdot a}\), by centering the trial functions and optimizing their coefficients. Also \(\|P_s h\|_s\le\|h\|_2\) by \((1+2s\lambda)e^{-2s\lambda}\le1\). For a unit test \(h\), split \(P_s h\) by \(\Pi_\theta\) and its complement. The first term in the pairing with \(X_a-m_a\) is bounded by the trial dual norm and the second by \(\eta_\theta\|X_a-m_a\|_2\). Take the supremum using self-adjointness, then the triangle inequality in the squared sum and integral, and apply (3).

In particular \(\eta_\theta\le1\). If the trial span contains all eigenfunctions of \(L_\theta\) below \(\Lambda\), then \(\eta_\theta\le e^{-s\Lambda}\). The residual is orthogonal to those low modes in both norms. Its energy norm is bounded by that of \(P_s\) applied to the high part of the input, at most \(\sqrt{1+2s\Lambda}\,e^{-s\Lambda}\) times the input norm. Passing to its ordinary norm divides by at least \(\sqrt{1+2s\Lambda}\). For a uniform bound \(\eta_\theta\le\eta\), the error in (4) is at most
\[
                 \eta\sqrt{p\log(1+NU/p)} .
\]
Indeed the posterior mean minimizes square loss. The linear predictor \(N\theta_u/(p+Nu)\) has mean square loss \(Np/(p+Nu)\), giving this integral.

This is a sufficient comparison in terms of two new estimates. The trial family must approximate the heat images at small total error, and its endpoint cost must be small. Taking more functions can make the extra squares in (3) expensive. Neither property follows from the other.

### 3. An exact expression with changing functions

For each reference tilt \(w\) let
\[
 M_s(w)=\operatorname{Cov}_w(P_s^w X),\qquad
 Z_w=M_s(w)^{-1/2}P_{2s}^w X,\qquad
 V(w,\theta)=\operatorname{Tr}\operatorname{Cov}_\theta Z_w .
\]
These matrices \(M_s\) are positive definite at finite \(s\) by injectivity of the heat flow and linear independence of the coordinates modulo constants on the full product. Self-adjointness and contractivity give
\[
 \operatorname{Cov}_w Z_w\preceq I,\qquad
 \|\operatorname{Cov}_w(Z_w,X)\|_{\rm F}^2=\operatorname{Tr} M_s(w)=B_w(s),
 \qquad
 V(w,w)=\operatorname{Tr}\big(M_s(w)^{-1}M_{2s}(w)\big)\le p .
                                                                    \tag{5}
\]
Indeed \(\operatorname{Cov}_w(P_{2s}^w X,X)=M_s(w)\). There is no truncation to a low eigenspace.

For a deterministic partition \(0=u_0<\cdots<u_l=U\) abbreviate \(\vartheta_k=\theta_{u_k}\). Each expected difference in the first line below is nonnegative.
\[
 \begin{aligned}
 \mathcal B_U(s)
   &=\lim_{\max\Delta u_k\to0}
       \sum_{k=0}^{l-1}\mathbb E
                    [V(\vartheta_k,\vartheta_k)-V(\vartheta_k,\vartheta_{k+1})]\\
   &=V(0,0)-\mathbb E V(\theta_U,\theta_U)\\
   &\quad+\lim_{\max\Delta u_k\to0}
       \sum_{k=0}^{l-1}\mathbb E
               [V(\vartheta_{k+1},\vartheta_{k+1})-V(\vartheta_k,\vartheta_{k+1})].
 \end{aligned}                                                      \tag{6}
\]
Freeze \(Z_{\vartheta_k}\) at the start of an interval. The expected variance difference is the expected squared change of its posterior mean, by conditional total variance. Equation (1) identifies it with
\[
         \int_{u_k}^{u_{k+1}}\mathbb E
           \|\operatorname{Cov}_{\theta_v}(Z_{\vartheta_k},X)\|_{\rm F}^2\,dv .
\]
For two tilts the density ratio is bounded above by \(\exp(2\sqrt N|\theta-w|)\). Minimizing mean square over constants gives
\(\operatorname{Cov}_\theta Z_w\preceq\exp(2\sqrt N|\theta-w|)I\).
By Cauchy–Schwarz the squared Frobenius norm in the integral is at most \(N\) times this exponential. The supremum of the exponential over the finite observation interval has finite expectation, by the bounded drift in the data representation and Gaussian tails for each Brownian coordinate maximum. Continuity of \(P_s^\theta X\) in the tilt follows, for example, from the bounded potential perturbations in section 4 on compact sets of parameters. Dominated convergence and (5) prove the first line of (6). The remaining lines are algebraic telescoping.

This calculation keeps track of the extra term from changing the functions. The endpoint by itself is at most \(p\) in magnitude. Even a bounded endpoint would not control the sum without information on the extra term.

### 4. Differentiating the excited spectral trace

Write \(\ell=\log(d\mu_\theta/dx)\) for log density against Haar, \(\psi=e^{\ell/2}\) and use \(\Delta=\operatorname{div}\nabla\le0\). Unitary conjugation gives
\[
 H=\psi L\psi^{-1}=-\Delta+\tfrac14|\nabla\ell|^2+\tfrac12\Delta\ell ,
 \qquad H\psi=0 .
\]
The posterior density is a martingale with noise coefficient \((X-m)\psi^2\), so
\[
         d\psi=\tfrac12(X-m)\cdot dW\,\psi
                          -\tfrac18|X-m|^2\psi\,du .
\]
The operator derivatives in (7) are multiplication operators.
\[
       A_a^{\rm op}=\partial_{\theta_a}H=-\tfrac12 L X_a,\qquad
       R=\mathcal D H=\tfrac14\sum_a|\nabla X_a|^2-\tfrac12 m\cdot L X.
                                                                    \tag{7}
\]
The Laplacian term in \(H\) is fixed. Its potential and parameter derivatives are smooth and bounded on each compact set of tilts.

Let \(g_i\) be a real orthonormal eigenbasis in the posterior space with \(g_0=1,\ Lg_i=\lambda_i g_i\). The product is connected, so \(\lambda_0=0\) is simple. Matrix entries of (7) are taken in \(\psi g_i\), with \(A_{ij}^{\rm op}\) a vector over the observed coordinates. Set
\[
 x_{ij}=\mathbb E_\theta[(X-m)g_i g_j],\qquad
 d_{ij}=\mathbb E_\theta[g_i\,\nabla X\cdot\nabla g_j],
 \qquad \delta_{ij}=\lambda_j-\lambda_i.
\]
Integration by parts gives
\[
 \begin{aligned}
 d_{ij}-d_{ji}&=\delta_{ij}x_{ij},&
 A_{ij}^{\rm op}&=-\tfrac12(d_{ij}+d_{ji}),\\
 R_{ii}&=\sum_j\left[\tfrac14\delta_{ij}|x_{ij}|^2+
                                      x_{ij}\cdot d_{ji}\right].
 \end{aligned}                                                      \tag{8}
\]
For the first line, subtract the two eigenvalue equations paired against the product of the other eigenfunction and \(X-m\), and apply the product rule to \(L X\) in its weak form. For the last line the sum of \(\delta_{ij}|x_{ij}|^2\) is \(\mathbb E_\theta[g_i^2\sum_a|\nabla X_a|^2]\). This follows by subtracting \(\lambda_i\|(X-m)g_i\|^2\) from the gradient norm squared of \((X-m)g_i\) and testing the equation for \(g_i\) against \(|X-m|^2 g_i\). The remaining sum is
\(\mathbb E_\theta[g_i(X-m)\cdot(\nabla X\cdot\nabla g_i)]\).
Use \(\sum_a X_a\nabla X_a=0\) and integrate by parts to obtain the second term of \(R_{ii}\).

For \(\lambda>0\) put
\[
     F(\lambda)=E_1(2s\lambda)
            =\int_{2s}^\infty e^{-r\lambda}\,\frac{dr}{r},\quad
     F'(\lambda)=-e^{-2s\lambda}/\lambda,\quad
     \mathcal T_s(\theta)=\sum_{i>0}F(\lambda_i).
\]
This trace omits the ground state. Write \(F'_i=F'(\lambda_i)\) and
\(\beta_{ij}=(F'_i-F'_j)/(\lambda_i-\lambda_j)\) for unequal positive levels, \(F''(\lambda_i)\) for equal ones. The formula for the drift is
\[
 \mathcal D\mathcal T_s
  =\sum_{i>0} F'_i\left[R_{ii}
                 +\frac{|A_{0i}^{\rm op}|^2}{\lambda_i}\right]
            +\tfrac12\sum_{i,j>0}\beta_{ij}|A_{ij}^{\rm op}|^2 .     \tag{9}
\]
In particular the double sum in (9) is nonnegative.

Here are details concerning the zero eigenvalue and convergence. First differentiate \(\operatorname{Tr}e^{-rH}-1\) at fixed \(r\). The derivative of the exponential in direction \(A\) is
\(-\int_0^r e^{-(r-v)H} A e^{-vH}\,dv\), obtained by differentiating the product of the two semigroups at complementary times. For the trace, cyclicity gives the first derivative \(-r\operatorname{Tr}(e^{-rH} A)\). A second differentiation in the eigenbasis gives the divided difference of the derivative of \(e^{-r\lambda}\), with its continuous value on equal levels. The drift has the factor \(1/2\) on this second derivative. These differentiations use bounded perturbations of a compact-manifold Laplacian. For positive times the traces converge absolutely, as seen by putting the longest time factor in trace norm and using the operator norm on the others. The unperturbed sphere heat trace is finite by the polynomial multiplicities and quadratic eigenvalues of spherical harmonics, and a bounded potential shifts ordered eigenvalues by at most its supremum norm.

In this finite-\(r\) formula \(A_{00}^{\rm op}=0\). Also \(d_{i0}=0\), \(d_{0i}=\lambda_i x_{0i}\), whence
\[
      R_{00}=\tfrac14\sum_{i>0}\lambda_i |x_{0i}|^2
                =\sum_{i>0}|A_{0i}^{\rm op}|^2/\lambda_i .
\]
All terms multiplying the derivative at zero therefore cancel before integrating in \(r\). The remaining mixed terms give exactly the additional \(0i\) term in (9). Locally the positive spectrum is separated from zero by continuity of ordered eigenvalues and simplicity of the zero mode. The surviving terms decay exponentially in \(r\) up to polynomial factors, uniformly on a compact neighborhood. For example the excited divided difference is bounded by \(r^2(e^{-r\lambda_i}+e^{-r\lambda_j})\), and each row sum of \(|A_{ij}^{\rm op}|^2\) is bounded by the sum of the squared multiplier norms. The same cancellation for a single second derivative follows by differentiating the simple ground eigenvalue, or by the displayed computation coordinate by coordinate with \(\tfrac12\partial_{\theta_a}^2 H=\tfrac14|\nabla X_a|^2\). This justifies differentiation under the integral and proves (9).

Substitute (8). For an unordered pair with \(\lambda_i\ne\lambda_j\), the combined contribution is
\[
             \frac{F'_i |d_{ji}|^2-F'_j |d_{ij}|^2}
                         {\lambda_i-\lambda_j}.                    \tag{10}
\]
Take \(F'_0=0\) in this expression only, following the cancellation in (9). Indeed \(A_{ij}^{\rm op}=-d_{ji}-\delta_{ij}x_{ij}/2\), and expanding the square gives (10). For a repeated positive eigenvalue keep the **ordered** pairs including the diagonal, each with contribution
\[
                  F'_i\,x_{ij}\cdot d_{ji}
                             +\tfrac12 F''(\lambda_i)|d_{ji}|^2 .
\]
One may always use (9) to avoid small denominators. Regrouping (8) is absolutely justified since \(\sum_j|d_{ji}|^2\le C\lambda_i\) by bounded gradients, \(\sum_j |x_{ij}|^2\le 4N\), and the energy identity in (8) bounds the sum with \(|\delta_{ij}|\) by \(C(1+\lambda_i)\).

In particular each pair \(0,i\) contributes
\(-e^{-2s\lambda_i}|x_{0i}|^2\). Their sum is exactly \(-B_\theta(s)\). Formula (10) and the repeated-level terms show what else a spectral telescope would have to control.

### 5. A compact calculation of the extra terms

Take a single uniform spin \(y\in S^b\) and observe all \(b+1\) coordinates, with \(b=3\) or \(1\). Rotate a tilt of length \(r\) to the first coordinate. The conjugated operator is
\[
          H_r=-\Delta-\tfrac b2 r y_1+\tfrac14 r^2(1-y_1^2).
\]
At zero tilt the first positive eigenvalue is \(b\), with orthonormal eigenfunctions \(v_j=\sqrt{b+1}\,y_j\). Degree two has eigenvalue \(2(b+1)\), from restriction of harmonic homogeneous polynomials to the sphere. The first cluster has eigenvalues
\[
   \lambda_j(r)=b+c_j r^2+O(r^3),\qquad
 \begin{array}{c|cc}
 b & c_1 & c_j,\ j>1\\ \hline
 3 & 1/5 & 2/15\\
 1 & 1/6 & 1/6
 \end{array}                                                        \tag{11}
\]
with the indicated parallel and transverse multiplicities.

For detail, multiplication by \(y_1\) takes a degree-one eigenfunction into degrees zero and two. Put \(a_j=\|y_1 v_j\|^2,\ b_j=|\langle1,y_1 v_j\rangle|^2\). Then
\[
      c_j=\tfrac14(1-a_j)
                    +\tfrac{b^2}{4}\left(\frac{b_j}{b}
                              -\frac{a_j-b_j}{b+2}\right).
\]
Indeed in the eigenvalue equation solve the complementary component to first order by applying the inverse of \(b-(-\Delta)\) off the first cluster to the linear perturbation of the cluster vector. Substitution gives the displayed second-order term. The inverse on that complement stays bounded for nearby eigenvalues and small \(r\) by the Neumann series. The first-order block is zero and the second-order matrix is diagonal by reflection symmetries. Equivalently, restrict to functions invariant under all orthogonal transformations fixing the first unit vector, including reflections, for the parallel eigenfunction, or to functions odd in coordinate \(j>1\) for the corresponding transverse one. Each contains just one first-level vector at zero, so the local equation is a simple scalar equation with analytic eigenvalue and eigenprojection by the same complementary inverse and the implicit function theorem. The moments are \(a_1=3/(b+3),\ a_j=1/(b+3)\) for \(j>1\), \(b_1=1/(b+1),\ b_j=0\) otherwise. They follow by rotating two coordinates by \(45\) degrees, giving \(\mathbb E y_1^4=3\mathbb E y_1^2 y_2^2\), and using \(\sum_j y_j^2=1\).

For the quaternion case and any fixed sufficiently small \(r>0\), the lowest positive cluster is transverse and its derivative in \(r\) is nonzero by (11). In (9) the diagonal second-derivative term for a normalized transverse eigenvector is at least \(\tfrac12 F''(\lambda_j)|\lambda_j'(r)|^2\), by differentiating its eigenvalue equation in the radial direction. This is at least \(c(r)s\, e^{-2s\lambda_j}\) for large \(s\). The other terms of the double sum are nonnegative. The first sum is bounded in magnitude by \(C(r)e^{-2s\lambda_j}\) for \(s\ge1\), by bounded multipliers and convergence of the heat trace. Thus the excited trace has **positive** observation drift at this tilt for sufficiently large \(s\), although the ground-pair contribution is negative.

The term in the last line of (6) can have either sign as well. At fixed \(U>0\) and \(s\downarrow0\), both endpoint values of \(V\) tend to \(p\) by (5) and invertibility of \(\operatorname{Cov}_\theta X\). Meanwhile \(\mathcal B_U(s)\) tends to the strictly positive integrated posterior variance, so the extra term is positive. For the other sign take a quaternion and start at zero tilt. By symmetry \(M_s\) is diagonal along axis one. In each coordinate its entry is
\[
        a_j(r,s)=w_j(r)e^{-2s\lambda_j(r)}+O(r^2e^{-14s})
\]
near zero, where \(w_j(0)=1/4\) and \(w_j(r)\) stays bounded below. Indeed the centered coordinate has no ground component, its projection off the first cluster has norm \(O(r)\) by smoothness of the cluster projection, and the higher spectrum is at least seven for small \(r\). The corresponding ratio \(a_j(r,2s)/a_j(r,s)\) differs from \(e^{-2s\lambda_j(r)}\) by \(O(r^2e^{-14s})\), using the leading term as a lower bound in the denominator. Write \(V_*(\theta)=V(\theta,\theta)\). Summing these ratios and using (11) gives
\[
              \mathcal D V_*(0)=-\tfrac{24}{5}s\,e^{-6s}
                                       +O(e^{-14s}) .
\]
The factor four in applying \(\tfrac12\Delta_\theta\) to \(r^2\) is the dimension of the observation. Since \(B_0(s)=e^{-6s}\), the derivative at \(U=0\) of the last line of (6) is \(B_0(s)+\mathcal D V_*(0)<0\) for large \(s\). The local derivative follows by the smoothness near zero and the bound \(0\le V_*\le p\) outside that neighborhood. This gives a negative term for small positive \(U\).

### 6. Failure of an integrated trace comparison on Wilson links

Fix any finite \(U>0\). For one uniform quaternion,
\[
     \liminf_{s\to\infty} s e^{6s}\,\mathcal B_U(s)\ \ge\ \frac{55}{32},
           \qquad
     \lim_{s\to\infty} s e^{6s}\,\mathcal T_s(0)=\frac23 .            \tag{12}
\]
For the first assertion put \(u=v/s\) in (2). At that observation time the tilt has the law of
\((v/s)X_*+\sqrt{v/s}\,G\) with \(G\) a standard four-dimensional Gaussian independent of \(X_*\). At each fixed \(v,G,X_*\), \(s r^2\to v|G|^2\). Keep just the first cluster in the nonnegative heat sum. Each weight tends to \(1/4\) by continuity and rotational invariance. Fatou on the product of \(dv\) and the two probability laws, with the indicator \(v\le sU\), gives the lower bound
\[
    \frac14\sum_{j=1}^4\int_0^\infty
                    (1+4c_j v)^{-2}\,dv
      =\frac14\left(\frac54+3\frac{15}{8}\right)=\frac{55}{32}.
\]
The integrand is the elementary Gaussian integral of \(e^{-2c_j v |G|^2}\). The second assertion follows from the first multiplicity four and \(E_1(x)\sim e^{-x}/x\), obtained by shifting the lower limit in its defining integral and using dominated convergence. Higher levels are exponentially smaller by the heat trace bound.

Take now a fixed periodic Wilson box at \(t=0\), with \(N\) observed spatial links. The posterior factors over links. The heat sum in (2) is \(N\) times the single-link sum, since a single-coordinate test evolves on its own factor. All modes supported only on the unobserved links persist in the full product at every tilt. Their entire excited trace is also the trace of the cut operator with the observed slice fixed. Thus the decrease from the initial trace to either the expected posterior trace at \(U\) or the cut trace is bounded above by the initial trace minus that of the unobserved factors alone. This last difference is
\[
                  \left(\tfrac23+o(1)\right)N\, e^{-6s}/s .
\]
Indeed exactly \(4N\) first eigenvectors in the product involve an observed link, and all other eigenvalues above the first cluster are separated by a fixed gap. Consequently the putative coefficient-one upper bound for \(\mathcal B_U(s)\) fails. The ratio of the integrated variance to this positive difference has limit inferior at least \(165/64\). The same obstruction applies to an integral over all \(u\) against the cut comparison, since the integrand is nonnegative.

The strict failure at a sufficiently large **fixed** \(s\) persists at small positive Wilson coupling on that box. At fixed tilt or fixed boundary data the potentials and eigenvalues vary continuously with the coupling, with locally uniform heat trace bounds. For the expectation at \(U\), integrate over the initial field against Haar with its continuous positive density and over a fixed standard Gaussian in the channel. Nonnegativity and Fatou give lower semicontinuity of the expected posterior trace and of the integrated variance. The initial trace is continuous. This suffices for strict failure, and the conditional cut comparison follows in the same way. For finiteness of the finite-\(U\) expectation, (7) and the potential formula give \(H\ge-\Delta-C(1+|\theta|)\) on a compact coupling range. The gap is at least the Haar gap times \(e^{-\operatorname{osc}\ell}\), by bounding the gradient integral below and the minimum mean squared deviation from constants above by density comparison. Here \(\operatorname{osc}\ell=\sup\ell-\inf\ell\le C(1+|\theta|)\). The count of levels shifted down from Haar eigenvalues at most \(2C(1+|\theta|)+2\) grows at most polynomially by the sphere spectra. Each of them contributes at most \(C_s(1+|\theta|)\) by the gap and the logarithmic divergence of \(E_1\) at zero. The remaining tail is bounded by the Haar heat trace at a reduced time. This gives an integrable polynomial bound.

For a uniform circle and the two real observed coordinates, (11) gives a stronger obstruction to generalizing a constant times this trace. For \(|\theta|\le1/\sqrt{s}\), the first cluster contributes at least \(c e^{-2s}\) to \(B_\theta(s)\) for large \(s\). For \(1/s\le u\le U\) the two-dimensional observation density conditional on the true spin is
\[
        (2\pi u)^{-1}\exp[-|\theta-uX_*|^2/(2u)] .
\]
On this disk the exponent is bounded below by \(-(1+\sqrt U)^2/2\). The event therefore has probability at least \(c_U/(su)\). Integration gives \(\mathcal B_U(s)\ge c'_U e^{-2s}\log(sU)/s\), whereas the initial excited trace is asymptotic to \(e^{-2s}/s\). This excludes any universal fixed multiple of the initial trace for these compact spins.

## Not done / not checked

GAP: the comparisons do not prove a small value of (2) for physical Wilson boxes. The sign and size of the excited-state terms in (9)–(10), the cost of changing functions in (6), and the simultaneous bounds required by (4) are distinct open estimates. The counterexamples use fixed volume and long heat time. They do not preclude a more specific estimate at weak bare coupling on growing boxes, nor an upper bound with other terms. There is no mass-gap conclusion.

## Resume here

Look for a family that captures the slow posterior heat images in (4) while retaining a small determinant decrease. The error and the determinant are both costs of the same choice of functions. A test of changes in the spectral trace alone must account for the contributions of excited states.
