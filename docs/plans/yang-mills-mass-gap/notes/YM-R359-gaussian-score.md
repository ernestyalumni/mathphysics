# YM-R359 | A two-sided pressure comparison by transporting a cutoff Gaussian

## Result

Use the four-dimensional periodic fundamental \(SU(2)\) Wilson action and the counting metrics of YM-R351 and YM-R358. The integer periods satisfy \(b\le N_i\le2b,\ W=\prod_i N_i\). Write \(D\) for the ordinary scalar Laplacian on the ordinary mean-zero transverse slice \(\mathscr V\), \(q=\dim \mathscr V=9(W-1)\), and \([u]_5=W^{-1/5}\|u\|_5\) with counting norms. At any fixed angular tuple \(a\) in the domain of YM-R351 (1), let \(S_a(v),J(a,v)\) be the action and absolute Jacobian of that chart. Use its full fifth-norm domain \(\mathcal B_5=\{v\in\mathscr V:\ b[v]_5<\epsilon\}\), with small fixed chart constants. Set \(Q=S_a''(0),\ G=Q^{-1}\) and
\[
 \begin{aligned}
   Y_N(t,a)&=\int_{\mathcal B_5}
       e^{-t(S_a(v)-S_a(0))}\frac{J(a,v)}{J(a,0)}\,dv,\qquad
      G_N(t,a)=\frac{(2\pi/t)^{q/2}}{\sqrt{\det Q}} .
 \end{aligned}
\]
We propose that for sufficiently small fixed \(c_0>0\), sufficiently large \(t\) and every integer \(b_*\le b\le c_0\sqrt t\),
\[
 \boxed{\displaystyle
       \left|\log\frac{Y_N(t,a)}{G_N(t,a)}
                        -\frac Wt\beta_N(a)\right|\le C W/t^2 .}    \tag{1}
\]
Here \(\beta_N(a)\) is the **finite-volume, fixed-background** first coefficient of YM-R327 (19). The error is uniform on the angular domain. At \(b\) of order \(\sqrt t\) this gives an absolute \(O(1)\) error after subtracting that coefficient. Replacing it by a common coefficient or estimating a weighted angular integral costs a separate error.

The proof uses one test probability, the image of a cutoff Gaussian under the change in YM-R358. The test has relative entropy at most \(C W/t^2\) with respect to the normalized true transverse law. This supplies both directions of (1).

## Labels

**conjectured**. Paper calculation conditional on the deterministic fifth-norm chart and differentiated row estimates of YM-R351, the Fourier coefficients of YM-R327 and the Gaussian cancellation of YM-R358. The entropy comparison, support, moment bounds and remainder estimates are given below. The actual Wilson coverage probability is unnecessary for this fixed-background calculation. No measurements or formal replay.

## Evidence

### 1. Scaling and the transport

Write \(\lambda=t^{-1/2}\), \(x=v/\lambda\), and let \(\nu\) be the probability with potential
\[
 V(x)=\lambda^{-2}(S_a(\lambda x)-S_a(0))-\mathcal R(\lambda x),
 \qquad \mathcal R(v)=\log J(a,v)-\log J(a,0)
\]
on \(\Omega=\{x:\lambda b[x]_5<\epsilon\}\subset\mathscr V\). Its normalizer divided by that of the centered Gaussian \(g\) on the slice with precision \(Q\) is \(Y_N/G_N\), since scaling gives the same volume factor. By YM-R351 (2) and \(\|D^{-1}\|\le C b^2\),
\[
             V''\succeq cD,\qquad cD\preceq Q\preceq C D            \tag{2}
\]
for small enough \(c_0\). The Hessian correction from \(\mathcal R\) has norm \(O(\lambda^2)\).

Use the homogeneous action and log Jacobian terms \(S_j,J_j\) at zero with factorials included, and put
\[
 \begin{gathered}
 B=G D,\quad C_3=S_3,\quad H(y)=C_3''(y),\quad R=S_4-J_2,\quad
                         T=S_5-J_3,\\
 U(y)=B\int_0^\infty e^{-sD}\nabla C_3(e^{-sD}y)\,ds,\qquad
 Y(y)=U'(y),\qquad \mathcal T(y)=y-\lambda U(y).
 \end{gathered}
\]
The operator \(Y(y)\) is distinct from the scalar integral \(Y_N\). The insertion of \(B\) on the output gives \(\langle Q y,U\rangle=C_3(y)\) and \({\rm Tr}\,Y(y)=0\) by YM-R358. With
\[
   \Theta=R-\langle\nabla C_3,U\rangle
                   +\tfrac12\langle U,Q U\rangle+\tfrac12{\rm Tr}(Y^2)
\]
the remaining input from that note is
\[
        \mathbb E_g\Theta=-W\beta_N(a),\qquad
                       \mathbb E_g\|D^{-1/2}\nabla\Theta\|_2^2
                                                      \le C W.       \tag{3}
\]

### 2. The transport is small in three operator norms

We prove for every \(y\in\mathscr V\)
\[
 \|Y(y)\|_{2\to2}+\|Y(y)\|_{5\to5}
            +\|D^{1/2}Y(y)D^{-1/2}\|_{2\to2}
                     \le C b^{1/5}\|y\|_5\le C' b[y]_5 .           \tag{4}
\]
All norms are counting norms. In Fourier variables write \(\rho_k^2=\sum_i|1-e^{\mathrm i k_i}|^2\), with \(k_i=2\pi j_i/N_i\). The ordinary transverse projection \(P\), zero at the constant mode, and \(B\) extended by zero off the slice are uniformly bounded on both \(\ell^2\) and \(\ell^5\). For \(P\) this follows from the order-zero kernels of YM-R351 Section 3. For \(B\), use \(Q=\iota^* H_a\iota\) on the slice, with \(H_a\) the action Hessian on ambient links at the constant configuration. Away from the low modes \(\rho_k<C_1/b\) one can use the full component matrix
\[
     \mathcal Q(k)=P_k H_a(k)P_k+\rho_k^2(I-P_k),
         \qquad B(k)=\rho_k^2 P_k\mathcal Q(k)^{-1}P_k.
\]
Here \(P_k=(I-zz^*/|z|^2)\otimes I_3,\ z_i=1-e^{\mathrm i k_i}\). At zero background the transverse Hessian is \(\rho_k^2 I\). For \(\rho_k\ge C_1/b\) its change is \(O(\rho_k/b+b^{-2})\) by the local face formula of YM-R326 (4), valid also on continuous angles by the same product rule. Thus for \(C_1\) large, \(\mathcal Q\) has inverse of norm \(C\rho_k^{-2}\) on this region. Its derivatives of order \(j\le6\) cost \(C_j\rho_k^{2-j}\) before inversion. Indeed the linearized face is \(O(\rho_k+1/b)\), higher angle derivatives are bounded, the constant face deviation is \(O(b^{-2})\), and the derivative costs of \(P_k\) are \(C_j\rho_k^{-j}\). This yields \(\|\partial^j B(k)\|\le C_j\rho_k^{-j}\). At grid modes with \(\rho_k<C_1/b\) the symbol is bounded by (2) and zero at zero. There are at most \(C(1+C_1)^4\) such modes since \(N_i\le2b\). A projection onto one scalar Fourier mode has norm one in each counting \(\ell^p\) by Hölder, so they can be treated individually. The annular kernel proof and first-difference argument of YM-R351 (11), followed by its fifth-norm estimate, apply to this multiplier too.

For scalar heat on the full torus write \(\Delta\) for the positive scalar Laplacian, acting componentwise. Up to \(s=b^2\),
\[
 \|\nabla^j e^{-s\Delta}\|_{p\to q'}
       \le C(1+s)^{-j/2-2(1/p-1/q')}
          \qquad (j=0,1,\ 1\le p\le q'\le\infty).
                                                                    \tag{5}
\]
For \(j=0\) the heat kernel has mass one and maximum \(C(1+s)^{-2}\) by the normalized Fourier sum, giving the bounds by Young's inequality. One difference costs \(C(1+s)^{-1/2}\) in first norm by shifting one Poisson count as in YM-R339 Section 5 and splitting heat time. For \(s\ge b^2\), on mean-zero inputs use the same bound with \(1+s\) replaced by \(b^2\) and the factor \(C e^{-c s/b^2}\). For instance the centered kernel has maximum \(C W^{-1}e^{-c s/b^2}\) and a first difference costs an additional \(C/b\) by the nonzero Fourier sum. On general inputs without a difference we can subtract the constant output whenever a mean-zero projection follows. The heat on \(\mathscr V\) is the restriction of this scalar heat.

For \(y_s=e^{-sD}y,\ p_s=e^{-sD}p\), the vector \(H(y_s)p_s\) is the projection of a finite sum of local products. At zero background there is one ordinary first difference on one of the three slots by the Wilson curl formula of YM-R325 Section 5. At the current \(a\) there is also an error with no differences and coefficients \(O(1/b)\). Fixed shifts of individual inputs are harmless. For the unweighted \(p=2,5\) operator norms in (4), use the product of one fifth norm and one input norm, then (5) with heat smoothing exponent \(2/5\) to the output norm. A difference on either input or on the output costs one additional half power, and a coefficient \(1/b\) gives the same bound through \(b^2\). Thus the integrand is bounded by the two input norms times \(C(1+s)^{-9/10}\) through \(b^2\), then \(C b^{-9/5}e^{-c s/b^2}\). Both integrals are \(O(b^{1/5})\). The projection and \(B\) can be applied to the output at the end.

For the last norm in (4), estimate one difference of the output in second norm with input \(p\) measured by \(\|\nabla p\|_2\). When the Wilson difference is on \(p_s\), apply (5) with the output difference and \(\|\nabla p_s\|_2\le\|\nabla p\|_2\). The coefficient \(1/b\) uses \(b^{-1}\|p\|_2\le C\|\nabla p\|_2\). A Wilson difference on \(y_s\) can be moved onto the output and \(p_s\) by the discrete product rule. It remains to treat terms with two differences on the output. In second norm these cost at most a constant times
\[
               \left\|\int_0^\infty
                           \Delta e^{-s\Delta}(y_s p_s)\,ds\right\|_2
\]
for each scalar product of possibly translated entries. Indeed the two-difference multiplier divided by the scalar Laplacian is bounded on all nonzero frequencies. For this calculation the projection may be placed after the integral. The product identity gives
\[
 \begin{aligned}
 2\int_0^\infty\Delta e^{-s\Delta}(y_s p_s)\,ds
   &=y p+\int_0^\infty e^{-s\Delta}
      \big(\Delta(y_s p_s)-(\Delta y_s)p_s-y_s\Delta p_s\big)\,ds .
 \end{aligned}                                                       \tag{6}
\]
Differentiate \(e^{-s\Delta}(y_s p_s)\) and use decay of both mean-zero entries. The bracket is a sum of products of first differences on the two inputs, with signs and fixed shifts. The first term costs \(\|y\|_5\|p\|_{10/3}\le C b^{1/5}\|y\|_5\|\nabla p\|_2\) by the ordinary fourth-norm Sobolev inequality and Hölder. For the integral, the product is in \(\ell^{10/7}\), with a factor \(C(1+s)^{-1/2}\) from the difference on \(y_s\), and \(\|\nabla p_s\|_2\le\|\nabla p\|_2\). The output heat costs \(C(1+s)^{-2/5}\) up to \(b^2\). Above that time its general-input norm is \(O(b^{-4/5})\) and both differenced inputs have exponential tails in \(s/b^2\), including the factor \(C/b\) on the \(y\) input. This proves the same integrated bound as before. Equation (6) avoids an extra logarithm from estimating the two output differences separately in absolute value at each heat time. This completes (4).

Fix \(\eta>0\) sufficiently small compared to \(\epsilon\) and the constants in (4). On the convex set \(\Omega_\eta=\{y:\lambda b[y]_5<\eta\}\) the three norms of \(\lambda Y\) are each at most \(1/4\). The map \(\mathcal T\) is injective there by integrating its derivative on segments, has positive determinant and is a diffeomorphism onto its open image. The fifth norm bound and \(U(0)=0\) give \(\mathcal T(\Omega_\eta)\subset\Omega\). For the determinant, \(\lambda Y\) has spectrum in the disk of radius \(1/4\). Real eigenvalues give positive factors and nonreal ones occur in conjugate pairs. Fix the chart parameters first and all constants in (4) and (5) using only the zero-field background bounds. Then take \(\eta\le 8\epsilon/9\) so small that the last estimate of (4) times \(\lambda\) is at most \(1/4\) on this region. Only after that choose \(c_0\) in (2) and (7), a fixed tail power sufficiently large for the polynomial bounds below, and finally the lower threshold on \(t\). All segments \(y-\sigma\lambda U(y)\), \(0\le\sigma\le1\), are inside \(\Omega\) as well. The inverse derivative has operator norm at most two in the \(D^{1/2}\) metric.

### 3. A cutoff and a finite-dimensional entropy comparison

Choose a smooth cutoff \(\chi\) of \(\lambda b[y]_5\), valued in \([0,1]\), equal to one through \(\eta/2\) and zero from \(3\eta/4\) onward. It is even and continuously differentiable, including at zero by the constant region. Write \(Z_\chi=\mathbb E_g\chi^2,\ dg_\chi=\chi^2 dg/Z_\chi\). By shrinking \(c_0\) after fixing \(\eta\), for every fixed \(m>0\) we have
\[
 \Pr_g\{\lambda b[y]_5>\eta/2\}\le C_m t^{-m},\qquad
          |Z_\chi-1|+\mathbb E_g\|D^{-1/2}\nabla\chi\|_2^2
                                                       \le C'_m t^{-m}.
                                                                    \tag{7}
\]
Indeed the Gaussian coordinates have uniformly bounded moments of every fixed order, since \(G\preceq C D^{-1}\) and the scalar inverse has bounded diagonal in four dimensions. Hence \(\lambda b\mathbb E_g([y]_5)\le C c_0\), taken smaller than \(\eta/4\). The Lipschitz constant of \(\lambda b[y]_5\) in the \(D^{1/2}\) metric is at most \(C\lambda b W^{-1/5}\le C t^{-2/5}\), using \(\|p\|_5\le\|p\|_4\le C\|\nabla p\|_2\) on the slice. The same holds in the \(Q^{1/2}\) metric. For a centered Gaussian Lipschitz observable of constant \(K\) in that metric its \(2^j\)-th norm is at most \(C_j K\) for fixed \(j\). To see this, start with the Gaussian variance bound and apply it to powers \(|f-\mathbb E f|^p\) of the centered observable. For power \(p\), \(\mathbb E |f|^{2p}\) is bounded by \((\mathbb E |f|^p)^2+p^2 K^2\mathbb E |f|^{2p-2}\). Absorb by Hölder and iterate. Smooth approximation or truncation gives the bound for Lipschitz tests from the Gaussian variance inequality. Taking high fixed moments proves (7), including the derivative bound by the support of the cutoff derivative.

We use the following entropy inequality on an open bounded convex domain in a finite real Euclidean space. Suppose the normalized positive density \(p\) has bounded potential \(V\in C^2(\Omega)\) on the open domain with \(V''\succeq cD\), \(D\) positive definite. For a continuously differentiable probability density \(q_0\) of compact support inside the domain,
\[
 {\rm Ent}(q_0\mid p)=\int q_0\log(q_0/p)
       \le \frac1{2c}\int_{q_0>0} q_0
                       \|D^{-1/2}\nabla\log(q_0/p)\|^2.            \tag{8}
\]
In our application boundedness for a fixed box follows from compactness of the local group for the action and \(|\mathcal R(v)|\le C\|v\|_2^2\) by YM-R351 (2) and vanishing of its linear term. There is no uniform bound in dimension needed for \(V\) itself. Here is a proof for these hypotheses to specify the boundary convention. In fixed orthonormal coordinates map \(q_0\) to \(p\) successively by increasing conditional quantiles. At the first coordinate use the source distribution function followed by the target inverse distribution function. At coordinate \(i\) fix the preceding source coordinates and their already mapped target coordinates, then apply the corresponding construction to the conditional one-dimensional laws. This gives a triangular map \(T_0\), with \(T_{0,i}\) nondecreasing in coordinate \(i\). It sends \(q_0\) to \(p\) by iterated conditioning. For almost every point with \(q_0>0\),
\[
      \log\frac{q_0(x)}{p(x)}
         =\sum_i\log\partial_i T_{0,i}(x)
                                      +V(x)-V(T_0(x)).
\]
Indeed each diagonal derivative is the ratio of the two conditional densities by differentiation in that coordinate, and these ratios multiply to \(q_0(x)/p(T_0(x))\). The target conditional density is positive on an interval for almost every prefix, by convexity and positivity. Its distribution function has the ordinary inverse derivative rule at almost every sampled interior value by one-dimensional differentiation. The source conditional density may vanish on some intervals. Use its nondecreasing distribution function on the whole line and endpoint target values for probabilities zero and one. No derivative in a preceding coordinate is used.

The maps in these one-dimensional fibers are bounded, with nonnegative distributional derivatives. Thus integration by parts gives
\[
    \int q_0(\partial_i T_{0,i}-1)
                 \le-\int (\partial_i q_0)(T_{0,i}-x_i).
\]
One can integrate in \(x_i\) for fixed other coordinates first. Any additional singular derivative of the nondecreasing function is nonnegative and may be discarded in the inequality. Prefixes with zero source marginal make no contribution. Compact support removes endpoint terms. Now use \(\log z\le z-1\), the lower Hessian bound along the interior segment from \(x\) to \(T_0(x)\), and complete the square in \(D^{1/2}(T_0(x)-x)\). Both endpoints are interior almost surely, since \(q_0\) has compact support there and \(T_0\) has target distribution \(p\). This proves (8). The argument also applies when the source support itself is nonconvex.

Let \(\mu=\mathcal T_\#g_\chi\). This law has a continuously differentiable density of compact support inside \(\Omega\). The logarithmic residual on \(\Omega_\eta\) is
\[
        \Psi(y)= V(\mathcal T(y))-\tfrac12\langle y,Qy\rangle
                                 -\log\det(I-\lambda Y(y)).
\]
Substituting densities in the relative entropy and using (4), (7), (8) gives
\[
 \begin{aligned}
 {\rm Ent}(\mu\mid\nu)
   &=\log(Y_N/G_N)-\log Z_\chi
                                 +\mathbb E_{g_\chi}(\Psi+2\log\chi),\\
 0\le {\rm Ent}(\mu\mid\nu)
   &\le C\mathbb E_{g_\chi}\|D^{-1/2}\nabla\Psi\|_2^2+O(t^{-10}).   \tag{9}
 \end{aligned}
\]
The inverse transpose of \(I-\lambda Y\) has norm at most two in the dual \(D^{-1/2}\) metric. The term from \(\nabla\log\chi\) is paid by \(\mathbb E_g\|D^{-1/2}\nabla\chi\|^2/Z_\chi\), since the density includes \(\chi^2\). Also \(\mathbb E_{g_\chi}|\log\chi|=O(t^{-10})\) by (7) and boundedness of \(u^2|\log u|\) on \([0,1]\). The required remainder assertions are
\[
 \begin{aligned}
       \mathbb E_{g_\chi}\Psi&=\lambda^2\mathbb E_g\Theta
                                             +O(\lambda^4 W),\\
       \mathbb E_{g_\chi}\|\nabla(\Psi-\lambda^2\Theta)\|_2^2
                                             &\le C\lambda^6 W .
 \end{aligned}                                                       \tag{10}
\]
Indeed (3) applies also as an upper bound on the nonnegative gradient moment under \(g_\chi\) up to a factor \(1/Z_\chi\). For the remaining term in the dual squared norm, multiply the second line of (10) by \(C b^2\), giving at most \(C'\lambda^4 W\) since \(\lambda b\le c_0\). Equations (3), (7), (9) then give (1). The rest of the proof establishes (10).

### 4. Gaussian bounds for the divided cubic

We use \(k,p,q'\) as grid frequencies with unitary Fourier transform. A bar or a reversed index in a real-field contraction does not alter the size bounds. Each homogeneous vertex of degree \(j\) in an extensive scalar polynomial carries factor \(W^{1-j/2}\) and conservation of total angle. The trilinear vertex \(T_*\) of YM-R358 Section 1, after removing this normalization, satisfies on its nonzero input and output modes
\[
             |T_*(k,p,q')|\le C/(\rho_k+\rho_p+\rho_{q'}).
                                                                    \tag{11}
\]
The factor in the divided vertex is
\[
 \int_0^\infty e^{-s(\rho_k^2+\rho_p^2+\rho_{q'}^2)}ds
                 =(\rho_k^2+\rho_p^2+\rho_{q'}^2)^{-1},
\]
since all three legs carry heat in YM-R358 (1). Thus (11) follows from the collected Wilson vertex bound by the sum of its input lengths and \(O(1/b)\), divided by \(\rho_k^2+\rho_p^2+\rho_{q'}^2\), with \(\rho_k\ge c/b\) on nonzero modes. The same estimate holds after multiplying the output by \(B\). We will repeatedly use the four-dimensional counting bounds
\[
   W^{-1}\sum_{k\ne0}\rho_k^{-j}\le C_j\quad(0\le j<4),\qquad
                W^{-1}\sum_{k\ne0}\rho_k^{-4}\le C\log(2b).
\]
For inverse powers at zero we assign value zero when a nonzero-mode sum is extended.

All moment estimates in this section are in the full centered Gaussian law \(g\). We use that a scalar Gaussian polynomial of fixed bounded degree has any fixed finite norm bounded by a constant times its second norm, independently of the dimension. For one proof whiten the variables and expand in the orthogonal homogeneous Wick terms, equivalently products of Hermite polynomials. In an even moment, the Gaussian generating function contracts the indices in pairs between distinct Wick factors, with no internal pair in a factor. Each contraction is bounded by the product of the Euclidean tensor norms by repeated Cauchy–Schwarz. Take absolute values before the first step. No contraction creates an internal pair because each factor is replaced separately. Explicitly, in a sum over an edge index appearing in two factors, apply Cauchy–Schwarz in that index and replace each of the factors by the square root of its sum of squares in that index. Iterate over all paired indices. The tensor norms in the Wick representation are bounded by the second norm by orthogonality and the fixed factorials. The number of terms depends only on degree and moment. Intermediate norms follow by monotonicity. This proof also applies to the real and imaginary parts of a complexified scalar entry.

For \(U\) we have
\[
    \sup_e\mathbb E_g|U_e|^p\le C_p\qquad (1\le p<\infty).           \tag{12}
\]
Indeed \(U\) is centered by translation equivariance on the slice. Pair the two quadratic expressions in its squared norm. By (11) and \(G(k)\preceq C\rho_k^{-2}I\), after division by \(W\) the result is bounded by
\[
       \frac C{W^2}\sum_{p,q'\ne0}
           \frac{\rho_p^{-2}\rho_{q'}^{-2}}{(\rho_p+\rho_{q'})^2}
                  \le \frac{C'}{W^2}\sum_{p,q'\ne0}
                                       \rho_p^{-3}\rho_{q'}^{-3}\le C'' .
\]
The output is fixed by the two inputs. Use translation invariance for each direction and the Gaussian moment estimate. In particular the entries of \(y-\sigma\lambda U(y)\) have bounded fixed moments uniformly for \(0\le\sigma\le1\).

We also have
\[
      \|Y(h)\|_{\rm HS}\le C\|h\|_2,\qquad
                       \mathbb E_g\|Y(y)\|_{S_4}^4\le C W,         \tag{13}
\]
where \(S_4\) as a norm subscript means the Schatten fourth norm. For the first, the entry on row and column frequencies \(k,p\) is at most \(C W^{-1/2}|\widehat h(k-p)|/(\rho_k+\rho_p)\) on nonzero modes by (11). At fixed difference sum first over \(p\), using the normalized inverse-square estimate. For the second write \(Y=B\widetilde Y\) with \(\widetilde Y(y)=T_*[y,\cdot,\cdot]\) symmetric. This symmetry uses the identical heat on all three legs of the symmetric cubic. The translation-invariant matrix \(M=\mathbb E_g\widetilde Y^2\) satisfies at \(k\ne0\)
\[
   \|M(k)\|\le\frac C W\sum_{p\ne0}
                    \frac{\rho_p^{-2}}{(\rho_k+\rho_p)^2}
               \le C'\left(1+\log(1+1/\rho_k)\right).
\]
Here \(p\) is the frequency of the random input in the matrix entry, the earlier difference of the output and column frequencies. The factor \((\rho_k+\rho_p+\rho_{k-p})^{-2}\) is bounded by \((\rho_k+\rho_p)^{-2}\). Sum first through radius \(\rho_k\) and then over larger geometric shells. Thus \({\rm Tr}\,M^2\le C W\) by the four-dimensional count. For a real Gaussian symmetric matrix linear in independent standardized scalars, \(\widetilde Y=\sum_i g_i A_i\), Wick pairings give \(\mathbb E{\rm Tr}\,\widetilde Y^4\le3{\rm Tr}\,M^2\), since \(|{\rm Tr}(A_i A_j A_i A_j)|\le{\rm Tr}(A_i^2 A_j^2)\) by Hilbert–Schmidt Cauchy. Explicitly the fourth expectation is \(2{\rm Tr}\,M^2+\sum_{i,j}{\rm Tr}(A_i A_j A_i A_j)\), and the crossing trace is the real Hilbert–Schmidt pairing of \(A_j A_i\) and \(A_i A_j\). Finally \(B\) is bounded in operator norm. This proves (13).

Throughout the proof a nonnegative Gaussian moment is also bounded for the cutoff law up to \(1/Z_\chi\). When passing a signed polynomial expectation between the two laws we use (7) and Cauchy. Every fixed-degree polynomial used below has at most a fixed polynomial bound in \(t\) for its second norm. Indeed \(W\le16t^2\), the finite sums have bounded depth, all nonzero inverse frequencies cost at most \(C b\) per inverse power, and ordinary Gaussian coordinate moments are bounded. Thus the required tail errors can be taken \(O(t^{-10})\) by using sufficiently large fixed \(m\) in (7).

### 5. Two products with a nonlocal derivative

We need
\[
 \mathbb E_g\|Y(y)^* X(y)\|_2^2\le C W,\qquad
       X(y)=\nabla R(y)\quad\text{or}\quad X(y)=H(y)U(y).           \tag{14}
\]
First we claim that for either input
\[
                    \mathbb E_g|\widehat X(k)|^2\le C\rho_k^{-2}
                                     \qquad(k\ne0).                 \tag{15}
\]
All Fourier entries have bounded component counts. The possible linear term from \(J_2\) is a bounded translation-invariant multiplier by YM-R351 (2). The remaining cubic polynomials have coefficients in the form
\[
  \frac1W\sum_{p+q'+l=k}
             A(k,p,q',l)[\widehat y(p),\widehat y(q'),\widehat y(l)],
 \qquad
              |A|\le C/(\rho_{q'}+\rho_l)
\]
on nonzero inputs. For the local quartic gradient a constant bound suffices and is covered by this estimate. For \(HU\) apply (11) on the two inputs of \(U\), and bound the other vertex and projections by constants. If an intermediate output vanishes in frequency the corresponding projected term vanishes.

An internal pairing in the cubic leaves a linear coefficient bounded by \(C W^{-1}\sum_{p\ne0}\rho_p^{-3}\), since at least one of the two displayed denominator inputs is paired. This part obeys (15). After removing the internal contractions, all pairings cross between the two triples. By symmetrizing the coefficient or applying Cauchy to the permuted coefficients, the resulting squared norm is at most
\[
            C W^{-2}\sum_{p+q'+l=k}
                     \rho_p^{-2}\rho_{q'}^{-3}\rho_l^{-3}.
\]
At least one input length is at least \(\rho_k/3\) by the triangle inequality on the torus chord lengths. If that input is \(p\), remove \(\rho_p^{-2}\) at cost \(C\rho_k^{-2}\) and sum independently in \(q',l\). For \(q'\) large, remove two of its three inverse powers at the same cost. At fixed \(l\) use
\[
             W^{-1}\sum_p\rho_p^{-2}\rho_{k-l-p}^{-1}\le C
\]
by Hölder with exponents \(3/2,3\). The remaining inverse cube in \(l\) is summable. The other case is identical. This proves (15).

For \(X_s=e^{-sD}B X\) and \(y_s=e^{-sD}y\), the fourth probability norms of any coordinate and its first difference satisfy
\[
 \sup_e\big(\|(\nabla^j X_s)_e\|_{L^4(g)}
                       +\|(\nabla^j y_s)_e\|_{L^4(g)}\big)
       \le C (1+s)^{-(1+j)/2} e^{-c s/b^2},\qquad j=0,1.           \tag{16}
\]
Here \(\nabla^j\) denotes spatial lattice differences. Translation invariance diagonalizes the covariance in frequency and gives \(\mathbb E X=0\) because \(X\) takes values on the mean-zero slice. Apply (15) and its linear counterpart for \(y\), sum \(W^{-1}\sum_{k\ne0}\rho_k^{2j-2}e^{-2s\rho_k^2}\) in geometric shells, then use the fixed-degree Gaussian moment bound. The same argument gives any fixed finite probability norm.

Since \(B\) and \(D\) commute and are self-adjoint,
\[
                 Y(y)^* X=\int_0^\infty e^{-sD}H(y_s) X_s\,ds .
\]
The local cubic has one difference or a coefficient \(O(1/b)\), as in Section 2. With a difference on either input, (16) and Hölder bound the integrand in \(L^2(g,\ell^2)\) by \(C\sqrt W(1+s)^{-3/2}e^{-c' s/b^2}\). A difference on the output is paid by the same half power via the second-norm operator bound on the differenced heat. The coefficient \(1/b\) gives the same estimate after decreasing the exponential constant. For \(s\le b^2\) use \(1/b\le\sqrt2(1+s)^{-1/2}\). For later times the spare exponential absorbs \(\sqrt{1+s}/b\). The outer projection commutes with the scalar heat and is a contraction in second norm. Integrating proves (14). The product estimate uses no independence of \(X\) and \(y\).

### 6. Action and gauge Jacobian remainders

Use \(x_\sigma=y-\sigma\lambda U(y)\) with \(0\le\sigma\le1\) on the support of \(g_\chi\). Write
\[
 \begin{aligned}
 V(x)&=\tfrac12\langle x,Qx\rangle+\lambda C_3(x)
                  +\lambda^2 R(x)+\lambda^3 T(x)
                           +\mathcal A(x)-\mathcal J(x),\\
 \mathcal A(x)&=\lambda^{-2}(S_a(\lambda x)-S_a(0))
                                  -\sum_{j=2}^5\lambda^{j-2} S_j(x),\\
 \mathcal J(x)&=\mathcal R(\lambda x)-\lambda^2 J_2(x)-\lambda^3 J_3(x).
 \end{aligned}
\]
The linear terms at zero vanish by translation symmetry. For the action remainder, bounded incidence, bounded derivatives on the chart and (12) give
\[
  \mathbb E_{g_\chi}|\mathcal A(x_\sigma)|\le C\lambda^4 W,\qquad
  \mathbb E_{g_\chi}\|\nabla\mathcal A(x_\sigma)\|_2^2
                                                  \le C\lambda^8 W. \tag{17}
\]
Here and below gradients at \(x_\sigma\) differentiate the argument before composing. For example the scalar remainder is a sum of local sixth-order products times \(O(\lambda^4)\). Each gradient entry before projection is a bounded number of local fifth-order products with the same factor. The transverse projection is a contraction in second norm.

For \(\mathcal J\) we use the differentiated rows of YM-R351 (14)–(16), extending the row bound through order five. We verify this extra order directly. Each local row of \(M(v)\) contains a vertex value, an adjacent vertex value, a transverse entry and a constant input, with smooth coefficients of \(v_e\) on a fixed neighborhood of zero. Five derivatives of each coefficient cost \(C\prod_{i=1}^5 |z_i(e)|\). The inverse at zero returns each listed input with kernel bounded by \(Cj\). This proves (14) of YM-R351 with \(m=5\). Multiplying this marked row on the right by one further perturbation costs a factor \(C\epsilon\), by
\(\sum_l j(e-l)|v_l|j(l-f)\le C\epsilon j(e-f)\)
as proved there. Iteration and summation give the order-five extension of (15). The trace expansion uses this bound on individual factors of orders summing to five, including the case of five factors of order one. All points \(\theta\lambda x_\sigma\), \(0\le\theta\le1\), are in the chart by convexity and Section 2. For clarity, \(M\) is the derivative matrix of the chart in the mean-zero gauge convention, with the \(v\)-independent pinned shear factor canceled in the ratio. In a trace for \(\mathcal R^{(m)}(v)\), each factor is of the form
\[
 (\partial^h M(v)[z_1,\ldots,z_h]M(v)^{-1})_{ef},
   \qquad
 \big|(\partial^h M(v)[z_1,\ldots,z_h]M(v)^{-1})_{ef}\big|
   \le C j(e-f)\prod_i |z_i(e)|,\qquad j(r)=(1+|r|)^{-3}.
\]
Distances use periodic distance between link origins, with fixed direction and color factors absorbed in constants. The total input count is \(m\), and there are \(1\le d\le m\) factors. At fixed starting row the summed absolute kernel weights are bounded by
\[
       C j^{*d}(0)\le
       \begin{cases}C& d\le3,\\ C L& d=4,\\ C b& d=5,\end{cases}
                  \qquad L=\log(2b).                              \tag{18}
\]
Indeed \(j*j\le C(1+|r|)^{-2}\), \(j^{*3}\le C(1+|r|)^{-1}\) by splitting near either endpoint and summing the remaining shells. For order five sum the product of the second and third convolutions. The four-dimensional bound on the number of points through radius \(r\) is \(C(1+r)^4\), also on these tori.

Whenever the inputs are chosen among \(y,U(y),x_\sigma\), their individual entries have bounded fixed moments under \(g_\chi\). Hölder on each product and (18) therefore give a first absolute moment bound \(C W\) times the applicable factor \(1,L,b\) for the trace. With one free gradient slot cycle the trace to put that slot at the fixed row, apply the triangle inequality in second probability norm and sum the squares over rows. Before projection this costs at most \(C W\) times the square of that factor, and projection preserves the bound. The same reasoning applies on the Taylor segments in the chart. We obtain
\[
 \begin{aligned}
 \mathbb E_{g_\chi}\|\nabla\mathcal J(x_\sigma)\|_2^2
                                               &\le C\lambda^8 W L^2,\\
 \mathbb E_{g_\chi}|\mathcal J(x_\sigma)-\lambda^4 J_4(y)|
                                               &\le C\lambda^5 W(b+L),\\
 \mathbb E_{g_\chi}\|\nabla J_3(x_\sigma)\|_2^2&\le C W.             \tag{19}
 \end{aligned}
\]
The first line uses order four in the gradient Taylor remainder. The second uses order five in the scalar remainder and changes \(J_4(x_\sigma)\) to \(J_4(y)\) by multilinearity at cost \(C\lambda W L\) before multiplying by \(\lambda^4\).

We also need the signed bound
\[
                             |\mathbb E_g J_4(y)|\le C W.           \tag{20}
\]
Let \(K_i(y)=\partial^i M(0)[y^i]M(0)^{-1}/i!\), where \(y^i\) means \(i\) copies of the argument. Expand \(\log\det\) at the identity. By cyclicity,
\[
             J_4={\rm Tr}\big(K_4-K_1 K_3-\tfrac12 K_2^2+
                                        K_1^2K_2-\tfrac14 K_1^4\big).
\]
Every term with at most three factors is bounded even in first absolute moment by (18). At zero the linear row \(K_1(y)\) is a finite sum of products of multiplication by a component of \(y\) and a Fourier multiplier of symbol bounded by
\[
                   C/\delta_k,\qquad \delta_k=\max(b^{-1},\rho_k).
\]
Indeed \(M(0)^{-1}\) returns a vertex value, a transverse entry and a constant column, by YM-R351 Section 3. Their symbols cost \(C/\rho_k,C,0\) on nonzero modes and \(0,0,C\) at zero. The constant-array map has physical kernel of order \(1/W\), equivalently a bounded multiplier at zero, where \(C\le C b=C/\delta_0\) with the cutoff below. The shifted vertex value in the local derivative has only an extra unit phase.

Trace four such rows and contract the four \(y\)'s under \(g\). Each multiplication carries \(W^{-1/2}\) with the unitary Fourier convention. With \(k\) an arbitrary initial frequency and paired nonzero increments \(\pm p,\pm q'\), the absolute sum after each pairing is bounded by
\[
   \frac C{W^2}\sum_{k,p,q'}\rho_p^{-2}\rho_{q'}^{-2}\,
                    \delta_k^{-2}\delta_{k+p}^{-1}\delta_{k+q'}^{-1}
\]
up to changes of dummy variables and a fixed factor. For a noncrossing pairing, start at the repeated frequency and reverse either increment if needed. For a crossing pairing the four corner frequencies are \(k,k+p,k+p+q',k+q'\). Bound the product at opposite corners \(k,k+p+q'\) by the average of their squares, then use the squared corner as the new origin. Indeed
\(\delta_k^{-1}\delta_{k+p+q'}^{-1}\le(\delta_k^{-2}+\delta_{k+p+q'}^{-2})/2\).
With the latter corner as \(k'=k+p+q'\), its neighbors are \(k'-q'\) and \(k'-p\). The zero contribution \(b^2\) in the inverse-square sum is at most \(C W\). For each \(k\), Hölder gives
\[
           W^{-1}\sum_{p\ne0}\rho_p^{-2}\delta_{k+p}^{-1}\le C
\]
using the two inverse-cube bounds, including the zero-mode contribution \(b^3/W\) for \(\delta^{-3}\). The other increment gives the same estimate. Finally \(\sum_k\delta_k^{-2}\le C W\), proving (20). This is where Gaussian contraction prevents the logarithmic loss in the scalar comparison. The absolute fourth-order differentiated-row estimate alone would give \(O(W L)\).

### 7. Collecting the scalar and gradient errors

In this section put \(x=x_1=\mathcal T(y)\) and suppress arguments \(y\) on \(U,Y\). The quadratic and cubic terms combine exactly to
\[
 \begin{aligned}
 \tfrac12\langle x,Qx\rangle+\lambda C_3(x)
            -\tfrac12\langle y,Qy\rangle
   &=\lambda^2\left(\tfrac12\langle U,Q U\rangle
                                      -\langle\nabla C_3(y),U\rangle\right)\\
   &\quad+\tfrac12\lambda^3 H(y)[U,U]-\lambda^4 C_3(U).
 \end{aligned}
\]
The term of order three in \(\lambda\) is odd under \(y\mapsto-y\), and \(g_\chi\) is even. The last term costs \(C\lambda^4 W\) in first absolute moment by (12) and locality. The \(y\)-gradient of the last two terms divided by \(\lambda^3\) is
\[
 \tfrac12 C_3'''[U,U,\cdot]+Y^*H(y)U-\lambda Y^*\nabla C_3(U)
\]
as a vector on the slice. Its expected squared norm is bounded by \(C W\), by locality, (12), (14) and the bound on \(\lambda Y\) from Section 2.

For \(R\), its first variation \(-\lambda\langle\nabla R(y),U\rangle\) is odd. For \(0\le\sigma\le1\),
\[
                \mathbb E_{g_\chi}\|R''(x_\sigma)U\|_2^2\le C W
\]
by the local quartic bound, (12) and boundedness of \(J_2''\). Integrating twice and using Cauchy gives
\(\mathbb E_{g_\chi}(R(x)-R(y))=O(\lambda^2 W)\). Its gradient is
\[
      (I-\lambda Y)^*(\nabla R(x)-\nabla R(y))-\lambda Y^*\nabla R(y).
\]
The first term uses the same Hessian bound integrated once. The second uses (14). Thus the expected squared norm is bounded by \(C\lambda^2 W\) before multiplying the gradient by \(\lambda^2\).

For \(T\), locality, (12) and (19) give
\(\mathbb E_{g_\chi}\|\nabla T(x_\sigma)\|_2^2\le C W\).
Use (4) for the composed gradient, and integrate once from \(y\) to \(x\) to bound the expectation by \(C\lambda W\), since \(T(y)\) is odd. For \(\mathcal A-\mathcal J\), (17)–(20) and the cutoff tail bound give a signed expectation \(O(\lambda^4 W)\) because \(\lambda b\le c_0\). Its composed gradient has squared expectation \(O(\lambda^8 W L^2)\), hence \(O(\lambda^6 W)\).

Finally the transport determinant has the expansion
\[
 -\log\det(I-\lambda Y)
      =\tfrac12\lambda^2{\rm Tr}\,Y^2+\tfrac13\lambda^3{\rm Tr}\,Y^3
                                + O(\lambda^4\|Y\|_{S_4}^4)
\]
by the convergent series, \({\rm Tr}\,Y=0\) and
\(|{\rm Tr}\,Y^j|\le\|Y\|_{S_4}^4\|Y\|^{j-4}\) for \(j\ge4\).
The cubic expectation vanishes. The derivative in direction \(h\) after subtracting the quadratic term is
\[
             \lambda^3{\rm Tr}\big((I-\lambda Y)^{-1}Y^2Y(h)\big).
\]
Its absolute value is bounded by \(C\lambda^3\|Y\|_{S_4}^2\|h\|_2\) by (13), Hilbert–Schmidt Cauchy and \(\|Y^2\|_{\rm HS}\le\|Y\|_{S_4}^2\). Applying (13) again gives the required scalar and gradient estimates for this term.

The linear log determinant derivative vanishes because \({\rm Tr}\,Y(h)=0\) for every direction \(h\) by YM-R358. In collecting the remainders use \(\lambda^5 W L\le c_0\lambda^4 W\) for \(L=\log(2b)\le b\) and \(\lambda^8 W L^2\le\lambda^6 W\) at large \(t\). All order-two contributions give exactly \(\lambda^2\Theta\). The cutoff error in its expectation is \(O(t^{-10})\) by (7) and Section 4. This proves (10), and then (9) proves (1) together with the asserted relative entropy bound. At no point is the term \(W\beta_N(a)/t\) assumed small.

## Not done / not checked

GAP: The estimate is conditional on the listed chart and Gaussian inputs. In particular (3) uses cancellation of the mean quadratic tensor of the residual. A term merely bounded in the crude Hessian norm could cost an extra logarithm in the squared dual gradient.

GAP: This calculation keeps \(a\) fixed and integrates all transverse coordinates in the fifth-norm domain. A common bulk coefficient, global chart covering, sign multiplicity, the action insertion and the residual angular integral each need their own estimates. The scalar comparison (1) gives no differentiated error. There is no conclusion here on a physical-scale absolute cost or a four-dimensional mass gap.

## Resume here

Audit the two-output-difference identity (6), the entropy comparison on the image of the cutoff, both contraction patterns in (20), and the mean-Hessian cancellation in YM-R358. For a signed insertion one can use a direct integration by parts in the true transverse law, with a separate comparison of centered polynomial moments to those of the transported Gaussian.
