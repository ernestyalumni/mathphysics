# YM-R358 | Cancellation in the Gaussian Hessian after a quadratic change of variables

## Result

Use the ordinary periodic fundamental \(SU(2)\) Wilson chart in four dimensions, with integers \(b\le N_i\le2b\), \(W=\prod_i N_i\) and \(b\) sufficiently large. With unit quaternions and imaginary quaternion coordinates write
\[
 U_{x,i}=g_x e^{v_{x,i}}e^{a_i}g_{x+i}^{-1},\qquad g_0=1,\qquad
 v\in\mathscr V=\{v:\ D_1^*v=0,\ \sum_x v_{x,i}=0\},\qquad
 (D_1\xi)_{x,i}=\xi_x-\xi_{x+i}.
\]
As in YM-R326 use the counting metric on \(\mathscr V\) and \(\sqrt W\,|da|\) on the constant tuple. Assume \(\max_i N_i|a_i|<0.55\pi,\ b\,{\rm dist}(a,\mathcal C)<\kappa\) with \(\mathcal C\) the collinear tuples and \(\kappa>0\) sufficiently small and fixed. Write \(S_a(v)\) for the sum of all face prices \(1-\operatorname{Re}U_p\) and \(J(a,v)\) for the absolute volume density. Let \(D\) be the positive ordinary Laplacian acting componentwise on the slice,
\[
 Q=S_a''(0),\qquad G=Q^{-1},\qquad B=G D .
\]
The scalar multiplier \(D\) commutes with \(G\). The Gaussian expectation \(\mathbb E_g\) below is centered with covariance \(G\) on \(\mathscr V\), without any cutoff. Write \(C_3,S_4,J_2\) for the homogeneous cubic and quartic action terms and the homogeneous quadratic term of \(\log J(a,\cdot)\), respectively, with factorials included. Put \(R=S_4-J_2\).

For a slice variable \(y\) define
\[
 \begin{aligned}
 U(y)&= B\int_0^\infty e^{-sD}\nabla C_3(e^{-sD}y)\,ds,\qquad
                   Y(y)=U'(y),\\
 \Theta(y)&=R(y)-\langle\nabla C_3(y),U(y)\rangle
                +\tfrac12\langle U(y),Q U(y)\rangle
                +\tfrac12{\rm Tr}\big(Y(y)^2\big).
 \end{aligned}                                                       \tag{1}
\]
The quadratic vector \(U\) has no relation to an individual link \(U_{x,i}\). The matrix \(Y\) need not be symmetric. Assume the convention of YM-R327 (19), namely \(W\beta_N(a)=\mathbb E_g[\langle\nabla C_3,G\nabla C_3\rangle/6-R]\), with \(J_2\) the quadratic Taylor term of \(\log J\) on this same slice. We propose
\[
 \boxed{\begin{aligned}
 \langle Qy,U(y)\rangle&=C_3(y),\qquad {\rm div}\,U(y)=0,\qquad
                       \mathbb E_g\Theta=-W\beta_N(a),\\
 \|\big(\mathbb E_g\Theta''\big)(k)\|&\le C(\rho_k+b^{-1})
                        \quad(k\ne0),\\
 {\rm Var}_g\Theta+\mathbb E_g\|D^{-1/2}\nabla\Theta\|_2^2
                              &\le C W .
 \end{aligned}}                                                       \tag{2}
\]
The frequency multiplier uses angles \(k_i=2\pi j_i/N_i\) and \(\rho_k^2=\sum_i|1-e^{\mathrm i k_i}|^2\). The constants are uniform in the displayed range. In particular there is no logarithm in the last estimate.

At nonzero \(k\), \(\rho_k\ge c/b\), so the second line of (2) is \(O(\rho_k)\). Both \(S'_a(0)\) and \((\log J)'(a,0)\) vanish on the slice by translation invariance and removal of constants. For motivation use the scaled potential
\[
      V(x)=\lambda^{-2}\big(S_a(\lambda x)-S_a(0)\big)
                                      -\log[J(a,\lambda x)/J(a,0)] .
\]
At fixed \(y\), the substitution \(x=y-\lambda U(y)\) cancels the first-order term of
\(V(x)-\frac12\langle y,Q y\rangle-\log|\det(I-\lambda Y(y))|\).
The coefficient of \(\lambda^2\) is precisely \(\Theta(y)\). This is a Taylor statement. The validity of the substitution on a large domain and estimates on the rest of the logarithm require further analysis.

## Labels

**conjectured**. Paper calculation conditional on the constant-background symbol and chart formulas of YM-R325–YM-R327, the twist estimate in YM-R162 and the ordinary counting normalization there. The finite comparison at zero external frequency, the auxiliary constant coordinates and the Gaussian tensor estimates are given below. No sampling or formal verification.

## Evidence

### 1. Gaussian identities and the Fourier rule for the vector

All operators on the slice use the real counting inner product. In Fourier formulas complexify these real maps, using the unitary Fourier transform with factor \(W^{-1/2}\). At \(k\ne0\) put \(z_i=1-e^{\mathrm i k_i}\) and let
\[
                 P_k=(I-zz^*/|z|^2)\otimes I_3 .
\]
The three real colors are the imaginary quaternion coordinates. Extend slice multipliers by zero on the orthogonal complement and set \(P_0=G(0)=B(0)=0\) for internal lines. By YM-R326 (4),
\[
           cD\preceq Q\preceq C D,\quad
              \|G(k)\|\le C\rho_k^{-2},\quad \|B(k)\|\le C .
\]
These hypotheses apply before any transport.

Let \(T=S_a'''(0)\) be the symmetric trilinear tensor, with \(C_3(y)=T[y,y,y]/6\). Use its ambient version before the three slice projections when convenient. The integral without \(B\) in (1) is a quadratic vector \(\widetilde U\) with symmetric derivative, given by
\[
     \widetilde U(y)=\tfrac12 P_{\mathscr V} T_*[y,y,\cdot],\qquad
          (T_*)_{kpq}=\frac{T_{kpq}}{\rho_k^2+\rho_p^2+\rho_q^2}
                         \quad(k+p+q=0)
\]
on the slice, identifying the last functional with a vector before its output projection. All gradients of \(C_3\) in (1) are slice gradients. Indeed each of the three heat factors contributes one scalar multiplier, and there are no ordinary zero modes on the slice. The integral converges for each finite box. Thus \(U=B\widetilde U,\ Y(y)=B T_*[y,\cdot,\cdot]\). Since \(Q B=D\),
\[
        \langle Qy,U\rangle
        =-\int_0^\infty \frac{d}{ds} C_3(e^{-sD} y)\,ds=C_3(y).
\]
The divergence of \(U\) is a translation-invariant linear functional and therefore vanishes identically on the mean-zero slice.

For any polynomial \(f\), Gaussian integration by parts yields
\(\mathbb E_g\langle\nabla f,U\rangle=\mathbb E_g(f C_3)\).
Apply it to \(C_3\) and use \(\nabla\langle Qy,U\rangle=Q U+Y^*Qy\). A second Gaussian integration by parts gives
\[
 \begin{aligned}
 \mathbb E_g\langle\nabla C_3,U\rangle
       &=\mathbb E_g C_3^2
         =\mathbb E_g\big(\langle U,Q U\rangle+{\rm Tr}(Y^2)\big).
 \end{aligned}
\]
Here \({\rm div}(YU)={\rm Tr}(Y^2)+\nabla({\rm div}\,U)\cdot U\), whose second term vanishes. Similarly \(G\nabla C_3\) has zero divergence by translation, and its pairing with \(Qy\) is \(3C_3\). Thus \(3\mathbb E_g C_3^2=\mathbb E_g\langle\nabla C_3,G\nabla C_3\rangle\). This proves the mean in (2), with the exact sign and coefficient
\[
             W\beta_N(a)=\tfrac16\mathbb E_g
                        \langle\nabla C_3,G\nabla C_3\rangle
                                                    -\mathbb E_g R .
\]
The expansion stated after (2) follows by the same pairing and the log determinant Taylor identity. In particular the last term in (1) is the trace of a square.

### 2. The expected Hessian as a form on one frequency

We will compare an arbitrary nonzero external frequency \(k\) to zero. Keep the internal slice fixed. Let \(T_h\) denote the operator on the slice obtained by inserting a test \(h\) into the ambient tensor \(T\) and projecting the other two slots onto the slice. Similarly define \(Y_h\) by inserting \(h\) in \(T_*\) and multiplying its output by \(B\). With a plane-wave external test, its external squared frequency \(\rho_k^2\) still appears in the denominator of \(T_*\). Extend the external test to arbitrary ambient polarizations by **omitting just the external projection**. A zero-frequency external test in the comparison below is an auxiliary constant variation. It does not restore a zero mode in any internal inverse.

For real slice vectors \(h\), differentiating (1) twice gives
\[
 \begin{aligned}
 \mathbb E_g\Theta''[h,h]
    ={}& \tfrac12 {\rm Tr}\big(G S_a''''(0)[h,h,\cdot,\cdot]\big)
                   -(\log J)''[h,h]\\
      &-2\mathbb E_g\langle T_h y,Y_h y\rangle
                +\mathbb E_g\langle Y_h y,QY_h y\rangle
                +{\rm Tr}(Y_h^2).                                \tag{3}
 \end{aligned}
\]
All derivatives of \(\log J\) here are at \((a,0)\) in the link coordinates. The term from \(S_4\) has factor \(1/2\) by homogeneity. In differentiating the product of two quadratic vectors, terms pairing the second derivative of one with the mean of the other vanish. Indeed \(\mathbb E_g U=\mathbb E_g\nabla C_3=0\) by equivariance and the mean-zero slice. The pairing \(U''[h,h]\) also takes values in that slice. The derivative \(Y(y)h=Y_h y\) follows by symmetry in the two input slots. For \(\log J\), the extension of the external tests just specified uses the same explicit mean-zero gauge derivative as in YM-R327 Section 5, differentiated in the ambient entries of \(v\) with the fixed columns of the chart. No chart interpretation of that extension is needed until Section 3.

Use (3) by real polarization, then complexify to test \(h_x=W^{-1/2} e^{\mathrm i kx}c\) and its conjugate, with \(c\) any unit complex direction-color vector. This gives the quadratic form of the multiplier at \(c\) when \(c=P_k c\). For example the middle two terms use \(-2\operatorname{Re}\mathbb E_g\langle T_h y,Y_h y\rangle\) and \(\mathbb E_g\langle Y_h y,QY_h y\rangle\) in Hermitian notation. The last term is \({\rm Tr}(Y_{\bar h}Y_h)\), using the bilinear extension of the trace formula. This prescription counts all real degrees of freedom through the complexification. We denote the extended sum on the right of (3) by \(\Omega_a(k)[c,c]\), also allowing \(k=0\) in that sum, with the internal conventions above.

### 3. The constant comparison and the change of chart

Set \(a=0,\ k=0\), and first take a real unit tuple \(c\) with \(h_x=c/\sqrt W\). Introduce the auxiliary chart \(g_x e^{a_i+v_{x,i}}g_{x+i}^{-1}\), using the same metric, pin, ordinary slice and constants. Write \(\widehat J(a,0)\) for its density, \(\widehat Q_a\) for its action Hessian in the ordinary slice at \(v=0\), and
\[
        \widehat g(a)=\log\widehat J(a,0)
                                   -\tfrac12\log\det\widehat Q_a .
\]
It is smooth near zero on each fixed lattice since both matrices are invertible there and \(\widehat Q_0=D\). Vary \(a=s c/\sqrt W\). The first and second derivatives of \(\widehat Q\) at zero are \(T_h\) and \(S_0''''[h,h,\cdot,\cdot]\), with \(S_0''''\) here the fourth derivative of the action in ordinary exponential link coordinates at identity. This is the consequence of **adding** the constants in the same exponential.

For any collinear \(a\) sufficiently near zero, the links commute and the physical configuration is flat. The full action differential vanishes, and the physical Hessian annihilates gauge tangents by gauge invariance, since differentiating the gauge identity gives zero mixed Hessian against any tangent at a critical point. The original and auxiliary chart derivatives at the constant field have the same mean-zero gauge columns, and their constant columns agree and occupy only the zero frequency. Their slice columns occupy nonzero frequencies. On the nonzero frequencies write the change from original to auxiliary columns in the basis of the original columns as a block matrix
\[
                       \begin{pmatrix} I & B_1\\0&T_1\end{pmatrix}
\]
in gauge and slice order. The extra gauge columns have zero pairing with the physical Hessian. Hence \(\widehat Q_a=T_1^* Q_a T_1\), while \(\widehat J(a,0)=|\det T_1| J(a,0)\) since the pin shear is the same and the constant columns agree. The metric factors also agree. Thus \(\widehat g\) equals the original log quotient on every such collinear line.

Only the germ at zero twist is used in the next derivative estimate. By YM-R162 (6)–(7) the change in this last log quotient from zero is \(O(b^2 |a|^2)\) on collinear lines. In fact the sinc terms change by \(O(|a|^2)\), while the derivative bound \(C|\theta_i|\) for the log reduced scalar determinant integrates to \(O(\sum_i \theta_i^2)\) with twists \(2N_i\) times the signed color components along the line. The ordinary zero index is omitted. This yields
\[
                      |\widehat g''(0)[c,c]|\le C b^2              \tag{4}
\]
for each unit \(c\) with all entries on one color axis. Both charts are invariant in their determinant quotients under simultaneous color rotations. Therefore every direction-pair block of \(\widehat g''(0)\) commutes with all of \(SO(3)\) on the imaginary quaternions and is scalar in color. One can see this using half-turns to remove off-diagonal entries and rotations interchanging the axes to equate the diagonal ones. Decompose a general real \(c\) into its three single-color parts to get (4) for every unit tuple. No simultaneous diagonalization of noncollinear constants is used.

For the constant external test, \(T_h\) preserves each internal frequency and \(G=D^{-1}\) on the slice. The denominator in \(T_*\) is exactly \(2\rho_p^2\) for each internal \(p\ne0\), and \(B=I\) there. Hence \(Y_h=G T_h/2\). With \(Z_h={\rm Tr}(G T_h G T_h)\), the last three terms of (3) at this test are respectively
\[
                           -Z_h,\qquad Z_h/4,\qquad Z_h/4.
\]
The two positive quarters are both necessary. Their sum with the first term is \(-Z_h/2\). If the volume term in (3) is taken from the auxiliary chart, the full expression is therefore exactly
\[
     -\frac1W\widehat g''(0)[c,c]
       =-(\log\widehat J)''[c/\sqrt W,c/\sqrt W]
          +\tfrac12{\rm Tr}\big(G S_0''''[h,h,\cdot,\cdot]\big)
          -\tfrac12 Z_h .                                         \tag{5}
\]
In (5) the derivatives of \(\widehat J\) are in the constant coordinates, consistent with \(h_x=c/\sqrt W\) in the ordinary array metric.

There is a small but genuine change from the external extension of the original log Jacobian to this auxiliary one. In mean-zero gauge coordinates at \(a=0\), consider the two matrices as functions of the full exponential link array \(u\).
\[
 \begin{array}{c|ccc}
        &\text{gauge column}&\text{slice column}&\text{constant column}\\ \hline
  M(u)&\xi_x-{\rm Ad}(e^{u_e})\xi_{x+i}&L_{u_e} w_e&{\rm Ad}(e^{u_e})c'_i\\
  \widehat M(u)&\xi_x-{\rm Ad}(e^{u_e})\xi_{x+i}&L_{u_e} w_e&L_{u_e}c'_i .
 \end{array}
\]
Here \(e=(x,i)\), \(L\) with subscript is the right-trivialized exponential differential and \(c'\) is a constant tangent. The first matrix is just the ambient row extension of the chart formula at \(a=0\). The second at \(u=s h\) is the actual auxiliary derivative at \(a=s c/\sqrt W\). They agree at zero. Passing from the pinned gauge tangent to the mean-zero tangent gives the common factor \(W^{-3/2}\) in absolute determinant, since the missing constant produces a simultaneous conjugation of the parameters, absorbed by a triangular shear. This applies in the original matrix on the actual slice and in the auxiliary matrix on its parameters. For (3) off the original slice define the extension by \(\log|\det M(u)|\) plus the constant pin term. No off-slice pinned change of variables is needed. In the additive chart at constants the omitted constant gauge input produces \((I-{\rm Ad}\,e^{a_i})\xi\), in the span of the constant columns.

After right multiplication by their common inverse at zero, the difference of first derivatives in direction \(h\) has rank at most twelve and operator norm \(O(W^{-1/2})\). The second derivative difference has rank at most twelve and norm \(O(W^{-1})\). Indeed the inverse constant-array component is the ordinary average with norm at most one as a projection onto arrays, and the row factors are bounded by \(C|h_e|\) or \(C|h_e|^2\). Each individual first derivative times the inverse has norm at most \(C b/\sqrt W\) by the ordinary inverse vertex multiplier. In the formula for a second log determinant derivative, use the trace of the second derivative and the trace of the square of the first, multiplying by the inverse as above. The rank bound on each difference gives a total discrepancy \(O(b/W)\). Thus (4)–(5) prove
\[
                        |\Omega_0(0)[c,c]|\le C/b^2.              \tag{6}
\]
By real symmetry at frequency zero the same estimate holds for complex unit tuples. This step retains the original constant columns at all actual frequencies. The small bound uses color invariance to determine the full quadratic form from collinear directions. An estimate of order \(W\) on the determinant second derivative would leave an order-one term.

### 4. Move the external momentum and the background

We give estimates for the **extended** right-hand side of (3), using the same unit polarization at both ends of the comparison. They avoid differentiating the external transverse projection near the zero frequency.

Let \(p\) be a loop frequency and \(q=p+k\), allowing reversals of the signs after reindexing. Write \(d_p=\max(b^{-1},\rho_p)\) and \(m=\max(d_p,d_q)\). Each term is a normalized sum \(W^{-1}\sum_p\) of contractions of fixed-size matrices. The two normalized external columns give \(W^{-1}\). The smooth local tensor coefficients from each translated face use finitely many translation phases. After suppressing the normalization of a single external column we have
\[
 \|T_h(p,q)\|\le C m,\qquad
               \|Y_h(p,q)\|\le C/m .                              \tag{7}
\]
For the first bound the collected Wilson vertex on three frequencies is \(O(\rho_p+\rho_q+\rho_k+b^{-1})\), by the curl in YM-R325 Section 5 or YM-R340 (5). Indeed it vanishes at simultaneous zero angles and zero background, with bounded first derivatives. Also \(\rho_k\le\rho_p+\rho_q\). The second bound follows by the denominator in \(T_*\), the bounded multiplier \(B\) and the internal projections. The two internal slots here belong to the slice, so a zero \(p\) or \(q\) gives zero for these operator blocks. At contributing indices the denominator is bounded below by \(c m^2\). The zero value in (6) uses the same convention.

For each summand the worst size needed is \(C(d_p^{-2}+d_q^{-2})\). The estimates use the following factors.

* The fourth action derivative in (3) has bounded coefficients and one Gaussian contraction \(G(p)\).
* For \((\log J)''\) the single trace with both derivatives at one row has one inverse multiplier, of order at most \(C/d_p\). The trace with two singly differentiated rows has one inverse multiplier at \(p\), the other at \(q\), each of order at most the corresponding reciprocal distance. This follows by differentiating the row formula of YM-R327 (22)–(23) with the plane waves, which shift the frequency by \(k,-k\). The constant-array multipliers are bounded at zero. For detail, away from the zero index the gauge output of the inverse is
\((z^*B_{\rm g})^{-1}z^*\), with \(z_i=1-e^{\mathrm i p_i}\), \((B_{\rm g})_i=I-e^{\mathrm i p_i}{\rm Ad}(e^{a_i})\). Its norm is \(O(1/\rho_p)\) since the Hermitian part of \(z^*B_{\rm g}\) is at least \(c\rho_p^2 I\). The slice output is identity minus \(B_{\rm g}\) times this gauge multiplier. One background derivative at fixed \(p\), or one frequency derivative at zero background away from zero momentum, adds at most one inverse power, by differentiating the inverse and \(\|B_{\rm g}\|\le C\rho_p\). Adjacent evaluations contribute only smooth unit phases. The marked rows use bounded local matrix coefficients and phases before these inverse outputs. Thus the two trace types cost \(C(d_p^{-2}+d_q^{-2})\) after enlargement, and one derivative in the comparable far region costs \(C\rho_p^{-3}\). A cross term through a constant column and a nonzero external mode can involve an inverse of size \(C b\). Its contribution with both normalized waves is at most \(C b/W\) by rank twelve and is included in the zero-index near set.
* The cross pairing of \(T_h,Y_h\) has one \(G(p)\) and the product of the two bounds (7). The \(Y_h,QY_h\) pairing has the same \(G(p)\), the factor \(C/m^2\) and \(Q(q)\) of order \(\rho_q^2\) on its slice. The last trace has two factors of size at most \(C/m\).

These bounds include the multiplicities of the fixed number of colors and directions. For complex external waves the opposite signs in the conjugate contraction give the same estimates. The \(Y_h\) factors multiply the output by \(B\), with no assumption that \(B\) commutes with a cubic coupling.

Put \(\eta=\rho_k+1/b\). The part with \(\rho_p\le C_1\eta\), for large absolute \(C_1\), costs \(O(\eta^2)\) both here and at \(a=k=0\). In fact \(\rho_q\le(C_1+1)\eta\), and the normalized sum of \(d_p^{-2}\) on such a ball is \(O(\eta^2)\) by the four-dimensional shell count, including the zero term \(b^2/W\). Reindex for \(q\). This also covers the entire sum when \(\eta\) is bounded below by a fixed constant.

On the rest both distances are comparable to \(\rho_p\). First move the background to zero at fixed grid indices. For \(s\in[0,1]\), \(sa\) stays in the cap and tube by homogeneity of the distance to the cone, so YM-R326 (4) applies at each step. Differentiation in \(a\) costs at most one more reciprocal power of \(\rho_p\) in the bounds for each product. Indeed \(Q'\) is \(O(\rho_p)\), \(G'\) is \(O(\rho_p^{-3})\) and \(B'\) is \(O(\rho_p^{-1})\) on these slots by YM-R326 (4). The Jacobian multiplier derivatives have order at most \(C\rho_p^{-2}\) by YM-R340 (3). The smooth cubic vertex derivative costs \(C\), so the differentiated bound for \(Y_h\) is at most \(C\rho_p^{-2}\). All segments from \(a\) to zero satisfy the angular conditions.

Next move \(k\) to zero on a shortest angle segment at \(a=0\). Neither internal argument meets zero and each stays comparable to \(\rho_p\) along this segment. Use the continuous symbols on those internal arguments. The same derivative costs apply by the explicit projection \(P_q\), the zero-background formulas \(G(q)=P_q/\rho_q^2,\ B(q)=P_q\), and YM-R340 (4) for the determinant multipliers. The derivative of \(\rho_k^2+\rho_p^2+\rho_q^2\) costs \(O(\rho_p)\) here. The external tuple \(c\) is held fixed as specified in Section 2. Every summand thus changes by at most \(C\eta\rho_p^{-3}\). Its normalized sum is \(O(\eta)\) since the inverse cube is integrable by the same shell count. We obtain
\[
             |\Omega_a(k)[c,c]-\Omega_0(0)[c,c]|
                                               \le C(\rho_k+b^{-1}).
\]
Using (6) and then restricting \(c\) to the external transverse subspace proves the second line of (2). All comparisons were on individual grid pairs or in continuous symbols away from their singularities. The lattice sum itself was never differentiated with respect to a period.

### 5. The fourth tensor and the variance estimate

Set \(R_0=D^{-1}\) on the slice and use it on each tensor slot, with zero extension elsewhere. By translation invariance the mean Hessian is block diagonal in frequency. The preceding result gives
\[
        \|R_0^{1/2}(\mathbb E_g\Theta'') R_0^{1/2}\|_{\rm HS}^2
           \le C\sum_{k\ne0}\rho_k^{-4}(\rho_k+1/b)^2
           \le C' W .                                              \tag{8}
\]
We next show
\[
             \|(R_0^{1/2})^{\otimes4}\Theta''''\|_{\rm HS}^2
                                                        \le C W .  \tag{9}
\]
Here the squared norm is the sum of squared entries over an orthonormal basis on each slot. Unitary Fourier changes preserve this sum. The quadratic terms in (1) disappear in the fourth tensor. Each term in the remaining tensor has coefficient \(W^{-1}\) times an internal contraction on four nonzero frequencies \(k_1+\cdots+k_4=0\). There are only finitely many pairings and orientation choices. Write \(\rho_i=\rho_{k_i}\). The following bounds apply before weighting the slots.

* \(S_4\) contributes a bounded factor from local derivatives.
* In \(\langle\nabla C_3,U\rangle\) the ordinary vertex has size at most \(C(\rho_1+\rho_2)\) and the divided vertex at most \(C/(\rho_3+\rho_4)\). The shared frequency has size at most either relevant pair sum by the difference inequality. A zero shared frequency gives zero because of the internal slice. The \(1/b\) cost in the numerator is absorbed by the nonzero input lengths.
* In \(\langle U,Q U\rangle\) the two inverse pair sums multiply \(Q\) at the shared frequency. Its squared-frequency factor is at most the product of the two pair sums, so the resulting factor is bounded.

After squaring, the worst nonconstant contribution to the sum in (9), aside from \(C W^{-2}\), is bounded by
\[
       \frac{\rho_1^2+\rho_2^2}{\rho_3^2+\rho_4^2}
                             \prod_{i=1}^4\rho_i^{-2}
        \le C(\rho_1^{-2}+\rho_2^{-2})\rho_3^{-3}\rho_4^{-3}.
\]
Any three of the four frequencies are independent uniform variables when three are freely chosen and the fourth is fixed by the sum. Omit zero input slots before taking the bound, or define the inverse powers to be zero at zero and extend the nonnegative sums. Each normalized inverse square and inverse cube sum is bounded. Thus the total cost is at most \(C W^{-2} W^3=C W\). A constant factor in the vertex bound uses the same sign-insensitive estimate, since \(1\le C[(\rho_1^2+\rho_2^2)/(\rho_3^2+\rho_4^2)+(\rho_3^2+\rho_4^2)/(\rho_1^2+\rho_2^2)]\) on contributing tuples. This proves (9).

Finally use the Gaussian variance inequality \({\rm Var}_g f\le\mathbb E_g\langle\nabla f,G\nabla f\rangle\le C\mathbb E_g\|R_0^{1/2}\nabla f\|^2\) on each real tensor entry. For these polynomials it also follows by expanding in orthogonal Hermite polynomials after whitening, as each degree \(j\) has gradient energy \(j\) times its squared norm. The odd derivatives of the even polynomial \(\Theta\) have zero Gaussian mean. Applying the variance estimate successively to the weighted gradient, the centered weighted Hessian and the weighted third tensor therefore gives
\[
 \mathbb E_g\|R_0^{1/2}\nabla\Theta\|^2
   \le C\|R_0^{1/2}(\mathbb E_g\Theta'') R_0^{1/2}\|_{\rm HS}^2
          +C'\|(R_0^{1/2})^{\otimes4}\Theta''''\|_{\rm HS}^2 .
\]
Use (8)–(9) and apply the variance estimate once more to \(\Theta\). This finishes (2).

## Not done / not checked

GAP: Independent review is needed for the zero-frequency comparison, especially the change of the twelve constant columns and the two quarter-traces in (5). The Gaussian estimate controls a Taylor coefficient on the ordinary transverse slice. A use of the nonlinear transport in a partition integral would also require support, injectivity, higher-order estimates and a valid two-sided comparison of the resulting laws. There is no conclusion here on the physical trace, continuum limit or mass gap.

## Resume here

Check the normalization and sign of every term in (3) at the auxiliary constant test, before restricting the external projection back to the actual slice. Then check the far-frequency argument and the three-free-index count in (9). For a transport argument retain the scalar denominator in \(T_*\) and the order of the output multiplier \(B\).
