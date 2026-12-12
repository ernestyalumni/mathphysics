# YM-R348 | The Wilson cubic saves two logarithms in the pressure remainder

## Result

Use the two periodic fundamental \(SU(2)\) Wilson boxes of YM-R346, with the same action, \(W,q,D_N,\beta,\gamma_N,B_*(t)\), and write \(L=\log t\). We propose that for sufficiently small fixed \(c_0>0\), all sufficiently large \(t\), and every integer
\[
                 \sqrt L\le b\le c_0\sqrt{t/L},                     \tag{1}
\]
the formulas (2) and the first **two** lines of (3) in YM-R346 hold with
\[
       E_N=\frac{b^2}{t}+\frac{W L}{t^2}+t^{-10},\qquad
              \eta_N=E_N+t^{-1/4}/L .
\]
Explicitly the pressure and the action insertion are
\[
 \begin{aligned}
 Z_N&=e^{WB_*(t)}\frac{W^{3/2}t^{3/2}}{2^{9/2}\sqrt\pi\,D_N^3}
                          (L+\gamma_N+O(L\eta_N)),\\
 t\mathbb E_N S&=q/2+3+\beta W/t-\frac1{L+\gamma_N}+O(\eta_N).
 \end{aligned}                                                       \tag{2}
\]
At the largest widths this gives
\[
          K_b=\tfrac32 L+\log L+O(1),\qquad
                       tK_b'=\tfrac32+O(1/L).                        \tag{3}
\]
The derivative holds at fixed periods. At this endpoint the errors do not resolve \(\gamma_N\) in the pressure or the \(1/L\) term in the slope. With \(b_0=\lfloor c_0\sqrt{t/L}\rfloor\) the claimed same-coupling spatial comparison becomes
\[
     \boxed{\displaystyle
     0\le\frac{K(h,n,t)}{(2n)^3}
          \le C\,\frac{(\log t)^{5/2}}{t^{3/2}}
                    \qquad(h,n\ge b_0).}                            \tag{4}
\]
As in YM-R346 this is the raw spatial density for the ordinary Wilson field.

## Labels

**conjectured**. Conditional paper calculation. It uses YM-R347 for probability of chart coverage, the fixed-slice differential bounds of YM-R325, the finite-dimensional variance argument of YM-R327, the moment computations of YM-R323, and the log determinant kernel estimates of YM-R341. We use the coefficient and angular inputs of YM-R340 and YM-R346 with a change of range checked below. No simulations or formal replay.

## Evidence

### 1. Changed hypotheses in the restricted integral

Use all notation of YM-R341. At every \(a\) in its angular domain we will prove its three estimates (1) with
\[
                          F=\lambda^4 W L+t^{-10},
                     \qquad \lambda=t^{-1/2}.                       \tag{5}
\]
In particular the coefficient in this local assertion is \(\beta_N(a)\). Write \(\mathcal H=\{\|x\|_\infty<M\},\ M=A\sqrt L,\ x=v/\lambda\). Fix the angular and transverse chart constants first. Use the same small fixed \(\epsilon,\kappa\) as in YM-R347 and YM-R341. The cutoff multiplier \(A\) here is unrelated to the probability exponent of YM-R347, which will be fixed at 100. Choose a uniform positive lower bound for curvature in units of \(D\), smaller than the one for the constant-background quadratic. Choose \(A\) for the \(t^{-300}\) tails with that lower bound, then take \(c_0\) small depending on \(A\) and the fixed chart constants. On \(\mathcal H\), \(\lambda b M\le A c_0\) is sufficiently small to ensure containment in the full scaled chart and curvature for \(U_s\). Indeed the cubic, quartic and fifth-degree parts cost respectively at most
\(C\lambda b M,\ C(\lambda b M)^2,\ C(\lambda b M)^3\)
in the \(D\)-relative Hessian, by YM-R341 (5) and the Wilson cubic form bound. The full law with potential \(V\) has curvature by YM-R325 (2) and \(b^2/t=o(1)\). Convex combinations \(U_1+r\Delta\), \(\Delta=V-U_1\), have the same lower bound on \(\mathcal H\). This fixes the constants without assuming \(\lambda b M\to0\).

Consequently the variance inequality YM-R341 (6) and all the tilted linear estimates hold as there. In particular under every law on these domains before handle weighting,
\[
  \mathbb E x=0,\qquad \sup_i\mathbb E |x_i|^p\le C_p
                  \quad\text{for each fixed positive }p.            \tag{6}
\]
The constants are uniform also under the interpolations. We only use (6) before any added linear tilt, by applying the variance bound along such tilts. The large-field cutoff errors of YM-R341 (10), (13) and the radial identity remain valid since \(W\le t^2\), the same crude polynomial bounds hold on \(\mathcal H\) and the same tail bounds apply.

### 2. The Wilson vertex in the Fourier variance argument

Define \(R_0=D^{-1}\) on the ordinary transverse slice, \(H(x)=C_3''(x)\) for the Wilson cubic, \(K(x)=R_0^{1/2}H(x)R_0^{1/2}\). Use \(r_k\) for the ordinary inverse scalar symbol, zero at the constant frequency. For an orthonormal slice basis \(e_j\) put \(A_j=K(R_0^{1/2}e_j)\), \(\mathfrak M=\sum_j A_j^2\). We claim for every slice vector \(z\) and every nonzero frequency \(k\)
\[
        {\rm Tr}\,K(z)^2\le C\|z\|_2^2,\qquad
                   0\preceq\mathfrak M_k\preceq C r_k I .          \tag{7}
\]
**Wilson vertex lemma and proof.** Use the unitary Fourier transform with one component vector at each frequency. The array \(z\) is real and matrices are complexified for this calculation. On each face write the local product as
\(P(v)=P_0+P_1(v)+P_2(v)+P_3(v)+\cdots\),
using ambient quaternion Taylor components. The exact price is \(|P(v)-1|^2/2\), so its cubic term is
\[
      \langle P_1,P_2\rangle+\langle P_0-1,P_3\rangle .
\]
The constant commutator has \(|P_0-1|\le C |a|\,{\rm dist}(a,\mathcal C)\le C\kappa/b^2\) by subtracting the common-line projections in the cross product. The twisted first variation \(P_1\) is the ordinary oriented sum \(v_i(x)+v_j(x+i)-v_i(x+j)-v_j(x)\) plus a local linear term with coefficients \(O(1/b)\), by smoothness in the four constant factors. The second and third coefficients are bounded local tensors. Polarize this formula before estimating the entries. Every principal summand now carries a unit difference on one of its three inputs. Its multiplier has size at most the distance of that angle to zero. Translations contribute unit phases. Three unitary Fourier factors and the sum over the common base give \(W^{-1/2}\) with the third frequency fixed by momentum conservation. In particular for a repeated input the physical bound is
\(C(|z|_++b^{-1}\|z\|_2)\|z\|_4^2\)
by Hölder on the local translations. For unit Fourier columns at frequencies \(k,l\) the entry of \(H(z)\) is bounded by
\[
   C W^{-1/2}\big(d(k)+d(l)+d(l-k)+b^{-1}\big)|\widehat z(l-k)|,
\]
where \(d\) is distance of the Fourier angle to zero. This uses the collected trilinear vertex, before taking absolute values, and the two external projections have norm one or less. For the trace in (7) both \(k,l\) are nonzero, so the factor in parentheses is bounded by \(C(d(k)+d(l))\). Its square times \(r_k r_l\) is at most \(C(r_k+r_l)\). For given \(l-k\), the sum of these bounds divided by \(W\) is bounded, by YM-R323 (4). Summing in the difference proves the trace estimate. For the second bound follow YM-R323 (5) with \(k\) held fixed. The three frequencies are \(k,l,l-k\), all nonzero on contributing terms. Now use \(d(k)\le d(l)+d(l-k)\). The two summed inverse symbols are reduced to \(C(r_l+r_{l-k})\), leaving the exterior \(r_k\). Parseval in the input column gives (7).

It follows that \({\rm Tr}\,\mathfrak M^2\le C W L,\ \|\mathfrak M\|\le C b^2\). YM-R323 Section 2 then gives
\[
       \mathbb E{\rm Tr}\,K(x)^2\le C W,\qquad
       \mathbb E{\rm Tr}\,K(x)^4\le C W L,\qquad
       \mathbb E{\rm Tr}\,K(x)^6\le C W b^2 L .                     \tag{8}
\]
More explicitly \({\rm Cov}\,x\preceq C R_0\) by linear variance. The covariance controls \(\mathbb E K^2\) by \(C\mathfrak M\). The variance applied to entries of \(K^2\) charges \(C\,{\rm Tr}(\mathfrak M\mathbb E K^2)\) plus the squared Hilbert–Schmidt norm of the mean. For \(K^3\) the three differentiated terms are controlled by \(C\,{\rm Tr}(\mathfrak M\mathbb E K^4)\), and the squared mean costs at most \(\|\mathbb E K^2\|\,\mathbb E{\rm Tr} K^4\). No independence of Fourier modes is used.

### 3. The interacting variance table with fewer logarithms

As in YM-R341, put \(G=Q^{-1},\ u=G\nabla C_3,\ R=S_4-J_2,\ T=S_5-J_3\), and
\[
 A_4=\langle\nabla C_3,u\rangle,\quad
 B_5=\langle\nabla A_4,u\rangle,\quad
 P_*=\langle\nabla R,u\rangle,\quad N_*=\langle\nabla T,u\rangle .
\]
Use the primal and dual norms of YM-R341. Before inserting the handle,
\[
 \begin{aligned}
   \mathbb E|\nabla C_3|_-^2+\mathbb E|u|_+^2&\le C W,\\
   \sup_i\mathbb E|u_i|^4&\le C L^2,\qquad
                      \mathbb E\|u\|_2^2\le C W L,\\
   \mathbb E |H u|_-^2&\le C W L .
 \end{aligned}                                                        \tag{9}
\]
For the first line apply the variance inequality to the mean-zero equivariant vector \(R_0^{1/2}\nabla C_3\) and use (8). For the next line put \(w=G e_i\) for a scalar coordinate, using the extended inverse by zero on the orthogonal complement. Then \(\|w\|_2^2\le C L\) by the scalar Fourier bound for \(G(k)\) and the \(R_0^2\) diagonal estimate. By (7), \({\rm Tr}\,K(w)^2\le C L\). Since \(\nabla u_i=H(w)x\), the linear fourth moments from the tilted variance bound give
\[
           (\mathbb E|\nabla u_i|_-^4)^{1/2}\le C\,{\rm Tr}\,K(w)^2
                                                     \le C L
\]
by summing the squared linear coordinates in second norm. Apply the variance inequality to \(u_i\) and \(u_i^2\) as in YM-R323 (16), using \(\mathbb E u_i=0\). For the last line of (9), the derivative of \(H u\) is \(H(u)+H G H\). The vector variance bound of YM-R323 (17) costs \(C\mathbb E({\rm Tr}\,K(u)^2+{\rm Tr}\,K(x)^4)\), by weighted Schatten Hölder since \(\|D^{1/2}G D^{1/2}\|\le C\). Here for \(\Gamma=D^{1/2}G D^{1/2}\), Schatten Hölder gives
\(\|K\Gamma K\|_{\rm HS}\le\|\Gamma\|\|K\|_{S_4}^2\) and
\(\|K\Gamma K\Gamma K\|_{\rm HS}\le\|\Gamma\|^2\|K\|_{S_6}^3\).
Apply (7)–(8).

We obtain
\[
 \begin{array}{c|c}
 f&{\rm Var}\, f\ \text{at most}\\ \hline
 C_3&C W\\
 A_4,\ R,\ T&C W L\\
 B_5,\ P_*,\ N_*&C W b^2 L^2
 \end{array}\qquad
 \mathbb E|N_*|\le C W\sqrt L .                                    \tag{10}
\]
The first two cubic entries follow from (9), since \(\nabla A_4=2 H u\). For \(B_5\) use \(\nabla B_5=2H(u)u+4H G H u\). The first term costs \(C b^2\sum_i\mathbb E|u_i|^4\) in squared dual norm. For the second, apply YM-R323 (17) to \(H G H u\). Its derivative is
\[
                    H(G H u)+H G H(u)+H G H G H .
\]
* For the first weighted matrix the expected squared Hilbert–Schmidt norm is bounded by \(C\mathbb E\|G H u\|_2^2\le C b^2 W L\) by (7), (9).
* For the second it is at most \(C(\mathbb E{\rm Tr}\,K(x)^4\,\mathbb E{\rm Tr}\,K(u)^4)^{1/2}\le C W b^2 L^{3/2}\). Here the deterministic fourth trace bound of YM-R323 (15) still gives \(C b^4\sum_i|u_i|^4\) before expectation.
* For the third use \(C\mathbb E{\rm Tr}\,K(x)^6\le C W b^2 L\).

This proves the required variance bound for \(B_5\).

### 4. Evaluate the local derivatives in expectation

For \(f=R,T\),
\[
   \mathbb E (f'')^2\preceq C I,\qquad
   \mathbb E\|f''u\|_2^2\le C W L,\qquad
   \mathbb E|\nabla f|_-^2\le C W L .                              \tag{11}
\]
The local action Hessian entries are bounded sums of products of two or three nearby \(x_i\)'s. For the first inequality test on a deterministic vector, square, use bounded incidence and (6), and project only at the end. For the second, Hölder with (9) costs \(C L\) per row. The fixed \(J_2''\) has bounded operator norm. For \(J_3''(x)\) use the closed walks in YM-R341 Section 1 of length at most three. For a deterministic input \(w\), the scalar output in row \(i\) is bounded in \(L^2\) of the field, before slice projection, by \(\sum_j D_{ij}|w_j|\). Here \(D_{ij}\) is the sum of the absolute walk majorants starting at \(i\) and carrying the second input at \(j\), with the remaining field factor estimated by (6). Row and column sums are both bounded by \(C\) from the diagonal convolution estimate YM-R341 (2). Hence the first bound follows by Cauchy and summation. When the second input is \(u\), each product of a field component with \(u_j\) costs \(C\sqrt L\) in second norm by (6), (9). This proves the second bound. For the third apply the vector variance argument of YM-R341 Section 3 to \(\nabla f\) and use
\[
         {\rm Tr}(R_0 f'' R_0 f'')\le {\rm Tr}(R_0^2(f'')^2)
\]
before taking expectation. In particular (11) and (9) give the absolute mean bound on \(N_*\) in (10).

Apply the variance inequality to \(P_*, N_*\) using their gradients \(f''u+H G\nabla f\). The first term costs \(C b^2 W L\) in expected squared dual norm by (11). The second costs \(C b^2 M^2 W L\) using the relative cubic bound on \(\mathcal H\). This completes (10). We also have
\[
        \mathbb E|\langle\nabla f,u\rangle|\le C W L
                              \qquad(f=B_5,P_*,T).                 \tag{12}
\]
For \(T\) use (10). For \(P_*\) use (11) and (9) as in YM-R341 (9). For \(B_5\) the term \(4\langle H u,G H u\rangle\) is covered by (9). For its remaining term use the same derivative structure as in (7), now in physical coordinates:
\[
          |C_3'''[u,u,u]|
                  \le C\big(|u|_++b^{-1}\|u\|_2\big)
                                  \left(\sum_i |u_i|^4\right)^{1/2}.
\]
This follows from a curl paired with two locally translated entries at zero and the bounded coefficient change \(O(1/b)\). Use Poincaré on the zero-mean slice, then Cauchy in the law and (9), to give \(C W L\) as required.

In the action and determinant remainders on \(\mathcal H\) we use
\[
 \begin{gathered}
 \big(\mathbb E|\Delta|^2\big)^{1/2}
      +\big(\mathbb E|X_*-X|^2\big)^{1/2}\le C\lambda^4 W L,\\
       \mathbb E\|\nabla\Delta\|_2^2\le C\lambda^8 W L^2 .            \tag{13}
 \end{gathered}
\]
This uses moments of the local coordinates **before** a sum of absolute values. For each sixth-order local action remainder or radial term the cost per face in second norm is \(C\lambda^4\) by (6) and bounded derivatives. For the log determinant extend the same local matrix \(M(v)\) of YM-R341 to ambient entries, retaining its fixed input subspaces, and take \(\log|\det M(v)|\) near each nonsingular point. Restrict derivatives to the slice by projecting after the estimate. Use the kernel majorant for the differentiated rows times the inverse **preceding** YM-R341 (3), uniformly along every Taylor segment since \(b\lambda M\le A c_0\). For each walk of length at most four starting at a fixed row, the product of up to four entries has second norm bounded by a constant by (6) and Hölder. The bound on the differentiated inverse matrix is uniform at every point along the Taylor segment, so the absolute walk weights still sum to \(C L\) per initial row. This costs \(C\lambda^4 L\) in second norm per initial row, including the radial remainder. For a gradient coordinate fix the initial row at the single differentiated input, leaving three fields, then sum the squared row estimates and project orthogonally. The same local argument with five fields covers the action gradient. No independence or centering of distinct rows is needed.

### 5. Both interpolations

The cubic identity YM-R341 (10) is unchanged. With \(D_*=\lambda A_4+\lambda^2 P_*+\lambda^3 N_*\), (10) and \(\lambda b\sqrt L\le c_0\) give, in standard deviation,
\[
 \sigma(D_*)\le C\lambda\sqrt{W L},\qquad
 \sigma(\lambda^2 R+\lambda^3 T)\le C\lambda^2\sqrt{W L}.
\]
For the three odd tests in (12), \(\sigma(f)\le C b\sqrt W L\). The covariance with \(D_*\) therefore costs at most \(C\lambda b W L^{3/2}\le C W L\). Using (12) in the cubic identity and integrating \(d\mathbb E_s f/ds=-{\rm Cov}_s(f,\Phi)\) gives
\[
                |\mathbb E_s f|\le C\lambda W L
                           \qquad(f=B_5,P_*,T).
\]
For \(A_4,R\), the directional mean is now bounded by \(C\lambda W L\) and so is the covariance with \(D_*\). A second integration gives \(\mathbb E_s f=\mathbb E_g f+O(\lambda^2 W L+t^{-10})\) for these two tests. Thus YM-R341 Section 4 yields the same \(\beta_N(a)W/t\) in the log and polynomial insertion, with errors \(O(F)\) of (5). The \(N_*\) mean is multiplied by \(\lambda^4\).

Along the interpolation \(U_1+r\Delta\) the log correction from \(\Delta\) is obtained by integrating its mean. It costs \(O(F)\) by (13). This replaces the deterministic supremum comparison. Also
\[
 \sigma(\Delta)\le C b\lambda^4\sqrt W L,\qquad
                   \sigma(X)\le C\lambda\sqrt W .
\]
The first follows from the variance inequality and (13), the second from (10). Hence the integrated covariance error of the signed mean is \(O(b\lambda^5 W L)=O(F)\). Apply (13) again for \(X_*-X\) at \(r=1\). With the uniform tails this proves YM-R341 (15) with the new \(F\). The basepoint average of the handle gradient in YM-R341 (16) uses only second moments and the same variance inequality. The product of the resulting standard deviations is bounded by
\[
                    C\big(\lambda^3 b^3+\lambda^2 b^3 F/\sqrt W\big)
                         \le C'(b^2/t+F) .
\]
This proves the three asserted fixed-background estimates including the centered signed one. Neither a derivative of a log error nor a supremum norm for (13) has been used.

### 6. The actual Wilson integral

Choose \(c_0\) even smaller if needed to apply YM-R347 (1)–(3) with failure exponent 100. This replaces YM-R339 in the coverage and injectivity step of YM-R346. In particular the chart with no wrapping changes covers the high-probability event on the support of the handle weight. The resulting estimate for each omitted test is YM-R346 (5), with \(W\le t^2\) as before.

For \(e_a=(W/t)(\beta_N(a)-\beta)\) the pointwise comparison YM-R340 (1) gives only a bounded supremum, \(C b^2\log(2b)/t\le C'\), throughout (1), in fact \(O(c_0^2)\). Thus \(e^{e_a}\le C\) and \(|e^{e_a}-1|\le C|e_a|\). The integrated bound (10) in YM-R340 continues to hold, as follows. Its proof uses \(|a|^2\le C b^{-2}|y|^2\) and \((1+z)e^{-z} L_a\le C e^{-z/2}\), with \(z=t S_0\), \(y_i=W^{1/4}\operatorname{Im}e^{a_i}\) and \(L_a\) the normalized Jacobian determinant in YM-R346. These estimates require only the angle cap and \(\log^2(2b)=o(t)\). Integration on the fixed ball costs \(O(t^{-3}L)\) without a weight and \(O(t^{-3})\) with \(|y|^2\). Therefore after the \(W^3\) measure normalization the error is at most
\[
       C (W/t)b^{-2}t^{-3}(L+\log(2b))
                           \le C' t^{-3} L b^2/t .
\]
In YM-R346 (6) both terms with \(e_a\) or \(e^{e_a}-1\) are thus charged after integration. The other errors use the fixed-background bounds of Section 5 multiplied by bounded \(e^{e_a}\) and at most \(C(1+z)\). Since \(E_N=O(1/L)\), exponentiating the transverse log remainder costs \(O(E_N)\) uniformly. The remaining angular determinant comparison and signed angular evaluation in YM-R346 Section 2 use only \(W\le t^2\), \(\log(2b)=O(L)\) and the same fixed amplitude bounds. The leading denominator is of order \(L\) in the common units, and the signed numerator has error \(O(L\eta_N)\), giving (2).

The scalar product of YM-R346 Section 3 has \(|\log\Phi_b(2b)|\le C\) also in (1), since \(b\omega_k\ge c|k|\) on the centered nonzero spatial modes, independently of \(t\). The exact extensive cancellations there give (3). At \(b_0\) we have \(b_0^3\ge c t^{3/2}/L^{3/2}\). Thus YM-R165 (1) with the bound \(K_{b_0}=O(L)\) gives (4). No differentiation across periods is involved.

## Not done / not checked

GAP: These estimates are conditional on the cited finite-box Wilson inputs and need independent review. The chart in the maximum norm has an obstruction on larger boxes in YM-R347 (4). The density bound on the physical trajectory still leaves a factor of order \(M^3\) in the total bound before the logarithmic gain. There is no physical small-cost estimate, continuum construction or gap proof.

## Resume here

Check the use of the two triangle inequalities in (7) before the Fourier sums, the moment bounds for walks in (11) and (13), and the replacement of the uniform potential comparison by a log interpolation. At \(b\) of order \(\sqrt t\) an averaged chart would require new coverage and form estimates. For a pressure bound alone, an additive error of order \(\log t\) in the log of each volume would suffice.
