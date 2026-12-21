# N41 C0r. Post-radial shared-rim cutoff bounds

**Status.** Paper bound and prospective arithmetic design. This improves the pre-radial C0 allowance in the connected-corner note at b8f661b6b, Section 7. It retains every allowed electric spin and the common shared-frame conjugation. No new physical row calculation or cutoff-independent row sign is claimed.

## 1. Exact Haar sector norm after the two nonshared radial averages

Write \(d_n=n+1\), \(\alpha_n\) for the normalized temporal Wilson character coefficient, and
\(w_n=d_n\alpha_n^2\) for the rim character amplitude. The fixed shared-frame corner in (9)--(10) of the connected-corner note is
\[
 H_g(x,Y)=E_{n_2,n_3}\prod_{ij\in\{12,13,23\}}
    p(x_{ij}\widehat g_iY_{ij}^{-1}\widehat g_j^{-1}),
\quad
 \widehat g_1=1,\quad \widehat g_2=n_2g,\quad \widehat g_3=n_3g.
\]
Use product Haar in \(Y\) initially. For a fixed triple of rim labels \(\ell=(a,b,c)\), let \(F_\ell\) be this averaged term including its three rim amplitudes. Different triples belong to mutually orthogonal tensor Peter--Weyl sectors. Let
\[
 R(n,m)=\frac{1}{d_nd_m}
       \sum_{J=|n-m|,\,|n-m|+2,\ldots,n+m}d_J\alpha_J^2 .
\]
Then the post-radial Haar norm is exactly
\[
 \|F_\ell(x,g;\cdot)\|_{\rm Haar}^2
          =(w_aw_bw_c)^2 R(a,c)R(b,c). \tag{1}
\]
In particular no assumptions on ancestor \(x\), shared frame \(g\), or relative rotation of the three \(Y\) coordinates are required. For \(m=0\), \(R(n,0)=\alpha_n^2\), as in the two-rim exact Cartesian reader.

Here is the index justification. At \(n_2=n_3=1\) the three terms without the \(w\) amplitudes are translated characters, each of Haar norm one. Substituting
\[
 Y'_{12}=g^{-1}n_2gY_{12},\qquad
 Y'_{13}=g^{-1}n_3gY_{13},\qquad
 Y'_{23}=g^{-1}n_3gY_{23}g^{-1}n_2^{-1}g
\]
into that base product gives precisely the frame-dependent characters above. Thus the \(n_2\) action couples a left index on rim 12 to a right index on rim 23. The \(n_3\) action couples a left index on rim 13 to the remaining left index on rim 23. Pullback or inverse conventions can interchange a representation and its dual, without changing the SU(2) fusion list or the central spectral scalar. Conjugations by fixed \(g\) preserve the central integration law. The two actions commute and preserve each label sector.

Identify a Haar spin-\(n\) sector using the basis \(\sqrt{d_n}D^n_{ij}(Y)\). A unit-norm translated character, even with an inverse in its argument, corresponds to a unitary coefficient matrix divided by \(\sqrt{d_n}\), possibly transposed or conjugated. Both individual indices of this vector have reduced density \(I/d_n\). The product of three such vectors has independent such reduced densities on the used index of rim 12 and that of rim 13. The two integral operators \(K_2,K_3\) on the coupled indices are central convolution averages. Their squares have scalars \(\alpha_J^2\) on the full fusion projections \(P_J^{a,c}\) and \(P_J^{b,c}\), respectively.

The partial trace of \(P_J^{a,c}\) over the used rim-12 index commutes with the representation on the remaining rim-23 index. It is \(d_J I_c/d_c\) by Schur's lemma and its full trace \(d_J\). Averaging it against \(I_a/d_a\) yields the scalar \(d_J/(d_ad_c)\). Taking this partial trace for \(K_2^2\), and the corresponding rim-13 trace for \(K_3^2\), leaves scalars on the two ends of rim 23. Their expectation in its translated-character vector is therefore the product of the two scalars, even though those ends may be entangled. Since \(K_2,K_3\) are commuting self-adjoint operators, this evaluates the squared norm after the averages and proves (1).

Each \(R(n,m)\le\max_{J\text{ in fusion}}\alpha_J^2\), because the dimension weights sum to one. When the coefficients are monotone decreasing this gives \(\alpha_{|n-m|}^2\). No monotonicity premise is needed for (1); the full weighted sum is preferable. In particular even when \(n=m\) and the channel \(J=0\) survives at full strength, its weight is only \(1/d_n^2\) in (1). This avoids a large loss in the bound from retaining only the weakest suppressed intermediate spin.

## 2. Exact operator norm of the magnetic cross-sector multiplication

The one-chord magnetic reference is central with positive character coefficients \(c_r=c_r(s)\) at positive coupling \(s\); its density relative to Haar is
\(W_s=\sum_r d_r c_r\chi_r\).
For the Haar sector projections \(P_n,P_m\), set
\[
 G_{nm}=\sum_{r=|n-m|,\,|n-m|+2,\ldots,n+m}d_r c_r.
\]
Then
\[
 \|P_m W_s P_n\|_{\rm op}=G_{nm}, \tag{2}
\]
where \(W_s\) denotes multiplication. This is a norm between whole matrix-coefficient sectors, including noncentral functions. It is stronger than bounding each character by its dimension.

To verify (2), for one character \(\chi_r\) write \(f_A(Y)=\sqrt{d_n}\operatorname{Tr}(A D^n(Y))\) with Haar norm \(\|A\|_{\rm HS}\). When \(m\in n\otimes r\), let \(J:V_m\to V_n\otimes V_r\) be an isometric intertwiner. SU(2) fusion has multiplicity one. The projected product has normalized coefficient matrix
\[
 \sqrt{d_n/d_m}\,\Phi(A),\qquad \Phi(A)=J^*(A\otimes I_r)J.
\]
The coefficient map is a unital compression and
\(\Phi(A)^*\Phi(A)\preceq\Phi(A^*A)\).
Moreover \(\operatorname{Tr}\Phi(A^*A)=(d_m/d_n)\operatorname{Tr}A^*A\), since the partial trace of \(JJ^*\) over \(V_r\) is \((d_m/d_n)I_n\). Thus the displayed normalized coefficient map has Hilbert--Schmidt norm at most one. Outside the fusion list its projection is zero. On the normalized character \(f=\chi_n\) equality is attained, since \(P_m(\chi_r\chi_n)=\chi_m\) for each allowed \(r\). Nonnegative magnetic coefficients give (2) by the triangle inequality and simultaneous attainment on \(\chi_n\). In particular \(G_{nm}=\int\chi_n\chi_m W_s\,d{\rm Haar}\) is a positive semidefinite real Gram matrix in its label indices, but the proof of (2) is needed to use its entries for arbitrary matrix coefficients.

## 3. Positive allowances for all six corner moments

Define
\[
 \gamma_\ell=w_aw_bw_c\sqrt{R(a,c)R(b,c)},\qquad
 B_{IJ}=\sum_{\ell\in I,\ell'\in J}
       \gamma_\ell\gamma_{\ell'}G_{aa'}G_{bb'}G_{cc'}, \tag{3}
\]
where \(I,J\) are sets of triples and all terms are nonnegative.
The retained set is \(L=\{0,\ldots,K\}^3\), and its complement is \(T\). Denote all triples by \(\Omega\). Equations (1)--(2) give
\[
 \|H_g-H_{g,K}\|_{\lambda}^2\le B_{TT},\qquad
 \|H_g\|_\lambda^2,\|H_{g,K}\|_\lambda^2\le B_{\Omega\Omega}. \tag{4}
\]
These estimates hold for every \(g,x\). For either fixed shared frame or independent frames and for any common conjugation \(r\), replacing the two full \(H\) factors in the raw inner product by their \(K\)-cutoffs omits precisely all label pairs with at least one label in \(T\). Conjugation acts unitarily within each Haar sector and preserves the product magnetic law. Thus
\[
 |T_{\rm full}-T_K|,\ |T^0_{\rm full}-T_K^0|
                   \le \eta=2B_{TL}+B_{TT}. \tag{5}
\]
This is valid before or after integrating shared frames or the one common \(r\). It therefore applies to each of \(U,V,U_0,V_0\). For Haar magnetic reference \(G_{nm}=\delta_{nm}\), so the mixed term vanishes exactly. For nonzero magnetic coupling the actual label mixing is paid by (2), including cross-label terms even when \(p_K\) is signed.

The constant sector gives the separate mean error and retained mean upper
\[
 m_T=\sum_{\ell\in T}\gamma_\ell G_{0a}G_{0b}G_{0c},\qquad
 m_L=\sum_{\ell\in L}\gamma_\ell G_{0a}G_{0b}G_{0c}.
\]
For all fixed \(g,x\), \(|m(g)-m_K(g)|\le m_T\), \(|m_K(g)|\le m_L\).
The raw mean \(M\) error is at most \(m_T\), and the raw \(Z\) error is at most
\[
                          \eta_Z=2m_Tm_L+m_T^2. \tag{6}
\]
The independent \(Y\) copies in \(Z\) are handled by these mean bounds.
For the six-rim joined row through the common \(g\), (4) and a telescoping difference across the two corners give full row \(L^2\) allowance
\[
               \delta_{\rm joined}\le2\sqrt{B_{TT}B_{\Omega\Omega}}. \tag{7}
\]
The subsequent common conjugation contracts \(L^2\). This additional bound can be used directly in N41's joined-row test, independent of the five one-corner thresholds. Equations (4)--(7) are absolute errors, not directional signs of the actual physical tail.

For comparison, the C0 whole one-rim squared norm is
\(L_0^2=\sum_{n,m} w_nw_mG_{nm}\), and its omitted sector squared norm is \(\Delta_0^2=\sum_{n,m>K} w_nw_mG_{nm}\).
Since \(R\le1\), the unaveraged product majorant dominates (3). Indicator union over the marked tail rim in each label triple and Cauchy--Schwarz in the positive semidefinite \(G\) imply \(B_{TT}\le9\Delta_0^2L_0^4\), and \(B_{\Omega\Omega}\le L_0^6\).
Indeed a cross pair with different marked rims gives factors bounded by
\((\sum_{n>K,m}w_nw_mG_{nm})^2L_0^2\le\Delta_0^2L_0^4\),
as does a pair with the same marked rim. Also \(2B_{TL}+B_{TT}\le2\sqrt{B_{TT}B_{\Omega\Omega}}\) by the same Gram Cauchy--Schwarz, subtracting \(B_{TT}\ge0\).
Thus both (5) and (7) are analytically at most the pre-radial C0 allowance \(6\Delta_0 L_0^5\). The actual gain is yet to be calculated with directed positive coefficients.

The N38k sufficient allocation uses \(e_C^0\le0.045,e_C\le0.09,u_C\le0.05,w_C^0\le0.07,w_C\le0.22\). Given \(M\in[14/25,36/25]\) from the independent magnetic mean bound, set \(d_{M^2}=m_T(72/25+m_T)\). Then the absolute uncertainty charged to the signed test \(U-(1+E)M^2\) is at most \(\eta+(1+E)d_{M^2}\), and the corresponding test with \(U_0\) is identical. For \(Z-(1+u)M^2\) it is \(\eta_Z+(1+u)d_{M^2}\). For \(V-U-Z+(1-W)M^2\), or its invariant counterpart, the charge is at most \(2\eta+\eta_Z+(1-W)d_{M^2}\). These are sufficient additional errors before testing the full moments at a fixed ancestor, divided by \((14/25)^2\) if expressed in normalized variance units. A directed finite-cap margin greater than the respective charge suffices to carry that test to full spin. An isolated small charge is not a full-spin sign or a uniform input cover.

## 4. General two-rim Cartesian rotation addendum

For completeness the E1 quadratic pair-Gram reduction has an exact higher-label extension. After the independent nonshared-frame averages the scalar rim polynomial on rims 12 and 13 is
\(F(t)=\sum_{n\le K}d_n\alpha_n^3\chi_n(t)\) with \(\chi_n\) the degree-\(n\) SU(2) scalar Chebyshev character. Expand \(F(h\cdot Y)F(h'\cdot Y)\) in Cartesian powers. At fixed \(Y_0\), the direction is uniform on \(S^2\). For vectors \(u,v\in\mathbb R^3\) write \(A=|u|^2,B=|v|^2,C=u\cdot v\). For \(i+j\) even,
\[
 E[(u\cdot n)^i(v\cdot n)^j]=
 \frac{\displaystyle\sum_{\substack{0\le z\le\min(i,j)\\z\equiv i\equiv j\ (2)}}
 \binom iz\binom jz z!(i-z-1)!!(j-z-1)!!
 A^{(i-z)/2} B^{(j-z)/2} C^z}{(i+j+1)!!},
\]
with \((-1)!!=1\). This is sphere pairing counting, and odd total degree gives zero. The remaining radial factor for powers \(d^p(d')^q\) is the scalar moment of \(Y_0^{p+q-i-j}(1-Y_0^2)^{(i+j)/2}\). This produces a finite polynomial in the two vector dot products and their scalar components for every cap.

The common Haar rotation of two dot powers also has a polynomial formula at arbitrary degrees. The monomial Legendre expansion is \(z^p=\sum_\ell c_{p\ell}P_\ell(z)\) with
\[
 c_{p\ell}=\frac{(2\ell+1)p!}{(p-\ell)!!(p+\ell+1)!!}
\]
for \(0\le\ell\le p\) and \(p-\ell\) even, zero otherwise. Orthogonality gives \(c_{p\ell}=(2\ell+1)\int_{-1}^1 z^pP_\ell(z)\,dz/2\); Rodrigues' formula and \(\ell\) integrations by parts give the displayed coefficient, including \(c_{00}=1\), \(c_{11}=1\), \(c_{20}=1/3,c_{22}=2/3\). Use the ordinary spherical harmonic addition formula for the Haar rotation:
\[
 E_R[P_\ell(\hat u_1\cdot R\hat v_1)P_j(\hat u_2\cdot R\hat v_2)]
  =1_{\ell=j}\frac{P_\ell(\hat u_1\cdot\hat u_2)P_\ell(\hat v_1\cdot\hat v_2)}{2\ell+1}.
\]
Writing \(Z_\ell(D,Q)=Q^{\ell/2}P_\ell(D/\sqrt Q)\), a polynomial in \(D,Q\), and \(A_i=|u_i|^2,B_i=|v_i|^2,D_u=u_1\cdot u_2,D_v=v_1\cdot v_2\), gives
\[
 E_R[(u_1\cdot Rv_1)^p(u_2\cdot Rv_2)^q]=\sum_\ell
 \frac{c_{p\ell}c_{q\ell}}{2\ell+1}
 (A_1B_1)^{(p-\ell)/2}(A_2B_2)^{(q-\ell)/2}
 Z_\ell(D_u,A_1A_2)Z_\ell(D_v,B_1B_2).
\]
Only matching parity contributes. This identity follows from the unit-vector formula when all norms are positive and extends by polynomial identity/continuity when a norm vanishes. It has no division by a vector norm. For \(p=q=2\) it reduces to the already independently compared E1 formula. For the two active rims \(D_u=x_1\cdot x_2-a_1a_2\) and \(D_v=x_1\cdot x_2-b_1b_2\) as before. Thus all \(g,g'\) integrals still reduce to Cartesian central monomial moments without an explicit common rotation quaternion expansion. This is a paper extension within the two-rim geometry. A three-rim rotation or nonshared-frame contraction needs additional channels.
