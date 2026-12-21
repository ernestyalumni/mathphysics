# YM-N41E2c — exact bilinear color blocks and compact Gram factorization

## Claim and scope

For the E0 averaged symmetric-power basis and E1's actual common-color projection, every central bilinear color Gram reduces to a single real-rational multiplicity matrix per color (real when the central coefficients are real rational in these conventions), times a fixed binomial tensor. In particular the compact projected Gram W0 factors into three multiplicity Grams divided by the **same exact singlet norm** used by E1. This removes all magnetic-index loops from the compact Gram itself and enables a streamed six-moment consumer whose local multiplicity buffers have at most \((K+1)^3(4K+1)\) coefficients. The exact coefficient generation and wall time at large cap are separate. This is a paper derivation following E0 (56280ab03), E1a, E2's interface, and the fixed basis verified on the cap-one regression. No measurement is registered here.

## 1. Central pair in the E0 convention

Let \(V_R=\mathrm{Sym}^R(\mathbb C^2)\) with averaged symmetric basis \(v_A\), \(A=0,\ldots,R\). The norm squared of \(v_A\) is \(1/\binom RA\); the basis is orthogonal. Write \(D^R(r)\) for the group matrix in this basis. For every \(R\), the bilinear invariant line of \(V_R\otimes V_R\) is spanned by
\[
 \mathcal I_R=\sum_{A=0}^R(-1)^A\binom RA v_A\otimes v_{R-A}.        \tag{1}
\]
Indeed the tensor \(e_0\otimes e_1-e_1\otimes e_0\) is invariant under determinant-one matrices; its Rth product, symmetrized independently in each factor, is exactly (1), with coefficient \((-1)^A\binom RA\) because each of the \(\binom RA\) orientations projects to \(v_A\) in the first factor and \(v_{R-A}\) in the second. Distinct irreducibles have no bilinear invariant in \(V_R\otimes V_S\) unless \(R=S\), by self-duality and the SU(2) Clebsch–Gordan rule.

Use E1's forward-basis color functions
\[
 f^n_{R,A}(Y)=\sum_{i,j} B_R[A,(i,n-j)]t_jD^n_{ij}(Y),
 \qquad t_j=(-1)^j\binom nj,
\]
where \(B_R\) is the E0 rational dual intertwiner for \(V_n\otimes V_n\). These transform as the coordinates of a column in \(V_R\) under common conjugation of Y. This is precisely the convention in the E2 interface. Conversely the forward matrix entry is \(t_j^{-1}\sum_{R,A}C_R[(i,n-j),A] f^n_{R,A}\). The possible colors are \(R=0,2,\ldots,2n\).

Under any central law (including a real or complex finite signed central law for these polynomial moments), conjugation invariance places the bilinear covariance vector \((E f^n_{R,A}f^{m}_{S,B})_{A,B}\) in the invariant subspace. Thus
\[
 E f^n_{R,A}f^m_{S,B}
 = \mathbf 1_{R=S,A+B=R}\,(-1)^A\binom RA\,\Gamma_R[n,m],
 \quad
 \Gamma_R[n,m]=E f^n_{R,0} f^m_{R,R}.                       \tag{2}
\]
No Hermitian conjugation appears here. The same formula applies to the shared frame g with its own central law and its larger range of degrees. The expectation in color \(R>0\) vanishes because its column must be invariant. At \(R=0\) record the one mean vector \(m[n]=E f^n_{0,0}\). In the E0 real rational intertwiner convention, the entries of the central law's forward pair map are real rational when the coefficient list is real rational, so \(\Gamma_R\) is real rational. Since R is even, interchanging the two factors of (1) has sign \(+1\); by commutation of scalar functions it follows that \(\Gamma_R[n,m]=\Gamma_R[m,n]\). We do not require positivity of these **bilinear** matrices.

This identity means that each \(\Gamma_R\) can be computed by a single paired color-integral entry for each multiplicity pair (n,m), using E0 exact forward-map expansion and central pair integration. All other color entries then follow from (2). If the fiber law is not conjugation invariant, this reduction is unavailable.

## 2. Compact three-color Gram

Fix three admissible E1 colors \(\mathbf R=(R_1,R_2,R_3)\). Their common singlet \(I_A\) is the exact rational invariant column in \(V_{R_1}\otimes V_{R_2}\otimes V_{R_3}\), with \(A=(A_1,A_2,A_3)\) in the full magnetic weight range. E1 uses the normalized dual
\[
 J_A=\frac{I_A}{\|I\|^2\prod_{j=1}^3\binom{R_j}{A_j}},
 \qquad
 \|I\|^2=\sum_A \frac{I_A^2}{\prod_j\binom{R_j}{A_j}}.
\]
The spin representations and E0 intertwiner columns are real in this polynomial coordinate convention, so the squared norm uses real squares. The exact E1 coefficient extraction is \(z_{\mathbf n,\mathbf R}=\sum_A h_A I_A\); the corresponding projected value basis is
\[
 F_{\mathbf n,\mathbf R}
   =\sum_A J_A \prod_j f^{n_j}_{R_j,A_j}(Y_j).
\]
With \(\bar A=(R_1-A_1,R_2-A_2,R_3-A_3)\), invariance under the common group element sending \(e_0\mapsto e_1\), \(e_1\mapsto-e_0\) gives
\[
 I_{\bar A}=(-1)^{\sum_j A_j} I_A,\qquad
 J_{\bar A}=(-1)^{\sum_j A_j}J_A .
\]
This follows directly from its action \(v_{A_j}\mapsto(-1)^{A_j}v_{R_j-A_j}\); the binomial products are unchanged. It does not require a particular E0 scale for the column. The three independent central output laws and (2) now imply that W0 vanishes between distinct color triples and that
\[
\begin{split}
 W_0[(\mathbf n,\mathbf R),(\mathbf m,\mathbf R)]
   &=\left(\prod_{j=1}^3\Gamma_{R_j}[n_j,m_j]\right)
      \sum_A J_A J_{\bar A}
               (-1)^{\sum_j A_j}\prod_j\binom{R_j}{A_j} \\
   &=\frac{\prod_{j=1}^3\Gamma_{R_j}[n_j,m_j]}{\|I\|^2}.
                                                               \tag{3}
\end{split}
\]
The last sum is \(\sum_A I_A^2/(\|I\|^4\prod_j\binom{R_j}{A_j})\). Thus the normalization in (3) is exactly the E1 dual, not a Euclidean norm or an arbitrary intertwiner scale. It is unchanged in the full contraction under rescaling I because z rescales correspondingly. Nonadmissible color triples have no projected coefficient. This explicitly reduces the E1 compact Gram construction from a sum over magnetic weights to three multiplicity coefficients and the single cached singlet norm.

## 3. Streamed axis schedule

For each ordinary Y variable, apply the exact forward-to-color coefficient map (the transpose of the forward-entry inverse formula above) on its coefficient index. Apply the same change to the shared g variable. Let \(h_{\mathbf R,A}(\mathbf n)\) denote the resulting tensor coefficient block at four colors \(\mathbf R=(R_1,R_2,R_3,R_g)\) and four magnetic indices \(A\). Its indices \(\mathbf n=(n_1,n_2,n_3,r)\) range over \(R_i/2\le n_i\le K\) and \(R_g/2\le r\le4K\). The full V is exactly
\[
 V=\sum_{\mathbf R,A}
     (-1)^{\sum_i A_i}\prod_i\binom{R_i}{A_i}\ 
 h_{\mathbf R,A}^{\mathsf T}
 \left(\Gamma_{R_1}\otimes\Gamma_{R_2}\otimes\Gamma_{R_3}
             \otimes\Gamma^{g}_{R_g}\right)
 h_{\mathbf R,\bar A}.                                         \tag{4}
\]
This is a bilinear contraction of the coefficients of the two opposite magnetic weights in one fixed color quadruple. The four Grams are small centered multiplicity matrices with the degrees just stated; no dense tensor-product Gram needs to be formed. Since the \(\Gamma\) matrices are symmetric and every R is even, the summand for \(\bar A\) equals that for A. One can retain the lexicographically first representative of each complement pair, count non-self-complementary pairs twice, and self-complementary weight tuples once. The signed binomial product in (4) is preserved in exact modular arithmetic. No color truncation beyond the already registered rim cutoff occurs.

For M use all four color-zero axes and their mean vectors. For Z first mean-contract the three Y color-zero axes, then use the shared g color Gram (2). For U first mean-contract the g color-zero axis, then use the three Y color Grams. For U0 and V0 use compact coefficients z on each admissible Y color triple; there are no Y magnetic indices after this projection, and the Gram across the three Y multiplicities is exactly (3). U0 mean-contracts the color-zero g axis first; V0 retains the g complement pairs as in (4). Hence the same resident CSR axis and deterministic bilateral dot principles of E2 apply to **one multiplicity block** and its complement, with a scalar sign or singlet-normalization factor.

For cap K the size of a full fixed color/weight multiplicity block is
\[
 (K-R_1/2+1)(K-R_2/2+1)(K-R_3/2+1)(4K-R_g/2+1)
 \le (K+1)^3(4K+1).
\]
At K=5 this is at most 4536 complex residues, or 36,288 bytes. Two input blocks and two output/work blocks occupy at most 145,152 bytes, before small local Grams and partials. These figures are a local memory bound for the **axis contraction**, not for the coefficient generator, exporter, input spool, or entire run. The number of possible color/weight tuples before removing zeros is at most \((K+1)^6(4K+1)^2=20{,}575{,}296\) at K=5. The total operation count can still be substantial; all allowed tuples must be generated or proved zero. A coefficient generator restricted to chosen colors, or a sorted streamed producer with complete key coverage, is therefore necessary before claiming affordability.

## 4. Exact prospective checks

Before using the factorization in a physical cap-two or larger acquisition, verify (2) against the E0 full central pair for every allowed color pair and magnetic complement in a registered small cap. In particular include a nonzero mixed-spin pair (n,m), an odd A with nonzero \(\Gamma_R\), and an opposite-weight rather than identical-weight mutation. Verify (3) against the independently expanded E1 projected Gram for every cap-one projected label pair, including a nontrivial color triple and the signed norm mutation. Test the complete six moments on an exact fixture using (4), its mean adaptations, and both compact (3) and prior expanded projection references. Keep the Gaussian integer CRT and coefficient error budgets separate from these identities. No run or source freeze for these prospective tests is implicit in this paper note.

These identities reduce the resident axis contraction memory and simplify the common-color Gram algebra. They neither imply that the remaining physical cap-five coefficient generator fits a runtime budget nor establish N41's signed row bound or continuum mass gap.
