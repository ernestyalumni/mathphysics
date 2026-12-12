# YM-R143 addendum. Six complex charges in fundamental SU(3)

## Result

The following finite implication uses the R143 midpoint laws and the matrix comparison proved on paper in sections 1–2 and 4 below. On the untwisted periodic fundamental \(\mathrm{SU}(3)\) Wilson lattice put \(N=2m\) for an integer \(m\ge1\) and use a common \(\beta\ge0\). Denote
\[
 R=\frac{Z_\beta(m,N,N,N)^2}{Z_\beta(N,N,N,N)},\qquad
 w=W(N,m)
\]
where \(w\) is the mean real normalized trace on the long cube of a rectangle winding once spatially and extending halfway in time. Then
\[
 R\le 53/50\quad\Rightarrow\quad
 w\le\sqrt{7R/12}\le\sqrt{371/600}.
\]
Accounting for the dimension of the subspace tested by the six windings strengthens the uniform cap to
\[
                  R\le 53/50\quad\Rightarrow\quad w<39/50.          \tag{1}
\]
This uses the two temporal arcs from the two-color comparison with a different test. The six characters \(\sigma e_i\) for the two spatial orientations in three directions are pairwise distinct in \((\mathbb Z/3)^3\). Scalar traces and traceless matrices enter separate estimates.

## Labels

**Conjectured under the program's truth standard.** Two independent readings accepted the two finite calculations on paper, assuming the midpoint laws. No kernel proof or human expert acceptance is claimed.

## Evidence

### 1. Scalar traces under the difference of the laws

Use the two laws of `YM-R143-winding-strip-obstruction.md`, equations (2) and (3). They apply to the fundamental \(\mathrm{SU}(3)\) action because the Wilson price uses the real normalized trace and the same projected scalar kernel. Here \(\mu\) is the short-box first-slice law and \(P_2\) is the long-box joint law at times \(0,m\). The continuous projected kernel \(L=T^m\) obeys the positive two-point minor pointwise. For slice Haar \(dx\), the laws are \(L(x,x)\,dx/X\) and \(|L(x,y)|^2\,dx\,dy/Y\), where \(X,Y\) are the short and long partition functions. This includes \(m=1\) by direct diagonal integration. The two temporal arcs on the long cube then use distinct links. The minor implies
\[
  Q:=R\mu\otimes\mu-P_2\ \ge0,\qquad Q(1)=r:=R-1\ge0 .
\]

Write \(U_i\) for the three straight spatial winding holonomies from the same vertex at time zero. At the matching vertex at time \(m\) use \(U_i'\), conjugated back by the same forward temporal transport \(C_+\) to give \(V_i=C_+U_i'C_+^{-1}\). For \(j=(i,\sigma)\) with \(i=1,2,3\) and \(\sigma=\pm1\), take
\[
 H_j=U_i^\sigma=a_j I+b_j,\qquad
 K_j=V_i^\sigma=c_j I+d_j,
 \qquad a_j=\operatorname{tr}(H_j)/3,\quad c_j=\operatorname{tr}(K_j)/3 .
\]
The traceless matrices \(b_j,d_j\) are vectors in the eight-dimensional **complex** Hilbert space \(\mathcal V\) with inner product \(\langle b,d\rangle=\operatorname{tr}(b^*d)/3\). Thus \(\|b_j\|^2=1-|a_j|^2\). Negative orientations give complex conjugate scalar parts and adjoint matrix parts. In particular these six variables are dependent.

Under the short-box law, multiplying one spatial seam on all time slices by a primitive cube root of unity preserves every plaquette and product Haar. The six distinct nonzero characters are \(\sigma e_i\) in \((\mathbb Z/3)^3\). Within each conjugate pair the two characters are opposite, and their difference \(2e_i\) is nonzero modulo three. Consequently, for \(u=\mathbf E_\mu|a_j|^2\) independent of \(j\) by short-box spatial permutation symmetry and complex conjugation,
\[
 \mathbf E_\mu a_j=0,\qquad
 \mathbf E_\mu\overline{a_j}a_k=u\,\delta_{jk},\qquad
 \mathbf E_\mu\langle b_j,b_k\rangle=(1-u)\delta_{jk}.                \tag{2}
\]
In the second identity the entry for \(k=(i,-\sigma)\) and \(j=(i,\sigma)\) is \(\mathbf E_\mu\overline{a_j}^{\,2}=0\).

Put \(Z=\sum_{j=1}^6\overline{a_j}c_j\). This is real since the two signs pair up. Write \(S=\mathbf E_{P_2}Z/6\) and \(A=\mathbf E_{P_2}|a_j|^2\), where \(A\) is independent of \(j\) by symmetry of the long cube. The nonnegative lower-slice test of \(Q\) gives \(A\le Ru\). By (2) the independent mean of \(Z\) is zero and its independent second moment is \(6u^2\). Cauchy–Schwarz under the **positive difference measure** \(Q\) gives
\[
 36S^2=|Q(Z)|^2\le r Q(|Z|^2)
      \le r(6R u^2-36 S^2),\qquad
 |S|\le u\sqrt{r/6}.                                                  \tag{3}
\]
This calculation also covers \(r=0\).

### 2. The traceless matrix bound

Let \(G(x)\) and \(G(y)\) denote the Gram matrices of the two sets of traceless vectors. Conjugation by the common \(C_+\) preserves \(G(y)\). Define an operator on \(\mathcal V\) by
\[
 Mv=\sum_j b_j\langle d_j,v\rangle.
\]
Use the ordinary Hilbert–Schmidt norm on operators on \(\mathcal V\), with **no** further division by eight. Then
\[
 \mathbf E\|M\|_{\rm HS}^2
 =\mathbf E_{P_2}\operatorname{tr}(G(x)G(y))
 \le R\operatorname{tr}((\mathbf E_\mu G)^2)
 =6R(1-u)^2.                                                         \tag{4}
\]
The test is nonnegative by the Gram factorization. Expectations without a subscript are under the full long-box law.

Let \(U_0=C_+ C_-^{-1}\) be the temporal winding, with \(C_-\) the backward transport from the base vertex to the same midpoint. Put \(B=(I_{\mathcal V}+\operatorname{Ad}(U_0^{-1}))/2\), with \(\operatorname{Ad}(g)v=gvg^{-1}\). The negative arc replaces each \(K_j\) by \(U_0^{-1}K_jU_0\). Time reflection interchanges the arcs. Also
\(\operatorname{Re}\operatorname{tr}(UV^{-1})=\operatorname{Re}\operatorname{tr}(U^{-1}V)\)
for unitary \(U,V\) by adjoint and cyclicity, so both signs have the same real overlap. Thus
\[
 6(w-S)=\mathbf E\operatorname{Re}\operatorname{Tr}(M^*B)
       =\mathbf E\operatorname{Re}\sum_j\langle b_j,Bd_j\rangle.       \tag{5}
\]
The trace of conjugation on all \(3\times3\) matrices is \(|\operatorname{tr}U_0|^2\) by expansion in a matrix-unit eigenbasis. Removing the scalar direction subtracts one. Since conjugation is unitary, and the long cube is invariant under exchanging time and space,
\[
 \mathbf E\|B\|_{\rm HS}^2
    =\tfrac12\mathbf E(8+|\operatorname{tr}U_0|^2-1)
    =(7+9A)/2.
\]
Combining (3)–(5) by Cauchy–Schwarz gives
\[
 w\le\sqrt{R/6}
    \left[u\sqrt r+(1-u)\sqrt{(7+9Ru)/2}\right].                     \tag{6}
\]
Here we used \(R\ge1\) to enlarge the scalar term, and \(A\le Ru\) for the matrix term.

### 3. The one-variable maximum

For \(0\le u\le1\) the bracket in (6) is concave. If \(g(u)=\sqrt{(7+9Ru)/2}\), then \(((1-u)g)''=(1-u)g''-2g'<0\). The derivative of the bracket at zero is
\[
 \sqrt r-\sqrt{7/2}\,(1-9R/14)<0
\]
because \(r\le3/50\) gives \(\sqrt r<1/4\) and \(1-9R/14>1/4\). The derivative at zero is therefore less than \((1-\sqrt{7/2})/4<0\). The maximum is at zero. This proves \(w\le\sqrt{7R/12}\).

### 4. Omitting two singular directions

At each configuration the range of \(M\) has dimension at most six. Let \(\Pi\) project onto that range, so \(\operatorname{Tr}(M^*B)=\operatorname{Tr}(M^*\Pi B)\). Set \(t=|\operatorname{tr}U_0|/3\). Every singular value of \(B\) is at least \((1-3t)_+/2\). Indeed on the two traceless diagonal directions of an eigenbasis it is one. On the matrix unit joining distinct eigenbasis indices \(i,j\), with remaining index \(k\), it is
\[
 \tfrac12|\lambda_i+\lambda_j|
   =\tfrac12|\operatorname{tr}U_0-\lambda_k|
   \ \ge\ \tfrac12(1-3t)_+ .
\]
This estimate holds for repeated eigenvalues as well. The complement of the range of \(M\) has dimension at least two. Indeed, putting \(q=(1-3t)_+/2\), the inequality \(BB^*\ge q^2 I\) gives \(\|(I-\Pi)B\|_{\rm HS}^2\ge q^2\operatorname{Tr}(I-\Pi)\ge2q^2\). Subtracting this contribution gives
\[
 \|\Pi B\|_{\rm HS}^2
 \le \tfrac12(7+9t^2)-\tfrac12(1-3t)_+^2.
\]
Write \(\varphi(t)^2\) for the right side and take \(\varphi(t)\ge0\). In (5) insert \(\Pi\), then apply Cauchy–Schwarz pointwise to get
\[
 |\operatorname{Tr}(M^*B)|\le\|M\|_{\rm HS}\|\Pi B\|_{\rm HS}\le\|M\|_{\rm HS}\varphi(t).
\]
Taking expectations and applying Cauchy–Schwarz again avoids any measurable choice of projection or eigenbasis. For \(g(t)=(1-3t)_+^2\), convexity and monotonic decrease give \(\mathbf E g(t)\ge g(\mathbf Et)\ge g(\sqrt A)\) because \(\mathbf E t^2=A\). Thus the projected calculation uses the following upper bound for \(\mathbf E\varphi(t)^2\) in place of the full second moment of \(B\) in (6),
\[
 c(A)=\tfrac12[7+9A-(1-3\sqrt A)_+^2].
\]
The function \(c\) is increasing. For \(A\le1/9\) it equals \(3+3\sqrt A\).

If \(Ru\ge1/9\), the decreasing bracket in (6) is bounded by its value at \(Ru=1/9\). At this boundary the two bounds agree. It therefore suffices to consider \(x=\sqrt{Ru}\le1/3\) and the new bracket
\[
 (x^2/R)\sqrt r+(1-x^2/R)\sqrt{3+3x}.
\]
The tangent at \(x=1/5\) gives \(\sqrt{3+3x}\le K+Lx\), where \(K=11\sqrt{10}/20\), \(L=\sqrt{10}/4\). Dropping the nonpositive cubic term and completing the square gives the upper bound
\[
 K+Lx-(K-\sqrt r)x^2/R
 \ \le\ K+\frac{L^2 R}{4(K-\sqrt r)}
 \ <\ \frac{174}{100}+\frac{(5/8)(53/50)}{4(173/100-1/4)}
 \ <\ \frac{1852}{1000}.
\]
Here \(173/100<K<174/100\). The difference between \(1852/1000\) and the preceding rational expression is exactly \(27/296000\). Since \((53/300)(1852/1000)^2<(39/50)^2\), this proves (1).

### 5. Conditional conversion to area

Assume the separate full-period comparison (1) of `YM-R146-periodic-winding.md`. For \(\varepsilon=1-W(1,1)\) the long-cube plaquette price, the six-percent strip would require
\[
 (1-\varepsilon)^{2m^2}\le w<39/50,\qquad
 m^2\varepsilon>m^2[1-(39/50)^{1/(2m^2)}].
\]
In particular on a strip sequence with \(m\to\infty\), the lower limit of \(m^2\varepsilon\) is at least \(\tfrac12\log(50/39)\). No area comparison enters (1).

## Not done / not checked

The comparison requires the fundamental three-color action and the indicated cubic symmetry. The proof does not extract an upper bound for \(R\), a strip in any other regime, a physical scaling relation or a mass gap.

## Resume here

The paper readings checked the Gram conjugations, trace dimension and projection count. For independent replication start with (2)–(5), then isolate the unprojected bound before checking the rational tangent comparison in section 4.
