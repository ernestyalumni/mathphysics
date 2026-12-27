# YM-PAIR1g2. Negative second variation of the normalized pair correlation

## Result

Fix \(\beta=11949/5000\) and arbitrary real fields \(b,d\in\mathbb R^4\) with \(|b|^2+|d|^2=1\). Write \(\rho(t)=\rho(tb,td)\) for the maximal correlation of the actual pair of PAIR1g. Put \(a=I_2(\beta)/I_1(\beta)\). Then
\[
 \begin{array}{ll}
 \rho(t)\le a-3t^2/10000, & |t|\le1/80,\\
 \rho(t)<1/2,             & |t|\le7/50.
 \end{array}                                                       \tag{1}
\]
Zero field is a strict local maximum. At fixed combined field length the least negative quadratic coefficient occurs for \(d=-b\). This last comparison is only to second order. We do not reduce finite fields to antiparallel fields.

## Labels

**Conjectured** pending independent paper review. Analytic local estimates. No numerical grid, hardware use or priority claim. The global half bound remains open.

## Evidence

The moving normalized prediction is from PAIR1g at 6150009d2. I use the central harmonic expansion of GLUE6o at 9bd65607e, the strict-half design at 56c9bf4d2, and the linear-tilt covariance from PAIR1 (provenance at 6b14e8c93). The parallel PAIR1h submission 0352d4783 uses a separate near-zero estimate. Here the sign of the entire degree-one effective form enters, including the coupling to the constant mode.

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git show 6150009d2:"$N/YM-PAIR1g-field-bound.md" | head -45
git show 9bd65607e:"$N/YM-GLUE6o-antipodal.md" | grep -A10 -B4 "tag{5}"
git show 56c9bf4d2:"$N/YM-PAIR1e-strict-half-certificate-design.md" | head -18
~~~

### 1. Constant off-diagonal blocks

Use real spaces. Write \(K(x,y)=e^{\beta x\cdot y}/Z(\beta)\) on probability Haar, where \(Z(r)=\int e^{r x_1}dx\). This is the zero-field conditional kernel. On the degree-j sphere harmonics its eigenvalue is \(I_{j+1}(\beta)/I_1(\beta)\) by the central expansion and the addition formula on \(S^3\). In this convention the degree-j projector has kernel \((j+1)U_j(x\cdot y)\), fixed by the dimension \((j+1)^2\) on the diagonal. The first three eigenvalues are
\[
             1,\quad a,\quad c=1-4a/\beta .
\]
The subsequent eigenvalues decrease by the series ratio bound \(I_{j+2}/I_{j+1}\le\beta/[2(j+2)]\). Let \(u=a/\beta,\ v=c-a^2\). The following rational bounds suffice:
\[
 .492<a<.4922,\qquad .2058<u<.206,\qquad
 .176<c<.177,\qquad -.067<v<0.                                 \tag{2}
\]
For explicit arithmetic let \(s=142778601/10^8=\beta^2/4\), \(P_j=\sum_{k=0}^6 s^k/[k!(k+j)!]\), \(D_j=(50/49)s^7/[7!(7+j)!]\) for \(j=1,2\). After the first omitted term every successive ratio is at most \(s/(8\cdot9)<1/50\). The two rational comparisons are
\[
 .492(P_1+D_1)<(\beta/2)P_2,\qquad
 (\beta/2)(P_2+D_2)<.4922 P_1 .
\]
Substitution gives (2). In the zero-field conditional kernel the mean of y at x is \(ax\) and the covariance is \(uI+vxx^\top\), by applying the eigenvalues to coordinates and traceless quadratics.

On the direct sum of the two Haar spaces set
\[
 D_0=\begin{pmatrix}0&K\\ K&0\end{pmatrix},\qquad
 W(t)=\operatorname{diag}\left(
 E_K[e^{t(d\cdot y-b\cdot x)}\mid x],
 E_K[e^{t(b\cdot x-d\cdot y)}\mid y]\right).
\]
The entries of W act by multiplication and lie between \(e^{-\sqrt2|t|}\) and \(e^{\sqrt2|t|}\). By PAIR1g (2) the self-adjoint dilation \(D(t)\) of the actual normalized operator equals \(W^{-1/2}D_0W^{-1/2}\). Consequently
\[
             J(t)=D_0-aW=W^{1/2}(D(t)-aI)W^{1/2}.                \tag{3}
\]
The second largest positive eigenvalue of \(D(t)\) is \(\rho(t)\). The top eigenvalue is exactly one throughout.

Let P be the four-dimensional projection onto the \(+a\) eigenspace of \(D_0\), and \(Q=I-P\). The inverse on Q of \(Q(aI-D_0)Q\) has norm at most \(g=3.2\), by (2). Call this inverse G and extend it by zero on P. It is negative on the positive constant mode and positive on the remaining Q modes. In particular the top direction has not been discarded.

### 2. The four-dimensional Schur complement

Write \(V=J(t)-J(0)=\sum_{k\ge1}t^k V_k\), and \(H=QJ(t)Q\) restricted to Q. For \(g\|V\|<1\), H is invertible with one positive direction. This follows from the gap at zero and the norm bound along the straight perturbation. On P the Schur complement is
\[
 \begin{split}
 F(t)&=PVP-PVQH^{-1}QVP\\
     &=P(V+VGV+VGVGV+\cdots)P .                                 \tag{4}
 \end{split}
\]
Simultaneous inversion of both spheres conjugates \(J(t)\) to \(J(-t)\), commutes with P and acts as minus identity on P. Thus F is even. The quadratic term is \(F_2=P(V_2+V_1GV_1)P\).

Every real unit vector of P is \(\psi=(f,f)/\sqrt2\) with \(f(x)=2z\cdot x,\ |z|=1\). For \(w\in\mathbb R^4\) put
\[
 T_0(w)=\frac{(z\cdot w)^2}{4},\qquad
 T_2(w)=\frac{|w|^2}6+\frac{(z\cdot w)^2}{12},\qquad T=T_0+T_2 .
\]
These are the squared norms of the degree-zero and degree-two parts of \((w\cdot x)f(x)\) and their sum. Indeed the Haar second moment is \(I/4\), and the fourth moment has the three pairings with coefficient \(1/(4\cdot6)\).

Let \(B_\sigma=b+\sigma d,\ \sigma=\pm1\), and write \(k_0=1,k_2=c\). Then
\[
 \boxed{\displaystyle
 \langle\psi,F_2\psi\rangle =
 \frac a8\sum_{\sigma=\pm1}\left[
 (1-\sigma a)^2\sum_{j=0,2}\frac{a+\sigma k_j}{a-\sigma k_j}
                   T_j(B_\sigma)
       -u|B_\sigma|^2-vT(B_\sigma)\right].}                      \tag{5}
\]
To verify, \(V_1\) has diagonal entries \(a(b-ad)\cdot x\) and \(a(d-ab)\cdot y\). In the symmetric and antisymmetric copies of the Haar space the coordinates of \(V_1\psi\) are \(a(1-\sigma a)(B_\sigma\cdot x)f(x)/2\). Apply G with denominators \(a-\sigma k_j\). For \(V_2\) take minus \(a/2\) times the conditional raw second moments in W. The first of those is
\[
      ((b-ad)\cdot x)^2+u|d|^2+v(d\cdot x)^2
\]
and the other exchanges b,d. Averaging over the two copies in \(\psi\) gives
\(-a/8\) times the sum of \((1-\sigma a)^2T(B_\sigma)+u|B_\sigma|^2+vT(B_\sigma)\). Combining the two contributions gives (5).

### 3. Uniform sign and worst quadratic direction

For either sign the multiplier of \(T_0\) in the first term of (5) is exactly \(-(1-a^2)\). Put \(M_\sigma=(1-\sigma a)^2(a+\sigma c)/(a-\sigma c)\). By (2),
\[
          0<M_+<.56,\qquad 1<M_-<1.06 .
\]
For example upper bounds are \(.508^2(.6692)/.315\) and \(1.4922^2(.3162)/.668\) respectively, and the lower bound on the latter coefficient follows from \(1.492^2(.315)/.6692>1\). The coefficient of \(|B_\sigma|^2\) in the brackets of (5) is at most
\((1.06+.067)/6-.2058<-.017\).
The additional coefficient of \((z\cdot B_\sigma)^2\) is bounded above by
\[
       -(1-.4922^2)/4+1.06/12+.067/3<0.
\]
Since \(\sum_\sigma |B_\sigma|^2=2\), this proves \(F_2\preceq-.002 I_P\). The largest eigenvalue is attained by taking z perpendicular to both fields. Over all field directions it is largest when \(B_+=0\), since \(M_->M_+\).

For clarity, this effective coefficient also governs the actual second-order shift of the largest member of the cluster. Replace a only in the pencil \(D_0-aW(t)\) by \(\lambda\) near a and keep the projections fixed. The resulting Schur complement is analytic there and even in t. At zero it is \((a-\lambda)I_P\), hence it equals
\[
  (a-\lambda)I_P+t^2 F_2+O(t^4+t^2|\lambda-a|).
\]
The remainder is uniform over the compact field directions by the uniform complement gap. The complementary block still has exactly one positive direction. Testing at \(\lambda=a+t^2\lambda_{\max}(F_2)\pm C t^4\) with sufficiently large C brackets \(\rho(t)\) by inertia. This argument allows splitting or repeated modes. The bounds below instead work directly at the fixed threshold a.

### 4. A norm budget through fourth order and beyond

For \(s_0=|t|\le.14\), let \(v_j=\|V_j\|\) and \(s_k=\sum_{j\ge k}v_j s_0^{j-k}\) for \(k\ge1\). There is no change to the Bessel argument s of §1. The following bounds follow from the actual diagonals:
\[
 v_1\le .56,\qquad v_2\le .38,\qquad
 v_3\le .24,\qquad s_4\le .09 .
\]
Indeed \(a\sqrt{1+a^2}<.56\). For \(v_2\) the conditional raw second moment is at most \(1+a^2+u\) by \(v<0\). For \(j\ge3\) use \(a(\sqrt2)^j/j!\) and for the tail from j=4 the geometric ratio \(.14\sqrt2/5\). It follows that
\[
        (s_1,s_2,s_3,s_4)\le(.62,.42,.26,.09).
\]
For the first component use \(.56+.14(.38+.14(.24+.14\cdot.09))<.62\). In particular \(g s_0s_1<1\).

After dropping the vanishing odd-degree sums of (4), the terms of total degree at least four satisfy
\[
 \|F(t)-t^2 F_2\|\le s_0^4
 \left[s_4+g(2v_1 s_3+s_2^2)+3g^2s_2s_1^2+
                \frac{g^3s_1^4}{1-gs_0s_1}\right].              \tag{6}
\]
For products with two V factors either one degree is one and the other at least three, or both degrees are at least two. For three factors at least one has degree two or higher. Longer products are bounded by the geometric tail. These estimates justify (6) by absolute convergence. With the displayed bounds the bracket is below 14. For \(s_0\le1/80\) one may use \((.57,.39,.25,.09)\), making the bracket less than 10.

### 5. Comparison to the second singular value of the normalized pair

In the P,Q splitting write \(p+q\) and \(q'=q+H^{-1}QVPp\). The form of J is
\[
        \langle p,F(t)p\rangle+\langle q',Hq'\rangle .
\]
Restrict \(q'\) to the negative spectral space of H, a single linear constraint. For \(|t|\le.14\), the form is bounded above there by \(14t^4\|p\|^2\). The corresponding vector in (3) is \(w=W^{1/2}(p+q)\), with \(\|p\|^2\le e^{\sqrt2 |t|}\|w\|^2\). This yields a codimension-one upper bound on the Rayleigh quotient of \(D(t)\), giving
\[
      \rho(t)\le a+14t^4 e^{\sqrt2 |t|}
             < .4922+14(.14)^4(5/4)<1/2 .
\]
Here \(.14\sqrt2<1/5\) and \(e^x\le1/(1-x)\) suffice.

For \(s_0\le1/80\), (6) gives \(F(t)\preceq-(.002-10/6400)t^2 I_P\). On the negative space, H is bounded above by \(-.30 I\) since \(1/g-.57/80>.30\). The norm of \(H^{-1}QVP\) is bounded by \(g(.57/80)/(1-g(.57/80))<.024\). Thus
\[
      \|w\|^2\le e^{\sqrt2/80}(1+.024)^2(\|p\|^2+\|q'\|^2)
                   <1.1(\|p\|^2+\|q'\|^2).
\]
The form divided by \(\|w\|^2\) is at most \(-.0003t^2\) on this same codimension-one space, proving the first part of (1).

## Not done / not checked

**GAP:** No assertion for fields of combined length above .14 follows from this local expansion. In particular the worst quadratic direction is not a global angle reduction. PAIR1g supplies a separate sufficient finite-cover criterion. Its directed inputs are open.

## Resume here

Check the constant-mode contribution and sign in (5) independently. For larger fields, one option is a local Schur certificate at a nonzero center with a certified low-mode subspace and a bound for the remaining resolvent. Preserve the exact normalization in both marginal spaces.
