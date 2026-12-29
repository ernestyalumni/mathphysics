# YM-SEED71qvzxmj. Constant-angle and transverse derivatives of the full chart Jacobian

## Result

Use the four-dimensional SU(2) Wilson chart of SEED71qvzxma (1)–(3). The link representation is \(g_x e^{v_{x,i}}e^{a_i}g_{x+i}^{-1}\), with \(g_0=1\). Put
\[
   W=\prod_i N_i,\quad b\le N_i\le2b,\quad d=b^{-1},\quad
   L=\log t,\quad \lambda=t^{-1/2},\quad \theta=d/\lambda .
\]
Take \(b\asymp t^\alpha,\ 1/2<\alpha<1,\ r=t^{-\gamma},\ \alpha-1/2<\gamma<\alpha/2\). Use counting metrics on ordinary mean-zero co-closed link variables v and \(\sqrt W\,|da|\) on the tuple of constants. In particular a normalized angular derivative in a unit direction c in the twelve real tuple entries means
\[
        a\mapsto a+s c/\sqrt W,\qquad
                 e^{a_i}\mapsto e^{a_i+s c_i/\sqrt W}.
\]
The right-trivialized velocity of this factor is \(L_{a_i}c_i/\sqrt W\), where \(L_u=(e^{\operatorname{ad}u}-I)/\operatorname{ad}u\). We take ordinary second derivatives in the displayed coordinates.

Let \(\mathcal J(a,v)=\log J(a,v)\) for the **full** Jacobian including the twelve angle columns. For deterministic tangent tests \(p=(h,c), q=(k,f)\) with \(\|h\|^2+|c|^2,\ \|k\|^2+|f|^2\le1\), write \(\mathcal J_{pq}\) for the second derivative, using the normalized constants just specified. The v tests may be arbitrary slice vectors. Then
\[
     \boxed{\left| E\,\mathcal J_{pq}(a,v)-\mathcal J_{pq}(0,0)\right|
                  \lesssim_L d .}                                  \tag{1}
\]
The expectation is under the actual normalized high conditional at fixed a and low input z, with \(v=\lambda(z+y)\) as in SEED71qvzxma. This estimates an expected Hessian. Differentiating the expectation would also require the law's response. No angle-only term has been subtracted. In particular the reference for two constant tests is the Hessian in the **a** coordinates, and the reference for one constant and one mean-zero test is zero by translation invariance.

**Conjectured**, pending independent review. We need the deterministic complement inverse of R369 (7) and R373 §1, the pinning shear of R351 §6, and the following probabilistic bounds from SEED71qvzxma §1. They suffice even under the temporary hypothesis of that paper before closing its mean estimate. Write \(s_*=|a|+\|v\|_\infty\). We require
\[
       |a|+\|E v\|_\infty\le C d,\qquad E s_*^2\le C(d^2+\lambda^2 L).
                                                                    \tag{2}
\]
Indeed \(\|z\|_\infty,\|E y\|_\infty\le\epsilon_*\theta\), and centered high coordinates have bounded variance proxies and sub-Gaussian tails. We use \(\lesssim_L\) for a bound up to a fixed power of L. In (1), (2) the expectation is taken before the norm of a mean. There is no requirement that \(\|v\|_\infty=O(d)\).

## Evidence

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git ls-tree -r --name-only 0e843a5bc "$N" | grep -E '/YM-(R(351|369|373)-|SEED71qvzxma-)'
~~~

### 1. Fixed-column representation

Use the complement \(E_0=\mathrm{ran}\,d_{\rm lat}\oplus\{\text{constant link arrays}\}\), with orthogonal projection P. Here \(d_{\rm lat}\xi\) is the site difference \(\xi_x-\xi_{x+i}\). The input \(l=d_{\rm lat}\xi+c'\) uses a mean-zero site field and constant tuple \(c'\). In the mean-zero gauge the full differential, in right-trivialized output, has rows
\[
   \xi_x-\operatorname{Ad}(e^{v_e}e^{a_i})\xi_{x+i}
          +L_{v_e}w_e+\operatorname{Ad}(e^{v_e})L_{a_i}c'_i,
                  \qquad e=(x,i).
\]
The pinned-to-mean-zero change contributes a constant because the removed constant gauge acts by simultaneous conjugation on v and a, giving a triangular shear as in R351 §6. Identifying l with the complement input also costs a fixed determinant. By factoring \(L_{v_e}\) in each row and eliminating the w columns as in R373 (4), we obtain
\[
 \begin{aligned}
 \mathcal J(a,v)&=\mathrm{const}+\sum_e\log\det L_{v_e}+
                                               \log|\det M(a,v)|,\\
 M(a,v)&=I_{E_0}+P\{C-I+V B_0+(C+V/2)B_{\rm ang}\}|_{E_0},\\
 V_e&=\operatorname{ad}v_e,\qquad C_e=(V_e/2)\coth(V_e/2),\\
 (B_0l)_e&=(-\xi_x-\xi_{x+i}+c'_i)/2,\\
 (B_{\rm ang}l)_e&=-(\operatorname{Ad}(e^{a_i})-I)\xi_{x+i}
                                             +(L_{a_i}-I)c'_i .
 \end{aligned}                                                       \tag{3}
\]
In particular the \(L_{a_i}\) change on the constant columns is retained. All factors in the additive constant are independent of both a and v. This also defines an extension in the v entries using those same column spaces.

We use \(\|M^{-1}\|\le C\) throughout the chart, as in SEED71qvzxma §1. Write \(\Delta=M-I_{E_0}\). No small operator norm for \(E\Delta\) will be used. To make that distinction precise, decompose every occurrence of \(B_{\rm ang}P\) into fixed kernels times local smooth coefficients in a. Use the kernels taking a projected input to \(\xi_{x+i}\) and \(c'_i\), including the appropriate direction and component selections. Include \(B_0P,P\) in the same finite kernel list. Up to a bounded number of scalar component choices, \(\Delta\) is a sum of
\[
                    P\,\mathrm{diag}(g)\,K
\]
with K in this list and \(g_e\) a smooth function of \(v_e,a_i\), zero at the joint origin. The coefficients have uniform bounded derivatives of every fixed order on the domain. Thus \(\|g\|_\infty\le C s_*\), whereas
\(\|E g\|_\infty\le C(d+E s_*^2)\) by Taylor expansion and (2).

The same representation for \(M_p\) uses coefficient sizes at most \(C H_e\), for \(M_{pq}\) at most \(C H_e K'_e\), where
\[
               H_e=|h_e|+|c_i|/\sqrt W,\qquad
               K'_e=|k_e|+|f_i|/\sqrt W .
\]
Their second norms are bounded, so the products have bounded first norm. For the change in coefficients from the origin the same estimates have the extra factor \(s_*\), and for the **mean** change the extra factor \(d+E s_*^2\). This applies to mixed direction tests as well. Each angle mark brings its \(W^{-1/2}\) before summing over sites. It does not introduce a second inverse-gradient kernel by differentiating the site input, which is fixed.

### 2. Row and column bounds

Every fixed kernel in §1 is a translation-invariant matrix with finitely many components. Each has row and column second norms bounded by C and pointwise bound \(C(1+\mathrm{dist})^{-3}\) in maximum periodic distance. Indeed the mean-zero site inverse on projected gradients has order minus one. The constant extractor has entries \(O(1/W)\), and P has a zero-order symbol. Summation on dyadic shells gives the claimed bound as in SEED71qvzxma §2. A product of two such kernels with a diagonal factor of maximum norm \(\delta\) between them has row and column second norms at most \(C\delta\sqrt L\). The convolution of two copies of \((1+\mathrm{dist})^{-3}\) is bounded by \(C(1+\mathrm{dist})^{-2}\) by splitting near either endpoint and then summing doubling shells. Its squared sum is \(O(L)\). With a diagonal factor of second norm one, the Hilbert–Schmidt norm of the product is at most \(C\sqrt L\), by Parseval and the Cauchy bound on the normalized convolution of two inverse squares in R373 §1.

Consequently, with origin denoted by superscript 0,
\[
 \begin{aligned}
 \|M_p\|_{\rm HS}+\|M_{pq}\|_{S_1}&\le C,\\
 \|\Delta M_p^0\|_{\rm HS}+\|M_p^0\Delta\|_{\rm HS}&\lesssim_L s_*,\\
     \|\Delta P e_i\|+\|e_j^* K\Delta\|&\lesssim_L s_* .
 \end{aligned}                                                       \tag{4}
\]
Here \(e_i,e_j\) denote component unit vectors. For the first product on the second line, take out the left bounded projection and the \(O(s_*)\) diagonal, leaving two kernels with a second-norm diagonal between them. In the other order sum the squares of row bounds with the weights \(H_e^2\). The last line uses a column of the product of two Fourier kernels for the first term, whose squared norm is \(O(L)\) before the \(O(s_*)\) factor, and the row estimate for the second. More directly \(KP=K\) for the extracted inputs. The same two lines hold for \(E\Delta\) with \(s_*\) replaced by \(d+E s_*^2\). Also \(M_p-M_p^0\) and \(M_{pq}-M_{pq}^0\) have the first-line norm bounds with a factor \(s_*\), or a factor \(d+E s_*^2\) on taking expectations first.

### 3. Expectation after the two marked derivatives

Set \(N=M^{-1}\). The two trace terms for the Hessian are
\[
            \operatorname{Tr}(N M_{pq})-
                           \operatorname{Tr}(N M_p N M_q).
\]
Use the exact identities
\[
             N-I=-N\Delta=-\Delta N,\qquad
             N=I-\Delta+\Delta N\Delta .
\]
The second derivative \(M_{pq}^0\) is a sum of column-row products \(P e_i e_j^*K\) with bounded absolute coefficient sum. For the first trace at these fixed coefficients the term linear in \(\Delta\) therefore costs \(O_L(d+E s_*^2)\) after expectation by (4). The term with \(\Delta N\Delta\) costs \(O_L(s_*^2)\) pointwise, using the two sides of (4) and the uniform inverse bound. The changed coefficients themselves have the stated mean bound, and their pairing with \(N-I\) costs \(O_L(s_*^2)\) pointwise by the column estimate. This controls the entire first trace. It also applies to the first derivative in any single ambient v coordinate, whose coefficient list has bounded absolute sum.

For the second trace write \(A_p=N M_p-M_p^0\) and likewise for q. Then \(\|A_p\|_{\rm HS}\lesssim_L s_*\) by (4), using \(N(M_p-M_p^0)-N\Delta M_p^0\). Thus \(\operatorname{Tr}(A_p A_q)\) costs \(O_L(s_*^2)\). For \(\operatorname{Tr}(A_p M_q^0)\), the part from \(M_p-M_p^0\) alone costs \(O_L(d+E s_*^2)\) in expectation. The part with \((N-I)(M_p-M_p^0)\) costs \(O_L(s_*^2)\) by cycling \(M_q^0\) next to \(N-I=-\Delta N\). With both marks fixed at the origin the linear inverse term again has the required mean estimate, and the quadratic inverse remainder is
\[
       \operatorname{Tr}(\Delta N\Delta M_p^0 M_q^0)
          =\operatorname{Tr}\big(N(\Delta M_p^0)(M_q^0\Delta)\big)
          =O_L(s_*^2).
\]
The term with p and q exchanged uses the same two estimates. For the explicit one-link sum in (3), Taylor expansion of the local Hessian at zero gives the mean cost \(C(d+E s_*^2)\) by the summable marked weights. This proves (1) since \(d^2+\lambda^2L=O(d)\).

The same calculation keeping only first differences gives the deterministic estimate
\[
       |\mathcal J_{pq}(a,v)-\mathcal J_{pq}(0,0)|
                          \lesssim_L |a|+\|v\|_\infty .
\]
It is uniform in the tests, so it applies to the mixed operator before taking a probability norm. The estimate (1) applies to the operator **after** expectation. A random correlation between a test and the linear term would invalidate the use of (2) to gain a power.

### 4. Coordinate conventions

The coordinates of (1) incorporate \(L_{a_i}\) on the angle columns, even at nonzero v. They give derivatives of \(\log J(a,v)\), with fixed chart domains. A scaled angular direction \(\lambda c/\sqrt W\) instead contributes one additional factor \(\lambda\) per mark.

If the variation follows the group path \(e^{s c_i/\sqrt W} e^{a_i}\) while differentiating the same scalar \(\mathcal J\), its log-coordinate velocity is \(L_{a_i}^{-1} c_i/\sqrt W\). The difference in normalized velocity from c is \(O(d)\), and the acceleration has size \(O(d/W)\) by smoothness of the local logarithm and zero acceleration at \(a=0\). For a second mixed derivative of the symmetrized chart \(e^{(s c_i+u f_i)/\sqrt W}e^{a_i}\) use polarization. The unnormalized angular gradient of \(\mathcal J\) has size \(O(W)\) by the local row representation and bounded inverse in (3). The Hessian on normalized directions is \(O(1)\) by the first line of (4) and the trace formulas. Hence this alternative also gives (1), at an additional cost \(O(d)\). The mixed angle and transverse variation needs only the velocity correction.

## Checks and remaining gap

**GAP.** This argument retains the full angle density. At the joint origin it does not equate a second angular derivative with a second derivative of the transverse extension along an added constant v. Those are different chart formulas. For a determinant cancellation one should use the same angle coordinates on the action Hessian and the Jacobian. This estimate alone supplies no probability bound on the angle distribution.
