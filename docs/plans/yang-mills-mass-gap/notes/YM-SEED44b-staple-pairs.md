# YM-SEED44b. A signed covariance of two Wilson staple fields

## Result

For each pair of SEED44 prefixes there is a matrix of covariances of the two local Wilson fields. Its two indices each have size \(O(\log^3(s/\eta))\), uniformly over \(\beta\ge1\). Only coefficients nonconstant in **both** arguments enter the signed numerator. They are tested against the actual endpoint direction in SEED44, including the change of law.

The total absolute error in the signed test is at most \(\eta\). We also give a one-sided estimate using a Gram matrix on the paired indices. Its summed price is at most \(2I(X;Y)+\eta\) even after deleting the pure row and column coefficients. To get a useful bound the signed pairing or the restricted price still needs an infrared estimate.

## Labels

**Conjectured** pending independent review. **Source-claims** for SEED4, SEED43 and SEED44. An author-side reader checked the product approximation and suggested retaining the two directional weights in the Gram matrix. The leakage correction in §3 is needed here to control the positive price when we keep only mixed coefficients. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED4-first-mask SEED21-staples SEED43-hitsets SEED44-reveals
do
    git show 10a188133:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. A joint exterior and two independent one-link updates

Use the exact order and laws of SEED44 (3)–(8) for the unselected periodic pure SU(2) Wilson field, sides \(4s,8s,8s,8s,\ s\ge8,\ \beta\ge1\). In particular \(X=S_0,\ Y=S_s\), with all positive links on the indicated anchor boundaries. The hit test F integrates the prescribed list at \(Z=S_{\lfloor s/4\rfloor}\) before exposing any prefixes. Let \(N=N_XN_Y\) count the pairs of chord positions, and \(\Sigma\) denote summation over these positions and integration over the true joint prefixes H,K. At fixed prefixes let \(\mathsf P\) be the actual joint law of the two new squares W,V and \(\mathsf Q\) the product of its marginals.

Denote by \(\Theta\) the full remaining field with just the two new links omitted. Under the law of \(\Theta\mid H,K\), **both** omitted links have been integrated. The conditional draws of W,V given \(\Theta\) are independent, since no face contains both new links. The other three links of each square are in its prefix. In the two square coordinates, relative to probability Haar, the respective densities are
\[
     k_\xi(w)=e^{\xi\cdot w}/Z(\xi),\qquad
     k_\zeta(v)=e^{\zeta\cdot v}/Z(\zeta),\qquad
     |\xi|,|\zeta|\le6\beta,\quad Z(b)=\int e^{b\cdot w}\,dw .
\]
The six staple contributions defining each real four-vector include the known frame isometry. The pair of fields \((\xi,\zeta)\) is drawn **jointly** from \(\Theta\). Therefore the density of \(\mathsf P-\mathsf Q\) is \(\operatorname{Cov}_\Theta(k_\xi(w),k_\zeta(v))\). A product of the two exterior marginals in the first term would erase the entire signal. This conditional average differs from taking absolute values inside a two-exterior covariance.

Recall
\[
 \begin{gathered}
  \lambda=2/25,\quad a=25/8,\quad Z_2=d^2+e^2,\quad L=A d+B e,\\
  A=1-\lambda(3M_-+M_k),\qquad B=-\lambda(2a+3N_-+N_k),\\
  \mathcal T=\Sigma\big[(\mathsf P-\mathsf Q)L-
                                  \lambda(\mathsf P+\mathsf Q)Z_2\big].
 \end{gathered}                                                     \tag{1}
\]
Here B denotes the local coefficient only. By SEED44, \(A\ge17/25,\ A^2+B^2\le b_*=229/100,\ Z_2\le25/4,\ |L|\le4\). These are functions of \(H,K,w,v\) defined by integrating the unmodified end laws. The next approximation is only of the densities against which they are tested.

### 2. Fixed cap and Taylor coefficients

For \(0<\eta<1\) put
\[
 \begin{gathered}
 \delta=\eta/(128N),\quad x=\log(512/\delta),\quad H_*=4096x^{3/2},\\
 C=\{w:1-\operatorname{Re}w\le 2x/\beta\},\quad
 \sigma=dw/|C|\text{ on }C,\qquad
 D=\left\lceil\frac{72x+\log(16H_*^2/\delta)}{\log 2}\right\rceil .
 \end{gathered}
\]
Each prescribed face has original probability outside C at most \(\delta\) by SEED4 (6). More precisely, writing \(t=(\mathsf P+\mathsf Q)((C\times C)^c)\), we have
\[
                             \Sigma t\le4N\delta                     \tag{2}
\]
by a union bound, since the marginals are shared. This uses the average of the actual prefixes.

On \(C^2\) write \(c,m\) for the subdensities of \(\mathsf P-\mathsf Q,\mathsf P+\mathsf Q\) relative to \(\sigma^2\). There is no conditioning on landing in the cap. For each individual \(\xi\), use the polynomial
\[
   T_\xi(w)=\frac{|C|e^{\xi\cdot {\bf1}}}{Z(\xi)}
                   \sum_{l=0}^D\frac{(\xi\cdot(w-{\bf1}))^l}{l!}
\]
with \({\bf1}\) the identity quaternion. The proof of SEED43 (3) before orthogonal projection gives
\[
 \||C|k_\xi\|_\infty\le H_*,\qquad
 \||C|k_\xi-T_\xi\|_\infty\le H_*e^{72x}2^{-D}
                                \le\delta/(16H_*).
\]
Indeed the one-link normalizer uses the ball of angle \((6\beta)^{-1/2}\), and on the complex circle of radius two the real part of the continued quaternion has squared length at most \(1+12(1-\operatorname{Re} w)\). The same bounds hold on the right. Thus replacing both factors in either product costs at most \(2H_*\delta/(16H_*)+(\delta/(16H_*))^2<\delta/4\). Define
\[
 \widetilde c= E_\Theta T_\xi T_\zeta-(E_\Theta T_\xi)(E_\Theta T_\zeta),
 \qquad
 \widetilde m= E_\Theta T_\xi T_\zeta+(E_\Theta T_\xi)(E_\Theta T_\zeta).
\]
The products use w on the left, v on the right. Both sup errors are at most \(\delta\), including for atypical fixed prefixes.

### 3. Delete pure coefficients and pay for the boundary of the cap

In \(L^2(\sigma)\) take an orthonormal polynomial basis through degree D with first element 1. Use \(\varphi\) for the column of its remaining elements. Its length is
\[
                       d_*=\sum_{l=0}^D(l+1)^2-1 .
\]
This follows from the spherical decomposition on the three-sphere, with restriction to a set with interior. Let \(a_\xi=\int T_\xi\varphi\,d\sigma\), and use \(a_\zeta\) on the right. Keep the covariance matrix and its associated polynomial
\[
  C_*=\operatorname{Cov}_\Theta(a_\xi,a_\zeta),\qquad
  c_*(w,v)=\varphi(w)^\top C_*\varphi(v),\qquad
  g=\widetilde c-c_* .                                             \tag{3}
\]
The discarded g is the sum of the row and column means minus the overall mean of \(\widetilde c\). It need not vanish. For the exact c each of those three quantities has \(L^1\) norm at most t. For instance the full marginal difference on w vanishes, so its integral over \(v\in C\) equals minus its integral over \(v\notin C\). Hence
\[
 \|g\|_1\le3(t+\delta),\qquad |c-c_*|\le b_0:=\delta+|g|,
 \qquad \Sigma\int b_0\,d\sigma^2\le16N\delta .                     \tag{4}
\]
For the sum density use
\[
   m_*=\widetilde m+2\delta+|g|,\qquad b_0\le m_*-m\le b_0+2\delta .
                                                                    \tag{5}
\]
In particular \(m_*\ge\delta\), even if both directions are very unlikely at this prefix.

Define
\[
   \ell=\int\varphi(w)\varphi(v)^\top L(w,v)\,d\sigma^2,\qquad
   \widehat{\mathcal T}
        =\Sigma\left(\langle C_*,\ell\rangle_F
                         -\lambda\int m_* Z_2\,d\sigma^2\right).
\]
The pairing uses the real Frobenius inner product. Then
\[
                    |\mathcal T-\widehat{\mathcal T}|\le\eta .       \tag{6}
\]
Indeed the lost exterior costs at most \((4+1/2)\Sigma t\), the numerator costs \(4\cdot16N\delta\), and the change of the subtraction costs at most \((1/2)(16+2)N\delta\). The sum is at most \(91N\delta\). We used no regularity of the direction beyond its size. In particular no derivative of a clipped profile or factor n enters the error. The coefficient calculation in (3) is local in its two arguments. Evaluating its true conditional expectation and the test functions can still require full Wilson integrations.

### 4. A lower bound on the subtraction from the same coefficients

Write \(\Phi=\operatorname{vec}(\varphi(w)\varphi(v)^\top)\), \(u=\operatorname{vec}\ell,\ z=\operatorname{vec} C_*\) in the same order. Set
\[
        K_*=\int\frac{\Phi\Phi^\top}{m_*}\,
                      \frac{A^2+B^2}{b_*}\,d\sigma^2,\qquad
        J_*=u^\top K_*^{-1}u .
\]
The matrix is positive definite by the lower bound on A, finiteness and positivity of \(m_*\), and orthonormality. For each coefficient vector v, Cauchy–Schwarz applied to \(\int(v^\top\Phi)(A d+B e)\,d\sigma^2\) yields
\[
                   (v^\top u)^2\le b_* (v^\top K_*v)
                                            \int m_*Z_2\,d\sigma^2.
\]
Thus \(J_*/b_*\) is a lower bound on that last integral. Replacing the directional weight \((A^2+B^2)/b_*\) by one gives a weaker lower bound requiring only \(m_*\) in the matrix. One may also restrict to a subspace in the variational formula
\(J_*=\sup_v(2v^\top u-v^\top K_*v)\). The numerator in (6) still uses all of (3).

Consequently
\[
 \begin{split}
 \mathcal T
 &\le\eta+\Sigma\left(z^\top u-\lambda J_*/b_*\right)
 \le\eta+\frac{b_*}{4\lambda}\widehat{\mathcal R},\\
 \widehat{\mathcal R}
 &=\Sigma\frac{[(z^\top u)_+]^2}{J_*}\ \le\ 2I(X;Y)+16N\delta .
 \end{split}                                                       \tag{7}
\]
The last two estimates use the full matrix, with a zero term for \(u=0\). Complete the square for the first line. For the last inequality the summand is bounded by \(z^\top K_*z\le\int c_*^2/m_*\,d\sigma^2\). Pointwise we have
\[
             \frac{c_*^2}{m_*}
                    \le\frac{(|c|+b_0)^2}{m+b_0}\le\frac{c^2}{m}+b_0.
\]
Now apply (4) and SEED44 (12). The extra \(|g|\) in (5) pays for the discarded coefficients even where m is small. A bound on \(\|g\|_1\) alone cannot justify dividing the squared error by the original m.

### 5. Scale and scope

By SEED44 (10), one sufficient first-mask test is
\[
 \boxed{\frac{283}{220}\Delta_n+
       \frac{64}{55}\eta+\frac{458}{55}\widehat{\mathcal R}
           \le p_n(2\epsilon-\epsilon^2),\qquad \epsilon=1/150000 .}
\]
For instance \(\Delta_n\le10^{-6},\ \eta\le10^{-7},\
\widehat{\mathcal R}\le2\cdot10^{-7}\) suffice, even using \(p_n\ge1/4\). A sharper signed version uses (6) in SEED44 (10) and can retain its subtraction (7). For legitimate different orders average the signed bounds including all their own prefixes and frame coordinates. Do not average coefficients from unrelated frames entrywise.

Here \(N\le(32)(864)s^6\), \(D=O(\log(s/\eta))\), and \(C_*\) is \(d_*\) by \(d_*\). The optional Gram matrix acts on \(d_*^2\) coordinates. The orders of integration and the cutoff return are unchanged. At fixed \(L_{\rm phys}\), take \(s=\lceil L_{\rm phys}/a_{\rm mesh}\rceil\), cutoff first at the issued outer index, then the same outer returns. Only the clipping budget is supplied asymptotically by the SEED42b schedule under the stated inputs to SEED10.

## Not done / not checked

**GAP:** No estimate here proves the required smallness of the signed pairing or the restricted response on the running family. Small entropy per unit area need not make the total in (7) small. Neither the number of distinct prefixes nor the cost of producing their conditional integrations is controlled by the local degree. There is no claim for later masks or the continuum mass gap.

## Resume here

The coefficients in (3) are nonlinear functions of six local staples at each end. At a fixed pair of prefixes, condition on a separating skin and propagate each tested coefficient with its own endpoint pin. Keep their common skin posterior under both pins when taking the covariance. A signed estimate of this conditional overlap would go directly into (6).
