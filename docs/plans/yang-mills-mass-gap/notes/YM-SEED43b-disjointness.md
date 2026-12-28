# YM-SEED43b. Signed comparison of two hit sets on the same references

## Result

The sign needed for SEED42b (6) can be priced by a single bounded trial in SEED43. At each partial middle reading the trial measures whether two hit sets intersect, with independent fields given that reading and **the same reference list** used on both sides. Only the part of the intersection matrix centered in both arguments contributes. The calculation keeps signs across all partial readings.

There is also a sufficient estimate in terms of the operator norm of that centered matrix. The total Wilson multiplier on a mean norm is of order \(s^3\log^{3/2}(s/\eta)\), with absolute error \(\eta\) in the signed comparison. This bound holds at physical separation for every \(\beta\ge1\). It still needs a small norm on the actual hit-set laws. The product Bernoulli control passes the norm test, but is not the conditional Wilson law.

## Labels

**Conjectured** pending independent review. **Source-claims** for SEED42b and SEED43. An author-side reader supplied the separate survival expansion in §5 and checked the four-pair and product estimates. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED42-coarse SEED42b-coincidence SEED43-hitsets
do
    git show 0b5bd0e64:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. Joint sampling and a signed trial

Use the ordinary Wilson skins \(X,Z,Y\) at \(0,\lfloor s/4\rfloor,s\) in SEED43, with marginal laws \(\mu,\pi,\nu\). Write \(P=P_{XY},\ Q=\mu\otimes\nu,\ r=dP/dQ\). Set
\[
   A_z(x)=a_z(x)\wedge\alpha,\quad B_z(y)=b_z(y)\wedge\gamma,\quad
   b(x,y)=E_\pi A_z(x) B_z(y),\quad \Delta_n=1-E_Q b ,
\]
where \(a_z,b_z\) are the actual conditional end densities relative to their own marginals and \(\alpha,\gamma>1,\ \alpha\gamma=n\ge2\) with n integral. At fixed ends use the independent list \(D=(z_1,\ldots,z_n)\sim\pi^n\) and two independent families of coins with respective success probabilities \(A_{z_i}(x)/\alpha,\ B_{z_i}(y)/\gamma\). Let S and T be the sets of successful indices. Define
\[
     J(S,T)=1_{\{S\cap T\ne\varnothing\}},\quad
     F(x,y)=E[J\mid x,y]=1-(1-b(x,y)/n)^n .
\]
The signed contrast \(D_n=C_n-C_n^{\rm pair}\) of SEED42b (6) is exactly
\[
      D_n=\int F(r-1)\,dQ,\qquad
      G\le\frac{D_n+\Delta_n}{p_n},\quad p_n=(1-1/n)^n .           \tag{1}
\]
The second assertion uses the comparison already proved there. In particular the sign in the first assertion is for **intersection**, when integrating against matched minus independent.

Draw the position j and prefix H, the two conditional fields and the extra draws defining U in SEED43 (8). Now make fresh reference lists and coins independent of these draws, using \(X_1,Y_2\) as the two arguments and the one common list on both sides. Then
\[
       |D_n-E[U J(S,T)]|\le\eta,\qquad
       E[(U J)^2]\le 4N^2 d H_*^2/\delta^2 .                       \tag{2}
\]
This follows by first averaging the new randomization at the two ends, then applying SEED43 (7)–(8) to F. The actual input marginal of z for the hit trials remains \(\pi\), even though the fresh **field** draws use the same H. Replacing it by a middle draw conditioned on H changes F from one position to the next. The variance in (2) is for the exact hit probabilities and exact conditional draws. It gives no accuracy bound for a numerical substitute for either.

### 2. A bound by the centered intersection operator

At fixed \(H,D\) generate S by \(x\sim\mu_H\) and T by \(y\sim\nu_H\), independently, keeping the same reference list in their probabilities. Denote these conditional set laws by \(\lambda,\omega\). On the product of these two laws let \(J^\circ\) be J minus its row and column means plus its overall mean. Let \(\rho_{H,D}\) be the operator norm of this kernel from \(L^2(\omega)\) to \(L^2(\lambda)\). Equivalently take the largest singular value of the matrix with entries \(\sqrt{\lambda(S)\omega(T)}\,J^\circ(S,T)\). Using disjointness instead changes only the sign. In particular \(\rho_{H,D}\le1/2\) by the Hilbert–Schmidt norm and the variance of a binary variable.

Let N be the number of chords in the fixed middle tree order of SEED43. For \(0<\eta<1\) put
\[
       L=\log(2048N/\eta),\quad H_*=4096 L^{3/2},\qquad
       \bar\rho=N^{-1}\sum_j E_{H,D}\rho_{H,D}.
\]
Here \(H_*\) is for the cap in this section, with a different allocation than (2). Then
\[
              \boxed{|D_n|\le\eta+N H_* \bar\rho.}                \tag{3}
\]
This estimate uses no empirical denominator or angular truncation.

Indeed at a fixed H and w write \(p,q_x,q'_y\) for the full Haar densities of SEED43 §1. Both \(f(x)=q_x(w)-p(w)\) and \(g(y)=q'_y(w)-p(w)\) have zero mean in the respective conditional marginal. In the inner integral in (1) of that note, at fixed D the factor involving these functions becomes
\[
       E_{S,T} J^\circ(S,T)\, E[f(x)\mid S]\,E[g(y)\mid T] .
\]
The expectations here are at \(H,D\). Conditional independence follows from the product of the two prefix-conditioned marginals, with independent coins. The absolute value is at most \(\rho_{H,D}\|f\|_2\|g\|_2\) by projection. In the cap \(C=\{1-\operatorname{Re} w\le 2L/\beta\}\), the full densities are bounded by \(K=16e^{1/2}(6\beta)^{3/2}\) as in SEED43. Therefore both squared norms at w are at most \(Kp(w)\), by the true mixing identities. Dividing by p and integrating over C costs at most \(K|C|\rho_{H,D}\le H_*\rho_{H,D}\). On the complement the absolute contribution is at most \(4\int_{C^c}p\) since J is bounded by one. Its mean is at most \(\eta/N\) by the original one-face exponential moment. This proves (3).

A sufficient ordinary-law inequality at the first mask is thus
\[
     \Delta_n+\eta+N H_*\bar\rho
                \le p_n(2\epsilon-\epsilon^2),\qquad
                     \epsilon=1/150000 .                          \tag{4}
\]
The signed version uses \(E[U J]\) in place of the norm term by (2) with its own allocation. The latter retains cancellations that (3) drops.

### 3. A four-pair test and when to average the references

One may take the operator norm **after** integrating the reference list into the actual kernel \(F(x,y)\) at each H. Double-center F under \(\mu_H\otimes\nu_H\) and write it as \(F^\circ_H\). Let its operator norm be \(\rho_H'\). The proof of (3) applies without change with \(N^{-1}\sum E_H\rho'_H\). One has \(\rho'_H\le E_D\rho_{H,D}\) by testing against arbitrary mean-zero unit vectors of x and y before averaging D. A further upper bound is
\[
 (\rho'_H)^4\le E\!\left[
   F^\circ_H(x,y)F^\circ_H(x',y)
   F^\circ_H(x',y')F^\circ_H(x,y')\mid H\right].                   \tag{5}
\]
Here \(x,x',y,y'\) are independent under their conditional marginals. This is the sum of the fourth powers of the singular values by expansion of the trace. To evaluate this product using bits, use **independent** lists for the four entries, but a **shared** list within each entry. For example the alternating difference of four J values on the entry and on independent replacement end arguments has conditional mean \(F^\circ_H(x,y)\). Use fresh replacements for each entry. The average in (5) is nonnegative although its individual samples can be signed.

### 4. A product control

Take \(\alpha=\gamma=\sqrt n,\ p=1/\sqrt n\). Suppose, only for a control, that the two set laws at fixed \(H,D\) were each the product Bernoulli law of parameter p. With square-root weights the disjointness matrix is the n-fold tensor power of
\[
      M=\begin{pmatrix}1-p&\sqrt{p(1-p)}\\
                         \sqrt{p(1-p)}&0\end{pmatrix}.
\]
Let \(u=(\sqrt{1-p},\sqrt p)\), the constant direction. Double centering compresses on both sides off \(u^{\otimes n}\). The eigenvalues satisfy \(1\ge\lambda_+\ge1-p^2,\ |\lambda_-|\le p\) by the Rayleigh quotient at u, the Hilbert–Schmidt norm and the determinant. If v is a leading unit eigenvector, then
\[
       1-|\langle u,v\rangle|^2
        \le\frac{\|(M-(1-p^2)I)u\|^2}{(1-p^2-\lambda_-)^2}
        \le\frac{p^3}{(1-p^2)^2}.
\]
The numerator is the variance of the one-bit conditional avoidance probability, \(p^3(1-p)\). The leading tensor term after compression thus has norm at most \(np^3/(1-p^2)^2\). Every other term in the orthogonal spectral decomposition has eigenvalue of absolute value at most p. Therefore
\[
                  \rho_{H,D}\le p+np^3/(1-p^2)^2\le5/\sqrt n .
                                                                    \tag{6}
\]
This would pay the norm term of (4) at the schedule of SEED42b §1. Marginal success probabilities of size p do not imply the product law.

### 5. A decomposition by the surviving set of trials

Here is an alternative for the independent-end scalar of SEED42b. Use \(a=1-1/n,\ q=1-b/n,\ d_n=a^{n-1}\). Exact finite Taylor division gives
\[
 \begin{split}
 C_n-p_n &= d_n\Delta_n+\sum_{k=0}^{n-2}w_k T_k ,\\
 T_k&=E_Q[(b-1)^2q^k],\qquad
 w_k=\frac{n-1-k}{n^2}a^{n-2-k},\qquad
 \sum_k w_k=1-p_n-d_n .
 \end{split}                                                       \tag{7}
\]
Expand \(q^n\) around a to first order, divide the remainder by \((q-a)^2\), and set \(q=1\) to obtain the weight sum. For \(T_k\) use the first k no-coincidence events, followed by two distinct fresh trials. Multiply the survival indicator by the two factors \(n1_{\rm coincidence}-1\), one per fresh trial. The expectation is exactly \(T_k\), since the trials are independent at fixed ends before revealing their individual references.

More explicitly, disclose the first k references and the left hit set S there. Impose avoidance of S by the right answers. Under Q this gives a product of the left posterior given S and the right posterior given avoidance, at those references. With the Hilbert space \(L^2(\pi)\), let \(m_A,m_B\) and \(K_A,K_B\) be the two separate means and covariance operators of the clipped profiles \(A_\cdot(x),B_\cdot(y)\) under those posteriors. At this history the mean of \((b-1)^2\) equals
\[
 (\langle m_A,m_B\rangle-1)^2+
 \langle m_B,K_A m_B\rangle+\langle m_A,K_B m_A\rangle+
                                  \operatorname{Tr}(K_AK_B).       \tag{8}
\]
Indeed expand the inner product using the two independent centered residuals. All cross terms vanish, with finite second moments by clipping. Average (8) with the original weight of the history **including survival**, giving zero weight to impossible histories. This recovers \(T_k\) without dividing by a survival probability.

For \(n\ge3,\ 1\le K_0\le n-2,\ L_0>1\), a one-position sufficient price is
\[
 C_n-p_n\le d_n\Delta_n+\frac{K_0 L_0}{n}
       +d_n\frac{I(X;Y)}{\log L_0-1+1/L_0}
       +(1-p_n-d_n)T_{K_0}.                                      \tag{9}
\]
For the early terms on \(b\le L_0\), the second moment of \(b-1\) there is at most \(L_0\). Use \((b-1)^2\le1+(L_0-2)b\) and \(E_Q b\le1\), handling the negative coefficient by dropping it. Each weight is at most \(1/n\). On \(b>L_0\) even the full pointwise remainder in (7) is at most \(d_n b\) by monotonicity of \(g_n\) above one. Use \(b\le r\) and the entropy tail under P. Finally \(T_k\) decreases in k. For example with \(L_0=n^{1/3}, K_0=\lfloor n^{1/3}\rfloor\), the first three terms vanish on the stated growing schedule by SEED42 (3). Smallness of the last term is an additional input. Unlike (2), (8) separates positive contributions.

## Not done / not checked

**GAP:** The actual conditional centered operator norms and signed moment (2) remain unbounded at the needed size. The product law in §4 does not follow from a small per-area entropy or from independent public randomization. In (9) the surviving covariance cannot be deleted. The same running family is required at \(s=\lceil L_{\rm phys}/a_{\rm mesh}\rceil\), cutoff at fixed issued index first and then the same outer returns. There is no statement of a continuum mass gap.

## Resume here

Compare the actual hit-set laws to the product control at fixed public references. A test that infers unusually good agreement with some possible end configuration may distinguish these laws even if the two ends scarcely predict each other. Such a distinction by itself would not refute (3) or (5).
