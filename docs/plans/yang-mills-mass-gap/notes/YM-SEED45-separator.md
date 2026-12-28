# YM-SEED45. One common separator under two endpoint prefixes

## Result

Let T be any fixed randomized reading of the middle skin Z, using private randomness independent of the Wilson field. At each pair of prefixes replace the fresh-square law by a mixture of conditionally independent draws given T and **both** prefixes. The cumulative price of the substitution in the signed SEED44 test is at most \(19 I(X;Y\mid T)\) if we spend the original joint quadratic subtraction. A second option keeps half a subtraction for the projected joint law at price \(42 I(X;Y\mid T)\). These are absolute totals over all pairs of fresh squares.

Section 4 also gives a squared-error guarantee in the **original** SEED44b Gram matrix after a specified saturation and projection. The unmodified coarse covariance can fail such a guarantee, even for a three-state separator. The signed estimate does not require saturation.

## Labels

**Conjectured** pending independent review. **Source-claims** for the SEED44 comparison and the SEED44b cap reduction. The PI supplied the common-posterior identity and Gram completion. An author-side reader suggested the logarithmic dual bound and the rare-state control. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED4-first-mask SEED42b-coincidence SEED44-reveals SEED44b-staple-pairs
do
    git show 431e637e2:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. Keep the posterior fixed

Use the SEED44 pure unselected Wilson experiment on sides \(4s,8s,8s,8s\), \(s\ge8,\ \beta\ge1\). The readings \(X=S_0,\ Z=S_{\lfloor s/4\rfloor},\ Y=S_s\) include every positive link at the corresponding boundary anchors. All test functions, including the integrated common-reference hit test F, are kept as in SEED44. The new T is internal to a comparison. No extra data are given to the endpoint observer.

At a pair of chord positions, write H,K for the actual prefixes, W,V for the respective fresh squares and \(\Sigma=\sum_{j,k}E_{H,K}\) with the original **joint** prefix distribution. Use the local laws
\[
 \begin{split}
 \mathsf P&=P_{W,V\mid H,K},\qquad
 \mathsf Q=P_{W\mid H,K}\otimes P_{V\mid H,K},\\
 \mathsf P_0&=\int P_{W\mid H,K,T=t}\otimes P_{V\mid H,K,T=t}
                                                 \,P(dt\mid H,K).
 \end{split}                                                       \tag{1}
\]
All three have the same marginals. If \(\pi\) is the Z law and \(a_z^H,b_z^K\) are the two conditional prefix densities relative to their individual marginals, the common posterior is
\[
 \pi_{H,K}(dz)=
 \frac{a_z^H(H)b_z^K(K)}
      {\int a_{z'}^H(H)b_{z'}^K(K)\,\pi(dz')}\pi(dz).
\]
The law of \((Z,T)\) given the prefixes uses this measure followed by the one prescribed reading channel. This follows by the anchor range of the Wilson faces, which gives \(X\perp Y\mid Z\).

For the SEED44b coefficient vectors put
\[
 v_X(z)=E[a_\xi\mid Z=z,H],\qquad
 v_Y(z)=E[a_\zeta\mid Z=z,K].
\]
The underlying fresh links and the neighbors in their incident plaquettes lie strictly on their own sides. Indeed the anchors of a plaquette incident to such a link differ from its anchor by at most one in each coordinate, and the separating index lies at least two layers from either end. The two exterior functions therefore factor at fixed \(Z,H,K\). Define \(\bar v_X=E[v_X(Z)\mid H,K,T]\) and likewise for Y. With both covariances evaluated at fixed H,K,
\[
 \begin{split}
 C_*&=\operatorname{Cov}(v_X(Z),v_Y(Z)),\\
 C_0&=\operatorname{Cov}(\bar v_X,\bar v_Y),\\
 C_*-C_0&=E[\operatorname{Cov}(v_X(Z),v_Y(Z)\mid H,K,T)\mid H,K].
 \end{split}                                                       \tag{2}
\]
The first two matrices are precisely the mixed Taylor coefficients in SEED44b (3) for \(\mathsf P-\mathsf Q\) and \(\mathsf P_0-\mathsf Q\), respectively. In the second calculation take the two exterior draws independently given T,H,K. Each draw integrates out both fresh links before evaluating its own staple field. Replacing the posterior on either side by one with the other prefix absent changes (2).

### 2. A single information payment

Write \(J_T=I(X;Y\mid T)\), in nats. Then
\[
 \boxed{ \Sigma D_{\rm KL}(\mathsf P\Vert\mathsf P_0)
     \ \le\ \sum_{j,k} I(W_j;V_k\mid H,K,T)
     \ =\ J_T . }                                                  \tag{3}
\]
For the inequality first retain T in both laws, then forget it by data processing. For the equality expand the conditional information along the left list, then along the right list at fixed H. Each endpoint tree is Haar independently of the opposite endpoint and T by the independent site gauges that fix Z. The right tree is also independent of \((H,W,T)\). A fresh square determines its chord given its own prefix. This proves the chain rule with the indicated raw prefixes. The same channel T must be used throughout the array for this proof. It can include independent public randomization with its seed in the reading.

### 3. A signed comparison with the coarse matrix

Take \(L,Z_2,\mathcal T\) of SEED44b (1), so \(0\le Z_2\le25/4,\ |L|\le4,\ L^2\le(229/100)Z_2,\ \lambda=2/25\). For either \((\theta,c)=(0,19)\) or \((1/2,42)\) define
\[
 \mathcal T_0(\theta)=\Sigma\left[
    (\mathsf P_0-\mathsf Q)L-\lambda(\theta\mathsf P_0+\mathsf Q)Z_2
                          \right].
\]
Then
\[
                 \mathcal T\le \mathcal T_0(\theta)+c J_T.            \tag{4}
\]
Indeed put \(U=L-\theta\lambda Z_2\). If \(|U|\le M<c\) then
\(c\log(1+U/c)\ge U-U^2/[2(c-M)]\) by integrating the derivative. At \(\theta=0\) take \(M=4\) and use \((229/100)/30<\lambda\). At \(\theta=1/2\) take \(M=9/2\) and use
\[
 U^2\le(\sqrt{229/100}+\lambda(5/2)/2)^2 Z_2\le3Z_2,\qquad
                        3/75=\lambda/2 .
\]
In either case \(L-\lambda Z_2\le c\log(1+U/c)\). Thus at each prefix Jensen after a density change gives
\[
 \mathsf P(L-\lambda Z_2)
 \le cD_{\rm KL}(\mathsf P\Vert\mathsf P_0)
              +c\log(1+\mathsf P_0 U/c)
 \le cD_{\rm KL}(\mathsf P\Vert\mathsf P_0)+\mathsf P_0 U .
\]
Keep the \(\mathsf Q\) terms and use (3). The logarithm in the middle expression gives an optional further subtraction. No inverse local density is used in the signed estimate.

There is a finite local coefficient version. Use the cap, normalized measure \(\sigma\), degree, \(\delta=\eta/(128N_XN_Y)\), and test matrix \(\ell\) of SEED44b with \(0<\eta<1\). Let \(p_0,q\) denote the subdensities of \(\mathsf P_0,\mathsf Q\) on that cap product relative to \(\sigma^2\). Define
\[
 \mathcal B_T(\theta)=\Sigma\left[
    \langle C_0,\ell\rangle_F
        -\lambda\int(\theta p_0+q)Z_2\,d\sigma^2\right].
\]
Then
\[
          \mathcal T\le \mathcal B_T(\theta)+\eta+cJ_T.              \tag{5}
\]
Indeed the same Taylor proof applies to the independent exterior draws given T,H,K. The two subdensities still have the same two full marginal laws before restriction. The averaged mass of \(\mathsf P_0+\mathsf Q\) outside the cap product is at most \(4N_XN_Y\delta\). The integrated absolute numerator error **inside** is at most \(16N_XN_Y\delta\) by SEED44b (4) applied to the new pair. Multiply by the bound 4 on L. Dropping the exterior subtraction can only increase the upper bound. The sum of the two numerator errors is at most \(80N_XN_Y\delta\). The subtraction inside may use the two product Taylor approximants, with additional absolute error at most \(N_XN_Y\delta\) by the sup errors in SEED44b §2. This proves (5).

In particular a sufficient first-mask inequality is
\[
 \boxed{\frac{283}{220}\Delta_n+
  \frac{64}{55}[\mathcal B_T(\theta)+\eta+cJ_T]
                   \le p_n(2\epsilon-\epsilon^2),\quad
                     \epsilon=1/150000 .}                         \tag{6}
\]
It uses SEED44 (10) with its nonnegative rebate dropped. One may retain that rebate on the original law. This test has a signed coarse numerator and a known budget for discarding the conditional dependence inside the cells. The functions defining L still use the original endpoint laws, including the distinct conditional integrations in SEED44 §2.

### 4. Error in the original Gram metric

Here keep **all** quantities from the original SEED44b. Write \(p,q\) for the two original cap subdensities, \(c_*=z^\top\Phi\) for the mixed polynomial of \(\mathsf P-\mathsf Q\), and \(m_*\) for the enlarged sum density. With \(b_0\) from that note,
\[
 |c_*-(p-q)|\le b_0,\qquad
 m_*\ge p+q+b_0,\qquad \Sigma\int b_0\,d\sigma^2\le\eta/8 .
\]
Use the original weight \(d\omega=(A^2+B^2)d\sigma^2/(b_*m_*)\), \(b_*=229/100\), so \(K_*=\int\Phi\Phi^\top d\omega\). Define \(z_0^\sharp\) by projecting \(\min(p_0,m_*)-q\) onto the mixed basis in this weight,
\[
  z_0^\sharp=K_*^{-1}\int\Phi[\min(p_0,m_*)-q]\,d\omega .
\]
This approximation uses the original metric and envelope. It differs from simply vectorizing \(C_0\). We have
\[
 \boxed{\left(\Sigma\|z-z_0^\sharp\|_{K_*}^2\right)^{1/2}
                   \le\sqrt{\eta/8}+2\sqrt{J_T}.}                  \tag{7}
\]
Orthogonal projection fixes \(c_*\) and contracts the error. The part bounded by \(b_0\) has integrated square at most \(\eta/8\) since \(b_0\le m_*\). For the other part, \(p\le m_*\) gives
\[
  \frac{|p-\min(p_0,m_*)|^2}{m_*}
     \le 4|\sqrt p-\sqrt{p_0}|^2 .
\]
Integrate on the cap, extend the nonnegative right side to the full pair, and use squared Hellinger distance with no half factor bounded by relative entropy, then (3) and Minkowski. For \(0<\tau<1\) this gives
\[
 \mathcal T\le\eta+\Sigma[(z_0^\sharp)^\top u-\tau\lambda J_*/b_*]
     +\frac{b_*}{4(1-\tau)\lambda}
                     (\sqrt{\eta/8}+2\sqrt{J_T})^2                 \tag{8}
\]
by SEED44b (7), \(|(z-z_0^\sharp)^\top u|\le\|z-z_0^\sharp\|_{K_*}\sqrt{J_*}\), and square completion. Equation (5) avoids the original envelope in the retained coefficient calculation.

### 5. Why saturation matters

Consider a discrete separator taking three values with probabilities \(1-\rho,\rho/2,\rho/2\). The conditional arm outputs are deterministically \(00,10,01\), respectively. These outputs are independent at each exact separator value. Have T merge the last two values, keeping the first distinct. Then \(J_T=\rho\log2\). At the output \(11\), the three probabilities \(p,q,p_0\) on the full alphabet are \(0,\rho^2/4,\rho/4\). The unsaturated squared price \(\sum(p-p_0)^2/(p+q)\) therefore costs at least \(1/4\). The error has zero row and column sums. On this alphabet it belongs to the mixed subspace. Adding a floor \(o(\rho^2)\) to the denominator preserves the obstruction. Thus a raw weighted-square estimate does not follow from (3) and the common marginals alone. This is a control on the comparison, with no Wilson counterclaim.

## Not done / not checked

**GAP:** Neither (5) nor (8) proves the signed coarse term is small. The comparison applies to the actual family at \(s=\lceil L_{\rm phys}/a_{\rm mesh}\rceil\), cutoff at the fixed issued outer index first and then the same outer returns. It gives no result for the other masks or the continuum gap.

## Resume here

Use independent small-time heat on the separating skin as the reading channel. Compare the full noised law to the original Wilson law in relative entropy. The latter still separates the two ends at a fixed value of the middle argument, so a full-field relative entropy upper bound pays \(J_T\) once.
