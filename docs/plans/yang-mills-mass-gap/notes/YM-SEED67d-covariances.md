# YM-SEED67d. A hierarchy of mixed bit covariances for the Wilson label

## Result

Use two lists X,Y of SEED67c §5 with simultaneous bits \(B_i,C_j\). Standardize each bit by its true ordinary marginal mean and standard deviation, writing the results as \(b_i,c_j\). Put
\[
 b_I=\prod_{i\in I} b_i,\qquad c_J=\prod_{j\in J}c_j,\qquad
 \mathcal D_d^2=\sum_{\substack{I,J\ne\varnothing\\ |I|+|J|\le d}}
                          |\operatorname{Cov}(b_I,c_J)|^2 .         \tag{1}
\]
Use every subset of distinct indices indicated. In particular there is no factorial in this norm, and no independence within either list is assumed.

Take the same ordinary periodic SU(2) law and the hypotheses (1) of SEED67c in both directions. Thus \(M=\lfloor\beta^{1/12}\rfloor,\ s\ge M^2,\ T=\min(s,\lfloor\beta^{1/4}\rfloor)\). Every other probe in the union must be jointly exterior to each probe at its permitted distance, at least \(\lceil M^{71/64}(\log M)^{1/16}\rceil\). On the union set
\[
 \sigma_i=R_i^4/(\beta T),\quad \tau_i=R_i\sigma_i,\qquad
        H=\sum_i\tau_i^2\le H_0,\qquad S=\sum_i\sigma_i^2 .
\]
For sufficiently large coupling and integers \(1\le d\le\lfloor(\log M)/2\rfloor\) I obtain constants \(C,A>1\) independent of d, dimensions and regulator such that
\[
 \boxed{\begin{split}
     \mathcal D_d &\le C A^d\sqrt{G(B;C)},\\
     G(X;Y)&\le C\left[\frac{H}{d+1}
                            +A^d(\mathcal D_d+\sqrt S)\right].
 \end{split}}                                                      \tag{2}
\]
In particular when \(S\to0\), the whole restricted signal vanishes **if and only if** \(\mathcal D_d\to0\) for every fixed d. For each fixed d at most \(O_d(N^d)\) entries occur with N the combined list size. The proof does not require forming the exponentially large joint table. It does require bounding the complete sum at each degree. Section 4 gives a related test with an arbitrary exterior target.

## Labels

**Conjectured** pending independent review. **Source-claims** for SEED66–67c. An author-side reader suggested controlling bit polynomials by ordering their last index and bounding the conditional drift. We use vector coefficients and allocate the available moment orders over the degrees. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED66-parallel SEED66e-label-bins SEED67b-simultaneous SEED67c-quantitative
do
    git show a6b4d1cf6:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. An actual-law norm for bit polynomials

In the two-list calculation let P be the true joint law, Q the product of the **two list marginals**, and \(\mu\) the product of **all individual probe marginals**. Only in \(\mu\) are the standardized single-site bits independent. Denote them collectively by \(z_i\), and order the union deterministically. In the one-list version there can also be initial data \(\mathcal F_0\) as specified in §4. Let \(\mathcal F_i\) include these data and the first i exact probes. Under P or Q,
\[
 \|z_i\|_\infty\le C,\qquad
 m_i=E[z_i\mid\mathcal F_{i-1}],\qquad
          \left\|\left(\sum_i m_i^2\right)^{1/2}\right\|_{4d}
                                                        \le C\sqrt H . \tag{3}
\]
Indeed the marginal success probabilities are bounded away from zero and one by SEED66e §1. Pinsker gives \(m_i^2\le C D_{\rm KL}(l_i\mu_i\Vert\mu_i)\) where \(l_i\) is the next-probe likelihood. Under Q ignore all preceding observations of the opposite side. Under P retain the whole preceding list. In both cases use SEED67c (4) at \(2d\le\lceil\log M\rceil\), then sum by Minkowski. This is a bound on the realized sequence of conditional means.

For any polynomial of degree at most d in square-free monomials and any finite Euclidean coefficient space, we have
\[
 \left\|\sum_{|J|\le d} v_J\prod_{i\in J}z_i\right\|_{L^2}
            \le C_1^d\quad\text{if}\quad
                    \sum_{|J|\le d}\|v_J\|^2\le1
                       \quad\text{almost surely}.                \tag{4}
\]
Coefficients may depend on \(\mathcal F_0\) only. In (4) the probability is P or Q, with no conditioning on a favorable drift event.

Here is a direct proof of the uniform moment bound needed for the induction. For \(2\le p\le4\) and a finite Euclidean martingale \(Z_j=\sum_{i\le j} D_i\) starting at zero,
\[
           \|Z_N\|_p\le C_2
                    \left\|\left(\sum_i\|D_i\|^2\right)^{1/2}\right\|_p .
\]
Indeed Taylor's formula for the p-th power of the norm after removing its linear term costs at most \(C(\|Z_{i-1}\|+\|D_i\|)^{p-2}\|D_i\|^2\) with an absolute C. Sum expectations and use \(\|D_i\|\le2\max_j\|Z_j\|\). Hölder and Doob bound the result by \(C'\|Z_N\|_p^{p-2}\|(\sum_i\|D_i\|^2)^{1/2}\|_p^2\), proving the estimate, with \(p=2\) also immediate.

For a homogeneous polynomial of positive degree write it as \(\sum_i z_i Q_i\) by taking the last index i of each monomial. Each \(Q_i\) is predictable. The martingale part with increments \((z_i-m_i)Q_i\) costs at most \(C\|(\sum_i\|Q_i\|^2)^{1/2}\|_p\) by the preceding estimate. The drift costs at most
\[
 C\sqrt H\,\left\|\left(\sum_i\|Q_i\|^2\right)^{1/2}\right\|_{p'},
                            \qquad \frac1{p'}=\frac1p-\frac1{4d},
\]
by (3) and pathwise Cauchy. The stacked vector \((Q_i)_i\) is a homogeneous polynomial one degree lower in a larger Euclidean space. Its total coefficient square sum is unchanged because each monomial has exactly one last index. Start at \(p=2\), and after at most d steps all exponents remain at most 4. The last constant vector has norm at most one. This proves (4) for each homogeneous part. Summing the \(d+1\) estimates enlarges the exponential constant by at most a factor two in its base.

### 2. The measured directions

For measures \(P,Q\) on a common space write
\[
       J_0(P,Q)=\frac12\int\frac{(dP-dQ)^2}{dP+dQ}.
\]
When comparing a joint law to the product of its two marginals use the notation \(J_0(X;Y)\) of SEED67c §5. In particular \(J_0(X;Y)\le2G(X;Y)\), \(G(X;Y)\le4J_0(X;Y)\).

Every square-free bit statistic of degree at most d and coefficient norm at most one has expectation difference between P and Q bounded by \(\mathcal D_d\). Indeed constants and one-sided monomials cancel, and the others have differences exactly the covariances in (1). Choosing the coefficient vector parallel to those covariances attains the bound when it is nonzero. For this test W, Cauchy on the two bit laws and (4) give
\[
      |E_P W-E_Q W|
         \le \sqrt{2J_0(B;C)}\,(E_P W^2+E_Q W^2)^{1/2}
         \le C C_1^d\sqrt{G(B;C)} .
\]
This proves the first half of (2). There is no Gram inversion since the norm constraint is on coefficients in the orthonormal product reference.

### 3. Inverting the comparison at fixed degree

Use the two densities \(F=dP/d\mu,\ F'=dQ/d\mu\) from SEED67c §5. Denote by \(D,D'\) their transforms with \(J(x)=K_1 x/(K_1+x)\), \(K_1=M^{60}\). This notation for transformed densities is distinct from \(\mathcal D_d\). In the product reference let
\[
 Z=(F-F')/(F+F'),\quad W=L Z_{\le d}=
                \sum_{|J|\le d} w_J\prod_{i\in J}u_i ,
 \qquad W_B=\sum_{|J|\le d} w_J\prod_{i\in J}(z_i/r_i).
\]
Here \(u_i\) are the standardized squared magnitudes, \(r_i=E_{\mu_i}u_i z_i\ge r_0>0\), \(Z_{\le d}\) is the support projection on at most d sites, and L projects each site onto \(1,u_i\). The coefficient norm of W is at most one. By (12)–(14) of SEED67c **before** estimating the tested direction,
\[
  \left|2J_0(X;Y)-\int(D-D')W_B\,d\mu\right|
            \le C\big(M^{-60}+H/(d+1)+r_0^{-d}\sqrt S\big).       \tag{5}
\]
In detail, replacing F by D and \(F'\) by \(D'\) against the bounded sign costs \(O(M^{-60})\). Each of Z and \(D-D'\) has support tail of second norm \(O(\sqrt{H/(d+1)})\). The part of the latter orthogonal to L costs \(O(\sqrt S)\) in second norm, and \(L W_B=W\). Equation (5) therefore discards only priced directions.

To compare the last integral with actual mixed covariances we need the test under P and Q. Although \(W_B\) is bounded at each fixed dimension, its supremum bound would depend on list size. Instead \(0\le D\le F\), so (4) and the first estimate of SEED67c (8) yield
\[
 \int(F-D)|W_B|\,d\mu
       \le\left(\int(F-D)d\mu\right)^{1/2}(E_P W_B^2)^{1/2}
       \le C M^{-30}(C_1/r_0)^d .                                 \tag{6}
\]
The identical bound holds under Q with the primed densities. The expectation difference for this full polynomial is bounded by \(r_0^{-d}\mathcal D_d\) by §2. Combine (5)–(6), \(M^{-30}\le C\sqrt S\) for a nonempty union, and \(G(X;Y)\le4J_0(X;Y)\). This proves (2).

If \(G(X;Y)\to0\), then \(G(B;C)\to0\) by posterior projection in the paired experiment, so every fixed-degree sum tends to zero. Conversely take the upper limit of the second bound in (2) with d fixed. If all sums vanish and \(S\to0\) this costs at most \(C H_0/(d+1)\). Only now let d increase. No uniform decay in d was assumed.

For finite certification with intervals, simultaneous absolute errors \(\epsilon_{IJ}\) in the covariances in (1) give
\[
              \mathcal D_d\le \|\widehat{\mathrm{Cov}}\|_{\ell^2}
                                 +\Big(\sum_{I,J}\epsilon_{IJ}^2\Big)^{1/2}.
\]
Errors must include ordinary bit standardization, any discarded entries, and the two true marginal products. This observation does not supply those bounds.

### 4. A one-sided test for a general target

Now only X is an admissible list with target Y as in SEED67c (1). Use instead
\[
   \mathcal V_d =
    E_{y,y'}\left(\sum_{1\le|I|\le d}
          |E[b_I\mid Y=y]-E[b_I\mid Y=y']|^2\right)^{1/2} ,
\]
where \(y,y'\) are independent marginal alternatives. The average is **outside** the Euclidean norm. Then
\[
   \mathcal V_d\le C A^d\sqrt{G(B;Y)},\qquad
   G(X;Y)\le C\left[H/(d+1)+A^d(\mathcal V_d+\sqrt S)\right].        \tag{7}
\]
To see the first bound, choose the unit coefficients for each pair along the displayed vector, zero when it vanishes. Under the first law X has its conditional law at y and under the second at \(y'\). Start each filtration with both alternatives. Under each law the unused alternative is independent of the selected pair, so the drift bound (3) is unchanged on average. Thus (4) applies to the random coefficients under each law. Cauchy on the paired bit laws gives the first bound exactly as in §2. For the other direction use SEED67c §§3–4 before the final bit estimate. The coefficients now depend on the pair but have norm at most one pointwise before inversion. Use (6) averaged over both alternatives by the same Cauchy bound and then the actual conditional bit differences, at cost \(r_0^{-d}\mathcal V_d\). This proves (7). It leaves the conditional bit statistics under the actual outer law.

## Not done / not checked

**GAP:** No decay of the mixed covariances has been proved. A fixed small support size leaves \(CH/(d+1)\) in (2), and the number of terms grows with the list. This is a statement about the restricted probes at the logarithmically increased spacing, with the issued cutoff taken before increasing the degree in the vanishing criterion. The other interface variables, overlapping probes, corners, trace tails and later physical returns remain open. No physical gap follows.

## Resume here

Try to control the complete covariance sum by summing over relative positions and connected parts on a fitted geometry. Even at degree two the sum is over every cross pair. A decay estimate on finitely many chosen pairs does not pay for the missing entries.
