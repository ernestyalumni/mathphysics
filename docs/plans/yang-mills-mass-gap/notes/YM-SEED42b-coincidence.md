# YM-SEED42b. A one-bit test at each end per reference

## Result

For two **independent** ends and n common reference configurations, let \(C_n\) be the probability that the two ends never both answer yes on the same reference. Each end uses a conditional Wilson probability ratio and private randomization. Write
\[
  p_n=(1-1/n)^n,\qquad d_n=(1-1/n)^{n-1},\qquad
  J_n=(C_n-p_n)/d_n,\qquad n\ge2 .
\]
At any finite cutoff the actual squared prediction of SEED42 satisfies
\[
           \boxed{G\le2J_n,\qquad
                    J_n\le(25/8)G+e\,\Delta_n.}                  \tag{1}
\]
The clipping price \(\Delta_n\) is a one-reference probability deficit. It is needed only for the second direction. The ordinary Wilson input of SEED10 makes \(\Delta_n=o(1)\) at a prescribed \(\log n=o(s^3)\) along \(s,\beta\to\infty\). No disclosure of a realized intermediate configuration is used.

This gives a sufficient test of one positive scalar with a nonzero baseline. Section 4 also compares the no-coincidence probability on independent ends to the same event on true matched ends. Neither test has been shown to pass the required physical threshold.

## Labels

**Conjectured** pending independent review. **Source-claims** for SEED10 and SEED42 §§1–2. Two author-side readers checked the constants and sampling laws. Paper only. The bits below define probability integrals, with no simulation.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED4-first-mask SEED10-decrement SEED41-annuli SEED42-coarse
do
    git show 0ec59c39e:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. One and n references

Use \(X=S_0,Z=S_{\lfloor s/4\rfloor},Y=S_s\) of SEED42. Let \(P=P_{XY}\), \(Q=\mu\otimes\nu\), with actual marginal laws \(\mu,\pi,\nu\) of \(X,Z,Y\). Write
\[
 a_z=dP_{X\mid z}/d\mu,\qquad b_z=dP_{Y\mid z}/d\nu,\qquad
 r(x,y)=E_\pi a_z(x)b_z(y).
\]
The original middle-law identity gives \(dP/dQ=r\). Use the orbit readings or the equivalent raw end profiles, with the same true messages on both arms.

Choose \(\alpha,\gamma>1\) with \(\alpha\gamma=n\). On one independent reference \(z\sim\pi\), answer yes at the two ends with respective probabilities
\[
                  \min(a_z(x)/\alpha,1),\qquad
                  \min(b_z(y)/\gamma,1).
\]
Use independent private coins and independent repetitions with fresh references each time. The common randomness is independent of both fields. Put
\[
 b(x,y)=E_\pi[(a_z(x)\wedge\alpha)(b_z(y)\wedge\gamma)],\qquad
 \Delta_n=1-E_Q b .
\]
Here the unsubscripted b always has both end arguments. It lies in \([0,n]\) and \(b\le r\). Conditional on x,y the coincidence probability on one reference is \(b/n\). Therefore
\[
 C_n=E_Q g_n(b),\qquad C_n^{\rm pair}=E_P g_n(b),\qquad
                 g_n(t)=(1-t/n)_+^n .                            \tag{2}
\]
Averaging the endpoints separately **on each repetition** would give a different scalar. The ends in (2) remain fixed across all n trials. At \(\alpha=\gamma=\sqrt n\) the expected number of yes responses on either end is at most \(\sqrt n\) since each profile integrates to one.

The single-reference deficit is \(1-n\Pr_Q(\text{both yes on one reference})\). By the tail argument in SEED42 §2,
\[
 0\le\Delta_n\le
     \frac{I(X;Z)}{\log\alpha-1+1/\alpha}+
     \frac{I(Y;Z)}{\log\gamma-1+1/\gamma}.                         \tag{3}
\]
Indeed the missing product is at most \(a_z b_z(1_{a_z>\alpha}+1_{b_z>\gamma})\). Integrate the unmarked end under Q and use the entropy of the corresponding joint law. For \(R=\lfloor\min(s^{1/3},\beta^{1/80},\lfloor s/4\rfloor/4)\rfloor\) large, take \(n=\lceil\exp(s^3/\sqrt R)\rceil\) and equal thresholds. Then \(\Delta_n=O(R^{-1/2})\) by SEED42 (3). The construction does not require a uniform likelihood bound.

### 2. A scalar bound for the original sign

With \(F(a,b)=(a-b)^2/[2(a+b)]\), define
\[
        V=E_Q\frac{(r-1)^2}{1+r}.
\]
Then
\[
                          V/2\le G\le V .                         \tag{4}
\]
The lower bound follows from Jensen in the second independent candidate. For the upper bound use
\[
  F(a,b)=\int_0^\infty (a e^{-ta}-b e^{-tb})^2\,dt.
\]
At each x and t the two independent y values give twice the variance of \(r e^{-tr}\). Centering instead at \(e^{-t}\) increases that second moment. Integrate to obtain \(G\le2E_Q F(r,1)\). The variance identity also shows that the upper bound discards a nonnegative square.

For \(t\ge0\) put \(f_n(t)=(g_n(t)-p_n)/d_n+t-1\). We claim
\[
 \frac12\,\frac{(t-1)^2}{1+t}
   \le f_n(t)\le\frac{25}{16}\,\frac{(t-1)^2}{1+t}.                \tag{5}
\]
For \(t=1-x,\ 0\le x\le1\), integrate
\[
             x\le(1+x/(n-1))^{n-1}-1\le e^x-1
\]
from zero to x, using a dummy variable inside the integral. Thus \(x^2/2\le f_n(1-x)\le e^x-1-x\). The last expression times \(2-x\) is at most \(x^2\), by the exponential series whose coefficients after degree two are nonpositive.

For \(t=1+z,\ z\ge0\), the derivative in z satisfies
\[
      1-e^{-z}\le 1-(1-z/(n-1))_+^{n-1}\le\min(z,1).
\]
The integrated lower bound \(z-1+e^{-z}\) is at least \(z^2/(2+z)\) because the difference after multiplication by \(2+z\) is \(z-2+(2+z)e^{-z}\), increasing from zero. The integrated upper bound for \(z\le1\) is \(z^2/2\), and for \(z\ge1\) it is \(z-1/2\). The latter divided by \(z^2/(2+z)\) gives \(1+3/(2z)-1/z^2\le25/16\). This proves (5), including \(n=2\) and the extension past n.

### 3. The independent-end test

Since \(E_Q r=1\), (4)–(5) imply
\[
                   G/2\le E_Q f_n(r)\le (25/8)G.
\]
Also \(g_n\) is decreasing and 1-Lipschitz, so
\[
 0\le J_n-E_Q f_n(r)
       =E_Q[g_n(b)-g_n(r)]/d_n\le\Delta_n/d_n\le e\,\Delta_n .
\]
This proves (1). In particular an excess of \(C_n\) above its baseline caused by either clipping or actual end dependence is charged in the sufficient direction. An excess does not by itself falsify the original first-mask target.

### 4. A signed comparison using both end laws

Let \(D_n=C_n-C_n^{\rm pair}\). There is also the test
\[
                    G\le\frac{D_n+\Delta_n}{p_n}.                 \tag{6}
\]
For the unclipped version \(D_n^0=E_Q(1-r)g_n(r)\), subtract the constant \(p_n\) inside the expectation. Below 1, the slope magnitude of \(g_n\) is at least \(d_n\ge p_n\). For \(r=1+z>1\),
\[
                 g_n(1+z)/p_n=(1-z/(n-1))_+^n\le 1/(1+z).
\]
Thus \((1-r)(g_n(r)-p_n)\ge p_n(r-1)^2/(r+1)\) on both sides. Clipping can decrease the integral only when \(r>1\). There convexity gives
\[
        (r-1)(g_n(b)-g_n(r))
              \le (r-1)\frac{r-b}{r}(1-g_n(r))\le r-b .
\]
Consequently \(p_n G\le D_n^0\le D_n+\Delta_n\).

For fixed public references use the original selector experiment, one left bit list and one right list per candidate, with private coins. The difference of the no-coincidence indicators for the minus and plus candidates has correlation \(D_n\) with the selector after averaging the references. Indeed the matched end pair has law P and the other has law Q. The statistic is bounded in modulus by one. Thus \(D_n^2\le E G_{\rm bits}\) by projection and Cauchy–Schwarz, with prediction conditional on the same public list. Equation (6) gives an upper comparison without assuming that one binary statistic is sufficient.

### 5. Recovering the end prediction with a paid loss

One can also use k independent lists of n references each, with independent coins. Keep the resulting bit strings at each end. Denote the conditional squared prediction with these readings by \(G_{n,k}\), averaged over the public references. Then
\[
       0\le G-G_{n,k}\le
                  4\big(\sqrt{\Delta_n}+1/\sqrt k\big)^2 .        \tag{7}
\]
Indeed for one pair of bit strings let H count the total coincidences. Given the original x,y and averaging the public lists and private coins, H is binomial with \(nk\) trials of success probability \(b(x,y)/n\). Thus \(E(H/k)=b\), and at \(b>0\)
\[
 E(\sqrt{H/k}-\sqrt b)^2
          \le E(H/k-b)^2/b\le1/k.
\]
At \(b=0\) there is no error. Under Q the squared distance of \(\sqrt b\) from \(\sqrt r\) is at most \(\Delta_n\). For the two candidates use \((\sqrt{H_+/k},\sqrt{H_-/k})\) as the trial vector of SEED42 §4. Each comparison has the indicated error under the independent-end reference. The two counts need not be independent. The polar-angle argument gives (7) since the coins and public references attach to the raw experiment by a selector-independent channel. In particular the weight in its squared error is still \((r(x,y)+r(x,y'))/2\). The binomial assertion was used after averaging the independent randomization, not conditionally on the already fixed public list.

With the schedule of §1 and \(k=R\), the omitted prediction is \(O(R^{-1/2})\). One can also fix all public references and all uniform thresholds for the coin tosses in advance. To obtain a deterministic common right map use **the same** uniform thresholds for both right candidates. This change leaves the two separate mean-square bounds unchanged and preserves the polar-angle argument. Some fixed choice then satisfies (7) for its conditional prediction. This last existence statement does not allow picking thresholds with knowledge of the actual end configurations.

### 6. Physical scope

For every n a sufficient test, without a clipping correction, is
\[
        C_n\ \le\ p_n+d_n(\epsilon-\epsilon^2/2),
                           \qquad \epsilon=1/150000 .             \tag{8}
\]
By (1) this pays SEED4 (2)–(3). Alternatively one may bound the signed quantity in (6) with its deficit, or the retained bit prediction with the error in (7). With a growing list, use strict slack in (8) on the issued family, \(s=\lceil L_{\rm phys}/a_{\rm mesh}\rceil\) at fixed physical length, cutoff first at fixed outer index, then the same outer returns.

A control illustrates why \(\Delta_n\) matters. Let the end symbols be independent uniform in \(\{1,\ldots,m\}\) and let the latent state be their ordered pair. Then \(G=0,\ r=1\) and the two profiles are m times the respective singleton indicators. If \(\alpha=\gamma=\sqrt n<m\), then \(b=n/m^2\) everywhere. Thus \(C_n=(1-1/m^2)^n\) can tend to one even at zero end dependence, and \(D_n=0\). This example has no claimed Wilson law.

## Not done / not checked

**GAP:** There is no estimate of the excess in (8) at the desired size. The bits use actual conditional ratios, which themselves require integration over annuli. The number of bits is subexponential in area on the stated schedule, and need not be polynomial or computationally practical. No uniform mass gap is inferred.

## Resume here

For fixed references the two random hit sets under Q are independent, but each set can be highly correlated across its own indices. Determine the signed deviation of their probability of disjointness from the independent-trial baseline, keeping the law of the common references. Separate the one-reference deficit from higher joint terms.
