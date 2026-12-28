# YM-SEED67b. One simultaneous threshold per separated Wilson probe

## Result

Use the ordinary, unselected SU(2) Wilson measure and the translated scalar or vector probes of SEED66b on sides \(4s,8s,8s,8s\). For each probe let \(k_i=1\) or 3, respectively, and set
\[
     U_i=|X_i|^2/k_i,\qquad B_i=1_{\{U_i\ge1\}},\qquad
                   X=(X_i)_{i=1}^N,\quad B=(B_i)_{i=1}^N .
\]
At each i require the target and **all other probes** to be jointly exterior,
\[
                  \sigma(Y,X_{-i})\subset \mathcal H_{d_i}^{(i)} .   \tag{1}
\]
Here \(\mathcal H_{d_i}^{(i)}\) reads all positive links anchored at periodic maximum distance at least \(d_i\) from center i. Sufficient support margins are given in SEED66c §3. Use
\[
 \begin{split}
 M&=\lfloor\beta^{1/12}\rfloor,\quad s\ge M^2,\quad
 T=\min(s,\lfloor\beta^{1/4}\rfloor),\\
 R_0&\le R_i\le M^{1/4},\qquad
             \lfloor M^{71/64}\rfloor\le d_i\le s,\\
 \sigma_i&=R_i^4/(\beta T),\quad \tau_i=R_i\sigma_i,\qquad
             H=\sum_i\tau_i^2,\quad S=\sum_i\sigma_i^2 .
 \end{split}
\]
Along any sequence at growing \(\beta\) with H bounded and \(S\to0\), I obtain
\[
 \boxed{\displaystyle
       G(B;Y)\to0\quad\Longleftrightarrow\quad G(X;Y)\to0
                     \quad\Longleftrightarrow\quad I(X;Y)\to0 .}    \tag{2}
\]
G is the mean squared posterior sign with two independent true alternatives for Y as in SEED4. The bits in B are read together, with **no** earlier exact probe values provided. The conclusion concerns vanishing and gives no explicit comparison constant. If Y is another such list with its own simultaneous bits C, with (1) also holding for that list with target X and the same type of budgets on both sides, \(G(B;C)\to0\) is equivalent to all of (2).

## Labels

**Conjectured** pending independent review. **Source-claims** for SEED66b–e and SEED67. An author-side reader checked the deterministic selection of two alternatives. This application uses only fixed moments and the abstract sequential implication of SEED67. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED66b-energy SEED66c-bins SEED66d-sign SEED66e-label-bins SEED67-product
do
    git show 3f166e265:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. Conditional estimates in the product of the ordinary marginals

Denote the ordinary one-probe laws by \(\mu_i\) and put \(\mu=\bigotimes_i\mu_i\). For each realized Y write \(f_Y^2\) for the density of the **joint** conditional law of X relative to \(\mu\), \(f_Y\ge0\). The density exists by the chain rule since (1) covers all earlier probes as well, and SEED66b supplies the positive conditional densities. We work up to null sets. No uniform bound on \(f_Y^2\) is needed.

Set \(v_i=\operatorname{Var}(U_i)\) and \(u_i=(U_i-EU_i)/\sqrt{v_i}\). By SEED66e §1, \(v_i\) and the variance of \(B_i\) stay bounded above and away from zero. The centered standardized bit has uniformly positive correlation with \(u_i\) and both have uniformly bounded fourth moments under \(\mu_i\). Thus these deterministic thresholds provide (1) of SEED67.

Fix i and denote by l the likelihood of \(X_i\) relative to \(\mu_i\) given \((Y,X_{-i})\), using (1) of this note. By SEED66b (4) we have
\[
  l=1+a u_i+e,\qquad
  a=(E[U_i\mid Y,X_{-i}]-EU_i)/\sqrt{v_i}=O_p(\tau_i),\qquad
  B_e=\left(\int e^2/(1+l)\,d\mu_i\right)^{1/2}=O_p(\sigma_i).
\]
Here \(O_p\) means bounded in each fixed outer moment with the stated scale, in the original joint law. For \(t=\sqrt l\), the following two estimates in the test variable \(X_i\) suffice,
\[
 \begin{split}
  \int(t-1)^2\,d\mu_i&\le 2a^2+2 B_e^2,\\
  \int(t-1-a u_i/2)^2\,d\mu_i
                  &\le C(B_e^2+a^4) .                   \tag{3}
 \end{split}
\]
Indeed \(t-1=(a u_i+e)/(1+t)\). Put \(v=a u_i,\ w=|e|/(1+t)\). Then
\[
 |t-1-v/2|\le w+\tfrac12 |v|\min(1,|v|+w)
                \le \tfrac32 w+\tfrac12 v^2 ,
\]
splitting at \(|v|=1\). Use the fourth moment of \(u_i\). This proves the sharper fourth-power error suggested by the PI directly, with no expansion through a zero of l.

In the notation of SEED67, define
\[
       d_i^*(Y)=\|(1-P_i)f_Y\|_2^2,\qquad
       e_i^*(Y)=\|(1-L_i)f_Y\|_2^2 .
\]
For fixed \(Y=y\) factor \(f_y=f_{y,-i}t\), where \(f_{y,-i}^2\) is the density of all coordinates except i under that same conditional law, relative to their product reference. The two projections hold these other coordinates fixed. Using 1 and \(1+a u_i/2\) as trial functions for t gives (3) averaged over \(X_{-i}\mid y\) with its **actual** law. Jensen and the fixed moment bounds imply
\[
   \|d_i^*(Y)\|_{L^2(P_Y)}\le C\tau_i^2,\qquad
                 E e_i^*(Y)\le C(\sigma_i^2+\tau_i^4).
\]
In particular
\[
 \begin{split}
 E\sum_i d_i^*&\le C H,\qquad E\max_i(d_i^*)^2\le C H\max_i\tau_i^2,\\
 E\sum_i e_i^*&\le C(S+H\max_i\tau_i^2).
 \end{split}                                                       \tag{4}
\]
The last two bounds go to zero since \(\max_i\tau_i\to0\) by the explicit scales. The likelihood factor \(f_{y,-i}^2\) is essential for these estimates.

### 2. Transfer between actual alternatives

For any two conditional laws \(p,q\) with a common dominating measure, write TV for half the integral of their absolute difference. The fixed-pair label square satisfies
\[
       {\rm TV}(p,q)^2\le
            \int \frac{(p-q)^2}{2(p+q)}\le{\rm TV}(p,q) .          \tag{5}
\]
Use Cauchy with total mass two, then \(|p-q|\le p+q\). Thus vanishing G is equivalent to vanishing mean TV for two independent alternatives. For any observations A,D this mean pair TV is between
\(\|P_{A,D}-P_A\otimes P_D\|_{\rm TV}\)
and twice that quantity, by averaging against the law of the other alternative and by the triangle inequality. In particular the vanishing property can be used with the two arguments interchanged.

Let \(G(B;Y)\to0\) and suppose \(G(X;Y)\ge\epsilon>0\) on a subsequence. By (5) pairs with X distance at least \(\epsilon/2\) have probability at least \(\epsilon/2\). By (4) choose a **fixed** large constant K such that for either of the two alternatives the event \(\sum_i d_i^*>K\) costs at most \(\epsilon/16\) in probability. The bit distances, both maximum coordinate costs and both sums of projection errors tend to zero in probability. There exists a deterministic sequence of thresholds tending to zero so that imposing all five upper bounds by these thresholds discards probability tending to zero, for instance by Markov at the square root of the summed first moments plus the inverse sequence index.

Therefore one may select two deterministic readings at each sufficiently late index with X distance at least \(\epsilon/2\), bit distance tending to zero and both sets of square-root bounds (2) of SEED67. Select inside the full-measure sets of all the conditional identities. Apply SEED67 with the same \(\mu\), the same standardized statistics and the same simultaneous threshold channel at those two alternatives. It forces the X distance to tend to zero, a contradiction. The reverse implication follows from TV contraction.

The argument also gives the information part of (2). Vanishing information implies vanishing G by SEED66e. In the other direction the fourth moment of the log likelihood under the true joint law is bounded for bounded H. Indeed the proof of SEED66d (3) before using \(H\le1\) gives \(C(H^2+S+H^4)\), with the last term coming from the fourth power of the drift bound. Use SEED66e §2 with that fourth moment. None of these arguments requires a limit law for Y.

For two lists, start from \(G(B;C)\to0\). Interchange the arguments using (5), then apply the one-list result to Y with target B. Its exterior condition follows from that with target X. This gives \(G(Y;B)\to0\), hence \(G(B;Y)\to0\). The result for X with target Y finishes the proof. Contraction of TV dependence gives the converse. This conclusion does not require computing conditional laws given atypical simultaneous bit strings.

### 3. Scale and two controls

At \(R_i\asymp M^{1/4},T\asymp M^3\), \(N\asymp M^{55/2}\) is allowed by the estimates if the supports fit. Indeed \(H\asymp1\) and \(S\asymp M^{-1/2}\). This illustrates the difference between assuming small total information and testing for it under a bounded budget. The sufficient placement requires a large torus and makes no prediction of the issued side.

To check the statistical regime, let Y be a fair sign and conditional on Y take n independent real normals with variance \(1+aY,\ a=n^{-1/2}\), at large n. Write U for the square of one observation. The true marginal is the equal mixture, with \(EU=1,\ v=2+3a^2\). The conditional likelihood against that marginal is
\[
  1+Y\tanh\left(-\tfrac14\log\frac{1+a}{1-a}
                                  +\frac{aU}{2(1-a^2)}\right).
\]
It differs from \(1+aY(U-1)/v\) in second norm by \(O(a^2)\), by \(|\tanh x-x|\le C x^2\) and the uniform fixed moments. The same holds conditional on all other observations together with Y. Thus the probabilistic input of §1 has \(\tau_i=a,\ \sigma_i=a^2\), bounded H and vanishing S. The success probability \(\Pr(U\ge1\mid Y)\) has expansion \(q_0+\phi(1)aY+O(a^2)\), with \(\phi\) standard normal density and \(q_0\) the baseline probability. The statistic \(n^{-1/2}\sum_i(B_i-E B_i)\) has bounded second moment and covariance with Y tending to \(\phi(1)>0\). By Cauchy the squared prediction of Y given the bits stays bounded below, and the pair label square is half that value because the alternatives differ half the time. Every individual bit has vanishing dependence. Bounded H alone thus allows a nonvanishing signal in this statistical control.

To check why a small projection error is needed, let the reference for each of n coordinates be uniform on \([0,2]\), with score \(u(x)=\sqrt3(x-1)\) and threshold \(1_{\{x\ge1\}}\). Take the two product densities
\[
             \prod_{i=1}^n(1\pm n^{-1/2} w(x_i)),\qquad
                 w(x)=(x-1)^2-1/3 .
\]
They have identical bit laws since w is centered on each half interval. Yet the normalized sum \(n^{-1/2}\sum_i w(x_i)\) has a fixed nonzero difference in means and bounded second moments. Its Cauchy bound under the mixture gives a positive fixed-pair label square. For each density the square root is a product of normalized factors \(1\pm w/(2\sqrt n)+O(n^{-1})\). Each coordinate cost is \(O(n^{-1})\), but w is orthogonal to both 1 and u. The summed projection error in SEED67 (2) tends to \(E w^2/4>0\). The two controls are probability models only.

## Not done / not checked

**GAP:** The implication is qualitative. The simultaneous bit law can be exponentially large and the argument leaves its actual dependence on the target open. Changing from earlier probes to all other probes in (1) is a real restriction. Overlap, the full Wilson interface, corners and the two trace tails remain unpaid. The estimate applies to the stated families in the cutoff limit first, at each fixed issued outer index with the hypotheses in force. No interchange with the later physical returns or continuum gap statement follows.

## Resume here

Seek a quantitative version where conditional moments grow in the wider-spacing regime, or an upper test on the full correlated bit vector under its actual Wilson law. A collection of marginal one-bit bounds does not by itself address that test.
