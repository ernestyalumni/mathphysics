# YM-SEED71qvp. The signed outward pairing and its surviving square

## Result

Use the true radial layer \(X=X_r\) of SEED71qvc and put
\[
 g=m_{r-1},\qquad m=m_r,\qquad n=m_{r+1},\qquad
 u_j=E m_j^2,\qquad D=\Delta_r+\Delta_{r+1}.
\]
Take a SEED71qvk projection with deficit \(\alpha=\alpha_r\), with fixed transport paths as below. Let P denote its charged part. This has the same action on g, m and n as the whole projection. Let H be the full raw complement of the tested radius-r longitudinal layers. Enlarge the charged comparison space by allowing multiplication by arbitrary bounded H functions and closing the span. Write \(\Pi\) for this projection,
\[
 \delta=E[(1-\Pi1)^2\mid H],\qquad z=m-Pm,\qquad B_r=E[z n].
\]
Then \(\delta\ge\alpha\) almost surely and
\[
 \boxed{\begin{split}
 4B_r={}&4\alpha u_{r+1}-(1-\alpha)D\\
   &+E[(\delta-\alpha)(g+n)^2]
         +\|(\Pi-P)(g+n)\|_2^2+\|P(g-n)\|_2^2 .
 \end{split}}                                                       \tag{1}
\]
The second line is nonnegative. Even after removing the exact conditional deficit term \(E[\delta gn]\), the remaining pairing is a positive squared fitting error up to at most \((1-\alpha)D/4\). This gives a limit on a strategy based solely on cancellation of opposite predictions. It uses the **actual** preceding and following posteriors.

For a retained reading W of SEED71qvo containing all the tested inputs, the pairing of the **second** residual \(E[m\mid W]-Pm\) with n differs from \(B_r\) by at most
\[
             R_W+\sqrt{R_W\Delta_{r+1}},\qquad
             R_W=\|m-E[m\mid W]\|_2^2 .                             \tag{2}
\]
Its mask mean cost is \(O(1/s)\) for \(k=O(\sqrt{N/\log s})\) at a radius minimizing D. In particular this comparison retains the main positive term \(\alpha u_{r+1}\) in the lower bound up to \(O(1/s)\).

## Labels

**Conjectured** pending independent review. **Source-claims** for the original radial, raw-bank and transport comparisons. The PI proposed the outward pairing and a transport-dependent choice of the bank. A proof reader supplied the polarization with the conditional deficit split. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED71qvc-radial-response SEED71qvi-fresh-runs SEED71qvj-layer-polynomials SEED71qvk-inward-contraction SEED71qvo-twelve-cube-erasure
do
    git show 4b1bbed18:"$N/YM-$f.md" | grep -n '^#'
done
~~~

### 1. The two projections

Use real \(L^2\) of the **whole** ordinary Wilson field. Fix r in \([s/4,s/2]\) with both neighbors in the same range, and fix a deterministic subset of active j steps. The tested coordinates consist of all radius-r longitudinal links on these steps. All other readings of \(X_r\), including the boundary chart without its sign, form A. Each of A, g and n is H-measurable. Indeed the chart and P pins of SEED71qvc do not use the tested links and the two raw neighboring layers are disjoint from them. Below P denotes a projection, distinct from the pins.

Use the center sign group of the selected steps and its product character \(\chi\). The action multiplies the step's j links by \(-1\), preserving the Wilson measure. It can also be implemented on these observations by a site gauge with remote return. It fixes A. It has character \(\chi\) on S and hence on g, m and n. Use the SEED71qvk §1 space with a deterministic available raw list C in the tested layers, transport readings Y with the prescribed fresh links outside C, and a common bank at each step. Require the transports to transform by fixed center signs, as for deterministic paths. Write \(d y\) for normalized product Haar on their ambient group and \(\sigma y\) for the resulting action. The full comparison space is invariant, so its orthogonal projection commutes with the signed group average. Define P to be the orthogonal projection onto its \(\chi\)-part. Then \(P g=P m\) since \(m=E[g\mid X]\), and the action on all three charged functions agrees with the original projection.

Take the closed span of
\[
                a(H)G(A,C,Y),\qquad a\text{ bounded},\quad
                              G\in\operatorname{ran} P .
\]
Its projection \(\Pi\) satisfies \(P\le\Pi\). Both this span and its orthogonal complement are invariant under bounded H multipliers, so \(\Pi\) commutes with them. In particular for bounded H functions p and q,
\[
 \langle(\mathrm{Id}-\Pi)p,(\mathrm{Id}-\Pi)q\rangle
           =E[\delta p q],\qquad
                 \|\Pi p\|^2=E[(1-\delta)p^2].                     \tag{3}
\]
One also has \(0\le\delta\le1\) by testing the norm inequality on H events.

### 2. Conditional deficit

First take a bank depending only on A as in SEED71qvk. Put \(\tau=\tau_r\) for its comparison tail and \(F=F_r\) for its transport sum. At H the true distribution of C is the product over tested steps of their conditional marginals by SEED71qvj §1. Write L for the conditional density of Y at \(H,C\) against \(dy\). By SEED71qvk (4),
\(\int L^{-1}dy\le e^{2F}\).
For a finite sum f of the generators of §1 with the G's taken from the bounded defining tests after charge averaging, put \(\bar f=\int f(H,C,y)dy\). The averaging here holds H and C fixed. For each G the identity
\[
       G(A,\sigma C,\sigma y)=\chi(\sigma)G(A,C,y)
\]
gives raw oddness of its Haar average by invariance of \(dy\). Choose the defining versions by finite group averaging. The H-dependent multipliers are held fixed in this raw symmetry argument. The common raw bank is unchanged by integration over y. Thus \(\bar f\) belongs at H to the odd comparison class of SEED71qvj §3. Its distance from the constant satisfies
\[
 E[(1-f)^2\mid H]
    \ge e^{-2F} E[(1-\bar f)^2\mid H]
    \ge e^{-2F}(1-\tau)=\alpha.                                    \tag{4}
\]
The first step uses weighted Cauchy at \(H,C\), the second the conditional squared projection estimate. The conditional measures need not be center invariant. Bounded H multipliers and the charged defining tests suffice by successive \(L^2\) approximation. To pass the lower bound to \(\Pi1\) integrate against each H event and use \(L^2\) convergence. This proves \(\delta\ge\alpha\).

An extension allows the common bank to depend on \(A,y\), with the same bounds and C, provided the bank agrees on each orbit \(\{\sigma y\}\). In this case take
\[
 a=(1+6\beta)^{-1},\qquad f_0(v)=(1+v)(1-v)^{-3}-1,\qquad
 \alpha=(1-\tau)\prod_i[1-f_0(e^{-a l_i})]
\]
with positive factors. By SEED71qvi (2) the product here is a uniform lower bound on L. For each y replace f by its finite average over \(\sigma y\) with C fixed, including all group elements with multiplicity. This average is odd in C by the same character identity and stays in a single prescribed raw bank at this y. Lower bound L first, use Haar invariance and Jensen to pass to the finite average, then apply the conditional projection estimate for each y. This proves (4) with the new \(\alpha\). No union of the banks across y is used.

### 3. The exact signed term

The exterior filtration of SEED71qvc gives
\[
    E[g\mid X]=m,\qquad E[(g-m)n]=0,\qquad
    E[gn]=u_{r+1},\qquad \|g-n\|^2=D .
\]
For the second identity n is measurable in the full exterior starting at r, onto which m projects g. Consequently
\[
 \begin{split}
 B_r&=\langle(\mathrm{Id}-P)g,(\mathrm{Id}-P)n\rangle\\
    &=E[\delta gn]+\tfrac14\|(\Pi-P)(g+n)\|^2
                      -\tfrac14\|(\Pi-P)(g-n)\|^2 .                 \tag{5}
 \end{split}
\]
Here (3) is used before polarization. The last norm squared is \(E[(1-\delta)(g-n)^2]-\|P(g-n)\|^2\le(1-\alpha)D\). Separating \(\alpha E[gn]\) from the first term in (5) and expanding \(4gn=(g+n)^2-(g-n)^2\) gives (1).

### 4. The retained-data pairing

Fix a deterministic choice of erasures and readings W with
\(\operatorname{ran}P\subset L^2(W)\subset L^2(X)\). Set
\[
        z_1=m-E[m\mid W],\qquad z_2=E[m\mid W]-Pm .
\]
Then \(z=z_1+z_2\) orthogonally and \(E[z_1 n]=R_W+E[z_1(n-m)]\), giving (2). In particular
\[
 E[z_2 n]\ \ge\ \alpha u_{r+1}-(1-\alpha)D/4
                        -R_W-\sqrt{R_W\Delta_{r+1}}.                \tag{6}
\]
The second line of (1) divided by four can be added to the right side. Choose the deterministic radius minimizing D in the stated range. Then \(D=O(1/s)\) by summing the martingale budget. For the SEED71qvo grid avoiding the available raw bank, with all transports supplied and \(k=O(\sqrt{N/\log s})\), average (6) over the mask. The total subtracted terms are \(O(1/s)\), by SEED71qvo (1) and Jensen. That proof uses only \(\Delta\le C/s\). For \(s\alpha\to\infty\) and \(k\le c\sqrt{N/\log s}\log(s\alpha)\) as in that note, the cost is \(o(\alpha)\).

The test proposed for the outward pairing would require a genuine upper estimate. For example, for \(0<\epsilon\le1\) put
\[
       L_r=\big(E[z_2 n]-(1-\epsilon)\|z_2\|^2\big)_+ .
\]
The true identity \(E[z_2m]=\|z_2\|^2\) gives
\[
       \|z_2\|^2\le \Delta_{r+1}/\epsilon^2+2L_r/\epsilon .
\]
Indeed \(\epsilon\|z_2\|^2\le L_r+\sqrt{\Delta_{r+1}}\|z_2\|\), followed by Young's inequality.

For any deterministic list of radii (with separate admissible choices of P and W at each), the SEED71qvk deficit gives
\[
 E m_f^2 \sum_r\alpha_r
 \le 1+\epsilon^{-2}+\sum_r(R_{W,r}+2 L_r/\epsilon).                \tag{7}
\]
In fact \(\alpha_r u_{r-1}\le\Delta_r+R_{W,r}+\|z_{2,r}\|^2\) by projecting g, and each of the two sums of increments is at most one. Thus a fixed fractional deficit up to a summable error would suffice if the total comparison deficit diverges and the sparse losses are small relative to it. In the other direction
\[
          L_r\ \ge\ \epsilon\|z_2\|^2/2
                              -\Delta_{r+1}/(2\epsilon)
\]
by the same Young bound. For example, a nonvanishing terminal prediction together with \(R_W=o(\alpha)\) and \(D=o(\alpha)\) forces \(L_r\) at least of order \(\alpha\) for fixed \(\epsilon\).

## Not done / not checked

**GAP:** Formula (1) is an exact decomposition and yields a lower bound. Neither a small signed upper for (6) nor the needed estimate of the positive part in (7) follows. No decay of the physical terminal sign is claimed.

## Resume here

The operator \(\Pi-P\) measures the cost of removing hidden coefficients from the conditional fit. Any use of its quadratic form must retain the actual input \(g+n\). The universal conditional deficit and the cost of replacing its fitted coefficients are separate positive terms.
