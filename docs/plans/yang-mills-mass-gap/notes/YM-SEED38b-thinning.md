# YM-SEED38b. What the counts predict before and after the first cycles

## Result

The retained sign prediction of SEED38 admits an exact integral of conditional differences of Poisson intensities. The integrand uses the original two-copy candidate experiment, with a prescribed fraction of each crossing factor still present at the time of the observation. Its normalized integral in (5) measures the prediction gain beyond the original labels.

For a face with one endpoint still free under the site gauges, all eight counts together have a sign prediction price at most \(252/\beta\) on average, uniformly at the physical separation. A cancellation between the two halves of a face is important for this bound. A fixed positive fraction of the boundary faces can be ordered with such an endpoint. The gain per face goes to zero at growing coupling. The sum over the whole boundary and the gain after the preliminary reveals are still open.

## Labels

**Conjectured** pending independent review. **Source-claims** for the binary geometry and normalization of SEED12, the one-face bound of SEED29 and the exact crossing construction of SEED38. The PI supplied the jump criterion, and a same-family reader suggested the weighted triangle estimate in (7). Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED12-infrared SEED29-parallel SEED38-marks
do
    git show 18a92742b:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. The underlying experiment

Fix a cut pair \(1\le k\le H=\lfloor s/4\rfloor\) in SEED38. Use \(X_k=\partial_k\) and \(Y_k=\partial_{s-k}\) in the original ordinary Wilson law at \(\beta\ge1\). Draw two independent fields and a fair selector J. Initially observe the label triple
\((A_k(X_{k,J}),C_k(Y_{k,+}),C_k(Y_{k,-}))\).
Use exactly the SEED12 §5 rounded labels where prescribed, or any fixed individual readings, including constant ones. The free-end calculation below needs the applicable labels to be invariant under the indicated site gauge. The squared posterior sign prediction at this stage is \(a_k\). The observation lists to add are the selected inner count list and both outer count lists. The full value is \(h_k\), using uncapped counts as in SEED38 (4).

For each observed face f split the product around the cut into \(a,b^{-1}\), with \(a,b\in S^3\), and set
\[
    c_f=1-a\cdot b,\qquad
    \lambda_{f,j,\sigma}=\tfrac\beta2(1+\sigma a_j)(1+\sigma b_j),
          \quad j=1,\ldots,4,\quad \sigma=\pm1 .
\]
Conditional on the fields and selector, realize the counts as independent rate-\(\lambda\) Poisson processes run for time one. The selected list uses the selected field. Conditional on terminal counts, the arrival times are ordered independent uniforms in each coordinate, with no further information about the selector or field. One may observe any sublist first, then run the rest from zero to one. For example use §4 first and the remaining faces simultaneously afterward. We use time t for this observation procedure only.

### 2. Signed rate of prediction

At the start of a stage keep the labels and all previous data. Let \(\mathscr D_t\) be the history, including the current observations through t. Write
\[
 \pi=P(J=+\mid\mathscr D_t),\quad b_t=2\pi-1,\quad
 \lambda_i^\pm=E[\lambda_i\mid\mathscr D_t,J=\pm],\quad
 \bar\lambda_i=\pi\lambda_i^++(1-\pi)\lambda_i^- .
\]
Here i runs over active count coordinates. Use the history immediately before an arrival when computing its prediction. Let \(g(t)=E b_t^2\). At a deterministic sign or a zero denominator set the corresponding contribution to zero. Then
\[
  g'(t)=
     E\sum_i\frac{4\pi^2(1-\pi)^2(\lambda_i^+-\lambda_i^-)^2}
                            {\bar\lambda_i}.                      \tag{1}
\]
Indeed the conditional arrival density is \(\bar\lambda_i\), and an arrival changes the sign mean by \(2\pi(1-\pi)(\lambda_i^+-\lambda_i^-)/\bar\lambda_i\). The conditional sign expectation is a martingale, so its square increments in expectation by the expected squared jump plus a term of smaller order in the time increment. More explicitly, at a fixed cutoff the total rate is bounded deterministically. In time h the probability of two or more arrivals is \(O(h^2)\). The no-arrival change is \(O(h)\), and the likelihood for exactly one arrival of type i lies between \(h\lambda_i\) and \(e^{-h\lambda_{\max}}h\lambda_i\) at fixed latent state for a deterministic total bound \(\lambda_{\max}\). This gives the derivative in integrated form with uniform \(O(h^2)\) remainder per step. In particular g is absolutely continuous.

The conditional laws for (1) are explicit. For fixed J, multiply each observed crossing factor by the count likelihood at exposure \(t_f\), using \(t_f=1\) for earlier lists and zero for later lists. Apart from constants independent of the field, at positive exposure the new factor is
\[
 \exp[\beta(1-t_f)a\cdot b]\,
         \prod_{j,\sigma}(1+\sigma a_j)^{n_{j,\sigma}}
                           (1+\sigma b_j)^{n_{j,\sigma}} .         \tag{2}
\]
For sign probabilities use the full likelihood, including any factors needed for normalization. All nonobserved faces keep the original action. Formula (2) follows from \(\sum_{j,\sigma}\lambda_{f,j,\sigma}=\beta(4+a\cdot b)\). In particular dropping the no-arrival likelihood before time one would change the test.

There is a denominator-free upper price for (1). Define
\[
       D_t=\sum_i(\sqrt{\lambda_i^+}-\sqrt{\lambda_i^-})^2 .
\]
Cauchy gives \((\sqrt u+\sqrt v)^2\le(\pi u+(1-\pi)v)/[\pi(1-\pi)]\). Consequently
\[
            0\le g'(t)\le E[(1-b_t^2) D_t].                       \tag{3}
\]
The exact normalized comparison has a second form. Let \(F(t)=E\sqrt{1-b_t^2}\), the affinity of the two complete observation laws given the two signs. Then
\[
              -F'(t)=\tfrac12 E[\sqrt{1-b_t^2}\,D_t].              \tag{4}
\]
To verify it, at each history take the square root of the product of the two predictive likelihoods for the next h units. The no-arrival affinity is \(1-h\sum_i(\lambda_i^++\lambda_i^-)/2+O(h^2)\), and the single arrivals add \(h\sum_i\sqrt{\lambda_i^+\lambda_i^-}+O(h^2)\). Multiple arrivals cost \(O(h^2)\) by Cauchy. Integrate against the geometric mean of the two history laws, with density \(\sqrt{1-b_t^2}\) against their fair mixture.

Let \(F_0\) be the label affinity and concatenate the stages with their own t intervals. For \(F_0>0\) write
\[
 \begin{split}
  L_k&=\frac12\sum_{\rm stages}\int_0^1
                \frac{E[\sqrt{1-b_t^2}\,D_t]}{F(t)}\,dt,\\
        1-F_0 e^{-L_k}&\le h_k\le 1-F_0^2 e^{-2L_k}.              \tag{5}
 \end{split}
\]
Indeed (4) gives terminal affinity \(F_0e^{-L_k}\), positive by bounded rates. Use \(1-g\le F\le\sqrt{1-g}\). For \(F_0=0\) the labels already determine the sign. With constant labels \(F_0=1\), \(L_k\le-\log(1-\epsilon)\) suffices for \(h_k\le2\epsilon-\epsilon^2\). With general labels replace that inequality by \(F_0e^{-L_k}\ge1-\epsilon\). This is a predictive criterion at the actual cut, without a product assumption on the observed counts.

### 3. A whole face with a free endpoint

Take a stage observing the eight complete counts of just one face f after any previous reveals of whole faces. Its two partial products a and b follow the same oriented endpoints. Call one endpoint free when the relevant label observations are invariant under its site gauge and no earlier observed partial path in that field has this vertex as endpoint. Require this for either sign assignment of the relevant copy. An interior point of an earlier path causes no restriction, since the gauge actions there cancel. The criterion refers to the observation history before this stage.

Given any such history and sign, the current pair \(a,b\) is invariant in law under common left or right multiplication by Haar at that endpoint. This follows by a change of variables in the actual conditional field. In particular
\[
         u=(a+b)/|a+b|
\]
is marginally Haar. The event \(a+b=0\) has probability zero in the unconditioned Wilson law by absolute continuity, hence also for almost all histories and realized signs. The reference count law R, obtained by replacing both a and b by this same u and then integrating Haar u, is common to the two signs. This step uses only the symmetry of the history before seeing the new face.

For \(c=c_f\) write \(a=r u+d,\ b=r u-d\), where \(r^2=1-c/2,\ d\perp u,\ |d|^2=c/2\). Let \(\lambda^0\) denote the eight rates at \(a=b=u\). We have
\[
           \sum_{j,\sigma}(\sqrt{\lambda_{f,j,\sigma}}
                               -\sqrt{\lambda^0_{j,\sigma}})^2
                          \le9\beta c^2 .                          \tag{6}
\]
In fact for \(s_0=1+\sigma r u_j\) the relevant unscaled square root is \(\sqrt{s_0^2-d_j^2}\). The difference from \(s_0\) is bounded by \(d_j^2/s_0\) when \(s_0>0\), with zero difference at zero. Orthogonality gives
\(d_j^2\le(c/2)(1-u_j^2)\le c s_0\).
The remaining displacement to \(1+\sigma u_j\) is at most \(1-r\le c/2\). Squaring and summing proves (6), also when the reference coordinate rate vanishes. Estimating the two partial products individually by their distances to u would generally lose one power of c.

Let \(P_+,P_-\) be the two conditional laws of this count vector given the prior data and sign. Write \(H^2(P,Q)=\int(\sqrt{dP}-\sqrt{dQ})^2\). Two product Poisson laws of rates \(\lambda,\lambda^0\) have affinity
\(\exp[-\frac12\sum(\sqrt{\lambda}-\sqrt{\lambda^0})^2]\)
by summing the scalar series and multiplying. Mix the two laws over the same hidden field and use Hellinger contraction. Then
\[
        H^2(P_\pm,R)\le9\beta E[c_f^2\mid\text{prior data},J=\pm].
\]
With sign prior \(\pi\) at this stage, the added conditional squared prediction from SEED38 (9) is bounded by \(4\pi(1-\pi)H^2(P_+,P_-)\) using the Cauchy inequality in (3). By the triangle inequality through R and \(\pi(1-\pi)(a+b)^2\le\pi a^2+(1-\pi)b^2\) for the two distances to R, it is at most
\[
    4\{\pi H^2(P_+,R)+(1-\pi)H^2(P_-,R)\}
            \le36\beta E[c_f^2\mid\text{prior data}].              \tag{7}
\]
The face here is in the actual candidate or selected copy as appropriate. A deterministic prior costs zero.

### 4. How many faces can be charged this way?

Take a deterministic exposure order. In (7), average over the true prior data and sign. At either sign the named raw copy originally has the Wilson law. SEED29 §4 gives \(E e^{\beta c_f/2}\le2^{3/2}\). Thus \(E c_f^2\le16e^{-2}2^{3/2}/\beta^2<7/\beta^2\) by maximizing \(x^2 e^{-x/2}\) on the positive half-line. No conditional face moment at a prescribed history has been assumed. Every eligible face stage therefore contributes at most \(252/\beta\) to the **integral** in (1).

Here is one order. For a cut between \(\partial_i,\partial_{i+1}\), put \(m=s+2i\). On the positive time facet of \(D_i\) take the plaquette in directions time and j from x, where x and \(x+e_j\) lie on that facet and j is spatial. Just the positive j link from \(x+e_0\) is outside. The two endpoints of the partial paths are \(x+e_0,x+e_0+e_j\), giving the entire spatial \(m\times m\times m\) nearest-neighbor grid on the next plane. Reveal a rooted spanning tree there in parent-before-child order. Each such face introduces a new endpoint. Site gauges at these endpoints are independent changes of variables before the face is read. Previously exposed paths may traverse such a vertex internally.

Use this order first on the selected inner cut \(i=k-1\) and on each outer candidate cut \(i=s-k\). These planes are distinct even in the matched field. With constant or gauge-invariant labels the number of eligible stages in this construction is
\[
     n_0=(s+2(k-1))^3-1+2\{(s+2(s-k))^3-1\}.                    \tag{8}
\]
This includes the rounded norms of transported fluxes of SEED12 §5, since all components at the base transform by a common conjugation. Raw early lists or componentwise bins generally break the endpoint invariance. Use their actual stabilizer if available, otherwise (7) gives no such price with those data fixed.

For the first \(p\le n_0\) eligible faces in this order, the total gain is at most \(\min(1,252 p/\beta)\). In particular \(o(\beta)\) such reveals cost \(o(1)\) at either physical cut. For (8) the upper price has order \(s^3/\beta\) before the trivial cap. There is no implication that the entire tree contribution vanishes on a logarithmically running family. In addition, after a cycle closes, a fresh independent endpoint need no longer exist.

### 5. A square-root activity bound for the missing exposure

For one simultaneous stage let \(N_i(t)\) be its counts. With its initial data fixed as a recording scheme put
\[
        R=E\sum_i\lambda_i,\qquad
        S_t=\sum_i\big(N_i(t)/t-\lambda_i\big),\qquad t>0 .
\]
Conditional on the original latent fields, selector and previous-stage data, this score has mean zero and second moment \(\sum_i\lambda_i/t\). It is a complete-data score used for estimation. It need not be an observable. Differentiating in t at a fixed current count vector gives the exact second representation
\[
                   g'(t)=E[S_t(2J b_t-b_t^2)].                    \tag{9}
\]
For example write \(g(t)=E[2J b_t-b_t^2]\), using the posterior as a function of the counts and the data before the stage. The explicit derivative of the payoff in \(b_t\) integrates to zero conditional on these observations. The remaining derivative of the Poisson weight is \(S_t\). Equivalently differentiate the quotient of squared signed mass by unsigned mass in each count cell. Its derivative is bounded in integral by three times the absolute complete score. Bounded rates give a summable Poisson bound for the differentiated series on each compact positive t interval, also after integrating any initial data. No derivative through a cap or stopped arrival is used.

Since \(E[J\mid\mathscr D_t]=b_t\), the payoff in (9) has variance
\(4g(t)-3E b_t^4-g(t)^2\le4g(t)(1-g(t))\).
It follows that
\[
 \begin{split}
  0\le g'(t)&\le 2\sqrt{R/t}\sqrt{g(t)(1-g(t))},\\
  0\le \arcsin\sqrt{g(1)}-\arcsin\sqrt{g(t)}
                      &\le 2\sqrt R(1-\sqrt t).                   \tag{10}
 \end{split}
\]
Integrate where \(0<g<1\) and extend by continuity and monotonicity at zero or one. A version centered at the **already achieved** prediction is also available. Subtract \(2J b_{\rm init}-b_{\rm init}^2\) inside (9), where \(b_{\rm init}\) is the posterior before this stage. The conditional second moment of \(2J-b_t-b_{\rm init}\) given the current history is \(4(1-b_t^2)+(b_t-b_{\rm init})^2\le16/3\). By the martingale identity \(E(b_t-b_{\rm init})^2=g(t)-g(0)\),
\[
  \sqrt{g(1)-g(0)}-\sqrt{g(t)-g(0)}
                   \le(4/\sqrt3)\sqrt R(1-\sqrt t).               \tag{11}
\]
In particular the normalization in (1) does not cost a reciprocal lower bound on any rate. Equations (10)–(11) control a terminal interval through the prediction and the square root of the activity.

### 6. A finite retained test

For all three lists exposed simultaneously at the same t let \(g_q(t)\) use the overflow symbols of SEED38 at threshold q and all the initial labels. This experiment has a finite alphabet when the initial labels are finite. Continuous labels, if used, remain part of the data. Set \(n_f=n_k^-+2n_k^+\) in the notation there. Equation (5) of that note at exposure t gives
\[
      0\le g(t)-g_q(t)\le p_q(t)
        =\min\{1,n_f\exp(5\beta t(e-1)-q)\}.
\]
Use \(R\le5\beta n_f\). The uncapped terminal experiment has value \(h_k\). Thus a sufficient first-mask condition for this cut is
\[
 \boxed{\displaystyle
 \arcsin\sqrt{\min\{1,g_q(t)+p_q(t)\}}
        +2\sqrt{5\beta n_f}\,(1-\sqrt t)
        \le\arcsin\sqrt{2\epsilon-\epsilon^2},
             \qquad\epsilon=1/150000 .}                           \tag{12}
\]
Indeed (10) and SEED38 (7) before capping imply \(G(Q;D)\le g_0^{\rm skin}\le h_k=g(1)\), where \(g_0^{\rm skin}\) denotes the innermost versus outermost raw value from that note. Use SEED4 (2)–(3). In a staged version with (8) first, one can instead use (7) for the initial stages and (11) for an incomplete subsequent stage. These alternatives charge the initial labels once.

For fixed physical side \(s=\lceil L_{\rm phys}/a_{\rm mesh}\rceil\), (10) pays \(o(1)\) in prediction angle whenever \(1-t=o((\beta s^3)^{-1/2})\). Counting all possible missed arrivals alone would require \(1-t=o((\beta s^3)^{-1})\) for its corresponding guarantee. Neither comparison controls a fixed fractional thinning in general.

## Not done / not checked

**GAP:** A physical upper bound on the integrated branch contrast in (1) or (5) for the remaining stages, or on the actual retained term in (12), is still needed. The individual face price in (7) applies to the stated free endpoints only. These estimates do not give suppression through the entire collar. The cutoff comes first at the fixed issued outer index and then the same outer returns. No conclusion on the other masks or the continuum gap.

## Resume here

For an already exposed count list, individual frame averages can fail because both endpoints are observed. Test a simultaneous gauge change of a connected component of the earlier endpoint graph. The earlier likelihood depends on the individual displayed coordinate counts, so any remaining symmetry must be checked against those factors, including zero counts and the no-arrival term.
