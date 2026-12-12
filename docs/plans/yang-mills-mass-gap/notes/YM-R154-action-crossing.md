# YM-R154 | One active dyadic scale for the Wilson action response

## Result

A finite signed integral of ordinary Wilson action differences tracks the physical size of the first seed up to fixed factors. At each bare parameter **at most one** scale contributes. Neither monotonicity in the coupling nor the existence of an infinite-volume seed is needed for the identity.

On a specified ordered return, a frequent upper bound of \(\log M+O(1)\) on this integral is equivalent to the frequent six-percent Wilson test at some fixed positive integer physical length. Under the hypotheses of YM-R153 the matching **lower** bound \(\log M-O(1)\) holds eventually. Positive logarithmic running then forces a quantitative action response over a positive fraction of dyadic levels. **The upper bound is open.**

## Labels

**conjectured** for the new paper argument. **kernel-checked** only for the cited finite growth inequality in its own record. **source-claims** for the November assumptions. No numerical data, kernel replay or proof of the physical seed here.

## Evidence

### 1. A scalar identity on finite Wilson boxes

Use product probability Haar on the fixed compact matrix group and the unshifted partition integral of \(e^{-tS}\), where \(S\) is the sum of the prices \(1-\operatorname{Re}\operatorname{tr}\rho(U_p)/\dim\rho\) over the six face orientations per site. The bare parameter is \(t\ge0\). Write \(K_b(t)=2\log Z_t(b,2b,2b,2b)-\log Z_t(2b,2b,2b,2b)\). Let \(p_C,p_S\) denote the expected **mean price per face**, averaged over all orientations and sites on the cube and strip respectively. At finite volume the action is bounded, the integrals are positive and differentiation under the integral gives
\[
 D_b(t)=K_b'(t)=\mathbb E_C S-2\mathbb E_S S
                 =96 b^4(p_C-p_S).                                   \tag{1}
\]
There are \(6(2b)^4\) faces on the cube and half as many on the strip. For the two-dimensional representation of SU(2), the identity agrees with the combined comparison of YM-R83d. The direct differentiation above works for the stated matrix group without a twist. The sign in (1) matters. No sign for \(D_b\) is assumed. \(K_b(0)=0\).

We use YM-R134L/Realization, wilson_growth_wide, with \(c=1699/100\). For integers \(n\ge b\ge512\) and \(K_b(t)\le1/17\),
\[
           cK_n(t)\le(cK_b(t))^{n/b}.                                 \tag{2}
\]
Costs are nonnegative since the square of the sum of the nonnegative eigenvalues of the short-period transfer power dominates their sum of squares. The trace representation and collision inequality apply on the required positive sides. All boxes in (2) use the same coupling. Define
\[
 d_- = e^{-2}/c,\qquad d_+=e^{-1}/c,\qquad
 \ell(x)=\log(1/(cx)),\qquad
 F(x)=\begin{cases}
 0&x\le d_-,\\
 \log 2-\log\ell(x)&d_-<x<d_+,\\
 \log 2&x\ge d_+ .
 \end{cases}
\]
Both endpoints are below \(1/17\). For \(j\ge9\) put \(b_j=2^j\). If \(K_{b_j}\le d_+\), then \(K_{b_i}\le d_-\) for every \(i>j\) by (2). Thus the values \(F(K_{b_j})\) form a string of full values, at most one intermediate value, and zeros. Either string can be empty, and the full string could continue forever.

For \(J\ge9\) define the **finite** response
\[
 G_J(t)=
 \begin{cases}
 D_{b_j}(t)/[K_{b_j}(t)\ell(K_{b_j}(t))]&
       \text{if }9\le j\le J,\quad d_-<K_{b_j}(t)<d_+,\\
 0&\text{if no such }j.
 \end{cases}
\]
Only one index can satisfy the first line. The clipped function \(F\) is Lipschitz, and on the open interval \(F'(x)=1/[x\ell(x)]\). On compact parameter intervals each \(K_b\) is real analytic by the bounded action and strictly positive partition. Neither positive threshold is identically attained since \(K_b(0)=0\). The threshold sets there are finite. Each clipped composition is absolutely continuous on every compact time interval. Integrating the derivative of the finite sum therefore gives exactly
\[
 I_J(\beta):=\int_0^\beta G_J(t)\,dt
      =\sum_{j=9}^J F(K_{b_j}(\beta)).                                 \tag{3}
\]
This uses signed excursions, including recrossings. An independent check is to cut the integration path at every visit to either endpoint and telescope the changes of \(-\log\ell\) on the intervening active intervals. This works in both directions of travel.

### 2. A physical length criterion, with the cutoff order unchanged

Let \(M=M_N\to\infty\) and \(\beta=\beta(N,p)\ge0\) be the mesh denominator and native bare parameter. Use \(J=J(M)=\max(9,\lceil2\log_2 M\rceil)\). The upper end is deliberately much larger than any fixed multiple of \(M\). Work on any specified return with frequency meaning arbitrarily large returned periods, each with arbitrarily large mesh hits. The following are equivalent, with the constants chosen **outside** that frequency.

1. For some finite \(C\), frequently \(I_{J(M)}(\beta)\le\log M+C\).
2. For some finite \(B>0\), frequently there exists an integer \(512\le b\le BM\) with \(K_b(\beta)\le1/17\).
3. For some positive integer \(L\), frequently \(K_{LM}(\beta)\le\log(53/50)\).

To see \(1\Rightarrow3\), if all levels through \(J\) have \(K_{b_j}\ge d_+\), then \(I_J=(J-8)\log 2\ge 2\log M-8\log 2\), impossible on the hits once \(M\) is large. For the first \(j\) with \(K_{b_j}<d_+\), the \(j-9\) preceding levels each contribute \(\log 2\). Hence
\[
                  b_j\le512e^{I_J}\le512e^C M .
\]
Choose a fixed integer \(L\ge\max(1,512e^C)\). By (2), \(K_{LM}\le d_+\), which is below \(\log(53/50)\) since \(d_+<1/(2c)<3/53\le\log(1+3/50)\).

For \(3\Rightarrow2\) use \(\log(53/50)\le99/1699<1/17\), by the exponential series through degree four at \(99/1699\) and \(1683<1699\). For \(2\Rightarrow1\), take the first dyadic \(2^j\ge1700b\). By (2),
\[
       cK_{2^j}\le(1699/1700)^{1700}\le e^{-1}.
\]
Here \(2^j<3400b\). The next and all higher terms vanish. Thus \(I_J\le(j-8)\log 2\le\log M+\log(3400B)\), even if the truncation comes first. These implications are pointwise for sufficiently large mesh, with no diagonal selection or intersection of separate frequent events. For a request made **before** extraction, an unbounded set of periods each with arbitrarily fine hits can itself be enumerated as the request when the family and cutoff law are fixed and the inner mesh is retained. This gives a conclusion for the resulting return. It need not give the same conclusion for some other preselected return.

Condition 1 is therefore one precise missing upper estimate. From YM-R153, on its hypotheses all dyadic levels \(512\le b_j\le\eta M\) instead have \(K_{b_j}>1/17\) eventually in the full period-then-mesh order. Since \(2^{J(M)}\ge M^2\), (3) yields
\[
              I_{J(M)}(\beta)\ge\log M+\log\eta-9\log2                 \tag{4}
\]
eventually in that same order. A leading asymptotic with coefficient one will not close the upper estimate.

### 3. Forced first passages, using only the lower bound

Use also the November logarithmic running and gentle cutoff hypotheses
\[
   \frac{\beta(N,p)}{\log M_N}\longrightarrow a>0,\qquad
   \frac{\log M_{N+1}}{\log M_N}\longrightarrow1 ,
\]
where \(a=2\,\mathrm{wilsonOneLoop}\). The second follows by divisibility and the stated limit of the relative logarithmic increment. No bounded remainder for \(\beta-a\log M\) is asserted.

For \(j\ge9\) let \(T_j\) be the first \(t\ge0\) with \(K_{2^j}(t)=d_+\). Fix one period \(p\) beyond the threshold of YM-R153. At this fixed \(p\) the eventual lower bound ensures that every \(T_j\) is finite by continuity from zero. For large \(j\) take the first \(N\) with \(M_N\ge2^j/\eta\). Then \(N\to\infty\), \(M_{N-1}<2^j/\eta\), and the gentle condition gives \(\log M_N\sim j\log 2\). Consequently
\[
             \limsup_{j\to\infty}\frac{T_j}{j\log 2}\le a .            \tag{5}
\]
There is no need for monotonicity of the native bare parameters. At \(T_J\) level \(J\) has reached \(d_+\). Every lower level is also full, since any smaller width with cost at most \(d_+\) would force level \(J\) down to at most \(d_-<d_+\) by (2). Therefore the average of the signed active response on \([0,T_J]\), with indices truncated at \(J\), is \((J-8)\log2/T_J\). Under (5) its lower limit is at least \(1/a\), ruling out any common constant majorant strictly below \(1/a\), even almost everywhere.

For \(j>9\), up to and including \(T_{j-1}\) one has \(K_{2^j}\le d_-\) by (2), so \(T_j>T_{j-1}\). Let \(s_j\) be the last time in \([T_{j-1},T_j]\) with \(K_{2^j}=d_-\). On \((s_j,T_j)\) that level is active. The mean value theorem for \(F(K_{2^j})\) gives an interior \(t_j\) with
\[
 \frac{D_{2^j}(t_j)}{K_{2^j}(t_j)\ell(K_{2^j}(t_j))}
       =\frac{\log 2}{T_j-s_j}\ \ge\ \frac{\log 2}{T_j-T_{j-1}}.       \tag{6}
\]
For any fixed \(\epsilon>0\) the levels for which \(T_j-T_{j-1}\le(1+\epsilon)a\log 2\) have lower natural density at least \(\epsilon/(1+\epsilon)\). Indeed the number of larger increments through level \(J\) is at most \(T_J/[(1+\epsilon)a\log 2]\). On each qualifying level, \(x\ell(x)\ge 2/(ce^2)\) throughout the band, by differentiation. Equation (1) gives the concrete necessary response
\[
           b_j^4(p_C-p_S)(t_j)\ \ge\
                  \frac{1}{48ce^2(1+\epsilon)a}.                     \tag{7}
\]
This is at some coupling in the crossing interval, not necessarily a sampled native coupling. If \(T_j\) accumulates at a finite parameter, (6) makes the normalized response unbounded there along these scales. Otherwise \(t_j\to\infty\). We have not excluded the former alternative.

### 4. A sufficient local target and a test of its precision

Suppose for one regulator there is a nonnegative integrable majorant \(g\) on \([0,\beta]\) for which, for every \(9\le j\le J(M)\) and almost every \(t\) **only where its scale is active**,
\[
    96b_j^4(p_C-p_S)(t)\le g(t) K_{b_j}(t)\ell(K_{b_j}(t)).
\]
Then \(I_J(\beta)\le\int_0^\beta g\), with no factor counting scales. The majorant may depend on the regulator. A frequent budget \(\int_0^\beta g\le\log M+C\) would suffice. The signed test (3) can be weaker, since a positive majorant discards cancellations. Equations (5)–(7) show why a uniformly subcritical constant for all parameters and scales cannot work on the stated hypotheses.

Here is a check on the needed precision. In an abstract scalar model set
\[
 R(t)=\exp(t/a+\sqrt{1+t}-1)-1,\qquad
 K_b(t)=c^{-1}\exp(-b/R(t))\quad(t>0),\qquad K_b(0)=0.
\]
This smooth model saturates (2) and has exactly the active bands \(R(t)<2^j<2R(t)\). For \(512\le R(t)\le2^{J-1}\) the sum in (3) is \(\log R(t)-8\log2\), by counting full dyadic levels and adding the fractional one. Endpoint equalities give the same value. At \(t=a\log M\) this has leading term \(\log M\) and unbounded positive remainder. For every fixed \(L\), \(K_{LM}(t)\to1/c>1/17\). Thus leading order alone is insufficient under the growth comparison. This is a scalar stress test, not a Wilson integral or a counterexample to analyticity at the origin for Wilson data. Its identity (3) follows by direct differentiation on \(t>0\) and the zero initial segment for every finite truncation.

### 5. Provenance

The volume factor and action difference in (1) agree with notes/YM-R83d-center-and-within-sector-cover.md, the section on the three positive ensembles, after adding its two derivatives. The growth theorem is ledger/evidence/YM-R134L/Realization.lean lines 120–124. See also YM-R134S/RawWilson.lean lines 19–35 in that ledger. For the calendar and running see November c1bb5a5566b2bad9d593980d470439f815895317 under lean, YangMills/CutoffTrajectory.lean lines 15–39 and YangMills/LatticeFields.lean lines 50–54. See also YangMills/WilsonLattice.lean lines 35–50 for the mesh and reciprocal spacing conventions. The extra input for (4)–(7) is the paper result and hypotheses of YM-R153. The equivalence in section 2 is independent of that lower bound.

## Not done / not checked

GAP: nothing here bounds the integrated response from above by \(\log M+C\) on a physical sequence. Identifying the active index itself uses finite partition costs. The formula is not a low-variance estimator. There is no deduction of a physical mass gap or of the absence of a finite-coupling transition.

## Resume here

Target the signed difference in (1) in the active cost interval. A termwise bound on each extensive action loses a factor of order \(b^4\). Test cancellation by coupling the two strips and the cube, or by comparing their coarse actions before bounding any absolute value. Retain the actual native coupling, the additive remainder and the two orders of limits.
