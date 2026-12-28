# YM-SEED71c. One conditional sign and a cut in the actual shell

## Result

Consider the three masks with a single active index j. Keep the true Wilson pins P, all the framed squares and short contact paths W of SEED71, and the long connector K modulo sign. Write
\[
             B=(P,W,[K]),\qquad K=S\,\kappa([K]),\quad S=\pm1,
\]
choosing the representative whose first nonzero real quaternion coordinate in a fixed basis is positive. The sign is fair given B. For the full distance-two shell D,
\[
 I(X_Q;D\mid P)=I(W,[K];D\mid P)+I(S;D\mid B).                     \tag{1}
\]
The last term tends to \(\log 2\) in the small-cell regime of SEED71b. The lower test needs just one outer detour.

There is a complementary estimate for **raw** observations at large widths. In one length-k interval of the j axis erase only the transverse shell links at strictly interior levels. Keep every longitudinal shell link. For the remaining reading \(D_k\) specified below, \(1\le k\le s\),
\[
 \boxed{\displaystyle
 I(S;D_k\mid B)\le73s^3 f(e^{-2k/(1+6\beta)}),\qquad
              f(x)=\frac{1+x}{(1-x)^3}-1 .}                       \tag{2}
\]
Thus if \(s/[(1+\beta)\log s]\to\infty\), erasing a vanishing fraction of D suffices to lose all asymptotic sign information. No upper bound of this order is proved for D itself.

## Labels

**Conjectured** pending independent review. **Source-claims** for SEED71 and 71b. The PI suggested the center flip after revealing W, the raw graph criterion, free internal gauges and the sequential fresh-link estimate. R98 §1 supplies the Fourier bound. R442 §§1–2 uses the same character series in a different cylinder law. Here all plaquettes retain the actual Wilson coupling. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in R98-time-columns-hamiltonian R442-holonomy-signs SEED2-slab SEED71-actual-pins SEED71b-connector
do
    git show ee9b8f9a3:"$N/YM-$f.md" | grep -n '^#'
done
~~~

### 1. The exact bit

Use the periodic positive-link law of SEED71 §1 on \(4s,8s,8s,8s\) with \(s\ge8,\ \beta\ge0\). The parity before translation is 001, 010 or 100. In the coordinate \(x=x_j\) the two connected pin slabs have anchor ranges \([-s,-1]\) and \([s,2s-1]\). Their vertex ranges are contained in \([-s,0]\) and \([s,2s]\). The straight positive j path from zero to \(s e_j\) gives K. Take the same auxiliary tree as in SEED71 §4. Its other paths each have both endpoints on one pin component. Equation (1) is SEED71 (2) and the chain rule.

For any deterministic raw subset E of D, suppose the undirected graph of P and E does not join the pin components. Apply site gauge \(-1\) on the component containing the positive slab and \(+1\) elsewhere. It preserves P and E. It preserves W since the framed squares only conjugate at the common root, and the short transports have equal endpoint signs. K changes sign. Gauge invariance therefore gives
\[
                  E[S\mid B,X_E]=0.                              \tag{3}
\]
Here \(X_E\) means the raw links in E. The empty set gives fairness. Even for the entire D the conditional law of \((S,D)\) at B is invariant under flipping S together with the induced transformation on D from the empty-set gauge.

Put \(m=E[S\mid B,D]\) and \(j_0(u)=\log2-h_{\rm bin}((1-u)/2)\). Thus
\[
       \tfrac12 E m^2\le I(S;D\mid B)=E j_0(m)\le(\log2)E m^2.      \tag{4}
\]
Indeed the even Taylor coefficients of \(j_0\) are \(1/[2l(2l-1)]\) for powers \(2l,\ l\ge1\), summing to \(\log2\). In particular the absolute posterior bias matters.

Write Y for the detour of SEED71b §1. The same gauge flips Y. In the true law, with \(g=\kappa([K])\cdot Y\),
\[
             E[mg]=E[Sg]=E[K\cdot Y]=:\omega=W_{\rm rect}(3s+1,2s).
\]
Consequently \(E|m|\ge|\omega|\). More strongly, compare the true law with \(P_{B,D}r(dS\mid B)\) for **any** kernel using B alone. Apply a binary channel with probability of the positive outcome \((1+Sg)/2\), allowing probability zero at an endpoint. Its mean sign is \(\omega\) under truth and zero under the trial by symmetry of Y at B. Thus the mean TV, KL and affinity loss are at least
\[
         |\omega|/2,\qquad j_0(\omega),\qquad
         1-(\sqrt{1+\omega}+\sqrt{1-\omega})/2 .                  \tag{5}
\]
This works also with Y in place of D. Taking the fair trial gives the conditional information bound for KL. By SEED71b (6) both \(I(S;Y\mid B)\) and \(I(S;D\mid B)\) tend to \(\log2\) for \(\lfloor\beta^{1/12}\rfloor^2\le s=o(\beta^{5/9})\) as \(\beta\to\infty\). A small value of the one mean \(\omega\) would give no converse.

### 2. A bound for ordered transports

Let a reading consist of a list of path products \(Y_i\) of positive or inverse links. At step i suppose there are \(r_i\) distinct links occurring exactly once in the product, no two sharing any plaquette, whose complement determines the base A, the target T and all preceding readings. Use fixed paths and choices of links. Intervening factors may be arbitrary unit quaternions determined by this complement. Then
\[
            I(T;Y_1,\ldots,Y_n\mid A)
                    \le\sum_i f(e^{-2r_i/(1+6\beta)}).             \tag{6}
\]
For a straight run one can use the full run. From l eligible once-used links, when their joint complement determines all the other data, greedy selection gives at least \(\lceil l/19\rceil\) links because one link has at most 18 co-plaquette neighbors.

Condition on all links except the selected ones at this step. Their laws factor, with densities proportional to \(\exp(b_e\cdot u_e)\) against probability Haar and \(|b_e|\le6\beta\). Each is a translate of a central density. By R98 §1 the Fourier matrix in dimension \(d\ge2\) has operator norm
\[
          I_d(|b_e|)/I_1(|b_e|)\le e^{-(d-1)/(1+6\beta)}
\]
with zero at zero field. Indeed the neighboring Bessel ratios decrease by the integrated Turán identity there and the first ratio r satisfies \(r(2/t+r)<1\) at \(t=|b_e|>0\). This gives \(r\le e^{-\operatorname{arsinh}(1/t)}\). Inversion and fixed factors preserve the norm bounds. Independence multiplies the Fourier matrices in path order. Thus for the product density p, Plancherel and the Hilbert–Schmidt bound by \(\sqrt d\) times operator norm give
\[
    {\rm KL}(p\Vert 1)\le\|p-1\|_2^2
         \le \sum_{d\ge2} d^2 e^{-2r_i(d-1)/(1+6\beta)}
         = f(e^{-2r_i/(1+6\beta)}).
\]
Mix to the actual history \(A,T,Y_{<i}\). The expected KL to Haar pays the incremental conditional information plus the nonnegative expected KL given just \(A,Y_{<i}\). Sum these increments. No independence between different path products is used.

In particular \(I(K;D\mid P)\le f(e^{-2s/(1+6\beta)})\) before W is read. W may itself read those s links. For the detour Y, the entire spatial run at time \(2s\) of length \(3s+1\) misses B and S. Hence
\[
              I(S;Y\mid B)\le f(e^{-2(3s+1)/(1+6\beta)}).         \tag{7}
\]
This controls every test of that detour even after the extra local disclosures.

### 3. Keep all the straight bridges as raw links

Choose integer \(0\le a\le s-k\). Delete from D only the links of directions other than j at levels \(a<x<a+k\). This defines \(D_k\), with the start a suppressed in the notation. All k longitudinal steps from a to \(a+k\) have anchor j cell zero. Thus on any line in direction j either all k steps are in D or none are. Among the time and two remaining spatial cell offsets, \(4\cdot5^2-3^3=73\) choices have maximum circular distance two. There are exactly \(73s^3\) such runs, with disjoint interiors. The PI pointed out this count and the absence of the circular bypass for D.

Temporarily remove these longitudinal runs as well, and denote the remaining shell edges by E. Then \(P\cup E\) cannot link the two pin components. All its vertex j coordinates are in the arc \([-2s,3s]\) of the \(8s\) circle. The steps in the chosen interval are absent, including at \(a=0\) or \(a+k=s\), since P has no longitudinal link there. By (3) the outside reading \(X_E\) costs zero conditional sign information.

Each internal vertex of a removed run has no incident edge in E, by the deletion of the transverse links. It has no incident Q or P edge either. For Q this is SEED71 §1 applied to the D links. For P the internal levels belong to \([1,s-1]\). Site rotations at these vertices therefore preserve \(B,S,X_E\) and all run products. Given the products, each choice of the first \(k-1\) links per run determines its last link. The internal site rotations act transitively on the choices, with invariant probability equal to independent Haar on those first links, by successive group multiplication. Averaging the Wilson law over these rotations proves this conditional distribution without assuming an independent-link law. At \(k=1\) there are no internal gauges to use.

Thus writing \(Y_i\) for the length-k run products,
\[
 I(S;D_k\mid B)=I(S;Y_1,\ldots,Y_n\mid B,X_E).
\]
For each step its own run is unused by \(B,S,X_E,Y_{<i}\). No two links on it share a plaquette. Apply (6) with \(r_i=k\). This proves (2), including when distinct runs share plaquettes. Conditioning on the complement of **one** run at a time permits those interactions.

For example, take \(k=\lceil(1+6\beta)(2\log s)\rceil\) when this fits. Then \(f(e^{-2k/(1+6\beta)})\le C s^{-4}\), so (2) is \(O(s^{-1})\). The number of deleted links is exactly \(3(73s^3)(k-1)\) out of \(4(4\cdot5^3-3^4)s^4\) shell links. In the regime stated after (2) this fraction tends to zero. The resulting \(E|E[S\mid B,D_k]|^2\) is at most twice the right side of (2) by (4) with the smaller reading.

For the larger reading of **all** cells at distance at least two, add a second cut on \([4s,4s+k]\) to prevent a connection around the circle. The first strip now has \((4\cdot8^2-3^3)s^3=229s^3\) runs and the second \(256s^3\). The same argument applies with 485 in place of 73. In both strips the internal vertices meet neither Q nor P. This variant concerns that larger reading after both deletions.

### 4. A necessary cost of retaining sign information

For \(k\ge2\) put \(n=\lfloor s/k\rfloor\) and take the n consecutive length-k intervals beginning at \(0,k,\ldots,(n-1)k\). Let \(R_i\) denote the transverse shell links strictly inside interval i and \(D^{(i)}=D\setminus R_i\) the retained coordinates. Write \(m_i=E[m\mid B,D^{(i)}]\) and \(u_k=73s^3 f(e^{-2k/(1+6\beta)})\). Then
\[
 \begin{split}
 \sum_i I(S;R_i\mid B,D^{(i)})
       &\ge n\big[I(S;D\mid B)-u_k\big],\\
 \tfrac12\sum_i E\big(m-m^{[i]}\big)^2
       &=n E m^2-\sum_i E m_i^2
         \ge n(E m^2-2u_k).
 \end{split}                                                       \tag{8}
\]
Here \(m^{[i]}\) evaluates the original posterior function on an independent conditional redraw of \(R_i\) given \(B,D^{(i)}\), with S integrated out. The first line is the chain rule and (2). The second follows by conditional variance, orthogonal projection and (4). The sets \(R_i\) are disjoint, but the conditioning differs at every term. For the logarithmic choice of k, a positive limiting sign information requires a sum of resampling losses of order at least \(s/[(1+\beta)\log s]\). An upper bound \(o(n)\) for that sum would suffice to eliminate the sign. There is no general bound by the variance alone independent of n, as the product of independent fair signs has unit conditional variance on resampling any one factor.

## Not done / not checked

**GAP:** Denote the deleted links by R. In the same law, exactly,
\[
 I(X_Q;D\mid P)= I(W,[K];D\mid P)+ I(S;D_k\mid B)
                                      + I(S;R\mid B,D_k).         \tag{9}
\]
The first and third terms are open at physical width. A small fraction of links does not bound conditional information. In particular the internal site rotations used in §3 need not preserve R. At \(s=\lceil L_{\rm phys}/a\rceil\) the growing-width corollary requires its stated relation to \(\beta\) along the selected family, first at each fixed issued index and then with the prescribed outer returns. No full-cell or mass-gap estimate follows.

## Resume here

Restore transverse links while tracking the last term of (9). A useful comparison must condition on the actual outside and the full retained runs. An estimate for a fresh path with an unused interior does not automatically cover these added links.
