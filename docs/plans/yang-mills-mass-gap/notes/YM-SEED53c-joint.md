# YM-SEED53c. Simultaneous Wilson face bounds in the squared Gram trace

## Result

Use the entire translated span, law and size assumptions of SEED53b. Write
\[
 L_M=\log(2M),\quad u=R^{16}/s^{12},\qquad
 z=R^8/(\beta M),\qquad x=(R/h)^{16}.
\]
Then the drift Gram B of SEED53b obeys
\[
 \boxed{\displaystyle
 \operatorname{tr}B^2\le C\left[
   N x^2+N^2(u+z)^2+ N\log(2N)\,L_M^2 z^2\right].}                \tag{1}
\]
For \(N\ge L_M^3\) the last term is absorbed in the second. Thus no logarithm in M is needed in the coherent term for large grids. The estimate still leaves a coherent term of order \(Nz\) in operator norm. We keep the operator norm and susceptibility estimates separately.

## Labels

**Conjectured** pending independent review. **Source-claims** for SEED41e and SEED53–53b. An author-side reader suggested using simultaneous face pressure to sum the perpendicular residuals. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED41e-odds SEED53-plane SEED53b-susceptibility
do
    git show b599a3914:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. Put the excess in each row in counting first norm

Take n translated probe centers, all in the same orientation. For a fixed choice in SEED53 (7), translate its two faces, their frames, and the local score to every center. Distinguish the center j from the perpendicular colors \(i,i'\). Put
\[
       U_j=F_i(p_j)-Z_{a_j,i},\quad V_j=F_{i'}(q_j),\qquad
                   X_j=U_j V_j e^{itH_j}.
\]
The common third color and t are fixed, with \(|t|\le1\) and \(d\ge\sqrt M\) for the score construction. Use the same root-relative offsets and score radius at each center. By SEED53 (5)–(6), \(E U_j^2\le C/M,\ \|U_j\|_4\le C L_M\). For any subset A of centers, the \(q_l,\ l\in A\), are distinct parallel faces. They can have overlapping paths. Pointwise \(V_l^2\le2\beta(1-\operatorname{Re}U_{q_l})\), where \(U_{q_l}\) denotes plaquette holonomy. SEED41e (3) therefore gives
\[
      E\exp\!\left(\tfrac14\sum_{l\in A}V_l^2\right)
                           \le 2^{3|A|/2}.                         \tag{2}
\]
This is one simultaneous estimate in the original interacting law.

Write \(H_{jl}=E[U_j^2 V_l^2]\). For every deterministic A and each fixed j,
\[
                \sum_{l\in A}H_{jl}\le C(|A|+L_M)/M.              \tag{3}
\]
Indeed \(Y=\sum_{l\in A} V_l^2\) satisfies
\(\Pr(Y>8|A|+t)\le e^{-t/4}\) for positive t. Up to \(8|A|+32L_M\) use the second moment of \(U_j\). The positive excess of Y above this threshold has second norm at most \(C e^{-4L_M}\) by tail integration. Pair with \(U_j^2\) in second norm. This argument uses no mixed fourth-moment assumption.

Use (3) on the deterministic set where row j exceeds \(C/M\), with that same C. Thus \(H\) is bounded entrywise by the constant matrix of entries \(C/M\) plus a nonnegative matrix of row sums at most \(C L_M/M\). It follows that
\[
 \begin{split}
     |E[\overline X_j X_l]|&\le(H_{jl}+H_{lj})/2,\\
     \|\operatorname{Gram}(X)\|_{\rm HS}
          &\le \|H\|_{\rm HS}\le C(n+\sqrt n\,L_M)/M .             \tag{4}
 \end{split}
\]
The first line pairs \(U_j\) with the **other** center's \(V_l\) before applying \(2|ab|\le a^2+b^2\). It is essential that the expectation in (3) uses the same full law for every l. The excess matrix in (4) costs at most its row first norm in each row's second norm.

### 2. A common exterior at a fixed radius

Take \(C_0R\le d\le s\). Let \(\mathcal R\) be any one sigma field contained in every center's distance-d raw exterior. For \(g_j=E[f_j\mid\mathcal R]\), the result is
\[
  \|\operatorname{Gram}(g)\|_{\rm HS}\le C\left[
       n((R/d)^{16}+u)+(n+\sqrt n\,L_M)z\right].                  \tag{5}
\]
No separation of the n centers is required beyond distinctness of their translates on the torus.

For a random list Y use the operator taking coefficients to the corresponding linear combination in \(L^2\). Its Schatten fourth norm is
\(\|\operatorname{Gram}(Y)\|_{\rm HS}^{1/2}\). This norm is subadditive under sums or integrals of lists. Equivalently apply Hilbert–Schmidt Cauchy–Schwarz to the cross Gram of two lists, using the two operators times their own adjoints. A **common** conditional expectation contracts this norm, since the Gram decreases in positive order. For any list with each second norm at most a, the norm is at most \(\sqrt n\,a\).

If \(d<\sqrt M\) the last observation and SEED51 as in SEED53 §1 give (5). Otherwise repeat the characteristic-function identity of SEED53 for each center, using the same T and conditioning on \(\mathcal R\). To be explicit, in the derivative replace \(H_j\) by the near score and its error, then integrate from zero to one with scalar weight \(\exp(-(1-t^2)(\Pi h_R,h_R)/2)\) where \(h_R\) denotes the spatial probe cochain. Center the resulting list by subtracting its expectation. Real parts and centering preserve the bound by the triangle inequality and orthogonal projection. The multiplier is common and of modulus at most one.

All terms except the perpendicular residuals cost in individual second norm at most
\[
                      C[(R/d)^8+R^8/s^6+R^8/\beta+R^4 T/\beta].    \tag{6}
\]
Indeed the cutoff and distant variations use SEED53 (12). The near quadratic remainders and parallel derivative cost \(C(R^5+R^4)/\beta\). In each perpendicular product write the first component as score plus \(U_j\). For the score part SEED53 (3),(7) bound the derivative contribution by \(C(T+R^3)/\sqrt\beta\) before multiplying by the total coefficient \(CR^4/\sqrt\beta\). This accounts for \(R^4 T/\beta\) in (6). Thus we can use
\[
                  C[(R/d)^8+R^8/s^6+\sqrt z]             \tag{7}
\]
for all these terms, since \(T\sqrt M\le C\sqrt\beta\). Also \(R^8/\beta\le C\sqrt z\) as \(R\le M\).

For the remaining terms fix each translated error type in turn. Its list is the common conditional projection of X from §1. The expansion in SEED53 (8) uses deterministic coefficients equal for every translate, with total absolute sum, including the cochain weights and prefactor, at most \(CR^4/\sqrt\beta\) by SEED53 (11). Apply (4) in Schatten fourth norm before summing those coefficients and integrating the color and t. This costs at most
\[
              C\frac{R^4}{\sqrt\beta}
                      \sqrt{(n+\sqrt n\,L_M)/M}.
\]
Combining with (7) times \(\sqrt n\), then squaring, proves (5).

### 3. Two boxes of centers per comparison

For each dyadic k with \(1\le k<m\), keep grid pairs with
\(k\le |j-l|_\infty<2k\). Split the index cube into consecutive tiles of side \(\max(1,\lfloor k/4\rfloor)\) in each coordinate, truncating the last. There are \(O(N/k^3)\) tiles with \(O(k^3)\) centers each. Any tile can meet only a bounded number of partner tiles in this comparison, since the search radius is \(2k\). If two tiles contribute, **all** their cross distances are at least \(kh/2\) in lattice units by the two diameter bounds. They are distinct.

Around every center in the first tile take the raw anchor box of radius \(d=kh/8\), and take their union. Do the same in the partner tile. The two unions are disjoint with a gap larger than the interaction range. Let \(\mathcal R\) read all links outside the two unions. Conditional on this common exterior the fields of the two unions are independent. Within each union arbitrary intersections of boxes and all internal interactions are allowed. Consequently the entire cross matrix of scalar covariances of these two tiles equals that of the two lists projected onto this \(\mathcal R\). By SEED53b (2) it also equals the cross matrix of the original drifts.

Apply (5) to each list and use the cross-Gram inequality from §2. For the cross matrix the Hilbert–Schmidt norm is at most
\[
       C\left[k^3(x k^{-16}+u+z)+k^{3/2}L_M z\right].              \tag{8}
\]
One can reflect either entire tile's probes and boxes, using the reflection at each center in a fixed axis. The possible one-link anchor shifts leave room by the large minimum h. For the reflected list the parallel faces in (2) are still distinct. Equivalently use a single reflection of the torus to reduce that whole list and its exterior to the unreflected situation, allowing the grid centers to change. This does not require the partner list to be invariant. Thus (8) holds also for the even drift matrix by four-term expansion.

Restrict each cross matrix to the pairs in the desired shell. Its Hilbert–Schmidt norm only decreases. Squaring (8) and summing over tile pairs gives the shell cost
\[
                  CN\left[x^2 k^{-29}+ k^3(u+z)^2+L_M^2 z^2\right].
\]
The diagonal costs \(CN(x+u+L_M z)^2\) by SEED53. Sum the dyadic shells through m for (1). If \(N\ge L_M^3\), then \(\log(2N)L_M^2\le CN\).

In operator norm each shell costs at most a constant times (8), since every tile has boundedly many partners in both directions and the individual block norms are bounded by their Hilbert–Schmidt norms. Summing over dyadic k and adding the diagonal gives
\[
             \|B\|_{\rm op}\le C[x+N(u+z)+\sqrt N\,L_M z].         \tag{9}
\]
The axial excess in SEED53b (4) is bounded by the right side of (9) times \(\|a\|^2\), by keeping just the distinct-plane entries in each even block, which again reduces its Hilbert–Schmidt norm. This preserves the zero-lag subtraction and its signed local diagonal correction.

### 4. Absolute budget and the leftover space

Use (1) inside SEED53b (6)–(8), and (9) for (5) there. There is an alternative for the true two-arm term. At the two available endpoint distances let \(k_*=\min(k_-,k_+)\ge D\). Both observations lie in the **same** exterior outside the union of all boxes at radius \(k_*\). Apply (5) directly there with \(n=N\). The compressed Grams of the true predictions are dominated by this exterior Gram conjugated by \(\mathcal V^{-1/2}\), with \(\mathcal V\succeq vI_N\) as in SEED53b. Increasing the positive factors in turn gives
\[
 \|A_0 W C_0\|_{\rm HS}
       \le \frac C v \left[N((R/k_*)^{16}+u+z)
                                    +\sqrt N\,L_M z\right].        \tag{10}
\]
This needs no lower bound on the distance between neighboring centers beyond the original grid assumptions. For the finite filters take the minimum of (10) and \(v^{-1}\sqrt{\operatorname{tr}B^2}\) as an upper bound on the true product in SEED53b (7). Retain the two arm error terms of (7), the absolute centering cost, the other common directions \(P-W\), the conditional corner and **both** trace tails of (8) there.

For instance let \(R=\lfloor M^{1/4}\rfloor,\ h\asymp M^{3/4}\) a multiple of eight, \(m=\lfloor M^{11/3}L_M^{-1/6}\rfloor,\ s\ge4mh\), with the stated facet and arm geometry and \(k_*\ge M\). Then \(x=O(M^{-8}),\ z\asymp M^{-11},\ u=o(z)\) and \(N\asymp M^{11}/\sqrt{L_M}\). The normalized squared prediction operator bound is \(O(L_M^{-1/2})\) by (9). The absolute squared two-arm cost on W at zero arm error is \(O(1/L_M)\). The single-face upper expression \(N^2 L_M^2 z^2\) by itself would grow like \(L_M\) here. All of these comparisons allow subgrids inside a larger physical face.

## Not done / not checked

**GAP:** No decay of the coherent price \(Nz\) uniformly over all allowed grid sizes has been obtained. The result is for a list of scalar translates. The other common readings, corner and spectral tails remain open. Use the issued coupling and \(s=\lceil L_{\rm phys}/a_{\rm mesh}\rceil\), with cutoff first at fixed outer index and then the same outer returns. No full first-mask or continuum mass-gap conclusion is implied.

## Resume here

The large-grid price still allows distinct centers to share a small prediction aligned across the plane. Seek a joint estimate on the residuals \(U_j\) themselves in (4), including their signs under the real common exterior.
