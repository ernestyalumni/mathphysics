# YM-SEED71qvl. Centered prediction at fixed transport readings

## Result

Take any of the actual radii \(s/4\le r\le s/2\) of SEED71qvc. Write
\[
             g=m_{r-1},\quad m=m_r=E[g\mid X_r],\quad
             \Delta=E|g-m|^2 .
\]
Erase a deterministic block of k longitudinal layer links in \(0\le x_j<s\). Let W consist of all the remaining \(X_r\) data, together with any fixed measurable reading of \(X_r\), such as **all** original straight transport products. Define
\[
             R_W=E|m-E[m\mid W]|^2.
\]
This is the actual visible posterior loss on reintroducing the k links with those readings fixed.

Draw two independent full complements of the erased links, conditional on W. Use primes for the second draw. Let J be the sum of the two directed relative entropies between their conditional laws of the erased links on the common fiber. Then
\[
 \boxed{\qquad E[e^{-J/2}(g-g')^2]\le2\Delta,\qquad
             E[(g-g')^2]=2(\Delta+R_W).\qquad}                     \tag{1}
\]
Section 2 writes J entirely as differences of mixed Wilson staples paired with differences of the conditional link means. This keeps the common visible action in both laws until it cancels exactly from the symmetric entropy.

Suppose each erased link has a same-step neighbor still observed at that radius, with the two transverse sides of the detour observed. Then
\[
          E e^{J/52}\le 2^{6k},\qquad
          \Delta+R_W\le
                   2^{26/27}\Delta^{1/27} 2^{6k\cdot26/27}.         \tag{2}
\]
In particular at the minimizing radius, for any fixed
\(0<\zeta<1\) and
\(k\le(1-\zeta)\log s/(156\log2)\), the true loss is \(O(s^{-\zeta/27})\). The same bound holds in mean over a macroscopic radial interval. This controls the entire erased block in one estimate. The number of links in the full radial observation is much larger.

## Labels

**Conjectured** pending independent review. **Source-claims** for the radial martingale and simultaneous face estimate. The PI supplied the exact conditional-pair identity in §1. Author-side readers checked the mixed staple estimate and geometry. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED41e-odds SEED71-actual-pins SEED71qvc-radial-response SEED71qvk-inward-contraction
do
    git show 9a2591b0a:"$N/YM-$f.md" | grep -n '^#'
done
~~~

### 1. Projection at the retained visible law

Write Z for the erased links and H for their full raw complement. In particular H determines g, P and all chart data. At fixed W denote the law of H by \(\pi\). Given \(H=h,W\), let \(p_h\) be the density of Z against the following common measure \(\xi\). Disintegrate product Haar of Z by the additional reading in W with all other visible inputs fixed, taking the fiber law. This is common to the two complements, since the additional reading uses only \(X_r\). Use standard Borel readings throughout.

Under the true Wilson law \(p_h\) is obtained by multiplying \(\xi\) by the incident Wilson weights and normalizing. At finite regulator they are bounded above and below by positive constants, so the disintegration is valid at almost every actual history, also for singular fibers. There is no assumption of independence on the fiber.

Let \(p=\int p_h\,d\pi(h)\). The posterior of H given \(W,Z=z\) has density \(p_h(z)/p(z)\) against \(\pi\). Its mean of g is m by the true reverse identity since \(W,Z\) together give \(X_r\). Two independent posterior draws give the conditional variance, hence
\[
 E[(g-m)^2\mid W]
  =\tfrac12\iint(g(h)-g(h'))^2
          \left[\int\frac{p_h p_{h'}}p\,d\xi\right]d\pi(h)d\pi(h').  \tag{3}
\]
The bracket is at least \((\int\sqrt{p_h p_{h'}}\,d\xi)^2\) by Cauchy since \(\int p=1\). Jensen in each direction bounds this last square below by \(e^{-J/2}\) with
\(J=D(p_h\Vert p_{h'})+D(p_{h'}\Vert p_h)\).
Removing the bracket in (3) gives \(\operatorname{Var}(g\mid W)\). Its expectation equals \(\Delta+R_W\) by the orthogonal split through \(X_r\). This proves (1). The two h draws in (1) are independent given W **before** disclosing Z. In particular (3) keeps the actual visible mixture denominator.

### 2. Actual cancellation of the visible faces

A longitudinal link at active step t has transverse coordinate y on the cubic surface in SEED71qvc §1. Each face meeting it uses a neighboring longitudinal link at the same t. If the neighbor too lies on the surface, both transverse sides are observed. Their anchors are at one surface coordinate at steps \(t,t+1\), including \(t+1=s\) since the extra longitudinal distance at s is only one. Any P duplicates are known.

If y has one, two or three extremal transverse coordinates, the number of off-surface neighbors is respectively two, two or three. The surface sits in the coordinate lift without wraparound. Thus every face with an off-surface neighbor contains exactly one erased link and there are at most three such faces per erased link. Call this set of faces M. Let \(R_{ie}(h)\) be the unit quaternion staple for the face e in M at link i, with orientation chosen so its trace is the Euclidean dot product with \(z_i\). The dependence of the log density on Z is
\[
      \log p_h(z)=C(W,z)+\beta\sum_i z_i\cdot
                               \sum_{e\in M_i}R_{ie}(h)-c(h,W).
\]
In particular the faces coupling two erased links are included in C. Put \(\bar z_i(h)=\int z_i p_h\,d\xi\). Subtract the two log densities and integrate against \(p_h-p_{h'}\). Both the common action and the constants cancel and
\[
        J=\beta\sum_i (\bar z_i(h)-\bar z_i(h'))\cdot
                    \sum_{e\in M_i}(R_{ie}(h)-R_{ie}(h')).          \tag{4}
\]
The sign of each summand is retained in (4). Neither the means nor the fiber measures are calculated in a model with C deleted.

### 3. An ordinary tail for the price

Choose for each erased i one of the assumed detours, with observed transport \(T_i\). The detour faces are distinct since each contains only one erased link, and none is in M. Write
\[
 \begin{split}
  D_h&=E_h[\tfrac\beta2\sum_i|z_i-T_i|^2],\\
  B_h&=E_h[\tfrac\beta2\sum_i\sum_{e\in M_i}|z_i-R_{ie}(h)|^2],
 \end{split}
\]
where \(E_h\) means the true \(p_h\) integral at this W. Put \(D=D_h+D_{h'}\), \(B_*=B_h+B_{h'}\), \(d=\max_i|M_i|\le3\).

In (4) integrate over independent z and \(z'\) at the two complements. Insert \(R_{ie}-R'_{ie}=(z_i-z_i')+(R_{ie}-z_i)+(z_i'-R'_{ie})\). The common \(T_i\) gives \(\beta E\sum_i |z_i-z_i'|^2\le4D\) at these pins. Use Cauchy on the last two terms together, whose summed squared norm with weight \(\beta\) is at most \(4B_*\). Hence
\[
           J\le 4dD+4\sqrt{d D B_*}
                \le(4d+1)D+4d B_*\le 13(D+B_*).
\]
All touched costs in \(D_h+B_h\) are conditional expectations of true plaquette prices multiplied by \(\beta\). There are at most \(4k\) distinct faces. Using Cauchy on the two replicas, then conditional Jensen and SEED41e (3),
\[
     E e^{J/52}\le E e^{(D_h+B_h)/2}\le 2^{6k}.
\]
This need not hold uniformly in the observed products. It holds in their ordinary law.

Set \(b=(g-g')^2/2\le2\). By (1), \(E[b e^{-J/2}]\le\Delta\). Hölder on
\(b=(b e^{-J/2})^{1/27}(b e^{J/52})^{26/27}\)
proves (2). At the minimizing radius use \(\Delta\le C/s\). Alternatively, the \(\Delta_r\) sum over any tested radii is at most one, and Jensen bounds the mean of their \(1/27\) powers by the same power of their mean. The omitted sets may vary deterministically with r under a common bound on k.

### 4. Placement relative to the inward deficit

For any of the spaces in SEED71qvk measured by W, let P be its projection. The residual there is exactly
\[
       \|(I-P)m\|_2^2
          =R_W+\|(I-P)E[m\mid W]\|_2^2 .                            \tag{5}
\]
For example one can retain all original rail products and erase consecutive steps on one rail having an untouched neighboring rail. The product then fixes a joint transport through the erased run. Its individual links remain unrevealed. One can also erase a sparse set of links in multiple runs subject to the detour condition. The estimate is a single joint bound, with no sum of per-link costs.

For \(k\le (1-\zeta)\log s/(156\log2)\) it pays the first term of (5) at any comparison scale \(\alpha_r\gg s^{-\zeta/27}\) at the minimizing radius. This application requires W to include every raw input and every transport of the tested space. The staggered example in SEED71qvk §4 leaves vastly more than k raw links unavailable to the tests. One can retain those extra raw links in W for (5), but then the second term still includes their effect. Repeated erasures do not come with another copy of the same initial \(\Delta\).

There is a signed sufficient estimate for larger omissions directly from (1). For any positive threshold L,
\[
    R_W\le (e^{L/2}-1)\Delta
             +\tfrac12 E[(g-g')^2{\bf1}_{J>L}] .                   \tag{6}
\]
For \(s\alpha_r\to\infty\) one can take \(L=\log(s\alpha_r)\) at the minimizing radius. The first term is \(o(\alpha_r)\). It remains to pay the second term under the **same W**. Formula (6) does not require any detour and the necessary posterior means and staple differences in (4) still refer to the full conditional law.

## Not done / not checked

**GAP:** This pays a logarithmic block of genuinely omitted links with arbitrary product constraints. It does not control the large deletion in SEED71qvk, the whole polynomial complement in (5), or the original full sign. A useful improvement would bound the signed tail in (6) or the full bracket in (3) for a much larger common omission.

## Resume here

The exact bracket in (3) can exceed the pairwise affinity square by a large factor. Retain its denominator in any attempt to use many small changes of the full complement instead of one independent pair.
