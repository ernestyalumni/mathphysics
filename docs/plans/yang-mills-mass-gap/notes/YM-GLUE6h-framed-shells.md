# YM-GLUE6h. A framed separator test for the ordinary Wilson transfer

## Result

A local log cross-ratio bound \(1/16\) on the buffered kernels below implies a lattice transfer gap at least \(\log(64/55)/s\).
The test integrates a buffer in a box of at most three cells per axis, keeping the outside frames and the actual exterior reweighting.
It allows an arbitrary change in a whole pinned cell. No small variation distance between the full draws next to that cell is required.
The proof grows a pinned region and charges only changes reaching its outer separator. It does not use a dynamical coalescence hypothesis.
The Wilson test passes by an elementary estimate for \(\beta\le1/18,\ s=32\). At \(11949/5000\) and along a running trajectory the local bound is open.

## Labels

**Conjectured** pending independent review for the new finite criterion and strong-coupling calculation. **Source-claims** for the standard transfer identification used in GLUE6 §3. No measurements. The result at small coupling calibrates this test and makes no priority or best-window claim.

## Evidence

I used the heat-bath variance estimate in GLUE6e §3, the transfer convention of GLUE6 §3 and the common-prior cross-ratio comparison of R173 §2. The relevant elementary estimates are included below. GLUE1 §2 uses the transport cost of a complete block draw. R552bi §3 uses conditional angles in a splitting tree. The input here compares two boundary arguments of a partially integrated local kernel, with the next pinned cells included in the recursion.

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
sed -n '62,92p' "$N/YM-GLUE6e-site-posterior.md"
sed -n '36,54p' "$N/YM-R173-moving-cuts.md"
sed -n '39,155p' "$N/YM-GLUE6-global-transport-clustering.md"
head -105 "$N/YM-GLUE1-local-gluing-criteria.md"
head -190 "$N/YM-R552bi-overlapping-blocks.md"
git merge-base --is-ancestor 0e9951390 HEAD
~~~

These inspections were to the terminal. Work with the positive SU(2) Wilson density against independent normalized link Haar, exponent \(\beta\sum_p w_p\), where \(w_p\) is the real part of the unit quaternion plaquette product and \(\beta>0\). All conditionals below are the everywhere-defined normalized density versions. A site owns four outgoing positive links. Distances between link anchors on the lattice and between cell indices on their own grid use circular maximum distance.

### 1. A local kernel with the cut frames kept

Use a rectangular grid of cells. The time width is \(s\ge2\) lattice units. Spatial interval lengths may be any integers in \([s,2s-1]\). Use at least five intervals per axis. Cell distances of partners in a plaquette are at most one, since the anchor diameter of a plaquette is one.

Fix some cells, including a source cell \(C\). The two pin configurations agree except in \(C\), whose outgoing links are denoted \(x\) and \(x'\). Let \(B\) consist of the \(3^4\) cells within one cell step of \(C\). Let \(N\) be the **free** cells of \(B\) and \(R\) all remaining free cells. Use the following subdivision of the links in \(N\).

* The separator \(\Sigma\) consists of outgoing links based at sites on the outermost site layer of the rectangular box \(B\), in cells of \(N\).
* The integrated links \(I\) are all other links in \(N\). In particular the sites adjacent to the changed cell are integrated if free.
* Write \(y\) for the links of \(\Sigma\) and \(z\) for the other pinned cells of \(B\) apart from \(C\).

The entire separator is inside \(N\). A link of \(C\) is at least \(s\) lattice steps from \(\Sigma\). No plaquette meets both \(C\) and \(\Sigma\), both \(C\) and \(R\), or both \(I\) and \(R\). Every term touching \(I\) fits inside \(B\). These statements use anchors, including when a positive link at the outer boundary ends at a vertex just beyond the box. An irregular set of already pinned cells cuts holes in the buffer, but the material in every such hole is **fixed and common**.

Define the unnormalized kernel
\[
 K_z(x,y)=\int\exp\left(\beta\sum_{p:\,p\cap I\ne\varnothing}w_p\right)
                      \prod_{e\in I}dU_e .                         \tag{1}
\]
Here intersections count links. The input is the largest log cross ratio
\[
 \Delta=\sup_{z,x,x',y,y'}
       \log\frac{K_z(x,y)K_z(x',y')}{K_z(x',y)K_z(x,y')},
 \qquad \epsilon=\tanh(\Delta/4),                                 \tag{2}
\]
maximized also over allowed local shapes. Allowing all masks among the eighty neighbors suffices. Section 3 restricts them. Empty separators have zero cost.

All four copies use the same \(z\), and both occurrences of each of \(x,x',y,y'\) have identical link values. One may delete factors depending only on \((x,z)\) or only on \((y,z)\). One can choose a common site gauge for all four integrals by Haar change of variables in \(I\). In particular gauge fixing a forest of common \(z\) links is harmless. Explicitly, choose a spanning forest in the graph of the common \(z\) links, with one root in each component. Set \(g=1\) at roots and isolated vertices. Along each forest edge from parent \(u\) to child \(v\), set \(g_v=g_u z_{uv}\), using the inverse if traversed backwards. Use the same map
\(\mathcal F_z(U)_{uv}=g_u U_{uv}g_v^{-1}\)
on **every** link including both source alternatives, both shell alternatives, all hidden links and any outside continuation. The forest becomes identity and the Jacobian on integrated variables is one. Keep transformed nonforest links and their common root frames. A fresh local frame at a child is allowed only by applying its common map to that child's entire calculation after the parent pin assignment is fixed. The telescoping replacements in (4) may always be made in the original coordinates. Open paths between exposed frames must retain the relative frame. Independent conjugations of different occurrences of the same argument, or replacing the law by products of separately traced pieces, have no such justification.

### 2. Why the test pays for an arbitrary exterior

Integrate out \(I\) in the original conditional. Terms not touching \(I\) that see \(x\) are constant in \(y,R\). The remaining joint density on \(y,R\) is proportional to
\[
                        K_z(x,y)\,W(y,R).                         \tag{3}
\]
The same \(W\) appears for \(x'\), with all far interactions, remaining pins and Haar factors retained. For a bounded real observable \(f\) supported in \(R\), the conditional predictor
\(g(y)=E[f\mid y]\) therefore has no \(x\) dependence. It equals the expectation in \(R\) with **all** of \(N\) pinned, using \(y\) and any common fill of \(I\). In particular one may use the same fixed value of \(x\) in this representation of \(g(y)\) and \(g(y')\).

The two probabilities on \(y\) differ in total variation by at most \(\epsilon\), in the convention \(\sup_E|\mu(E)-\nu(E)|\). Indeed the normalized density ratio ranges in an interval \([u,v]\) of mean one under the denominator law with \(v/u\le e^\Delta\), independently of the common factor \(\int W(y,R)\,dR\). Linear interpolation of the positive part of the excess over one gives \((v-1)(1-u)/(v-u)\) for the upper bound when \(u<v\). Maximizing at fixed ratio gives \(\tanh(\Delta/4)\) as an upper bound. For equal endpoints the distance is zero.

Let \(D(C,\mathcal P;f)\) be the supremum of the absolute change in the conditional mean of \(f\) on changing the source cell, with \(\mathcal P\) the pinned cell set including \(C\). The supremum includes all the common pins. If the support of \(f\) is at least two cell steps from \(C\) and free, the preceding argument and telescoping the cells in \(N\) give
\[
 D(C,\mathcal P;f)
 \ \le\ \epsilon\,\sup_{\text{common pins}}\operatorname{osc}g
 \ \le\ \epsilon\sum_{Y\in N}D(Y,\mathcal P\cup N;f).               \tag{4}
\]
For the first inequality take the supremum of the predictor oscillations over the same common data. For the second, replace \(y\) by \(y'\) one cell at a time. Each step is a source change in \(Y\), with all previously fixed cells and all other members of \(N\) fixed, and the common fill unchanged. The two estimates can equivalently be implemented by maximally coupling the separator and telescoping on disagreement. The full \(I\) draws can disagree with probability near one. They are never charged as a separate failure.

The location of \(\Sigma\) is essential. A variation estimate for the marginal of \(R\) alone would bound the change by \(\epsilon\,\operatorname{osc} f\) and would not supply the predictor factor in (4).

### 3. A four-type bound, allowing the additional pins

Every recursive call fixes the entire preceding box \(B\), including its previously fixed cells. For a path of sources the pinned set is the initial pinned time band plus the union of the one-step boxes of **all previous sources**. Thus for the transfer application it suffices to check (2) on masks cut out locally by that band and those boxes. A finite larger family permits arbitrary unions of intersections with one-step boxes whose centers are at distance at most two from the current source, plus the possible time band and the source itself. The local pin values can all be arbitrary. In particular, if \(C_0,\ldots,C_k\) is a branch, the free neighbors in call \(k\) are exactly
\[
  N_k=B(C_k)\setminus\big(\mathcal P_0\cup\{C_k\}\cup
                                     \bigcup_{j<k}B(C_j)\big).
\]
Cut \(\Sigma_k\) from **this** \(N_k\), with the outer site layer defined by the full geometric \(B(C_k)\), not by internal hole boundaries. Every omitted neighbor contributes common pins if read. The next source belongs to \(N_k\), never to a hole. This avoids assuming that a previously tested rectangular conditional remains rectangular. For a cell that was a child, the change need only touch its part of its parent's separator if one retains that restriction throughout.

Classify a noninitial source by the number \(i\in\{1,2,3,4\}\) of nonzero coordinates of the step from its parent. A child step with \(j\) nonzero coordinates can occur only if some nonzero coordinate has the **same sign** as on the incoming step. Otherwise the sum of the steps has maximum norm at most one, inside the pinned parent box. Subtracting the disallowed vectors from \(\binom4j2^j\) gives the following upper count:
\[
 M_{ij}=\binom4j2^j-[t^j](1+t)^i(1+2t)^{4-i},
 \qquad M=
 \begin{pmatrix}
 1&6&12&8\\
 2&11&20&12\\
 3&15&25&14\\
 4&18&28&15
 \end{pmatrix}.
\]
With \(w=(10,16,20,23)^\top\), \(Mw=(530,872,1092,1233)^\top\le55w\). The initial counts \((8,24,32,16)\) have weighted sum \(1472\). For any \(0<\lambda<1\) with \(55\epsilon\le\lambda\), induction from the bound \(\operatorname{osc} f\) at distance one gives at distance at least \(d\ge1\)
\[
 \begin{aligned}
 D_{\rm child}(i)&\le(w_i/10)\lambda^{d-1}\operatorname{osc}f,\\
 D_{\rm initial}&\le3\lambda^{d-1}\operatorname{osc}f .
 \end{aligned}                                                   \tag{5}
\]
Indeed a step loses at most one unit of distance. For an initial step use \(1472/(10\cdot55)<3\). Induction is on the lower bound on distance and does not require the path to move toward the test. One may instead use row-specific \(\epsilon_i\) with \(\epsilon_i(Mw)_i\le\lambda w_i\) and change the initial constant accordingly. Only a bounded prefactor is needed on the first step.

One can even omit (2) on the initial step, using the trivial variation bound one and replacing 3 in (5) by \(\max(1,1472/(10\lambda))\). Then every tested source has a parent, with the corresponding inherited pins. This is a useful reduction of the required local geometries.

### 4. Two returns and the scale of the input

Fix the coupling and a spatial rectangular torus with each side at least \(5s\). It can be partitioned along each axis into at least five intervals of widths from \(s\) to \(2s-1\) by assigning the division remainder to one interval. Use time periods \(p\) divisible by \(s\). Pin all cells of the band \([0,s-1]\) in time and take a bounded real test on spatial links in slice \(t\ge s\), with \(p>2(t+s)\). Its cell distance from the band is at least \(\lfloor t/s\rfloor\). Telescope the pin configurations of the entire band one cell at a time. With \(M_s\) the number of spatial cells and \(C\) the initial constant of (5), the conditional predictor has oscillation at most
\[
                   C M_s\lambda^{\lfloor t/s\rfloor-1}
                         \operatorname{osc}f .                 \tag{6}
\]
Here the symbol \(C\) in (6) is a constant, independent of volume. In particular the covariance of \(f\) with its translate at time zero is bounded in magnitude by this expression times \(\operatorname{osc}f/4\), by conditioning and the range bound for covariance. This pays the entire initial cross section only once.

First take \(p\to\infty\) at fixed spatial volume and separation, through the fitting periods. For an invariant spatial test the positive normalized transfer and simple vacuum give the centered spectral moment as in GLUE6 §3. Next take \(t\to\infty\). The prefactor in (6) is fixed, so positivity and density of the spatial test vectors exclude normalized spectrum above \(\lambda^{1/s}\) off the vacuum. In lattice units,
\[
        m_{\rm lat}\ge\frac{\log(1/\lambda)}s,\qquad
        \Delta\le1/16\quad\Longrightarrow\quad
        m_{\rm lat}\ge\frac{\log(64/55)}s.                     \tag{7}
\]
Indeed \(\tanh(1/64)<1/64\). Spatial winding tests are included. Regular grids alone suffice on sides divisible by \(s\). If time widths are also allowed in \([s,2s-1]\) with the same bounds on the extra shapes, then a separation of \(t\) lattice steps from a band beginning at zero gives at least \(\lfloor t/(2s-1)\rfloor\) cell steps on the forward arc. Take the opposite arc sufficiently long too. The conclusion for this general partition uses \(2s-1\) instead of \(s\) in (7). There is no need for unequal time widths when taking the time return via multiples of \(s\). The rate is volume independent when the same test bounds hold over the permitted spatial volumes. There is no assertion of a uniform finite-period error from the factor \(M_s\).

Along a cutoff family with spacing \(a\), the corresponding spectral lower bound in physical units is \(\log(1/\lambda(a))/(a s(a))\). In particular fixed slack and bounded \(a s(a)\) suffice for this numerical lower bound to stay positive, on volumes with at least five cells per direction. For transfer to a particular continuum construction one must separately justify that the time return and spatial volume regime used here control its vacuum correlations or transfer spectra. If a construction instead fixes a physical period and removes the cutoff first, (7) alone does not exchange those limits. No such exchange, persistent control of center sectors in a different reconstruction, or issued-family estimate is assumed.

The dimensionless size of the local input matters here. Suppose all one can prove is
\(\Delta\le A s^k e^{-\mu a s}\) for fixed positive \(A,k,\mu\), for example \(k=3\) from a count of microscopic boundary sites. At fixed physical width \(a s\) bounded above and below, this upper bound diverges. To force it below \(1/16\) for large \(s\) one needs \(\mu a s\ge k\log s+\log(16 A)\). Taking \(a s\) of logarithmic order and using only fixed slack in (7) then gives a lower bound tending to zero. Conversely if \(\mu a s\ge 2k\log s\), (5) allows \(\lambda=(55A/4)e^{-\mu a s/2}\) for large \(s\), which gives a physical spectral lower bound at least \(\mu/2-\log(55A/4)/(a s)\). That alternative works only on the corresponding large tori. The minimum allowed physical side \(5a s\) then diverges, so it does not give the same fixed-volume cutoff statement. For the fixed-width route the target is suppression of the joint boundary interaction after row and column subtraction, with constants uniform in the cutoff. A microscopic area factor cannot simply be dropped.

### 5. An actual Wilson calibration

Here is one uniform hand estimate on (2). Set \(\alpha=9\beta<1\). Interpolate the hidden action in (1) affinely between the actions at \(x'\) and \(x\), keeping \(y,z\) fixed, and compare to the identical interpolation with \(y'\). This is an interpolation of exponent terms, so each one-link conditional is still a spherical exponential tilt. A single changed partner changes its four-vector parameter by at most \(2\beta\), since two distinct links share at most one square and a convex combination of unit staples lies in the unit ball. There are at most eighteen partners. The conditional variation distance per changed partner is at most \(\beta/2\). Indeed the directional log derivative is a centered linear statistic with variance at most one quarter of the squared field speed by GLUE6e §3. Interpolating the field and paying half the mean absolute derivative proves the claim.

For each interpolation parameter couple the two hidden laws to minimize the expected number of unequal links, attained by lower semicontinuity on the compact product. Write \(p_e\) for the mismatch probabilities. Replacing one conditional pair by a maximal coupling and using minimality gives
\[
           p_e\le (\beta/2)\sum_{j\sim e}p_j
\]
with the separator mismatches bounded by one and all common pins zero. Here \(j\sim e\) denotes other links in a common square. The original source in the interpolated action is identical in both laws. Each partner step changes anchor distance by at most one. A hidden link in a square touching \(C\) is at least \(s-1\) steps from \(\Sigma\). Expanding the inequality to first boundary hits and letting the depth grow therefore bounds its mismatch by \(\alpha^{s-1}/(1-\alpha)\), including the case of disconnected pieces. This comparison concerns a conditional inside (1), not any alleged equality of full redraws at \(x,x'\).

Differentiate the log kernel along the interpolation. Only squares meeting both \(I\) and \(C\) contribute. Each changed action term has range at most \(4\beta\) and depends on at most three hidden links, with no separator links in that square. Thus the expectation difference between \(y\) and \(y'\) is bounded by \(12\beta\alpha^{s-1}/(1-\alpha)\) per square. The number of these squares is at most
\[
       8(2s)^3\cdot4\cdot6=1536s^3 ,
\]
counting the two boundary layers per coordinate of the source cell, four outgoing links per site and six squares per link. This overcounts harmlessly. Integrating the derivative bounds the four-log difference directly:
\[
            \Delta\le 1536s^3\cdot12\beta
                              \frac{(9\beta)^{s-1}}{1-9\beta}.   \tag{8}
\]
At \(\beta=1/18,\ s=32\), the right side is \(2^{10}2^{15}2^{-30}=1/32\), smaller still for lower coupling. This checks the geometry, sign and units on an actual Wilson family. The argument is not an improvement over direct strong-coupling comparison. At \(11949/5000\) the premise \(9\beta<1\) fails outright.

### 6. A finite test for a tensor calculation

Only the change of a normalized ratio matters. For instance, if a positive tensor estimate \(\widehat K\) has
\[
  |\log K_z(x,y)-\log\widehat K_z(x,y)-u_z(x)-v_z(y)|\le1/128
\]
uniformly, the unknown row and column terms cancel. A computed upper bound \(1/32\) on the log cross ratio of \(\widehat K\) would then pay \(1/16\) for (2). This is an error budget, not a certificate from a small discarded norm or a few selected rows.

An equivalent target is the two-copy ratio
\[
 \frac{K_z(x,y)K_z(x',y')-K_z(x',y)K_z(x,y')}
      {K_z(x,y)K_z(x',y')+K_z(x',y)K_z(x,y')}.
\]
Its absolute maximum is \(\tanh(\Delta/2)\) by interchanging rows. A valid lower bound at one reachable mask and one pin quadruple exceeding \(\tanh(1/32)\) refutes the simple \(1/16\) test for that mask. It would not refute a weighted variant or a physical gap. At a fixed mesh only finitely many mask and size types are needed. For pin nets a movement of one link through geodesic distance \(d\) changes one \(\log K\) by at most \(6\beta d\) by direct differentiation, so a conservative four-term net charge is \(24\beta\) times the sum of the pin radii. The resulting search can be extremely large.

## Not done / not checked

**GAP:** the benchmark and running Wilson log cross ratios are unknown. The shape family includes additional pins created by earlier steps. A calculation on just an unpunctured annulus, an unframed central character, or a stationary average of favorable rows would not establish (4). The present criterion is sufficient only. No new measurement, formal verification or independent review of this note is claimed.

## Resume here

Audit (3)–(4) first, specifically the inside separator, all-common fill and increasing pinned set. Check the four-type transition counts, period order and (8). A first discrimination at larger coupling should use a reachable child mask and a four-boundary ratio with a certified denominator. Before scaling up, test whether long common pinned walls introduce a separate low-dimensional obstruction to this sufficient condition.
