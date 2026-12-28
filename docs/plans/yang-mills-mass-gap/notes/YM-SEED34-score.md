# YM-SEED34. An averaged likelihood score on the actual spherical cells

## Result

We replace a supremum of the link likelihood gradient on a dyadic cell by its square integral under the actual law. The geometry constant is uniform in the resolution and in the amount removed by intersecting a coordinate box with the sphere. Conditional Wilson mixtures contribute a separate scalar weight in (6). Averaged over the prescribed histories, we can truncate that weight at a fixed constant with an exponentially small absolute price in \(1/(\beta\delta^2)\), where \(\delta\) bounds the current cell diameter.

For the interleaved tree the resulting estimate (10) contains both the fully pinned likelihood score and the change due to the other links that are still uncertain. Equations (11)–(12) bound the latter at small whole-cell scale. They do not remove it at larger widths.

## Labels

**Conjectured** pending independent review. **Source-claims** for the geometry and Wilson moments in SEED29–33b. The PI supplied the squared-coordinate path and full-pin score split. Same-family collaborators contributed the interpolation density bounds and the two conditional projections in §6. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED29-parallel SEED32-dyadic SEED32b-descendants \
         SEED33-local SEED33b-staples
do
    git show 1407a50c3:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. The one-link geometry

Identify SU(2) with the unit round three-sphere. Take a positive-volume coordinate cell of SEED32 after the four sign bits of the link. Use normalized restricted Haar \(\lambda\), and a chord diameter bound \(\delta\). Reflect the signs once so the four coordinates are nonnegative. This is only a geometric calculation. In squared coordinates x we have
\[
   x_j\in[l_j,u_j],\qquad \sum_{j=1}^4 x_j=1,\qquad
     d\lambda=Z^{-1}\prod_{j=1}^4 x_j^{-1/2}\,dx_1dx_2dx_3 .        \tag{1}
\]
For example, take four independent standard normals, square and divide by their sum. The common radial variable integrates out to give (1). The eliminated coordinate can be chosen arbitrarily. Endpoints of cells do not affect these integrals. Clip every interval to the true range under the sum constraint and write \(w_j=u_j-l_j>0\) after clipping.

Suppose the original squared widths were \(a_j\), of sum A, and let R be one minus the sum of the original lower endpoints. Then
\(w_j=\min(a_j,R,A-R,A-a_j)\)
by solving the sum constraint in that coordinate. Choose an index of largest original width as index four. It also has largest clipped width, since each other original width is at most \(A-a_4\). Put \(R'=1-\sum l_j\) after clipping. Attainability of both ends of interval four gives
\(w_4\le R'\le\sum_{j<4}w_j\).

There is a lower bound for the normalizer
\[
                 Z\ge\frac16\prod_{j<4}w_j\prod_{j=1}^4u_j^{-1/2}. \tag{2}
\]
In fact for independent uniforms on \([0,w_j]\), \(j<4\), the probability that their sum belongs to \([R'-w_4,R']\) is minimized at either end of the displayed range of \(R'\). The sum distribution is symmetric unimodal, by convolving centered uniform densities. Integrating a symmetric decreasing function over a fixed-length interval decreases as its center moves away from zero, proving the convolution assertion by induction as well. At \(R'=w_4\) the probability is at least the unit three-simplex volume \(1/6\) since each width is at most \(w_4\). The density lower bound on this region gives (2).

### 2. Interpolating two Haar samples

If \(x,y\) are independent with (1), then for every \(0\le t\le1\) the density of \(z=(1-t)x+ty\) relative to (1) is at most a universal constant
\[
     K_0=\max\{24\sqrt2\,\pi^3,\quad
                 12\,\mathrm B(1/3,1/3)^3\,4^{3/4}\}.              \tag{3}
\]
Here \(\mathrm B\) is the Euler beta integral. By symmetry take \(0<t\le1/2\). At fixed z, substituting \(x=(z-ty)/(1-t)\) into (1) for the two samples and dividing by the reference density gives
\[
  \frac1{(1-t) Z}\int\prod_{j=1}^4 k_j(y_j)\,dy_1dy_2dy_3,\qquad
  k_j(y)=[y(1-y/r_j)]^{-1/2},\qquad r_j=z_j/t ,
\]
where \(y_4=1-\sum_{j<4}y_j\) and each factor includes the restrictions on both its x and y coordinates. Indeed the Jacobian is \((1-t)^{-3}\) and the four square roots restore \((1-t)^2\).

For \(p=1\) or \(4/3\), each single-variable integral is bounded by
\[
        \int k_j^p\le
        \mathrm B(1-p/2,1-p/2)\frac{w_j}{(u_j+l_j)^{p/2}}.         \tag{4}
\]
Suppress the index and note \(y\in[l,\min(u,r-l)]\), since \(x\ge l,\ t\le1/2\). Over this larger interval the integral increases up to \(r=u+l\). Below that threshold the substitution \(y=r v\) gives an expanding symmetric interval and a factor \(r^{1-p/2}\). Above the threshold the integrand decreases. At the threshold the average of \([v(1-v)]^{-p/2}\) on the central interval is bounded by its average on the full unit interval, by symmetry and monotonicity away from the center. This proves (4).

If the original coordinate side lengths are all at most \(1/2\), they differ by at most a factor of two in this order. Some coordinate has values above \(1/2\) in absolute value, by positive volume. Its original bin has lower endpoint at least \(1/2\) in the reflected orthant. If the longest side is h, this bin has squared width at least \(h/2+h^2/4>h^2\) when \(h\le1/2\). Thus a bin of largest squared width cannot start at zero. Its dyadic endpoints have ratio at most two and \(u_4/l_4\le4\) even after clipping. Now
\(k_4^2=1/y_4+t/((1-t)x_4)\le8/u_4\).
Use (4) with \(p=1\) on the other factors and then (2) to obtain the first constant in (3).

For the coarser cells after signs the original widths in ordinary coordinates are one or \(1/2\). All clipped squared endpoints are multiples of \(1/4\). Apply the convolution inequality
\(\|k_1*k_2*k_3*k_4\|_\infty\le\prod_j\|k_j\|_{4/3}\)
by pairing two \(L^2\) convolutions. With (4) and (2) the result is at most
\(12\,\mathrm B(1/3,1/3)^3 (w_4^3/\prod_{j<4}w_j)^{1/4}\),
which gives the second constant. At \(t=0,1\) the reference itself is recovered.

### 3. An averaged comparison of densities

Take any two smooth positive densities r and p against \(\lambda\) on this cell, extending smoothly to its closure. Write \(\ell=\log(r/p)\). Join the two signed samples by the path with the same signs and squared coordinates z of §2. Its speed is at most \(\delta/(2\sqrt{t(1-t)})\). Indeed for two nonnegative coordinates a and b,
\((a+b)^2\le((1-t)a^2+tb^2)/(t(1-t))\).
Differentiate the square root and sum the squares of the derivatives. Use the fundamental theorem of calculus and weighted Cauchy along the path. Since the speed bound integrates to \(\pi\delta/2\), (3) gives
\[
    E_{\lambda\otimes\lambda}|\ell(w)-\ell(w')|^2
       \le K_0(\pi\delta/2)^2 \int|\nabla\ell|^2 d\lambda.
\]
The gradient is the ordinary spherical gradient. Possible singular speeds at the endpoints are integrable.

Choose any constants \(M_r,M_p\ge1\) with
\(M_r^{-1}\le r\le M_r,\ p\le M_p\).
The sum of the two directed entropies is half the expectation under two p samples of the difference of density ratios times the difference of log ratios. For positive a,b,
\(|a-b|\le(a+b)|\log a-\log b|/2\)
by the hyperbolic tangent bound. Thus
\[
  D(r\Vert p)\le \tfrac12 E_{r\otimes p}|\ell(w)-\ell(w')|^2
      \le K\delta^2 M_r^2 M_p\,E_r|\nabla\ell|^2,\qquad
             K=\pi^2 K_0/8.                                      \tag{5}
\]
The last change of measure uses the lower bound on r once. The constants are coarse. This comparison avoids a supremum of the score itself.

### 4. The actual Wilson weights

Use SEED33b §1 with its **prelabel** histories \(\mathcal H=(B_Y,\text{earlier bits})\), target T a reading of the complementary links \(\Xi\), and link \(w=U_e\) in a level after signs. The target of interest is \(T=\bar X\). The current bit b is a function of w. Set \(X_*=(\Xi,U_{\ne e})\) and let \(S_e\) be the six-staple vector of SEED33. Conditional on \((\mathcal H,X_*)\), w has density
\(h\propto e^{\beta S_e\cdot w}\)
against its current restricted Haar. Let L be the oscillation of this exponent on its cell. Define
\[
 r(w)=E[h(w)\mid T,\mathcal H],\qquad p(w)=E[h(w)\mid\mathcal H],
 \qquad M_r=E[e^L\mid T,\mathcal H],\qquad M_p=E[e^L\mid\mathcal H].
\]
These are actual mixtures with w as the density argument. Jensen and \(e^{-L}\le h\le e^L\) give the bounds in (5). In particular \(M_r^2M_p\le e^{18\beta\delta}\). This deterministic option gives an averaged score comparison with an explicit price even at large cell oscillation.

Let \(\Pi_w\) denote tangent projection, \(P=(\mathcal H,w)\), and write
\[
 X_e=\sqrt\beta\,\Pi_w S_e,\quad
 g_e=E[X_e\mid Y],\qquad Z_e=E[X_e\mid T,Y]-g_e,\qquad
 M_e=E[g_e\mid T,P]-E[g_e\mid P].
\]
The M with index e is a vector. Differentiate the mixtures, using (2) of SEED33 and the conditional density of the other variables after fixing w. The derivative of \(\log(r/p)\) is
\[
       \sqrt\beta\,D_e,\qquad
 D_e= E[X_e\mid T,P]-E[X_e\mid P]=E[Z_e\mid T,P]+M_e .
\]
In particular \(\sqrt\beta Z_e\) is the log likelihood gradient at the complete outer reading, differentiating its fresh-link argument before any cell restriction. The vector \(M_e\) accounts for the induced change in the distribution of the other holes. By (5) and data processing,
\[
 \boxed{\displaystyle
 I(T;b\mid\mathcal H)\le I(T;w\mid\mathcal H)
         \le K\alpha\,E[M_r^2 M_p |D_e|^2],\qquad
                         \alpha=\beta\delta^2 .}                   \tag{6}
\]
The derivation also holds if other links already read in the prefix have been revealed completely, provided the current cell is unchanged and the information fixed in the prefix adds no further condition on w.

For \(\alpha\le1\) there are absolute constants \(C,c>0\) such that
\[
                   I(T;w\mid\mathcal H)
              \le8K\alpha E|D_e|^2+C\alpha e^{-c/\alpha}.          \tag{7}
\]
Here and below this is an actual-history average for a scheduled link. Include deterministic histories with their original probabilities. By SEED33 (3) we have \(E\exp(L^2/(288\alpha))\le2^{3/2}e^{1/4}\). Hence each fixed positive moment of \(M_r,M_p\) is bounded absolutely. If either conditional mean of \(e^L\) exceeds two, the corresponding conditional mean of \(e^L\mathbf1_{\{L>\log(3/2)\}}\) exceeds \(1/2\). Markov and Cauchy bound this event by \(C e^{-c_0/\alpha}\). Also
\[
           |X_e|^2\le12\beta\sum_{f\ni e}c_f,\qquad
           E\exp(|X_e|^2/144)\le 2^{3/2}.                          \tag{8}
\]
Indeed each projected staple has squared length at most twice its incident cost. Use the six incidences and the SEED29 face moment. Conditional Jensen bounds every fixed moment of \(D_e\). Hölder on the exceptional event and \(M_r^2 M_p\le8\) elsewhere prove (7). The bad-event estimate has used unconditional tails only after averaging over the actual pins and target.

### 5. Summing on the original tree

For \(l\ge1\) write
\(I_l=I(T;U\mid B_Y,J_l)\), \(\alpha_j=\beta\delta_j^2,\ \delta_j=4\cdot2^{-j}\), and \(\mathcal F=E\sum_e|Z_e|^2\).
Use \(\alpha_l\le1\). Let \(\mathcal L_j\) be the scheduled bits in the next complete level \(j+1\). In the following sums the indices e,P and \(M_e\) refer to the bit r in that level. Put
\[
   \mathcal M_l=\sum_{j\ge l}\alpha_j
                              \sum_{r\in\mathcal L_j} E|M_e|^2.    \tag{9}
\]
By (7), the chain rule, four occurrences per link per level and conditional Jensen, for every \(\epsilon>0\),
\[
 \boxed{\displaystyle
   I_l\le 8K\left\{(1+\epsilon)\frac{16}{3}\alpha_l\mathcal F
             +(1+1/\epsilon)\mathcal M_l\right\}
                     +C m\alpha_l e^{-c/\alpha_l}.}               \tag{10}
\]
We used \(\sum_{j\ge l}\alpha_j=4\alpha_l/3\). The infinite chain follows from the vanishing entropy tail SEED32 before the label subtraction. Keeping the exact square in (6) is valid as well. The original labeled contribution is exactly \(I_l-I(T;C\mid B_Y,J_l)\). In particular we have made no score differentiation through a clipped physical label.

### 6. Two bounds on the induced term

First, for every \(L_0\ge1\),
\[
       \mathcal M_l\le C m\alpha_l
                                  \{L_0 I_l+e^{-L_0/2}\}.          \tag{11}
\]
Clip \(g_e\) to the ball of radius \(\sqrt{144L_0}\). For a vector bounded by R the squared difference of its means under two laws is at most \(2R^2\) times their relative entropy by duality and Pinsker. Apply this to the two laws of Y given \((T,P)\) and P. Their mean divergence is \(I(T;Y\mid P)\le I_l\) since P refines \((B_Y,J_l)\) inside Y. The difference of conditional expectations is an orthogonal projection, so the squared tail charge is at most the squared norm of the removed part. By (8) and Jensen this costs \(C e^{-L_0/2}\). Twice the sum of the estimates and the geometric series give (11). This permits absorption of the \(I_l\) term for sufficiently small \(m\alpha_l L_0\), at the stated absolute error. For example in (10) take \(\epsilon=1\) and \(L_0=c_1/(m\alpha_l)\) for a sufficiently small absolute \(c_1\) and \(m\alpha_l\le c_1\).

Second, with no supremum over histories, at \(a_l=m\alpha_l\le1/40000\),
\[
                             \mathcal M_l\le C a_l^3 .             \tag{12}
\]
For one scheduled bit condition on \(P=(\mathcal H,w)\). Write V for the other late links. When V is empty \(M_e=0\). Otherwise each of these links has a known dyadic cell of diameter at most \(\delta_j\). The posterior ratio \(\mathfrak r\) of \((\Xi,V)\) given P against the product of its two conditional marginals satisfies
\[
       \|\mathfrak r-1\|_{q,\times}\le C_q\sqrt{a_j},\qquad
                      q=4,8,\quad a_j=m\alpha_j .
\]
The norm takes the product of the **true** marginals at P and then the original P average. This is SEED32b (2) with w fixed, before C. Its proof uses only the product Haar reference on the remaining coordinate cells and the oscillation upper bound with the indicated diameter. Different lengths of the partially read prefixes only decrease that bound. Choosing the representative from the conditional Wilson law restores the unconditional moment when the fixed-link reading is averaged. There is no conditioning of the face bound on an arbitrarily chosen w.

Replace V by any representatives of its cells in \(X_e\) and call the result \(X_0\), a function of \(P,\Xi\). Each staple contains three factors and there are six staples, giving
\(|X_e-X_0|\le18\sqrt{\alpha_j}\).
Also \(\|X_0\|_{8,\times}\le C\) since the sampled \(P,\Xi\) marginal is unchanged. Let \(b_0=E[X_0\mid P]\). In \(g_e=E[X_e\mid P,V]\), the change due to replacement costs at most \(18\sqrt{\alpha_j}\). The remaining difference from \(b_0\) integrates \(X_0(\mathfrak r-1)\) against the conditional \(\Xi\) marginal. Hence
\[
           \|g_e-b_0\|_4\le18\sqrt{\alpha_j}
                 +\|X_0\|_{8,\times}\|\mathfrak r-1\|_{8,\times}
              \le C\sqrt{a_j}.
\]
For the second projection enlarge T to all of \(\Xi\), which only increases the squared norm of the difference. Integrate \((g_e-b_0)(\mathfrak r-1)\) against the conditional V marginal, giving
\[
        \|M_e\|_2\le\|g_e-b_0\|_4\|\mathfrak r-1\|_{4,\times}
                                             \le C a_j .
\]
Substitute in (9) to obtain (12). In particular (10) is bounded by \(C(\alpha_l\mathcal F+a_l^3)\) in this range since the exceptional term there is absorbed by \(C a_l^3\). SEED32 already pays \(O(a_l)\) for the entire tail. Here the cubic term is a separate price for the part transmitted through the other holes, useful only with a good bound on the full score.

## Not done / not checked

**GAP:** Neither (11) nor (12) absorbs transmission for large \(m\alpha_l\). The averaged score comparison (6)–(7) itself has no such area restriction. Keep the label subtraction and initial cost as in SEED32. For \(s=\lceil L_{\rm phys}/a_{\rm mesh}\rceil\) take the cutoff first at fixed issued outer index and then the same outer returns. Coarse-bit information, the remaining terms of SEED16 (15) and the continuum mass gap are unresolved.

## Resume here

For the same tail \(I_l\), telescope by completing one link at a time inside the fixed product of cells. This auxiliary entropy calculation permits a nested sequence of full-link conditional projections. Group later increments of \(g_e\) in disjoint blocks and charge their response to the target by block information. The resulting covariance or exponential moment price must be tested on the true induced law.
