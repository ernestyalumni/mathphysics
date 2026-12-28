# YM-SEED71qvf. A charged visible obstruction on the actual radial layer

## Result

Use the radius r, B, S, m and X of SEED71qvc and the actual normalized overlap of SEED71qvd with odd \(h\ge16(1+6\beta)\log s\), on an interval strictly inside the active j arc. For all sufficiently large \(\beta,s\) where this fits, there is a real X-measurable function g with the following properties.

* It transforms as S under site gauges, including the sign convention for the connector representative. It is odd under every active layer center flip. Its definition is independent of the initial axes.
* Almost surely \(g^2=1\).
* Uniformly in the initial axes n, and also at the independent Haar average,
\[
  \boxed{\quad E_{\mathcal E_n}|g(x)+g(y)|^2\le C e^{-cs} .\quad}         \tag{1}
\]

Thus SEED71qvd (8) fails on the full charged gauge-covariant class even for the true weighted updates. This does not estimate the signed projection of S onto this example or the size of m. We use only the visible data. The construction relies on two-dimensional transverse curvature measurements at adjacent levels, an estimate of their relative rotation, and the signs of the actual longitudinal links.

## Labels

**Conjectured** pending independent review. **Source-claims** for SEED8b, SEED41e, the chart and the normalized matched law. Author-side readers supplied the two-dimensional Fourier scaling, conditional failure estimate and contour moment argument. The PI emphasized the gauge covariance, edge-pattern tie rule and endpoint domination. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED8b-growing SEED41e-odds SEED71-actual-pins SEED71c-sign SEED71qvc-radial-response SEED71qvd-normalized-overlap SEED71qve-axis-test
do
    git show d62c83a1f:"$N/YM-$f.md" | grep -n '^#'
done
~~~

### 1. Estimating a projective transport from two transverse sheets

Here and in §§2–3 fix a positive integer w **before** the regulators. We will use \(w=1\) for (1). Denote by \(V_x\) the actual straight j transport of length w based at x. Fix two directions transverse to j, numbered 1,2 in this local argument. At the two ends use only links in these directions, on the two parallel two-dimensional sheets. There is a projective reading \([L_x]\) on these sheets such that, for any prescribed \(p_0>0\), on a sufficiently spaced deterministic grid,
\[
  \Pr\Big(\min_\pm |V_x\mp L_x|>1/8
                \text{ at all }x\in D\Big)\le p_0^{|D|}               \tag{2}
\]
for every deterministic subset D. Spacing, required margins and lower thresholds on \(\beta,s\) can depend on \(p_0,w\) only. These are ordinary Wilson probabilities. The reading is covariant in \(SO(3)\) at the two endpoints. All quaternion norms are chord norms.

Take a real smooth even bump \(\psi_1\) on the open unit square, positive near zero, even separately in each coordinate, and \(\psi_2(x)=x_1\psi_1(x)\). Denote the positive two-dimensional lattice Laplacian by \(A_2\). For large integer R use 12-face coefficients on either sheet, with coordinates relative to its center,
\[
 h_a(x)=c_a(R^2 A_2)^3\psi_a(x/R)/\sqrt{\log R},\qquad
 c_a=\sqrt{2\pi}/\|\nabla(-\Delta_{\mathbb R^2})^3\psi_a\|_2 .
\]
Use the two color vectors obtained by summing the coefficients times
\(\sqrt\beta\,\Im U_f\) transported to the sheet center by signed coordinate paths within the sheet. Form a positive orthonormal frame by Gram–Schmidt with the third column the cross product.

Write the frames as \(E_0,E_w\). Take \(\operatorname{Ad}_{L_x}=E_0E_w^{\mathsf T}\), with any measurable quaternion lift. Degeneracy of the two vectors has probability zero for the chosen R. Indeed the squared cross product is real analytic in a finite number of links and is not identically zero by the positive success event below, which requires nondegeneracy. Equivalently two based plaquette axes on disjoint faces incident to the center provide a fallback almost surely. We compare the vectors in one frame by applying \(\operatorname{Ad}_{V_x}\) to the far pair **only for analysis**. Thus the paths for all four vectors are j first, then 1,2.

Use the infinite-lattice projection \(\Pi\) onto the curl range closure from SEED8b. In the Gaussian comparison of these twelve components the colors decouple. For the same bump at separation \(d=0,w\) the covariance per color is
\[
 \int_{\mathbb T^2}|\widehat h_a(k)|^2\, \kappa
        \int_{\mathbb T^2}\frac{\cos(d u)}
                    {\kappa+\lambda(u)+\lambda(v)}\,du\,dv\,dk ,
 \quad \lambda(u)=2-2\cos u,\quad
           \kappa=\lambda(k_1)+\lambda(k_2),                         \tag{3}
\]
with normalized torus differentials. This is the 12 diagonal entry of the Fourier curl projection. The two bumps have zero mixed covariance by parity. At \(d=0\) the inner integral is
\((4\pi)^{-1}\log(1/\kappa)+O(1)\) at small \(\kappa\), by comparison with the continuum denominator on a fixed disk. The integrated difference of those denominators' reciprocals is bounded since the numerator of the difference is \(O((u^2+v^2)^2)\). Inserting \(1-\cos(wu)\) gives a bound \(w^2/2\) instead.

Consequently the variance tends to one and the difference between variance and cross covariance is \(O_w(1/\log R)\). Indeed set \(k=\xi/R\), use \(R^2\kappa\to|\xi|^2\) and \(R^{-2}\widehat{\psi_{a,R}}(\xi/R)\to\widehat\psi_a(\xi)\) for the sampled bump \(\psi_{a,R}\), and apply Plancherel with measure \(d^2\xi/(2\pi)^2\). Repeated lattice differences give \(C_N(1+|\xi|)^{-N}\) bounds on that scaled transform for every N, and the logarithm divided by \(\log R\) costs at most \(C(1+|\log|\xi||)\). The limiting Gaussian vector therefore has law \((G_1,G_2,G_1,G_2)\) with independent standard three-dimensional normals. The nondegenerate frame comparison succeeds almost surely in this limit.

### 2. A simultaneous error estimate in the true law

Here are the details transferring (3) to (2). Use boxes of radius \(C R^3\) about the specified centers, with \(R>w+5\), separated so that no plaquette touches two free boxes. Free all links anchored in these four-dimensional boxes and condition on their shared exterior \(\mathcal H\). This is a proof of an unconditional bound. In particular we leave the internal transverse inputs of the observations free in this step.

For each coefficient h on one sheet or its translate, use the lazy walk decomposition of SEED8b §§2–3 with walk cutoff \(R^3\),
\[
  h=d_1v+d_2^*z+e,\quad
  \|e\|_1\le C/(R\sqrt{\log R}),\quad
  \sum_y(1+|y|^2/R^2)(|v(y)|+|z(y)|)\le C R^3 .
\]

Indeed \(\|h\|_1\le CR^2/\sqrt{\log R}\), \(\|h\|_2\le CR/\sqrt{\log R}\), \(\|h\|_\infty\le C\). For the error move six differences onto the four-dimensional walk, costing \(CR^8(R^3+1)^{-3}/\sqrt{\log R}\) by SEED8b (4). In the weighted sum use one difference up to \(R^2\) steps and seven above, summing
\[
 C(1+(k+1)/R^2)\min(R^2(k+1)^{-1/2},R^8(k+1)^{-7/2})
\]
over k. The covariance substitution error \(\|e\|_2\|h_b\|_2\) is now \(O(1/\log R)\).

For one free box let H denote the twelve components in the common frame, and \(C_R\) their Gaussian comparison matrix. For some deterministic probability weights \(w_f\) on local faces write
\(D_x=\sum_f w_f E[\beta(1-\Re U_f)\mid\mathcal H]\),
with the offsets translated to x. The conditional characteristic function satisfies
\[
 \left|E[e^{i\xi\cdot H}\mid\mathcal H]
                    -e^{-\xi^{\mathsf T} C_R\xi/2}\right|
 \le C(|\xi|+|\xi|^2)\left(\frac1{\log R}+\frac{R^5}{\sqrt\beta}\right)
                    (1+D_x).                                        \tag{4}
\]
We give the counts for this application of SEED41e §§2–3. Vary the links in direction v in the common frame. The root path to a varied tail avoids the link or ends in its inverse, so this is Haar divergence free. The cochain and all incidence faces are strictly inside the box. Put \(a_f=\sqrt{\beta(1-\Re U_f)}\). A framed link at y deviates from 1 by at most \(\sqrt{2/\beta}\) times a sum of \(O(1+|y|)\) such variables by coordinate interchanges.

Compare \(H_a\) to the scaled variation of the action. The e term costs \(C\|e\|_1\) in coefficient sum after replacing each \(a_f\) by one. Applying \(d_2\) to the framed curvature cancels the linear curl and leaves products of two link deviations. This costs \(C\sum |z(y)|(1+|y|)^2/\sqrt\beta\). In the action derivative the incidence error times a scaled face costs \(C\sum |v(y)|(1+|y|)/\sqrt\beta\). In the derivative of another component divided by \(\sqrt\beta\), the direct incidence error uses this last bound times \(\|h_b\|_\infty\), and the frame commutators cost \(C\|v\|_1\|h_b\|_1/\sqrt\beta\) since a path uses any given edge at most once. Thus every nondeterministic error is bounded by a polynomial of degree at most two in the \(a_f\) with nonnegative coefficients totaling \(O(1/\log R+R^5/\sqrt\beta)\). Bound linear terms and products by constants and squares. Normalizing their coefficients over the fixed number of components gives weights valid for all \(\xi\). Haar integration by parts against the exponential at \(t\xi\) gives its conditional mean derivative equal to \(-t(\xi^{\mathsf T} C_R\xi)\) times that mean plus an error bounded by the right side of (4). Integrate on \([0,1]\) using positivity of \(C_R\). This proves (4).

Choose a smooth compactly supported test \(0\le\chi\le1\) supported on nondegenerate pairs of frames with aligned projective error strictly below \(1/8\). Such a test can have expectation above \(1-p_0/4\) at the limiting Gaussian by inner regularity and continuity of Gram–Schmidt there. Its argument is the twelve common-frame components. The projective distance used here is precisely \(\min_\pm|V_x\mp L_x|\) since the far frame has been rotated by the true V.

For sufficiently large R the finite Gaussian expectation exceeds \(1-p_0/2\). Integrate (4) against the absolute Fourier transform of \(\chi\). The conditional failure probability is bounded by
\[
     p_0/2+C_\chi(1/\log R+R^5/\sqrt\beta)(1+D_x).
\]
For \(N=|D|\ge1\) set \(\overline D=N^{-1}\sum_{x\in D}D_x\). Conditional Jensen, convexity in the weights and SEED41e (3) give
\[
 E\exp(N\overline D/2)\le 2^{3N/2},\qquad
                   \|\overline D\|_N\le (2/\mathrm e)2^{3/2}.
\]
The translated faces are distinct across boxes for every one offset. Conditional independence holds by the Wilson factorization. Bound the product of the N failure probabilities by their arithmetic mean to power N. Taking the \(L^N\) norm of the mean and first enlarging R, then \(\beta\), proves (2). No independence of the conditional prices is used.

### 3. Relative signs on a grid

Take a square grid of \(n_0\) by \(n_0\) vertices in one sheet, spacing a fixed integer L larger than twice the required box radius plus four. The inputs for fitting signs are only the two sheets. Along edge xy use the observed transverse paths A and D from x to y at the lower and upper levels respectively. Define \(J_{xy}\) by
\[
                J_{xy}=\operatorname{sgn}
                    \langle L_x,A L_y D^{-1}\rangle .
\]
At a zero, take the sign of the first nonzero inner product using \(I L_x,J L_x,K L_x\) in turn with \(I,J,K\) the three pure unit quaternions of the lower frame at x. Use fixed edge orientations. This tie rule preserves covariance under both gauge changes and lift sign changes.

Let \(\tau_x\) be a true closest lift sign relative to \(V_x\). If both endpoints are good in (2) and \(|V_x-A V_y D^{-1}|\le1/4\), then \(J_{xy}=\tau_x\tau_y\) since the signed lifts are within \(1/2\) of each other after that transport. The strip exception requires
\(\sum_{f\in xy}(1-\Re U_f)>1/(32Lw)\) by telescoping the \(Lw\) elementary faces and Cauchy. Strips for distinct grid edges use distinct faces. Hence simultaneous strip failures on k specified edges cost at most
\[
             (2^{3Lw/2}e^{-\beta/(64Lw)})^k=b^k
\]
by SEED41e (3). Here and below all-set bounds are probabilities under the ordinary joint law.

Among any l prescribed erroneous edges, either at least \(l/2\) have strip failures or at least \(l/8\) of their at most \(2l\) endpoint vertices are bad, by vertex degree four. Therefore
\[
 \Pr(J_{xy}\ne\tau_x\tau_y\text{ on every specified edge})
                \le 2^l b^{l/2}+4^l p_0^{l/8}\le p^l.                \tag{5}
\]
Take any sufficiently small absolute p, choosing \(p_0\) first, then R, L and the lower thresholds on \(\beta,s\). All these choices are fixed before s grows.

Fit signs \(z_x\) by minimizing the number of disagreements \(z_xz_y\ne J_{xy}\), breaking ties lexicographically on the vector of **disagreement bits**. The grid is connected, so this specifies z up to one common sign. On changing the input lifts by local signs the same disagreement patterns are feasible in the same order. The fitted lifts \(z_x L_x\) therefore transform as the transports \(V_x\), up to one common sign.

Write \(N=n_0^2\). With probability at least \(1-Ce^{-c n_0}\), a common sign makes \(z_x=\tau_x\) on at least \(9N/10\) vertices. To see this, consider the cut of the signs \(z_x\tau_x\). In the dual grid take a separate stub for each boundary edge. The dual degrees at squares are even. Decompose the cut by a fixed rule into edge-disjoint simple cycles and paths between stubs. Each such contour is a cut by itself since it meets the perimeter of every grid square evenly, and these squares generate the cycle space. Flipping one side is an admissible change to z. Along that contour it changes the fitted edge products to the true ones. Thus at least half the edges on the contour must be erroneous by minimality. For a prescribed family simultaneously present the edges are disjoint, so (5) and a union over choices give probability at most \((2\sqrt p)^{\sum l}\), with l the contour lengths.

The smaller side of a length l cut has at most \(w_l=\min(l^2,N)\) vertices. If \(l<n_0\), all rows without horizontal cut edges and all columns without vertical cut edges carry the same sign by intersection. At most \(l^2\) vertices escape these rows and columns. Multiplying the cuts oriented on their smaller sides gives the original error spins up to a common sign. Their minority therefore has size bounded by \(W=\sum w_l\) over the selected contours. There are at most \(4N\,3^{l-1}\) possible contours of length l by directed nonbacktracking walks. Expand the product for \(e^{W/n_0}\) in subsets of present contours. The joint bound and \(w_l/n_0\le l\) give
\[
 \log E e^{W/n_0}
     \le\sum_{l\ge1}4N3^{l-1}(2\sqrt p)^l(e^{w_l/n_0}-1)
     \le (4n_0/3)\sum_{l\ge1} l^2(6\mathrm e\sqrt p)^l
     \le n_0/20 .
\]

This proves the claim by Markov. Also the chance that more than \(N/10\) vertices fail (2) is at most \(2^N p_0^{N/10}\). Outside both exceptions at least \(4N/5\) fitted lifts have dot product at least \(1-1/128\) with the true transport after one common sign. Consequently
\[
              \left|\sum_x\langle z_x L_x,V_x\rangle\right|>N/2    \tag{6}
\]
except with probability \(C e^{-c n_0}\). The test needs no guarantee at any particular root of the grid.

### 4. A charged test using only X

Use \(w=1\) and coordinates \((x_j,t)\) with t the original time. The other two spatial coordinates are zero on the following path from the negative contact of K to its positive contact,
\[
 (0,0)\to(-r,0)\to(-r,-r)\to(s-1+r,-r)\to(s-1+r,0)\to(s,0).
\]
The first and last parts are P paths. The other links have anchor distance exactly r, counting a reverse link by its positive anchor. This uses \(s/4\le r\le s/2\) and the one-bit geometry of SEED71 §1. There is no wraparound. At \(t=-r\) take transverse sheets in the remaining two spatial coordinates. Use a square grid starting at their origin, extending in their positive directions to at most \(s/2\) with fixed spacing L, so \(n_0\asymp s\). The local transverse neighborhoods have room since \(r\ge s/4\) and the radius is fixed. All measured links on these sheets are at distance r and are in X. All j bonds used on the grid at an active step are actual rails.

For each step in the chosen h-interval use §§1–3 separately. Select the common lift sign so that the sum in (6) is positive, using the actual observed j edges for V. At a tie orient by the first nonzero dot among the individual comparisons including the same three frame directions as in §3.

Replace that step on the path by the oriented fitted lift at the grid origin. Let D be the resulting open transport and set
\[
            g(X)=\operatorname{sgn}
                        \Re\left(D\,\kappa([K])^{-1}\right).        \tag{7}
\]
A spare raw vertical edge on the first time leg is used exactly once in D and in none of the fitting inputs or K. Conditional on all other raw links its law has a positive density against Haar, so a zero in (7) is null.

At every step the sign choice in (6) removes the residual ambiguity of the fit. Under a site rotation the fitted origin lift transforms by the gauges at the two endpoints, since all the dot products are invariant up to the common sign. Consequently D transforms exactly as K. If the connector sign changes by a factor \(\epsilon\), then the canonical representative transforms as K times that additional factor, so g also changes by \(\epsilon\). This includes a center step anywhere across the active arc. On an interval step such a flip leaves the transverse fit fixed and reverses its final orientation. Thus g belongs to the charged gauge class. In particular at fixed initial axes, conditional on the orbit of the common-parity discrete phase shifts in SEED71qs, g has zero mean. The shift \(h\mathbf1\) stays in this orbit and acts as the product of h center steps, preserving the observed measure and reversing g since h is odd. Here the orbit retains the phase differences, first phase residues, axes, relative integer parities and off-rail observations.

Under the **pure phase update** \(T_q\) of SEED71qvd only the longitudinal inputs change, each by chord at most \(\pi/h\). The entire fitted array up to common sign stays fixed. The sum in (6), computed with the same choice of common sign, changes by at most \(N\pi/h\). Thus if (6) holds on all h steps and \(h>2\pi\), the updated g equals its original value **for every tag and initial axis**. The unmodified pieces of D and the chart representative do not read a moving input. The probability of exception is at most \(Ch e^{-c n_0}\) before the matched update.

On the retained sublaw of the matched update the restoring gauge \(G_{-q}\) reverses S and therefore g. The successful sublaw at each endpoint is dominated by the Wilson law by SEED71qvd, including after tag-dependent restoration. Therefore
\[
          E_{\mathcal E_n}|g(x)+g(y)|^2
               \le 4Ch e^{-c n_0}/Z .
\]
This gives (1), absorbing \(h\le s\) into the exponential and using \(Z\ge1/2\) for large s. It uses no lower bound on matched transition probabilities, connectedness of the matched support or uniform phase approximation. In particular vanishing of the coarse conditional mean is compatible with exponentially small weighted energy.

## Not done / not checked

**GAP:** The example controls the operator tested on a visible scalar with the correct charge. The extra property of \(m_r\) as an inward conditional prediction has not been imposed on g. Even a perfectly stable visible sign could have zero correlation with S. No lower or upper on the actual terminal prediction, full-mask estimate or continuum assertion follows.

## Resume here

Test a comparison retaining the inward prediction. The transverse estimation in §1 also works for each fixed transport length w with thresholds depending on w. For a band with both entire transverse planes disclosed, test whether one can propagate the center itself from the inner to the outer reading.
