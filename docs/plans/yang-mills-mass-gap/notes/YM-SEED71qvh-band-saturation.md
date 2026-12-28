# YM-SEED71qvh. The full transverse planes can reveal the band signs

## Result

Take the true one-bit geometry and the conditional comparisons of SEED71qvg. There are absolute constants \(c_0,C_0,c,C>0\) with the following property. For one band of width w, assume
\[
               1\le w\le c_0\beta^{1/7},\qquad s\ge C_0 w^3 .        \tag{1}
\]
Given the supplied transverse end planes and the orbit of its inner chart inputs, one can estimate the actual member sign \(\epsilon_i\) from either radial observation \(U_i\) or \(V_i\) with error at most \(C\exp(-cs/w^3)\). The estimates are odd under flipping just the respective radial data at the selected step. Consequently, at the true law of the conditioning data,
\[
             E(1-A_i)+E(1-\lambda_i^2)
                          \le C\exp(-cs/w^3).                        \tag{2}
\]
In particular both tests in SEED71qvg (1) saturate on the logarithmically running family if **all** band widths satisfy (1). This includes the width-one conditioning on three-dimensional spin systems and also widths diverging as a power of the coupling. It gives no lower estimate for the original posterior without these supplied planes.

## Labels

**Conjectured** pending independent review. **Source-claims** for the radial geometry, disintegration, local Wilson calculation and joint strip estimates below. An author-side reader supplied the two-side grid decoding argument. The PI suggested checking the effect of the extra transverse planes. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED8b-growing SEED41e-odds SEED71-actual-pins SEED71qub-ambient SEED71qvf-charged-obstruction SEED71qvg-band-comparison
do
    git show afc265106:"$N/YM-$f.md" | grep -n '^#'
done
~~~

### 1. Three-dimensional frames at the two ends

Write \(T_x\) for the true length-w positive j transport starting at a transverse site x at the lower end of the band. We need only the following **ordinary joint** estimate. For any prescribed small \(p_0>0\) there is a projective estimate \([L_x]\) reading just the two transverse planes with
\[
      \Pr\big(\min_\pm |T_x\mp L_x|>1/8
                        \text{ at every }x\in D\big)\le p_0^{|D|}     \tag{3}
\]
for deterministic sets D within a common lift with room for the free boxes and with separations at least \(L=C_1 R^3\), for an integer \(R=K w\). Here \(K,C_1\) are fixed large integers and (1) allows the thresholds to depend on the prescribed \(p_0\). Take all boxes within the injectivity margin of the torus, with pairwise separation measured periodically.

Use the construction of SEED71qvf §1 on three-dimensional transverse planes. In the three transverse coordinates take the 12 orientation, a smooth bump \(\psi_1\) even in each coordinate and positive near zero, and \(\psi_2(x)=x_1\psi_1(x)\). Both have support in the open unit cube. Use the two coefficients on each plane
\[
                h_a=R^{-1}(R^2 A_3)^3\psi_a(\cdot/R),
\]
with \(A_3\) the positive transverse lattice Laplacian. For each sum of scaled imaginary plaquette vectors use transverse paths in coordinate order. Form the two orthonormal frames and take their relative rotation as before. Only for analysis rotate the far vectors to the common frame by the actual \(T_x\), giving paths first along j, then transverse. A degenerate pair counts as failure.

In the Gaussian comparison the colors decouple and the bumps have zero mixed covariance by reflection in the first coordinate. Per color the covariance at distance \(d=0,w\) is given by SEED8b §4 with multiplier
\[
 \frac{\kappa_{12}}{\sqrt{\kappa(4+\kappa)}}e^{-d\omega},\qquad
 \kappa=\sum_{l=1}^3(2-2\cos k_l),\quad
 \kappa_{12}=\sum_{l=1}^2(2-2\cos k_l),\quad
 \omega=2\operatorname{arsinh}(\sqrt\kappa/2).
\]
For either bump the variance converges to the strictly positive integral of
\(|\xi|^{12}|\widehat\psi_a(\xi)|^2(\xi_1^2+\xi_2^2)/(2|\xi|)\)
against \(d^3\xi/(2\pi)^3\). Indeed after rescaling \(k=\xi/R\) the coefficient transform divided by \(R^2\) converges to \( |\xi|^6\widehat\psi_a(\xi)\) with arbitrary power decay by repeated differences. The multiplier is at most \(C|k|\), and \(1-e^{-w\omega}\le Cw|k|\). This also bounds the difference from the cross covariance by \(Cw/R\). Consequently as K increases, uniformly for \(w\ge1\), these Gaussian vectors converge weakly to a common pair of independent nondegenerate three-vectors repeated at both ends.

### 2. Joint strip budget and the conditional comparison

Free all links in the disjoint four-dimensional boxes used for D, conditioning on their shared exterior \(\mathcal H\) as in SEED71qvf §2. We give the improvement in the error term that permits (1). All observations inside these boxes, including transverse links, are free in this proof. Set \(N=|D|\ge1\).

Use as elementary costs the squared quantities
\[
        a_{\mathcal R}^2=(\beta/l)|1-U_{\partial\mathcal R}|^2
\]
for straight unit-width strips of length \(l\ge1\), including elementary faces. For any one strip offset used inside the boxes,
\[
            E\exp\left(c_2\sum_{x\in D}a_{\mathcal R+x}^2\right)
                                                   \le C_2^N.       \tag{4}
\]
In the common frame along its long coordinate, the chord is the length of the difference of the two transverse link values. It is the norm of an interval sum of the ambient increments in SEED71qub (1). Place the seam outside these intervals. For the grid used below the entire construction lies in lifted coordinate ranges of length less than a period in every direction. More generally the sign convention on the interval can be fixed by reversing both sides, and it suffices here to impose the common-seam condition in (3). The rows for a fixed offset after division by \(\sqrt l\) have disjoint crossing supports and unit norm. The determinant bound at a fixed small multiple of \(\beta\) gives (4). This uses no conditional version of the strip bound.

In the signed coordinate tree a framed edge at y differs from identity by at most a sum of at most three strip chords of lengths at most \(C(1+|y|)\). Move the appended edge over each later coordinate run in turn, then merge on its own axis. A swap with a whole run produces one conjugated strip, also for a reversed run. Write
\(F=\sqrt\beta\,\Im U_f^{\rm framed}\).
Counting coefficients with each \(a_{\mathcal R}\) set to one, the edge error costs \(C\sqrt{1+|y|}/\sqrt\beta\) and a scaled face deviation costs one.

For the cube term in SEED8b use the exact identity for the six face holonomies, with their incidence signs and transports to one corner. For example order the six increasing paths from that corner to its opposite by the hexagon of permutations, swapping adjacent axes each time. The ratio of each path to the next is a conjugated face or its inverse, with prefix length zero or one. The six ratios multiply to identity and the orientations are the cube boundary up to common reversal. In the framed links, discarding the conjugations costs products of a prefix deviation with a face chord, and linearizing the product costs only products of two face chords by unit norms. Taking the imaginary part and scaling gives this bound on the coefficient sum for \(d_2 F(y)\),
\[
                         C\sqrt{1+|y|}/\sqrt\beta .                \tag{5}
\]
All errors are dominated by nonnegative polynomials of degree at most two in the strip variables. In particular we did not charge two macroscopic path deviations in (5).

For each h above, the lazy decomposition \(h=d_1v+d_2^*z+e\) of SEED8b (3) at walk time \(R^3\) gives
\[
 \|e\|_1\le C/R,\qquad
 \sum_y (1+|y|^2/R^2)(|v(y)|+|z(y)|)\le C R^3,\qquad
 \|v\|_\infty\le C\sqrt R .
\]
The last assertion sums \(C(k+1)^{-1/2}\|h\|_\infty\) for \(k<R^3\) using \(\|h\|_\infty\le C/R\). Translation by w costs only a constant in the weighted bound.

Now the argument of SEED71qvf (4) applies with bound
\[
 C(|\xi|+|\xi|^2)(R^{-1/2}+R^{7/2}/\sqrt\beta)(1+D_x),\qquad
 D_x=\sum_{\mathcal R}p_{\mathcal R}
                 E[a_{\mathcal R+x}^2\mid\mathcal H],              \tag{6}
\]
for deterministic probability weights on the strip offsets. To check the powers, the covariance error is at most \(\|e\|_2\|h_b\|_2=O(R^{-1/2})\), and the scaled e term costs \(C/R\). The cube and direct incidence terms use (5) and the framed edge estimate respectively, summing
\[
 C\beta^{-1/2}\sum_y\sqrt{1+|y|}(|v(y)|+|z(y)|)\le C R^{7/2}/\sqrt\beta .
\]
The direct test term also has the factor \(\|h_b\|_\infty\). The test frame commutators sum over paths of length \(O(R)\) and cost
\(C\beta^{-1/2}\|h_b\|_1 R\|v\|_\infty\le C R^{7/2}/\sqrt\beta\).
Haar divergence and box containment hold as in SEED71qvf. Bounding mixed products by half the sum of squares gives the asserted weights in (6).

By (4) and Jensen,
\(E\exp(c_2\sum_{x\in D}D_x)\le C_2^N\).
The \(L^N\) norm of \(N^{-1}\sum_x D_x\) is bounded by an absolute constant. Apply the same smooth success test, Fourier integration and conditional product estimate as in SEED71qvf §2. First choose K large for the Gaussian and \(R^{-1/2}\) errors, then \(c_0\) small for \(R^{7/2}/\sqrt\beta\). This proves (3).

### 3. Two known sides of a rectangular grid

For a fixed band use each of the two distances \(d=r-1,r\) separately. Work in the transverse plane of time and one inactive spatial coordinate z, holding the remaining spatial coordinate at \(\lfloor s/2\rfloor\). Use the rectangle
\[
          -d\le t_{\rm time}\le0,\qquad
          \lceil s/4\rceil\le z\le\lfloor3s/4\rfloor .
\]
Divide each axis into \(\lfloor\text{length}/L\rfloor\) intervals of length L except for the final one of length in \([L,2L)\). Take \(C_0\) large enough in (1) so both numbers of intervals are comparable to \(s/L\), all required boxes fit and common seams exist. The two transverse end planes of the j band contain all comparison paths and frame inputs even away from this rectangle.

At time zero, each length-w j transport lies in G, along its time-zero face and possibly the outward lead. The chosen representative of \(J_i\) gives its value up to the same \(\epsilon_i\) for all these vertices. This is because it crosses the chosen step exactly once. At time \(-d\) the actual transports are known from the radius-d reading, since all their j anchors have that distance. Write \(L_x\) on the two sides for these representative and actual transports, respectively. At remaining vertices use any lifts of the estimates (3) on the supplied planes. Let \(\tau_x\) be the closest sign to \(T_x\), so \(\tau_x=\epsilon_i\) on the inner side and 1 on the outer.

Take \(J_{xy}\) as in SEED71qvf §3 using the two supplied transverse transports along each grid edge. If both projective endpoints are good, an error \(J_{xy}\ne\tau_x\tau_y\) requires a rectangle chord larger than \(1/4\). The rectangle has sides w and \(l\in[L,2L)\). Split it into w straight unit-width strips of length l. By telescoping and Cauchy, the sum of their squared chords divided by l must exceed \(1/(32wL)\). In each of the two grid directions, distinct grid edges use disjoint sets of these crossing pairs. SEED71qub (1) as in (4) therefore gives a joint bound for k prescribed rectangle failures of one direction,
\[
             \exp(Cwk-c\beta k/(wL)).
\]
This is at most \(b^k\) with b arbitrarily small by decreasing \(c_0\) in (1), since \(L=C_1K^3 w^3\). As in SEED71qvf (5), among l erroneous edges either \(l/8\) vertices are bad or at least \(l/4\) rectangle errors have one orientation. A union bound gives
\[
 \Pr(\text{all l specified edges erroneous})
                  \le 4^l p_0^{l/8}+2\cdot2^l b^{l/4}\le p^l       \tag{7}
\]
for a prescribed sufficiently small p. No assumption is made on the conditional law of the end planes at this step.

### 4. Decoding the member sign

Minimize the number of disagreements of edge products with \(J_{xy}\) over vertex signs constrained to be \(+1\) on the outer side and constant on the inner side. Take the sign on the inner side as output. Break ties by the lexicographically first **edge disagreement vector**, with fixed edge order. The output is then unique by connectivity and the outer convention.

Flipping the radial input at the chosen step negates every outer \(L_x\). Edge comparisons transform by the product of those endpoint signs, including ties by the transverse frame convention of SEED71qvf §3. If needed use two based transverse plaquettes with disjoint links for the tie frame, noncollinear almost surely. Flipping all fitted spins except those on the outer side preserves each disagreement bit for the new comparisons. Thus the decoder is odd under this change.

If the output is wrong, the ratio of fitted to true vertex signs is constant and opposite on the two designated sides. The dual disagreement edges of these two spin configurations have even degrees at the squares. There are no stubs on the two constant sides and an odd number on each of the two free sides. Hence there is a simple dual path connecting the free sides, of length at least \(c s/L\). Every edge on the path is a discrepancy between the fitted and the true edge products. The path alone is a cut because it meets every elementary square evenly. One can flip the side away from the outer boundary while keeping both constraints. Minimality forces at least half the path edges to be erroneous in (7). There are at most \(C(s/L)3^l\) such paths of length l by starting on one free side. Thus the error is at most
\[
               C(s/L)\sum_{l\ge c s/L}(6\sqrt p)^l
                                      \le C'e^{-c' s/w^3}.         \tag{8}
\]
This estimates the sign itself on the two designated sides. A majority result over the whole rectangle would not establish it.

### 5. Consequences for both comparisons

Denote by R and V the two unit sign decoders using distances \(r-1\) and r, and by e the sum of their ordinary failure probabilities. They are respectively functions of \((H,J_i,U_i)\) and \((H,J_i,V_i)\). Projection gives \(E(1-A_i)\le E|\epsilon_i-V|^2\le4e\). Testing the conditional odd operator on these two signs gives
\[
      \lambda_i\ge |E[RV\mid H,J_i]|,\qquad
      E(1-\lambda_i^2)\le 4\Pr(R\ne V)\le4e.
\]

This proves (2). There are at most s bands. At \(\beta\asymp\log s\) the sum of the bounds in (2) is smaller than any fixed inverse power of s under (1). Therefore \(E\prod_i A_i\to1\). The actual enlarged sign prediction in SEED71qvg (2) saturates. For **every** threshold \(d_*>0\) with \(s d_*\to\infty\), Markov gives
\[
 \Pr(1-\prod_i\lambda_i^2\ge d_*)
          \le d_*^{-1}\sum_i E(1-\lambda_i^2)\longrightarrow0.
\]
The reverse criterion consequently also fails throughout this width range.

## Not done / not checked

**GAP:** The estimates use additional data in SEED71qvg. They do not prove saturation for the true radial reading alone. They also leave open an operator test tailored to the actual inward function in place of a worst-case odd norm. The proof requires complete end-plane access for the frame and edge comparisons. It does not cover a band with only its transverse boundaries at physical distance and no fine intermediate planes. There is no continuum inference.

## Resume here

For a positive signed upper bound one needs a different input, for example a width above the recovery range, or a comparison that does not disclose a chain of transverse planes. Separate the raw inward prediction from the charged-class obstruction of SEED71qvf.
