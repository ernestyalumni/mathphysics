# YM-SEED52b. Dyadic spatial differences and the two-sided trace budget

## Result

Take the actual SEED52 grid with \(m=2^J,\ N=m^3\). For a product Haar wavelet on the grid let V be the product of its three support lengths in grid units, including m for a constant factor. For any combination of the wavelets with \(V\le V_0\), the normalized squared exterior prediction is at most
\[
                  t=\frac{\lambda}{v+\lambda},\qquad
              \lambda=8\cdot96^3\,\varepsilon^2 V_0.                \tag{1}
\]
This is a bound on their entire span. There is no factor N in (1). The exceptional directions have an explicit, geometry-only list. Their fraction is at most \(C(1+\log V_0)^2/V_0\) for \(V_0\ge1\). Their contribution to a trace cannot be discarded on the basis of that fraction.

## Labels

**Conjectured** pending independent review. **Source-claims** for SEED50, SEED51 and SEED52. An author-side reader checked the scale comparison and the normalized trace accounting. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED50-middle-interface SEED51-prediction SEED51b-decrement SEED52-drift
do
    git show a50898cdf:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. The coefficient estimate

Use exactly SEED52 (1)–(2). In particular v is the variance of the locally unpredictable part of one probe, assumed at least \(v_0>0\). Let Z be the isometry on coefficient vectors of length m that extends by zero to length \(2m\) and then takes the unitary Fourier transform. Let W be diagonal there with entries \(W_m(\pi p/m)\) from SEED52 (4). On a line use the orthonormal Haar basis of dyadic half-block differences and the constant. Group terms with the same support length l, including the constant at \(l=m\), and denote the corresponding projections by \(P_l\). Then
\[
                     Z^*WZ\preceq96\sum_l l P_l .                 \tag{2}
\]

For \(l<m\) any vector z at that scale sums to zero on every aligned l-block. Its running sum y within each block has norm at most \(l\|z\|\), by Cauchy–Schwarz, and vanishes at each block end. After zero extension the circular backward difference of y is exactly z. Since \(W_m(t)|1-e^{-it}|\le16\), this proves \(\|WZz\|\le16l\|z\|\). At \(l=m\) the multiplier cap m gives the claim directly. Thus a mixed entry at lengths l and k costs at most \(16\min(l,k)\|P_l a\|\|P_k a\|\). After weighting the norms by square roots of their lengths, the dyadic row sum is bounded by
\(16\sum_{j\in\mathbb Z}2^{-|j|/2}=16(3+2\sqrt2)<96\).
This proves (2).

Tensor the positive form inequality (2) three times. In the notation of SEED52, with \(a_\xi\) the coefficients in this orthonormal product basis, we have
\[
     a^*Ba\le 8\cdot96^3\varepsilon^2
                              \sum_\xi V_\xi|a_\xi|^2 .            \tag{3}
\]
This applies after arbitrary superposition across the retained scales. No simultaneous diagonalization of the Wilson covariance and the Haar projections is assumed. The prediction from any subreading of the common exterior is at most \(a^*Ba\) in squared norm. Divide by the true squared norm \(v\|a\|^2+a^*Ba\) to get (1).

For exact dimension counting put \(n_l=m/l\) for \(2\le l<m\) dyadic and \(n_m=2\). The discarded dimension is
\[
               \sum_{l_1l_2l_3>V_0} n_{l_1}n_{l_2}n_{l_3}.        \tag{4}
\]
The original coefficient map is injective by \(v>0\). Each summand is at most \(8N/(l_1l_2l_3)\). With \(l_1l_2l_3=2^j\) there are at most \((1+j)^2\) ordered triples of exponents. Summing proves the stated discarded fraction. For example \(V_0=\min(m^3,\varepsilon^{-1})\) gives \(t=O(\varepsilon)\) when \(\varepsilon\to0\) and v is bounded below. The discarded fraction vanishes then, including when the cap retains all indices.

### 2. Alignment of the actual middle span

Let W now denote the orthogonal projection in the **true middle measure** onto the n-dimensional span of the chosen combinations of the translated centered scalar probes. It is a subprojection of the common reading P of SEED50. This is a span of linear combinations before the normalization by their Gram. It generally differs from the innovation space in SEED51b.

Let both arm distances be at least \(D=h/8\) as in SEED52. For either true predictor from the middle to the arm, restricted to W, the squared operator norm is bounded by t. The Hilbert–Schmidt square is at most
\[
                             T=\min(nt,N\varepsilon^2/v).          \tag{5}
\]
Indeed if the columns of a coefficient matrix X describe an orthonormal basis of this span in the true law, then \(X^*(vI+B)X=I\). Hence \(XX^*\preceq I/v\), and the sum of the squared predicted norms is at most \(\operatorname{tr}(X^*BX)\le N\varepsilon^2/v\). Here \(\operatorname{tr}B=N\|b_0\|_2^2\). In particular this trace estimate retains the diagonal budget without replacing every entry by the largest retained volume.

For the controlled centered products A,C of SEED50 use the two normalized operator errors \(\eta_\pm\) of SEED51b and put
\[
   t_\pm=\min(1,(\sqrt t+\eta_\pm)^2),\qquad
   T_\pm=\min(nt_\pm,(\sqrt T+\sqrt n\,\eta_\pm)^2).
\]
For the left prediction \(AW\) and right prediction \(C^*W\), these are upper bounds on the operator and Hilbert–Schmidt squares respectively. With the two positive Gram filters of SEED50, now using \(D_{\rm G}=A^*A,\ E_{\rm G}=CC^*\) and \(D_\alpha,E_\gamma\) for their filtered versions,
\[
   \|\sqrt{D_\alpha}W\sqrt{E_\gamma}\|_{\rm HS}^2
                  \le p_W=\min(t_-T_+,t_+T_-).                     \tag{6}
\]
Use \(D_\alpha\preceq D_{\rm G}\), \(E_\gamma\preceq E_{\rm G}\), and the operator norm on one side and Hilbert–Schmidt norm on the other. At zero approximation error this can be as small as \(O(N\varepsilon^4 V_0/v^2)\) as an upper bound, still an **absolute** cost.

The resulting full first-mask comparison from SEED50 is
\[
 \begin{split}
 G\le{}&3\zeta+\left(\sqrt{p_W}
       +\|\sqrt{D_\alpha}(P-W)\sqrt{E_\gamma}\|_{\rm HS}
       +\rho\sqrt{d_\perp e_\perp}\right)^2\\
       &+\alpha\operatorname{tr}E_{\rm G}
                              +\gamma\operatorname{tr}D_\alpha .  \tag{7}
 \end{split}
\]
The symbols \(\zeta,\rho,d_\perp,e_\perp\) are exactly the centering price, corner correlation cap and two complementary traces of SEED50. The \(P-W\) part includes the orthogonal remainder within the translated span and everything in I outside that span. The unretained coefficient vectors from (4) need orthogonalization against the retained ones in the true Gram to represent this remainder. The displayed triangle inequality includes possible reinforcement between all three terms.

### 3. Why axial reflection and a local boundary size alone leave planes

Here is a positive finite control with **different interactions**. It allows a frequency on only one coordinate plane to survive. On the same size torus take spins \(\sigma_x=\pm1\) with ferromagnetic nearest-neighbor weight \(\exp(J_0\sum \sigma_x\sigma_y)\) along time and any nonempty subset A of the three spatial axes. Omit couplings in the remaining directions. At every site include a second sign \(z_x\) with conditional probability \((1+\theta z_x\sigma_x)/2\), \(0<\theta<1\), independently given the spins. The law is positive, translation invariant and site-reflection positive for every axis by the two-half conditional factorization. Use the centered \(z_x\) at the grid centers as probes and the entire two-sign field for boundary observations. Disjoint boxes have the same conditional independence and boundary property as in SEED52. The individual drift norms are at most \(\theta\) by conditional expectation, and the residual variance is at least \(1-\theta^2\).

Distinct fixed transverse coordinates index independent connected components. At each finite size choose \(J_0\) so the probability of any disagreeing coupled edge is at most \(\delta<1/2\). For example the bound \(2^{|\Lambda|}e^{-2J_0}\) follows by comparison with an all-aligned state on a torus of \(|\Lambda|\) sites. Within a component all spin correlations are then at least \(1-2\delta\).

In each grid component average over the \(K=m^{|A|}\) active spatial slots with coefficients \(1/\sqrt K\). Across components use arbitrary coefficients of squared sum one. The resulting normalized-coefficient probe has variance at most \(1-\theta^2+\theta^2 K\) by conditional independence of the z signs. A single spin in each corresponding component on a common distant time plane, combined using those same transverse coefficients, has variance one and inner product with the probe at least \(\theta\sqrt K(1-2\delta)\). Thus the relative predicted square from that plane is at least
\[
             \frac{\theta^2K(1-2\delta)^2}{1-\theta^2+\theta^2K}.
\]
For one active spatial axis this permits arbitrary transverse oscillation with a constant in just the active direction. For three active axes it permits full volume reinforcement. The test does not rely on a singular measure or vanishing local innovation variance. It shows why removing all exceptional directions would require input beyond the used local norm, range and axial reflection assumptions. It does not assert this behavior for the Wilson field.

## Not done / not checked

**GAP:** No small bound on (7) as a whole. Even the tracked term needs an absolute comparison on the issued volumes if N is large. The weak-coupling decrease of \(\varepsilon\) on its own need not dominate the number of patches. The physical test still uses the actual coupling and spacing with cutoff first and the same outer returns. No later-mask or continuum conclusion is drawn.

## Resume here

Seek an estimate for the surviving low spatial averages using an additional property of the Wilson law, keeping the local drift and the scalar variance normalization. In particular distinguish the fully coherent average from modes that are constant along only one or two directions.
