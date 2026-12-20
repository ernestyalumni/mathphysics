# YM-LEM8m — Flat covariant holonomies and twisted exact-flux localization

Proposed analytic result, December 19, 2026. Depends on LEM8h (`a70342e2e`), with finite alias checks recorded at `14b461a0c`, and the Gaussian layer/collar estimates LEM8/LEM8b. Paper only. Independent review required.

The total-scale linear exact-flux projection and the uniform noncompact curvature kernel construction extend to the Gaussian fluctuation geometry about any flat SU(2) torus background, uniformly in its commuting holonomies, including their approach to central values. The extension uses twisted boundary Fourier modes, not an artificial lower bound on the charged mode's smallest momentum. The result applies to a quadratic Wilson Hessian at a flat background and to an additional globally curvature-convex noncompact model in that fixed covariant linear geometry. It does not extend a compact Wilson law with nonflat fields.

## 1. Trivialize a flat periodic background on the cover

Let U^0 be a periodic flat SU(2) link field on the fine hypercubic torus of side M=LN, L=2^k. Every plaquette is identity. Lift it to the lattice universal cover, where there is a parallel frame h(x) with

```
h(x) U^0_(x,mu) h(x+e_mu)^(-1)=I .
```

One obtains h by transport from a base point; flatness makes transport independent of contractible path. By periodicity,

```
h(x+M e_j)=H_j h(x),
```

where H_j is the based holonomy along the j-th torus generator. These H_j commute, since the flat field defines a representation of the abelian torus fundamental group. They can therefore be simultaneously conjugated into a maximal torus of SU(2).

Write a tangent link field in the convention U_(x,mu)(epsilon)=exp(epsilon a_(x,mu)) U^0_(x,mu). Its expression in the parallel frame is b_(x,mu)=Ad(h(x)) a_(x,mu). Under a torus period it satisfies

```
b_(x+M e_j,mu)=Ad(H_j) b_(x,mu).
```

The same twisted rule applies to site gauge tangents and plaquette fluxes in their base frames. In these variables the flat-background covariant site differential and covariant curl are the ordinary differences and signed plaquette sums on the cover, acting on twisted fields. Their Euclidean norms are unchanged by the orthogonal frame rotations. In particular the quadratic Wilson action at a flat background is beta times the ordinary twisted Maxwell energy, up to the fixed Lie algebra norm convention: the plaquette has linear variation db, and expansion of the Wilson trace at the identity gives its quadratic norm. The constrained real energy quotient is again identified with the exact twisted plaquette flux subspace. Nulls, including harmonic flat directions where present, are removed.

Nontrivial holonomies do not in general eliminate all constant zero modes: every SU(2) holonomy family lies in a common Cartan and its neutral adjoint direction is periodic. The charged directions described below can have a small but nonzero quasi-momentum, or return to zero when all adjoint holonomies become trivial.

## 2. Linearized averaging at the flat background

In the parallel frame the background links and all contractible path transports are identity on the universal cover. For the root-to-root path map its derivative is the sum of the fine link tangents on the path. For the projected average of the source (Definition projavg, main.tex around 32941), in a block tree gauge all its sixteen path values equal identity at the flat background. The derivative of its relative Lie-algebra projection at identity is the identity on Lie algebra tangents. Differentiating P_root exp(mean Pi_g(P_root^(-1)P_x)) therefore gives the average of the path differentials: the root derivative cancels the same derivative inside the relative paths. The cutoff-log average similarly has the ordinary logarithm derivative at equal paths.

Choose a tangent tree gauge with the scalar gauge variation zero at block roots and canceling the inside tree tangents. It can be chosen equivariantly with the same torus twists block by block. In that gauge the tree portions of the rooted paths have zero variation, leaving the length-two straight path sums from the sites in the block. Thus the derivative of the averaged map is the source's V^(1) in this gauge. Without that tangent gauge choice the physical coarse curvature derivative is the same, because the ordinary block average maps a fine gradient to the coarse gradient of its block mean (source Lemma straightpaths(ii), which also holds on equivariant twisted site functions by telescoping). Gauge covariance of the group map at its roots gives the same physical independence of the representative.

The coarse flat background has the same holonomies H_j across its torus period, expressed as identity links on the cover with twisted boundary. Repeating the linear gauged averages therefore gives exactly the total straight-path average of length L on physical tangent curvatures, as in LEM8h Section 1: its map C_L is the average of the L-by-L fine curvature squares from the sites in a block. No claim is made that the full nonlinear projected average composes away from a flat background.

## 3. Twisted Fourier aliases and the zero mode

The commuting adjoint transformations Ad(H_j) are simultaneously diagonalizable over the complexified Lie algebra. Their eigenvalues in each common color component are unit phases e^(i phi_j). For SU(2) these give a neutral real line with all phi_j=0, and two conjugate charged complex lines with opposite phases (or three periodic colors at central holonomies). In a fixed component the fine and coarse momenta are respectively

```
q_j=(2pi m_j+phi_j)/(LN),
theta_j=(2pi n_j+phi_j)/N .
```

Represent each theta in [-pi,pi]^4. The L^4 fine aliases of that coarse momentum are exactly q_r=(theta+2pi r)/L, r in {0,...,L-1}^4, up to 2pi periodicity. Choose the same cell alias basis L^(-2) exp(i q_r·s) as LEM8h. The twisted ordinary curl, the alias matrix D(q), and the normalized C_r coefficient of the total curvature average are unchanged as functions of these momenta. The twists change only the sampled theta values on the coarse torus.

If theta!=0 in a component, the fine exact low alias and the coarse exact flux each have dimension three, and C_0 is invertible between them with the uniform sinc bound. A charged theta may approach zero as the holonomies approach the center or as N grows, but LEM8h solves for its low alias in terms of high exact aliases and never divides by the low curl denominator. The exact graph projection formula and its analytic strip bounds therefore remain uniform as theta tends to zero. At theta=0 the low fine curl is zero, the coarse exact flux is zero, and by the cochain identity all high exact fluxes map to zero. The graph formula agrees with the sum of their high projections exactly as before. This also handles the neutral color and the fully periodic adjoint limit; no limiting projection at the singular ordinary low exact space is assumed.

The source Whitney curvature lift J_L, scalar filter T and total C_L satisfy the same identities on twisted arrays. One can either evaluate their local equivariant stencil formulas on the cover or use the shifted Fourier grid. In particular R_L^flux=J_L T^(-1) remains an exact right inverse of C_L on ambient arrays and maps exact to exact, with the same uniform norm and cell-moment bounds.

## 4. Uniform block kernels and curvature Hessian

For each color the infinite cell-symbol analytic projection of LEM8h is unchanged. A twisted finite-torus kernel is its periodization with unit complex phase factors: the discrete Fourier transform on a shifted grid reproduces the Fourier coefficient sum over lifts of the cell displacement, with phase e^(i phi·m) or its inverse according to Fourier sign convention. Thus the absolute block-operator row and column moment bounds follow from the same positive exponential majorant, independently of phi. The conjugate color components give real operators on the original adjoint field. The finite number of components and orthogonal site frame transformations cannot introduce a volume or holonomy factor.

Consequently the total linearized Gaussian effective form about a flat background has the same uniform curvature comparison Q_c<=S_k<=256 Q_c on its twisted physical quotient, the same exponentially local curvature kernel representation (with the corresponding shifted-grid evaluation), and the same constrained exact total-fiber projection estimate. The bounds follow also directly from the C_L contraction and R_L^flux right inverse of LEM8h; one need not compare with a periodic scalar zero-mode prescription.

More generally assume a *new real noncompact* model on the fixed covariantly exact flux space with smooth potential, Hessian represented by a flux kernel satisfying the global curvature coercivity and exponential fine moments of LEM8h. The kernel may mix the color directions and depend on configuration; after the local orthogonal frame rotations it still has the same norm bounds. The twisted constrained flux projection Pi is fixed, independent of configuration. Thus one may use the same ambient extension

```
A_ext=L_z I+Pi K(a)Pi+lambda(I-Pi)
```

of the conditional fiber vector covariance operator. The deterministic cell weight is scalar in each cell, so the weighted block bounds and force-covariance formula of LEM8h apply verbatim, uniformly in the flat holonomies. It follows that its total coarse effective curvature Hessian has the same uniform coercivity and exponential coarse-block moments.

For the polynomial end-layer estimate, on a fitting box choose a flat trivialization of the box and its active plaquette bases on the cover. Its constrained fluctuations are supported in that box, so the completed temporal square and Hardy-coordinate argument of LEM8b is identical in this local orthogonal frame, even if a periodic seam lies in a particular coordinate representation of the box. The exterior kernel row/column moments use the same torus metric, retained under frame rotations. The collar lift/screening and noncompact convex all-function arguments likewise use local stencils or covariantly transformed equivalents. Their constants do not require an adjoint holonomy bounded away from the center. Any stated tower assertion here concerns this fixed flat covariant *linear* geometry.

## 5. Obstruction at nonflat background

For a nonflat connection ordinary path transport is not independent of the path, and the covariant discrete curl of a covariant gradient is generally a plaquette-curvature commutator. Thus its image does not give the fixed exact cochain quotient used in the alias graph. Moreover at a nonstationary nonflat field the additive link-coordinate Hessian is not required to kill the first derivative of a nonlinear gauge orbit: invariance of the action along that orbit has also the acceleration term paired with the action gradient. The global compact Wilson potential includes both this nonlinear geometry and the Haar measure and has no global smooth uniform curvature floor in the flat real quotient. Small-curvature chart control and conditional chart removal/escape cannot be replaced by evaluating the flat Gaussian symbol at shifted momenta.

This note isolates flat holonomy as a situation where the uniform total-scale *linear* localization does survive, including charged quasi-zero momenta. It gives no compact Wilson coarse Hessian theorem about fluctuating nonflat backgrounds and no physical mass-gap claim. A separate calculation is needed to control perturbations in genuine covariant background curvature with constants compatible with the desired scaling.

## Review request

Check that the frame convention gives the stated twist and simultaneous adjoint phases, that the linearized projected path average agrees with the total cochain map modulo physical coarse gradients, and that the shifted-grid alias normalization and theta=0 treatment use the same exact graph projection of LEM8h. The phase-weighted periodization affects only the summands by unit factors. The global noncompact extension requires the same full-real-quotient Hessian assumptions; the quadratic result alone cannot infer them for the compact theory.
