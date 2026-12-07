# Absolute critical prefactor for the periodic SU(2) Wilson transfer

## Result

Fix a rectangular four-dimensional torus with all extents at least two. Let W be its number of spacetime sites and D′ the product of the positive eigenvalues of its scalar periodic nearest-neighbor graph Laplacian. Normalize the electric Wilson density to have unit Haar integral, and use the shifted nonnegative isotropic Wilson action. As β→∞ with these extents fixed, the full untwisted trace obeys

    Z₀ = W^(3/2) β^(3/2) [log β + O_box(1)] / [2^(9/2) √π (D′)³].

This determines the bounded term in the complete temporal cover cost and the absolute scales of all nonzero temporal center twists. At the periodic seed aspect L=2m, after first taking β→∞ at each fixed box and then L→∞, H_m−(3/2)log β−log log β approaches 8.3765869662…, and β^(3/2)log β times the single-plane twist ratio approaches 0.00431419432…. The thermal aspects and the order of limits are part of these statements.

## Labels

**Conjectured** for the paper proof of the compact critical prefactor and its physical consequences, with the leading coefficient and the single-sheet amplitude independently re-derived. The fixed-box remainder below is an author extension. **Reproduced** for the integer gauge-chart and Hodge checks, local tree-gauge ratios, the four seed-aspect scalar determinant comparisons, and the outward-rounded products. The localization uses the YM-R81 action comparison and the YM-R83b largest-radius estimate on r≥η. YM-R83b supplies the reduced four-holonomy coefficient. The sphere argument below derives the local constant separately. YM-R83c supplies the nonzero-flux projective saddle. YM-R83e gives an independent one-cell bound on its twisted numerator.

## Evidence

### Which configurations supply the logarithm

Write δ=β⁻¹ᐟ² and h₀=(2π²)⁻¹, the density at the origin of probability Haar in the unit-sphere exponential coordinates exp(iX·σ). At fixed W there are 4W links and W vertices. The transfer normalization is J_β^(−3W) times the shifted link integral, with J_β∼h₀(2π)^{3/2}δ³. Work with distinct positive oriented links and extents at least two.

The flat based holonomies commute. The singular locus consists of 16 central holonomy choices for four directions, each lifting to one full vertex-gauge orbit in link space. A flat center-valued link cocycle carries the identity-background orbit isometrically onto any one of these orbits without changing the action or Haar measure.

Only arbitrarily small fixed neighborhoods of these orbits contribute to the leading logarithm. To see this, use the tree coordinates of YM-R81 and its comparison S≥c[Σ dist(Y_e,F_e)²+Σ|Im W_i×Im W_j|²]. On the complement of the stated neighborhoods either an ordinary chord has a fixed positive distance from its seam target, or the largest imaginary radius of the four seam holonomies exceeds a fixed positive η. Otherwise every chord is close to an appropriate central representative in that gauge. The first alternative has exponentially small integral. The second has O_η(δ⁶) for its four-holonomy integral by the maximal-radius star estimate of YM-R83b on r≥η. After all other chord integrations and electric normalization this is O_η(δ⁻³). It vanishes relative to the δ⁻³log(1/δ) term. All constants in this localization refer to a fixed lattice.

### An anchored gauge chart and constant link logarithms

Use vertex gauges g_x with g at a selected basepoint fixed to I. Equip vertex and link Lie algebras with the unweighted product Euclidean metrics. At the identity background let d₀ be the ordinary vertex difference. Decompose the edge Lie algebra orthogonally into its gradient image, its direction-wise constant component, and divergence-free edge fields v with zero spatial *and temporal* mean in each direction. Here “mean” means the sum over all W spacetime vertices of the edge component in that direction. Let a_i∈ℝ³ denote the ordinary value of the constant link logarithm in direction i. Use the chart

    U_{x,i} = g_x exp[i(a_i+v_{x,i})·σ] g_{x+i}⁻¹.

The derivative at a=v=0 is the direct sum of the pinned gradient, the constant embeddings and the identity on v. The anchored group acts freely. At the identity-background orbit the chart is one to one in g, and its derivative is invertible at every g by gauge invariance. One common small product neighborhood works around the compact anchored gauge group. Indeed any sequences with coincident images and both transverse coordinates tending to zero have subsequences approaching the same anchored group element and then lie in a single inverse-function neighborhood. The image contains an open neighborhood of the orbit. There is no global gauge quotient of the constant color vectors in this chart; their common orientation is integrated. Center translation supplies the same coordinates and volume for all 16 singular orbits. Choose the constant-link chart radius below π/(2 max_i N_i) and shrink further for injectivity and positivity of the transverse Hessian. The constant link angle π/N_i already gives holonomy −I in direction i. These choices depend on the box.

On the section g=I, translation invariance of the *full* action implies ∂_v S(a,0)=0 for all constant a. Each derivative with respect to a link logarithm at (a,0) is independent of its site for any fixed direction, and each v has zero site sum. This is an exact stationarity condition even when the four constant link values do not commute. At the origin, the Hessian on v is d₁* d₁ for the ordinary plaquette curl, with no zero modes. In fact each nonzero scalar momentum has three transverse spacetime polarizations, each in three Lie algebra colors. Smoothness and fixed finite volume make the v Hessian uniformly positive on a neighborhood of a=v=0.

Write q=9(W−1)=dim(v). Choose a fixed sufficiently small product of balls about a=v=0 and integrate v with its orthonormal measure. The result uniformly in the retained a is

    e^(−S(a,0)/δ²) δ^q [(2π)^(q/2) j(a,0)/√det S_vv(a,0) + o(1)],

where j is the smooth positive chart Jacobian after integrating g. Taylor expansion in v around its stationary value, followed by v=δw, gives this statement. A uniform quadratic lower bound dominates the tails in w and all remainders are uniform on the compact a range. Changing the fixed chart radii only affects the previously controlled complement. The smooth amplitude can be bounded between its central value times 1±ε by taking the a range small. After the leading asymptotic at that fixed range, let ε tend to zero. This avoids demanding a quadratic approximation uniform in the noncommuting constant directions.

### Gaussian determinants and the critical integral

In exponential-normalized vertex tangent coordinates, the pinned scalar gradient has squared volume factor equal to one cofactor of Δ₀. This is D′/W because the normalized zero eigenvector is constant W⁻¹ᐟ². With three colors the gauge Jacobian is (D′/W)^{3/2}. The compact anchored gauge group has metric volume h₀^{−(W−1)}. The constant embedding a→(a_i)_x has squared norm WΣ|a_i|² and thus Jacobian W⁶ for its twelve real coordinates. The ambient link probability measure contributes h₀^{4W} at the identity-normal directions. Left and right translations preserve the ambient metric along the entire gauge orbit. The nonzero transverse Gaussian determinant contributes (D′)^(−9/2), since the positive spatial-temporal difference eigenvalue at each nonzero momentum occurs nine times on v. These are all metric-volume factors in the anchored chart.

On its constant section the action has the exact expression

    S(a,0)=2W Σ_{i<j} |Im exp(i a_i·σ) × Im exp(i a_j·σ)|².

Every orientation at every site occurs once. The map a_i→Im exp(i a_i·σ) has derivative the identity at zero. In YM-R83b the normalized Haar density of each imaginary vector at the origin is π⁻², counting both real signs of its quaternion. Therefore its four-holonomy result A₄(x)∼(2/π²)x⁶ log(1/x) gives for flat Lebesgue measure on the present central chart

    ∫ da exp[−S(a,0)/δ²] ~ 2π⁶ (2W)⁻³ δ⁶ log(1/δ).

For each small fixed chart, the radius outside a still smaller centered neighborhood pays O(δ⁶) by the same star estimate. Thus the smooth change-of-variables density may be replaced by its value at zero for the limit ratio. The chart covers only one central background, whereas the density π⁻² includes both real halves of an unrestricted quaternion. The conversion here is from that unrestricted density to Lebesgue measure, before multiplying by the 16 distinct gauge orbits.

Combining the factors gives the critical coefficient in the δ convention:

    16 × h₀ × (2π)^(−9/2) × W⁶ × (D′/W)^(3/2)
       × (D′)^(−9/2) × 2π⁶/(2W)³
      = W^(3/2) / [2^(7/2) √π (D′)³].

This multiplies δ⁻³log(1/δ). Since log(1/δ)=½ log β, the coefficient for β^(3/2)log β is K W^(3/2)/(D′)³ with K=1/[2^(9/2)√π].

### A fixed-box relative error bound

The preceding small-neighborhood estimate proves a relative o(1). A radial decomposition yields a quantitative bound. Write the four imaginary link vectors as a 3×4 matrix Y=rΩ with Ω on the unit sphere S¹¹ and put x=δ/√(2W). The polynomial f(Ω)=Σ_{i<j}|Ω_i×Ω_j|² vanishes on the rank-one submanifold M={n sᵀ: n∈S², s∈S³}, with (n,s) and (−n,−s) identified. The map is locally isometric for the product metric, so vol M=4π³. Its six-dimensional normal space inside S¹¹ at n sᵀ consists of N with nᵀN=0 and Ns=0. In frames with n and s on their first axes, the linearized 2×2 minors are precisely these six coordinates. Thus f is |N|²+O(|N|³) in normal coordinates, uniformly along compact M.

For 0<η≤1 the angular integral is

    ∫_{S¹¹} exp(−f/η²) dΩ = 4π⁶ η⁶ + O(η⁷).

In a fixed normal tube rescale N=ηu. The smooth volume density differs from its zero-normal value by O(|N|). Both the action and its quadratic part are bounded below by c|N|², so their exponential difference after rescaling is bounded by Cη|u|³ exp(−c|u|²). The complement pays exp(−c′/η²). The six Gaussian directions contribute π³.

Integrate first over a fixed centered Y-ball of radius R inside the chart. The part of the chart outside this ball costs O_box(x⁶) by the largest-radius estimate. The region r<√x has volume O(x⁶). For √x≤r≤R take η=x/r². The leading angular term integrates to 4π⁶x⁶ log(R/√x), and the angular error integrates to O(x⁷ ∫ r⁻³ dr)=O(x⁶). A smooth amplitude differing by O(r) from its central value costs another O_box(x⁶), since the radial measure is bounded by Cx⁶ dr/r here. This accounts for the chart factor and the local change from a to Y. The unweighted local integral is 2π⁶x⁶ log(1/x)+O_box(x⁶).

The same Taylor and Gaussian-difference estimate in v gives the previous transverse integral a uniform O_box(δ) error inside its brackets. Its contribution relative to the leading singular term is O_box(δ). The electric normalizer has the same or better relative accuracy by one-link Laplace expansion. Together with the localized complement O_box(δ⁻³), this proves the O_box(1) inside the logarithmic bracket of the result. It gives an upper bound of order 1/log β for the relative error. A limiting additive constant and a generic nonzero correction of order 1/log β remain unproved.

### Separate small-complex checks

On the one-site four-torus, which is used here only as a normalization control, the shifted integral is exactly A₄(δ/√2) and there are three electric normalizers. Consequently Z₀=A₄(δ/√2)/J_β³ has the stated coefficient with W=D′=1. This check uses no nonzero-mode Gaussian Jacobian.

Doubling that control only in time gives a second check. In temporal root gauge there are six spatial link variables, three per slice, and one final holonomy. Near each central background remove its seam signs. Split the final holonomy between the two time bonds by its local square root. Write the three pairs of spatial logarithms as a_i±v_i/2. This linear change has unit Jacobian and exchanging the two slices fixes v=0. At the origin the temporal action on v is Σ|v_i|², so its nine-dimensional integral gives π^(9/2)δ⁹. The new constant temporal per-link angle is half the root holonomy angle, giving a Jacobian eight. The constant action doubles from the one-site control; its critical integral is multiplied by 2⁻³. Relative to the one-time case the three extra spatial Haar densities and three extra electric normalizers therefore give the coefficient ratio 2^(−9/2)×8×2⁻³=√2/32. The periodic scalar Laplacian has W=2 and D′=4, for which W^(3/2)/(D′)³ is the same number. The ordinary finite boxes in the table use positive extents at least two.

Both one-cell and two-slice geometries have extent-one self-loops and serve as out-of-hypothesis controls. The two-slice Gaussian calculation above is by hand. The original integer identity for it evaluates only the final arithmetic.

An independent normal-form calculation fixes a spanning tree exactly to I. Each remaining chord retains Haar probability. At the origin let P send an edge field to its chord values after subtracting the unique pinned vertex gradient that cancels its tree values. Choose columns C spanning the constant link fields and independent integer plaquette boundaries V spanning their coexact complement to gradients. The tree-gauge chart is the tree projection of the same translation-stationary section. Its linearized matrix per color is T=[PC,PV]. With B the curl restricted to chords, the normal Hessian in the V coefficients is G=(BPV)ᵀ(BPV), since curls annihilate gradients. These coordinates need no separate gauge-orbit metric factor. The extra 3(W−1) chord Haar densities cancel the extra electric normalizers and transverse Gaussian powers relative to one site. The square of the full coefficient ratio to one site is

    [det(TᵀT)/det G]³ / W⁶.

The final W⁻⁶ comes from squaring the critical integral's W⁻³. On 1×1×1×2 the determinant pair (256,512) gives ratio √2/32. On 2×2×1×1 two different trees both give (2²²,2³⁰), hence ratio 2⁻¹⁸. Here W=4 and D′=4·4·8=128. The second control distinguishes the powers of W and D′ because D′≠W². The comparison evaluates relative local coefficients and shares the one-site absolute normalization.

### Complete cover and absolute electric-flux amplitudes

Define H_m=2 log Z₀(m)−log Z₀(2m) on the same spatial box. Write D′_m for the scalar periodic determinant with its zero mode omitted and D_t for the determinant with antiperiodic time on the same spatial lattice. The periodic spectrum on 2m time steps is the union of the periodic and antiperiodic spectra on m steps. Thus D′_{2m}=D′_m D_t. Write L for the spatial side, ω for the single spatial scalar dispersion with cosh ω=1+2Σ_i sin²(π k_i/L), and

    Φ_n(L)=∏_{k≠0} tanh²(n ω_k/2).

The scalar periodic circle's nonzero determinant at zero spatial momentum is n², and its antiperiodic circle determinant is 4. Factoring nonzero momenta into 2(cosh(nω)∓1) therefore gives D_t/D′_m=4/[m² Φ_m(L)]. Combining the two temporal trace coefficients at spatial side L=2m yields

    lim [H_m−(3/2)log β−log log β] = log(2^(9/2)/√π)−3 log Φ_m(L).

Let r₁=Z_B(m)/Z₀(m) for one specified temporal plane B on the short box. Its three possible plane choices on a spatial cube have the same value. The formula below gives the amplitude for one such choice. For this twist, YM-R83c gives the normalized twisted trace limit 2/(D_t D_q D_{q+t}), where q is the associated spatial sign vector. Its last two determinants combine to the periodic doubled-time box with spatial sign q. At L=2m that box is a hypercube. Comparing its determinant with the untwisted pseudodeterminant in the direction of the newly inserted sign gives D′_{2m}/(D_qD_{q+t})=(L²/4)Φ_{2m}(L). Hence

    lim β^(3/2)log β · r₁ = (√π/8) Φ_m(L)² Φ_{2m}(L).

The corresponding amplitudes for two and three temporal sheets use the consecutive scalar ratios of YM-R83c. These limit amplitudes are dimensionless. Each limit displayed so far in this section takes β→∞ at fixed L,m. The cover offset has O_box(1/log β) additive error. The rescaled sheet amplitude has O_box(1/log β) relative error because the rank-two twisted numerator has a compact smooth minimum set with positive normal Hessian and hence relative error O_box(δ) by the same Gaussian estimate. On the extent-one control YM-R83e independently brackets 64Z₁ between 0.99437527 and 1.00566015 at β=10⁸, with limit one. This checks the one-cell numerator. The absolute untwisted prefactor K still has no independent finite-β numerical validation.

In the ordered large-box limit Φ_m becomes ∏_{j∈ℤ³, j≠0}tanh²(π|j|/2), and Φ_{2m} becomes ∏tanh²(π|j|). The zero momentum is excluded in each. The summable dispersion bound and rigorous positive logarithmic series are the same as in YM-R83c, now with integer untwisted momenta and cutoff 12. The scale-dependent intervals below are rounded centers; full outward bounds are stored in the evidence.

| L=2m | Cover offset | Single-sheet amplitude | Two-sheet amplitude | Three-sheet amplitude |
|---:|---:|---:|---:|---:|
| 4 | 19.303545947 | 0.000002542611 | 0.000001457157 | 0.000001009765 |
| 8 | 12.344367598 | 0.000299049096 | 0.000198459416 | 0.000157141993 |
| 16 | 9.069552937 | 0.002703869820 | 0.001838908929 | 0.001488435666 |
| 32 | 8.534746177 | 0.003877517666 | 0.002651686931 | 0.002156906901 |
| 64 | 8.415388243 | 0.004202696218 | 0.002877941191 | 0.002343764905 |
| ∞ | 8.376586966 | 0.004314194322 | 0.002955613637 | 0.002407981352 |

### Replaying the checks

From `ledger/evidence/YM-R83d/`, with the neighboring `YM-R83c/` evidence directory present, run

    python3 tree_normal.py
    python3 critical_jacobian.py
    python3 critical_products.py
    python3 amplitude_crosscheck.py

The tree-gauge program computes the two local ratios above from integer incidence matrices and preserves repeated self-loop terms. The gauge-chart program selects an independent set of integer curl columns, constructs the entire anchored chart Jacobian on a two-dimensional and two four-dimensional periodic grids, and verifies its determinant using independent metric Gram factors. It also lifts the harmonic kernel directly in the Hodge matrix to check the power of D′. The last program separately verifies all four L=4 values using integer scalar graph determinants, including the anchored untwisted cofactor. The interval and integer routes share the same K. Their agreement tests the scalar determinant products. No script independently computes K.

## Not done / not checked

The O_box(1/log β) relative bound has no controlled dependence on the box. A two-β difference quotient for β^(−3/2)Z₀ has error O_box(1/log(β₂/β₁)) and targets the coefficient if the logarithmic separation diverges. Convergence for a fixed β₂/β₁ would require additional control. The constants give the exact proposed endpoint of a fixed-box experiment; the infinite-size entries are subsequent limits of those endpoints. They do not give an absolute twist ratio or mass gap on the physical running trajectory.
