# Scalar normalization and color projection in two reference calculations

## Result and labels

**Conjectured** under the program's convention for paper derivations pending independent review. For the cubic electric marking of YM-R79, any scalar normalization of the one-link temporal kernel that is bounded above still gives a Taylor radius tending to zero at weak coupling on the seed aspect ratio. For a different reference, the linearized SU(2) oscillator model on that cubic torus, global color projection leaves enough low-energy excitations to violate the physical seed threshold even after an optional spatial momentum projection. The first statement concerns a complex interpolation and the second concerns the thermal spectrum of a specified Gaussian model.

## Normalizing the electric kernel

Use the setting of `YM-R79-magnetic-reference.md`. Replace the family by the one-edge kernel (1−z)J+zK/c for any real c>0. At z=1 the scalar cancels from the ratio of the two periodic partition functions. Near zero the normalized parameter is

    t=z/[c+(1−c)z],          H_{m,c}(z)=H_{m,1}(t).

This follows by taking out the scalar 1−z+z/c on every edge and time step. The two powers in the numerator and denominator cancel it identically as a rational-function identity before taking the local logarithm. A nonzero original root or pole t, including infinity when present on the Riemann sphere, maps by 1/z=1−1/c+1/(ct). In particular a scalar can change the positions of the singularities. The first nonconstant coefficient at degree 4m becomes 2 Tr(G^m)/c^{4m} because t'(0)=1/c. Each partition function for the new family still has degree at most nE₀ at period n. The reduced zero count in YM-R79 therefore gives

    R_c ≤ c C [1+log(eβ)/L³]^(9/8) β^(−3/8).

On L=2m and β→∞ with β=O(log m), a radius bounded below by a positive constant requires c to grow at least on the order of β^(3/8). This necessary condition does not establish sufficiency. The finite-group scalar examples in the YM-R73 independent review at `457184e` motivate allowing c to vary.

## Soft modes surviving the color singlet projection

The model here freezes spatial zero modes, imposes the linearized Gauss law on each nonzero momentum, and then projects onto global SU(2) singlets. Space is the periodic cubic lattice of side L=2m, m≥3. For the unit-spacing massless lattice oscillator, the quadratic time action gives cosh ω(k)=1+2 Σ_i sin²(k_i/2). Thus ω_min=2 asinh(sin(π/L)). The six lowest momenta form three pairs ±k. Each pair supplies two independent real sine and cosine modes for each of its two transverse polarizations. There are twelve spatial oscillator species per color. After dividing out the vacuum eigenvalue, every two-particle state in the lowest shell has thermal weight t=exp(−2mω_min)≥exp(−2π).

The rank-two invariant color tensor is δ. Contracting the two creations with δ leaves an arbitrary symmetric pair of species, hence 12·13/2=78 independent singlets. They all occur in the unrestricted thermal trace. With normalized period-m probabilities p_i, one has Σp_i²≤p_vac≤1/(1+78t). Consequently

    H_m ≥ log(1+78 exp(−2π)) > 0.13 > 1/45.

Even if one also projects onto zero total spatial momentum, three opposite-momentum pairs with two choices of polarization for each member supply twelve distinct singlets. One-particle states transform in the adjoint and contain no singlet. With the zero modes frozen, every excited singlet has weight at most t. Let S be the total excited weight relative to the vacuum, so S≥12t. Its sum of squared weights is at most tS. The function (1+tS)/(1+S)² decreases in S for 0≤t≤1. Its value at S=12t decreases in t. In that projected sector,

    H_m ≥ 2 log(1+12 exp(−2π)) − log(1+12 exp(−4π)) > 0.044 > 1/45.

## Evidence and scope

Both bounds follow by exact mode counting and the elementary inequalities above. The free photon and free oscillator comparisons in `YM-Q01-topological-field-theory-and-the-seed.md` and `YM-R13-boundary-information.md` explain the relevance of a massless spectrum. This calculation keeps the residual non-Abelian color constraint explicitly. A comparison between this oscillator spectrum and the compact interacting Wilson transfer on periodic cubic boxes has not been established.
