# The first physical SU(2) Hamiltonian band through second order

## Result

For each periodic cubic spatial lattice L≥5, consider the strong-electric limit of the continuous-time SU(2) Hamiltonian in YM-R98. Put u=bB. The first physical excitation above the vacuum at u=0 has dimensionless energy 6 and multiplicity N=3L³, one normalized fundamental Wilson character per spatial plaquette. To second order its vacuum-subtracted hopping matrix in that basis is −11I/840−A/168, where A joins plaquettes sharing a link. The zero-momentum scalar branch gives the lowest gap,

    B(E₁−E₀) = 6 − (71/840)u² + O_L(|u|³).

The coefficient is exactly independent of L. A separate explicit remainder bound below has volume dependence. It cannot be used as a uniform thermodynamic perturbation series.

## Labels

**Conjectured** for the paper derivation, pending independent review. **Reproduced** for the exact compact-character integrals, finite torus incidence classes and full Fourier blocks in the supplied checks. **Inconclusive** for a convergent expansion with an L-independent radius and for the four-dimensional continuum.

## Evidence

### 1. Physical electric band

The dimensionless Hamiltonian is K+uV with K=−Σₑ Δₑ/2 acting on the site-gauge-invariant part of product Haar L², and V=−Σₚχₚ/2. Here χₚ is the unnormalized fundamental character of the plaquette holonomy. The normalized half trace in the Wilson action is χₚ/2. A nontrivial link of representation dimension d costs (d²−1)/2 in K. The support of a gauge invariant spin network has no degree-one vertex, since that vertex would need an invariant in a single nontrivial representation. Its support therefore contains a cycle. The shortest cycle at L≥5 has length four and is elementary. Energy 6 requires exactly that cycle, with the two-dimensional representation on every edge. Unique invariant pairings at its degree-two vertices give exactly the normalized trace function χₚ. Distinct plaquettes are orthogonal by changing the sign of one unshared Haar link. The vacuum is the constant and every higher level is at least 7.5. For L=4, straight winding loops have length four too, so that case is excluded.

Let P be the projection onto these N states. PVP=0 by link-sign parity. Three distinct elementary plaquettes cannot form a closed mod-two surface; a plaquette's four edges would require four distinct neighbors, as distinct elementary plaquettes meet along at most one edge. Any repeated plaquettes leave a single nonempty boundary. Similarly two distinct unordered pairs of distinct plaquettes cannot have the same mod-two edge boundary. Since K commutes with every individual link-center flip, the electric resolvent preserves each boundary signature even though the magnetic perturbation does not.

### 2. Cancellation of the extensive vacuum energy

The second-order vacuum shift is −Nu²/24: the norm-one intermediate χₚ costs 6 and the matrix element is −1/2. The band operator before vacuum subtraction is PVQ(6−K|Q)⁻¹QVP, Q=1−P. Acting on χₚ, a term −χᵣ/2 creates the following intermediate states.

| Relation of r to p | Electric energies | Squared norms before the factor 1/4 | Contribution to the diagonal |
|---|---|---|---:|
| r=p | 0 and 16 | 1 and 1 | 1/60 |
| One shared link | 9 and 13 | 1/4 and 3/4 | −1/21 |
| No shared link | 12 | 1 | −1/24 |

Indeed χₚ²=1+χ_{3,p}. The adjoint loop has four links of cost 4 and norm one. On a shared fundamental link the two factors decompose into dimensions 1 and 3. Choose orientations so that the shared variable enters as U and U⁻¹. Its Haar integral is χ(AB)/2, where A and B are the two remaining paths. Those paths have disjoint links and independent Haar holonomies. The scalar projection has squared norm 1/4 and total product norm is one. Each of the other six links costs 3/2. If the plaquettes have disjoint links, all eight links remain fundamental, even when the paths meet at a vertex.

Each plaquette has twelve distinct neighbors sharing one edge. Subtracting the vacuum energy changes the diagonal to 1/60+1/24+12(−1/21+1/24)=−11/840. For p≠q the common parity signatures permit only the two ordered ways to meet: the same intermediate product χₚχ_q or the two squares χₚ²,χ_q². For the squares only the vacuum overlaps: their adjoint loops are mutually orthogonal. This contributes +1/24 between every pair of distinct plaquettes. It cancels the −1/24 disjoint product coefficient exactly. The surviving nearest-neighbor hopping is 1/24−1/21=−1/168. This cancellation uses closed-loop gauge invariance and the vacuum subtraction explicitly.

### 3. Momentum splitting and error at fixed volume

The symmetric 12-regular adjacency A has top eigenvalue 12 with equal amplitudes. The graph is connected, giving a unique top eigenvector. The physical magnetic-field perturbation has a negative hopping coefficient, so this top adjacency eigenvector gives the lowest second-order energy. At wave vector kᵢ=2πnᵢ/L use phases at the plaquette centers and label the orientation by its normal i. Direct spatial shifts give

    Aᵢᵢ(k)=2 Σ_{j≠i} cos kⱼ,
    Aᵢⱼ(k)=4 cos(kᵢ/2) cos(kⱼ/2)       (i≠j).

At k=0 every entry is 4. The scalar coefficient is −71/840 and the two orthogonal orientation coefficients are −11/840. Near k=0 the largest adjacency eigenvalue is 12−4|k|²/3+O(|k|⁴), since its first perturbation is the average on the uniform vector. The dimensionless quadratic-order dispersion coefficient for that branch is therefore +u²|k|²/126. This describes the analytic small-k expansion of the displayed symbol.

Here is a volume-explicit perturbation check. If η=|u|N≤3/8, ‖uV‖≤η. Consider either isolated cluster (center E, unperturbed gap to its complement g, with g=6 for the vacuum and g=3/2 for the plaquette band). Its perturbed energies lie in [E−η,E+η]. The Feshbach matrix there at spectral parameter z is

    F(z)=E P + u² PVQ (z−Q(K+uV)Q|Q)⁻¹ QVP.

Its norm difference from the second-order matrix is at most 2η³/[g(g−2η)]≤4η³/g², by the resolvent identity and |z−E|≤η. Each ordered eigenvalue of F(z) is nonincreasing in z because the resolvent derivative is minus its square. Each crosses the line z exactly once in the cluster interval: the resolvent norm is ≤1/(g−2η), so the second term has norm ≤η²/(g−2η)≤η/2. Counting the crossings with multiplicity therefore pairs the ordered exact cluster energies with the ordered second-order coefficients with this error. Use η=0 directly. Subtracting the two cluster bounds gives

    |B(E₁−E₀) − 6 + (71/840)u²| ≤ (17/9) (N |u|)³.

This proves no L-independent convergence claim, even though every quadratic coefficient just computed is local.

### 4. Independent checks

Run `python3 haar_band.py` and `OPENBLAS_NUM_THREADS=1 python3 band_geometry.py` in `ledger/evidence/YM-R100`; outputs are in `checks.txt`. The local checker constructs the binary tetrahedral subgroup explicitly in quaternion coordinates and sums 13,824 shared-link configurations. Its defining fundamental and spin-one representations realize the needed Schur moments; it also verifies their moments directly. The other checker builds actual spatial plaquette boundaries on 5³ and 6³ cubes. It excludes unexpected collisions among 70,125 and 209,628 unordered pairs respectively, checks the full position-space operator on four independent Bloch planes, and diagonalizes the entire adjacency matrix. The all-L derivation uses cubic incidence and SU(2) Haar integration, not extrapolation from these tests.

## Not done / not checked

The Hamiltonian and physical time normalization are those of YM-R98. The plaquette band at b=0 is specific to gauge-invariant states; unprojected single-link states have lower energy. The explicit perturbation bound degrades with the spatial volume. The separate volume-uniform strong-coupling lower bound in YM-R98 does not establish convergence of this band expansion at fixed nonzero b as L grows. Removing the spatial cutoff and following the actual weak-coupling continuum trajectory remain open.
