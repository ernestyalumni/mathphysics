# Separated Wilson lines, the surviving singlet, and a selected stress readout

## The separated matrix word

On the actual fundamental SU(2) Wilson lattice let A and B be covariant quaternion matrices built in disjoint endpoint stencils. Write τ for half the trace and X°=X−τ(X)I. A thin parallel transporter P from their two basepoints makes τ(A P B P⁻¹) gauge invariant. Choose k links of the transport which lie off the endpoint stencils and all specified spectator stencils, occur exactly once in P, and share no elementary plaquette with one another. A straight segment permits every internal link outside the finitely sized endpoint stencils. The path P may be open. Its endpoints and unexposed factors can be held fixed when integrating these k links. The full word uses them twice and contains a genuine singlet:

    τ(A P B P⁻¹) = τ(A)τ(B) + τ(A° P B° P⁻¹).                              (1)

Use |X| for quaternion Euclidean norm. At any fixed collar, the second term has the following bounds in the notation of mathphysics@4a88b544128b3d4da2f794eaee3e7d208ac5b355:docs/plans/yang-mills-mass-gap/notes/YM-R94-bounded-wilson-words.md. If the endpoint norms are uniformly bounded by |A°|≤a, |B°|≤b₀, and the bare coupling is b≥1, then

    E_b[|E_b[τ(A° P B° P⁻¹) | ξ,u]| | ξ]
      ≤ a b₀ exp[−2 c₀ k/(18 b)],      c₀=1/(4e√π).                       (2)

This remains valid with a spectator of sup norm C off the k exposed links by multiplying the right side by C. To prove it, condition on all unexposed fields and the scalar class coordinates of the k exposed links. The imaginary quaternions form the three-dimensional adjoint representation. Each independent class average has multiplier a₃(X)=(4X²−1)/3. Their conjugations and the intervening deterministic rotations have operator norm at most ∏ |a₃(X_i)| after this conditional integration. Apply (3) and the shifted Haar integral bound of the preceding note, then condition back on the scalar energy. This proves (2) without a Fourier tail or a lower bound on the probability of a specific energy cell.

For the ordinary signed expectation at fixed collar, there is a sharper bound

    |E_b[τ(A° P B° P⁻¹) | ξ]| ≤ a b₀ ρ₃(6b)^k,
    ρ₃(t) = 1−4ρ(t)/t,      ρ(t)=E_t τ.                                    (3)

Integrating the radial coordinates first gives the adjoint multiplier ρ₃. The single-link identity t E_t(1−X²)=3ρ(t) gives the displayed formula for t>0, with ρ₃(0)=0. It is nonnegative and nondecreasing. Indeed ρ(t)/t is a weighted average of 1/[2(j+2)] for the positive weights (t²/4)^j/[j!(j+1)!]; these weights shift toward larger j as t increases. The function ρ(t) tends to one by concentration of exp(tτ) Haar at the identity. Hence −b log ρ₃(6b)→2/3. This canonical per-link estimate is attained when the exposed stars have six aligned staples, the unexposed line transport is the identity, and A°, B° are parallel unit imaginary quaternions. One such conditional test keeps the endpoint plaquette variables on disjoint links separated from the exposed line stars and fixes the intervening links. Equality in this test concerns the conditioned stars; no general lower bound on their unconditional signal follows.

Consider clover field-strength matrices (traceless parts of based plaquettes or bounded averages thereof) with endpoint scaling a_N⁻². At fixed positive physical separation k comparable to d_N, b comparable to log d_N, (2) forces their unrenormalized thin-line correlation to vanish even after that scaling. A traced product of the untraced Wilson action matrices A=a_N⁻⁴(I−U_x), B=a_N⁻⁴(I−U_y), on the other hand, retains the actual scalar action-price two-point function up to a super-polynomially small absolute error. The same holds for centered scalar products after subtracting the two endpoint means from the matrices. In particular this word cannot be treated like a single loop of the same total length with entirely distinct links. The elementary plaquette prices used in this example have not been identified as the actual selected stress cylinders.

## Why the actual native fields can accompany the Wilson probes

All source paths here are at `OpenAI-YM-20261104@c1bb5a5566b2bad9d593980d470439f815895317`. A fixed native degree-d token v has physical representative O_{N,p}(v) on the selected row. Let r=ref(d), N≥r, and let T be its terminal map. Write D_m for the mesh denominator, L_m=D_{m+1}/D_m and J_m for the common stage count. There is an absolute growth estimate, uniform in p,

    ‖T⁻¹v‖₁ ≤ ‖v‖₁ ∏_{m=r}^{N−1} columns_{m+1}
             ≤ ‖v‖₁ (D_N/D_r)^(1/16),     and ∏ columns_{m+1}=D_N^o(1).
    ‖O_{N,p}(v)‖∞ ≤ D_N^(d+o(1))                 for fixed v.                (4)

To derive it, use the actual transfer's `Based` premise in `lean/YM/Source/Construction.lean:44–57`. Apply `Based.back` at the *fixed vector* T⁻¹v from `lean/YM/Source/Insertion.lean:95–96`; `bare_coord` at 103 gives its original coefficient at N and `reads` at 111 gives v at r. The coefficient norm is the sum of coordinate norms in `lean/YM/Labels/Reference.lean:128`. The calendar has J≥4, J→∞, columns≥1, and all the other terms added inside its logCost are nonnegative by `lean/YM/RG/History.lean:36–52,64,94,106–109`. Thus log columns_{m+1} ≤ log L_m/J_{m+1}². Sum and use log D_N=Σ log L_m; the finite prefix divided by log D_N tends to zero and the squared-reciprocal tail can be arbitrarily small. No inverse comparison across periods is used.

The initial cylinder is a_N⁻ᵈ times a fixed-stencil linear polynomial section evaluated at the threshold-scaled coordinates, `lean/YM/Source/Insertion.lean:73–79,87`, `lean/YM/Source/Local.lean:86–108` and `lean/YM/Labels/Reference.lean:58–64`. Here “linear” refers to the coefficients: the section can be a higher-degree polynomial in link entries. Its finitely many basis polynomials have a fixed common sup bound since all matrix entries have modulus ≤1. The largest grade exponent is finite at fixed d. The inverse threshold is ≤√hatBeta_N by the definition using the monitor ≥1 in `lean/YM/RG/History.lean:70–75`; hatBeta_N=O(1+log D_N). This proves (4). Estimates for finite products follow by multiplying. Fixed compactly supported mesh-weighted smears have bounded total absolute test weights, because a_N^(4n) pays for the O(D_N^(4n)) placements of n points in that compact.

## A nonzero separated selected reading

Let W be an ordinary simple bare Wilson polygon of positive fixed physical perimeter, with a segment separated from all finite stencils under consideration and containing k comparable to D_N mutually plaquette-disjoint links. Such a polygon can be placed in a fixed physical window disjoint from the supports of the central fields. Carry the finite product F_N of native fields, any fixed additional native marker word and, optionally, the scalar energy as spectators. The proof of the preceding note's bound (4) needs only these k unused links, even if other parts of the polygon are conditioned. For any bounded measurable function f of the full holonomy,

    |E_{N,p}[F_N (f(W)−∫f dHaar)]|
      ≤ 2 ‖F_N‖∞ ‖f‖∞ C(1+6b)² exp[−c(k−4)/b] → 0.                        (5)

The same bound applies in conditional scalar-energy L¹ at each fixed collar when the chosen links lie inside it. Equation (4) pays the actual powers and terminal inverse matrices, uniformly in the period. At a fixed physical train separation, multiply by the further fixed native marker words of the phase selector in mathphysics@82c2ecd63242711b740ec647d73113976b3b4542:docs/plans/yang-mills-mass-gap/notes/YM-R97-native-phase-testing.md. Place the polygon to avoid their stencils, or take the marker separations sufficiently large for the fixed polygon. The bound still vanishes at the first mesh limit. Proceed in the original order through the selected volume, train separation and phase-localization limits. At each fixed selector degree its positive normalization is independent of N after passage to those limits. This constructs the corresponding mixed reading with factor ∫f dHaar; it adds no convergence rate for a joint diagonal.

For a concrete choice use f(W)=4τ(W)², a bounded nonconstant measurement of a simple Wilson loop. Its Haar mean is one from the unit-sphere coordinate variance 1/4. Insert the actual fixed-token representatives of the centered stress trace at the two points separated by physical time s in R97. The selected mixed reading equals C(s), which is strictly positive for every sufficiently small s>0 by the source's s⁸ log²(1/s)C(s)→3 dim(g)/π⁴. The field tokens, positive coefficient and selected-phase identification are the ones in R97; this construction defines the mixed loop reading by the displayed finite-row limits. The component with the mean-zero loop reading 4τ(W)²−1 vanishes. Thus (5) preserves a nonzero separated scalar signal while removing the loop's extra dependence on energy and the exterior. The magnitude and long-distance decay of C(s) itself remain the original infrared problem.

## Evidence and status

The check in `ledger/evidence/YM-R94/projected_words.py` directly averages noncommuting open transporters in the spin-one channel. It tests the adjoint term and the scalar term separately for endpoint matrices with both parts nonzero, as well as the contact control's first two angular moments. Results are in `ledger/evidence/YM-R94/projected-words.txt`. **Source-claims** for the identified native declarations, **Reproduced** for the finite checks and **Conjectured** under program convention for these unformalized deductions.
