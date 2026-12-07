# Geometry-uniform action barriers for rank-four center flux on the periodic SU(2) lattice

## Result

For the physical isotropic Wilson action on any hypercubic four-torus, nondegenerate center flux forces total shifted action at least 4/3, uniformly in the linear size. The sharper constants for its four coordinate-permutation classes are 2, 2, 3/2 and 4/3. All four are attained on the one-cell torus. The estimates extend to arbitrary rectangular extents by explicit area factors.
Every fixed-box twisted partition ratio has a large-β exponential rate given by its minimum action. Doubling a time period removes the temporal part of a rank-four mod-two twist and leaves a flat rank-two class. The connected cover comparison for this prescribed twist therefore has a strictly negative linear-in-β term. Its magnitude stays bounded below on bounded-aspect families.
In a prescribed nonzero magnetic flux, the eight electric-sector weights pair under translation by the magnetic vector at a rate set by the lightest rank-four classical twist. An exact four-point Fourier formula determines their total variation distance at every coupling.

## Labels

**Conjectured** for the original proof and its volume-independent classical estimates, with the original classical inequalities, census, and fixed-volume slope independently re-derived. The refinements below include additional author deductions. **Reproduced** for the exact permutation census, Gram witnesses, integer/quaternion slab checks and rational flux-sheet construction in the evidence.

## Evidence

### The closed sheet and physical normalization

Take distinct positive links (x,i) on the periodic hyperrectangle with extents L₁,…,L₄≥1, Haar probability and six positive oriented coordinate plaquettes per site. Write W=∏Lᵢ and Aᵢⱼ=LᵢLⱼ. A plaquette sign σ_p∈{±1} is a closed two-cochain, meaning its product round every elementary cube equals +1. The product of σ over an entire (i,j) coordinate plane is then (−1)^Bij, independent of its transverse location. For instance, multiplying cube identities across a plane cancels its side faces in pairs and translates the plane by one transverse link. The resulting alternating matrix B is symmetric with diagonal zero over the field of two elements. A change by a central coboundary can be absorbed by changing the corresponding link signs. Thus the partition function depends only on B. The canonical sheet in a direction pair is negative at plaquettes with both xᵢ=Lᵢ−1 and xⱼ=Lⱼ−1 when Bᵢⱼ=1; all transverse coordinates are included. Multiplication superposes these sheets.

Use τ(U)=Re tr U/2 and S_B(U)=Σ_p (1−σ_pτ(U_p)). The six plaquette types remain distinct even at extent one. The comparisons below use I_B=∫exp(−βS_B)dU and r_B=I_B/I₀. Any common electric normalization cancels in r_B.

### Exact minima on a single cell

Four holonomies Uᵢ have imaginary parts xᵢ=√ρᵢ nᵢ. Their commutator trace is 1−2ρᵢρⱼ(1−(nᵢ·nⱼ)²). Hence S_B is separately affine in each ρᵢ∈[0,1], and the minimum over radii for fixed directions is attained at a vertex. If any link is central (ρ=0), at least one negative pair incident to it contributes 2 because B has no zero row. It remains to consider four unit imaginary links. Half their action is the sum of sin² of angles at positive pairs and cos² at negative pairs.

A mod-two alternating 4×4 matrix is nondegenerate precisely when B₁₂B₃₄+B₁₃B₂₄+B₁₄B₂₃=1 mod 2. Equivalently the graph of its negative edges has an odd number of perfect matchings. The four graphs up to permutation and their exact minima are

| Negative pairs | Number of labeled patterns | Minimum S |
|---|---:|---:|
| Two disjoint edges | 3 | 2 |
| Three-edge path | 12 | 2 |
| Triangle with a pendant edge | 12 | 3/2 |
| Complete graph on four vertices | 1 | 4/3 |

For two disjoint edges take negatives (1,2),(3,4). With all four radii one set u=|n₁·n₂|, v=|n₃·n₄| and form A=n₁n₁ᵀ+n₂n₂ᵀ, B′=n₃n₃ᵀ+n₄n₄ᵀ. The leading eigenvalues are 1±u and 1±v, so tr(AB′)≤2+2uv. The half action is 4+u²+v²−tr(AB′)≥2+(u−v)², so the entire all-unit branch costs at least four. At any strictly positive radii the multi-affine interpolation gives that all-unit corner positive weight. A minimizing configuration of cost two therefore has at least one central link. With the first pair unit orthogonal and the remaining pair central the full action equals 2.

For the three-edge path relabel the positive edges as 12,23,34 (its complement is also a path). Set u=sin angle(n₂,n₃)≥0. The 12 and 13 terms together are 1+n₁ᵀ(P₃−P₂)n₁ with Pᵢ=nᵢnᵢᵀ and have lower bound 1−u, since the projector difference has eigenvalues 0,±u. The 34 and 24 terms give the same bound. The positive 23 edge gives u² and the negative 14 edge gives a nonnegative term. Thus the half action is ≥u²+2(1−u)≥1. Parallel directions n₁=n₂, n₃=n₄ perpendicular to the first pair attain equality.

For the triangle with pendant edge take positives 12 and 13. Write t=|n₂·n₃|. The two positive costs sum to at least 1−t by the largest eigenvalue of P₂+P₃, and the negative 23 cost is t². The half action is ≥1−t+t²≥3/4. Choose n₂·n₃=1/2, n₁ along their bisector, and n₄ normal to their common plane. Every remaining negative edge then costs zero.

For the complete graph its half action is Σ_{i<j}(nᵢ·nⱼ)². The positive semidefinite frame operator ΣPᵢ has trace 4 and rank at most three, hence its squared trace norm is at least 16/3. Subtract the four diagonals and divide by two to obtain 2/3. The four directions of a centered regular tetrahedron, with all off-diagonal dots −1/3, attain the minimum. The lower bounds below use this table's number b(B) for each graph.

### Basepoint rectangle bound in the original four-dimensional lattice

At each basepoint x choose Wᵢ(x), the Wilson product on the straight i-loop of exactly Lᵢ links. The boundary of the unfolded Aᵢⱼ-plaquette rectangle in the positive i and j directions has Wilson product [Wᵢ(x),Wⱼ(x)]. The two opposite sides project onto the identical based periodic loops in reverse, including when a side has length one.

The rectangular lattice Stokes identity writes that boundary product as a product of Aᵢⱼ individual plaquette matrices, each conjugated by a partial transport to the basepoint. One can successively attach neighboring squares along the rows of the *unfolded* rectangle; shared edges cancel after conjugating along a connecting path. An explicit order is obtained by taking the transport first along the bottom row to column a, then up that column to row b. Multiply the transported plaquettes in columns a=Lᵢ−1,…,0 and, within each column, in increasing b. In this tree gauge all vertical and bottom links are identity. Each column product telescopes to the inverse top horizontal link, hence their product traverses the upper boundary backwards. The projection to the torus occurs after this exact word identity, and treats repeated boundary links consistently. Multiplying each factor by its central sign multiplies the result by (−1)^Bij. For the chordal distance d(U,V)=|U−V| in unit-quaternion coordinates, d(I,U)²=2(1−τ(U)). It is bi-invariant and satisfies the triangle inequality. Cauchy-Schwarz gives at each x

    1−(−1)^Bij τ([Wᵢ(x),Wⱼ(x)])
        ≤ Aᵢⱼ Σ_{p in rectangle(i,j,x)} (1−σ_pτ(U_p)).

Summing over i<j on the left produces the one-cell action on four based holonomies, with pointwise lower bound b(B). Average over all W basepoints. A given orientation-(i,j) plaquette belongs to exactly Aᵢⱼ rectangles as the basepoint varies (all in-plane coordinates and the same transverse coordinates). Let Sᵢⱼ be the sum of its orientation's plaquette costs over all sites. Then

    b(B) ≤ Σ_{i<j} (Aᵢⱼ²/W) Sᵢⱼ,     min S_B ≥ b(B) W / max_{i<j} Aᵢⱼ².

Retaining the orientation weights before summing gives the stronger rectangular bound

    min S_B ≥ W min_{V∈SU(2)⁴} Σ_{i<j} c_ij(V)/Aᵢⱼ²,
    c_ij(V)=1−(−1)^Bij τ([V_i,V_j]).

Indeed Σ_x c_ij(W(x))≤Aᵢⱼ²Sᵢⱼ. Equality with the coarser estimate can persist on unequal rectangles. For two disjoint negative pairs with one of largest area, set both holonomies of that pair to I and choose perpendicular unit imaginary holonomies on the other negative pair. The only positive cost is two on the largest area. The weighted relaxation then equals 2W/max A².

For a hypercube the multiplier is exactly one and for extents (L,L,L,L/2) it is 1/2 on the final lower bound. The critical dimension four enters in this cancellation.

### A stronger hypercube bound from SU(2) geodesic length

Write θ(U)=arccos τ(U)∈[0,π], the bi-invariant geodesic distance to identity. The preceding product gives θ_boundary≤Σ θ_p for the signed plaquettes. Reduce these nonnegative angles, if necessary, to total θ_boundary≤π. At fixed total ≤π, replacing any pair by their average decreases the sum of 1−cos costs: cos a+cos b=2cos((a+b)/2)cos((a−b)/2)≤2cos((a+b)/2). Iteration or the compact minimizing argument gives

    Σ_{p in rectangle} (1−σ_pτ(U_p)) ≥ A Φ_A(c),
    Φ_A(c)=1−cos(arccos(1−c)/A),     c=1−(−1)^Bij τ([Wᵢ,Wⱼ]).

The function Φ_A is increasing and convex on 0≤c≤2. In the interior its derivative is sin(θ/A)/(A sin θ). Its logarithmic derivative in θ is A⁻¹ cot(θ/A)−cot θ≥0 because t cot t decreases on (0,π). Take limiting derivatives at the endpoints. On a hypercube A=L² is the same for all orientations. Averaging the six convex terms and the basepoints yields

    min S_B ≥ 6 L⁴ [1−cos(arccos(1−b(B)/6)/L²)].

Before applying Jensen, one obtains on every rectangular box

    min S_B ≥ W min_{V∈SU(2)⁴} Σ_{i<j} Φ_{Aᵢⱼ}(c_ij(V)).

For each orientation the basepoint sum of rectangle plaquette costs is Aᵢⱼ Sᵢⱼ; this cancels the factor Aᵢⱼ on the right of the rectangle inequality. On a hypercube, L⁴Φ_{L²}(c)→[arccos(1−c)]²/2 uniformly for 0≤c≤2 by Taylor's theorem on θ∈[0,π]. Consequently the unaveraged lower bound tends to half the minimum of the sum of the six squared angles. The displayed Jensen bound tends to 3 arccos(1−b(B)/6)².

The unaveraged relaxation is strictly stronger for the disjoint, path and triangle-with-pendant classes on a hypercube of side L>1 and in its limiting constant. Strict convexity follows from strict decrease of t cot t on (0,π), including for the limiting cost θ²/2. Equality would require a one-cell action minimizer with six identical costs b(B)/6. For disjoint edges a minimizing tuple has a central link, which forces incident costs to be zero or two. The same observation excludes a central link in any equal-cost minimizing tuple for the other classes. With all radii positive, the all-unit corner has positive interpolation weight and must minimize for these same directions. For the path the projector equalities require n₂⊥n₃ and n₁ parallel to n₂, n₄ parallel to n₃. The positive 12 and 34 costs vanish at every choice of radii in these directions. For the triangle with pendant edge no radius can be less than one at a minimizer, since some zero-radius corner would then have positive interpolation weight and cost at least two. At a minimizing unit tuple its negative pairs involving the fourth, normal direction have zero cost. These exclusions and compactness give the strict inequalities. The three sharper numerical minimum values are open. For the complete negative graph, the regular tetrahedron makes all six one-cell costs equal, so Jensen's step over the six directions is sharp in the relaxed four-holonomy problem. Saturation by a large lattice connection remains open.

### Periodic upper construction and the fixed-box rate

For each Bᵢⱼ=1, work in a common diagonal SU(2) subgroup exp(iασ₃). In the (i,j) pair, set link angles

    α_j(x)=π xᵢ/Aᵢⱼ,
    α_i(x)=−π xⱼ/Lⱼ when xᵢ=Lᵢ−1, and zero otherwise.

Set the remaining angles to zero and add all pair contributions. The unsigned (i,j) field strength is π/Aᵢⱼ modulo 2π except for an extra π at the prescribed sheet intersection. After its central sign the plaquette angle is π/Aᵢⱼ everywhere in that direction pair. Unmarked pairs have zero curvature. This directly gives

    min S_B ≤ W Σ_{i<j:Bᵢⱼ=1} [1−cos(π/Aᵢⱼ)].

Another upper bound sets every positive i-link on its coordinate seam to V_i and all other links to I. Only intersections of two seams contribute, with W/Aᵢⱼ faces of each orientation, so

    min S_B ≤ min_{V∈SU(2)⁴} Σ_{i<j} (W/Aᵢⱼ)c_ij(V).

On a hypercube this is L²b(B). At L=2 it improves the diffuse abelian construction for all four classes, giving 8, 8, 6 and 16/3 in table order. At L=3 it remains better for the triangle-with-pendant and complete classes, and at L=4 for the complete class only. At L≥5 the diffuse bound is smaller in all four classes: its per-negative-pair cost is at most π²/2, whereas the seam bound grows as L²b(B). These comparisons concern two trial fields.

For the diffuse upper construction at hypercubic side L the action tends to (# negative coordinate pairs)π²/2. For two complementary negative pairs this limit is π²; choosing matching flux orientations gives a self-dual constant abelian curvature in the continuum normalization. With all pairs marked the analogous self-dual lift requires opposite signs on the 13 and 24 components and matching signs on 12/34 and 14/23. Such sign choices preserve the mod-two twist. These are consistency checks on trial fields. They give no topological lower action bound for arbitrary compact lattice links.

On each fixed torus compactness, full Haar support, and continuity give −β⁻¹ log I_B→min S_B. The upper integral bound is exp(−β min S_B); every open sublevel neighborhood of a minimizer has positive Haar measure and gives the converse limit. The untwisted minimum is zero, so the same rate applies to r_B. Under a double cover in direction four the pullback has entries B′ᵢ₄=0 for i<4 and B′ᵢⱼ=Bᵢⱼ on the spatial block. Nondegeneracy of B forces at least one spatial entry nonzero, so B′ has rank two. It has a signed flat representative: express B′ as u∧v over the two-element field and take constant based seam holonomies i^{u_k}j^{v_k} in the quaternion group, using seam links and identity interiors. These have the required commutators. A link-sign change matches any other representative of the closed sheet in this class. Hence min S_B′=0 and for each fixed short box

    lim_{β→∞} [2 log r_short(B)−log r_double(B′)]/β = −2 min S_short(B).

The estimates bound the fixed-box slope uniformly from below in magnitude at bounded aspect. They do not interchange increasing the side lengths with β→∞. For doubled boxes with all extents at least two, the independent rank-two numerator and critical untwisted denominator of YM-R83c,d give r_double(B′)∼C_box β^(−3/2)/log β with C_box>0; this lies below the exponential scale measured here. A thermodynamic-first limit or its disagreement with the fixed-box-first limit would require more information. The uniform small-coupling region of YM-R83j controls some fixed β, not all large fixed β. This particular twisted-sector comparison has a different trace from the full untwisted transfer of the mass-gap seed.

### Electric-flux pairing in a prescribed magnetic background

Let m=(B₂₃,B₃₁,B₁₂)≠0 and e=(B₁₄,B₂₄,B₃₄), with entries in the field of two elements. Write r_e=Z(e,m)/Z(0,m) on the fixed lattice at the specified period. The magnetic Wilson transfer is a positive electric kernel sandwiched by positive magnetic factors, and commutes with the three spatial center translations. A temporal twist inserts their product labeled by e in its trace. Projection onto the eight simultaneous characters therefore gives probabilities p_f≥0, Σp_f=1, with

    r_e=Σ_f (−1)^(e·f) p_f,     p_f=(1/8) Σ_e (−1)^(e·f) r_e.

Each r_e is positive because its plaquette-sign integral has strictly positive integrand. The Pfaffian of the corresponding flux matrix is e·m. Rank-four twists are exactly the four odd ones. Thus for the translated weights p'_f=p_{f+m},

    p_f−p'_f=(1/4) Σ_{e·m=1} (−1)^(e·f)r_e,       p_0−p_m=(1/4) Σ_{e·m=1} r_e>0.

There is a sharp four-point formula. Arrange the four positive r_e as a≥b≥c≥d. Total variation T=(1/2)Σ_f|p_f−p'_f| satisfies

    T = max{a,(a+b+c−d)/2},        a ≤ T ≤ 3a/2.

For the lower bound the ±1 character test gives a Fourier difference of 2r_e; the dual factor 1/2 gives r_e. For the formula, pair f with f+m. On a complement to the line spanned by m, the four odd characters, after a common row sign, form the complete two-dimensional Walsh table. Hence 4T is the sum a+b+c+d and the absolute values of the three two-versus-two sums. Permuting a,b,c,d merely permutes those three absolute values. The sums a+b−c−d and a−b+c−d are nonnegative, so the remaining absolute value |a−b−c+d| gives the formula. The lower constant is attained when all four positive coefficients coincide. The upper constant is attained among nonnegative Fourier coefficients at (a,a,a,0) and approached with positive fourth coefficient. Taking a sufficiently small and the even nontrivial coefficients zero gives genuine nonnegative normalized probabilities. These are sharp transform constants; attainability inside the Wilson family is a separate question.

Because the purely magnetic denominator has zero minimum, for every fixed lattice

    lim_{β→∞} −β⁻¹ log T = lim_{β→∞} −β⁻¹ log(p₀−p_m)
                           = min_{e·m=1} min S_(e,m).

This rate is bounded below by 4/3 on every hypercube and by the rectangular factor above more generally. At one cell the rate is 3/2 for magnetic Hamming weights one and two, and 4/3 for weight three. The four odd sheets have action minima {2,2,2,3/2}, {2,2,3/2,3/2}, and {3/2,3/2,3/2,4/3} respectively. The magnetic denominator is shared in each comparison.

For m=(1,1,1), the three single temporal flips give the triangle-with-pendant graph and the triple temporal flip gives the complete graph. At small positive β the four-negative plaquette integral exceeds the six-negative integral: their slopes at β=0 are −13/2 and −15/2 from Eτ=1/4. At large β the complete graph has smaller action rate. Continuity forces at least one exchange of the dominant odd temporal twist. This concerns flux pairing in a fixed magnetic background; the equality of specific energy eigenvalues would require additional period information.

### Independent finite checks

From `docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R83f` run

    python3 flux_barrier.py
    python3 flux_fourier.py
    python3 barrier_refinements.py

The last program enumerates the seam-face multiplicities, uses rational bounds on the cosine to compare both upper constructions, and gives an unequal rectangular example attaining the coarse weighted relaxation. Its results are in `refinement-checks.txt`.

The outputs are in `barrier-checks.txt` and `fourier-checks.txt`. The second program independently sums the eight character projections, compares all 189 rational examples against the closed four-coefficient variation formula, checks its sharp constants, and enumerates the odd-sector one-cell rates. The program enumerates all 64 masks, groups nondegenerate ones under all 24 axis permutations, and computes explicit rational Gram witnesses. An exhaustive integer computation over 14,641 four-link configurations selected from one center element and ten rational rays recovers all four minima. This finite search checks attainability; the separate continuous matrix arguments establish the global lower bounds. It verifies every signed plaquette of the upper construction by rational arithmetic in units of π on extents (1,1,1,1), (2,2,2,2), and (2,3,2,4). A separate nonabelian check uses deterministically generated quaternion-group links and checks the full signed group element of every based-rectangle word in all twelve geometry/flux combinations, followed by its individual and averaged inequalities. These finite checks complement the estimates for arbitrary continuous links and extents.

## Not done / not checked

The true large-L minimum is undetermined between the lower and upper bounds. No entropy estimate here controls a flux ratio uniformly in β and volume together. The pulled-back rank-two ratio has vanishing classical rate, and its fixed-box asymptotic uses the separate YM-R83c,d results. Its impact on the complete physical seed and the thermodynamic-first order remain open. Independent review re-derived the original classical chain. The strict nontetrahedral relaxation and the additional scope statements are author refinements.
