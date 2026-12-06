# Two adjacent Wilson tubes and an anisotropic bound on the full spatial lattice

## Result

Two elementary square tubes sharing a wall have an exact double-cover control. In the electric Z₂ model the joint excitation uses six edges. With spatial plaquettes enabled the flux on the two squares can change between time slices. Two independent finite sums agree exactly for both models.
For SU(2) with the temporal walls active, trivalent spin addition gives every transfer eigenvalue and its multiplicity on this graph. Two vertex Haar integrals independently reproduce the short- and double-period traces.
On the entire spatial three-torus, the same support constraint bounds the complete SU(2) excited trace when all three temporal couplings are β and all three spatial couplings are γ. With spatial side 2t and F=3(2t)³ spatial plaquettes, a sufficient condition for the time-direction cost to tend to zero is

    4t asinh(3/(2β)) − tγF − log((2t)³) → +∞.

This covers positive spatial coupling of order 1/(βt³) at β proportional to log t for a sufficiently small constant. The isotropic sequence γ=β lies outside the estimate.

The companion note YM-R67b-electric-bridge-window.md strengthens this window by conditioning on the temporal seam.

## Labels

**Reproduced.** Exact Z₂ partition numerators, quadrature agreement with the SU(2) spin sum, elementary cycle counts, and the arithmetic steps in the explicit positive-coupling example below.

**Conjectured** under the program's review standard. The analytic trace formulas and the all-sector anisotropic bound are paper derivations awaiting independent review. They concern a time-direction finite-volume ratio. Identification of an isotropic continuum limit or its gap remains open.

## Evidence

### Cover, normalization and link sharing

Take spatial side 2t, t≥2, in each direction, with periodic time of length m. Compare m=t and 2t with the same spatial couplings and spatial period. In one spatial plane keep two adjacent unit squares A and B sharing exactly one edge. Their union has six vertices and seven edges. Between the two endpoints of the shared edge the three internally disjoint paths have lengths 3, 1, 3. Activate the temporal plaquette over each of the seven edges at every time step. Any other plaquette has coupling zero unless explicitly included. Normalized Haar integrates all unused links to one. Define the cost

    κ = 2 log Z_t − log Z_{2t}.

The factor exp(−coupling) in the absolute Wilson convention, as well as each constant per time step below, cancels. With a positive transfer operator whose eigenvalues are λ₀≥λ₁≥…≥0, set s_m=Σ_{j≥1}(λⱼ/λ₀)^m. Cyclic gluing gives κ=2log(1+s_t)−log(1+s_{2t}), including multiplicities. In particular 0≤κ≤2log(1+s_t). For the original finite rectangular Wilson transfer and cyclic gluing see mathphysics@63b204f:docs/plans/yang-mills-mass-gap/notes/YM-G02-C23-codex-2026-11-30.md:11.

### Exact Z₂ flux sum, including spatial plaquettes

Let u=tanh β and v=tanh γ. When enabled, the two square plaquettes A and B at each time slice have the same coupling γ. Divide Z_m by [(cosh β)⁷(cosh γ)²]^m. Expand each normalized plaquette factor as 1+uσ or 1+vσ. Haar summation imposes even incidence at every link. At a temporal link this forces the set of active wall plaquettes crossing a given time cut to be a spatial cycle. Its four choices f are 0,A,B,A⊕B, of lengths ℓ(f)=0,4,4,6. At a spatial link the change between the wall cycles above and below must equal the boundary of the selected cap faces. The two elementary face boundaries are independent, hence the unique selection at this slice is f_j⊕f_{j−1}, viewed as a pair of bits. With cyclic slice indices the result is

    Ẑ_m = Σ_{f₀,…,f_{m−1}} ∏_j u^{ℓ(f_j)} v^{popcount(f_j⊕f_{j−1})}.

For v=0 there are precisely four time-persistent sectors, giving Ẑ_m=1+2u^{4m}+u^{6m}. The two single loops have multiplicity two and the joint sector one. Independent squares would instead give 1+2u^{4m}+u^{8m}. Thus the first connected correction to the additive log cost of two independent tubes is 2u^{6t}+O(u^{8t}) at fixed t as u tends to zero. These tubes wrap periodic time and bound solid tubes in the ambient torus. They have trivial ambient two-dimensional homology. Neutral excitations of this kind enter the complete trace.

For v>0 the sum is the trace of (D C)^m with D_ff=u^{ℓ(f)} and C_fg=v^{popcount(f⊕g)}. The off-diagonal entries permit changes of flux. Multiplication by only the four time-persistent weights loses these histories. C is the tensor square of the 2×2 matrix with diagonal 1 and off-diagonal v, so D^{1/2} C D^{1/2} is positive and bounded above by (1+v)²D. Its leading eigenvalue is at least the vacuum diagonal 1. Min–max gives s_m≤(1+v)^{2m}(2u^{4m}+u^{6m}). This bound is useful when u⁴(1+v)²<1.

The independent code computes the one-step transfer directly in the original link variables. The four spatial gauge orbits are specified by the two Wilson-loop parities and have equal measure. Choose representatives with a single private edge on each square carrying its parity. For each pair of orbits, average the seven temporal plaquette factors over all 2⁶ vertex gauge assignments, multiply by the two spatial factors, and incorporate the next-orbit Haar mass 1/4. The cyclic trace of this matrix and the separate closed-surface sum agree in integer arithmetic with checked overflow for u=1/2, v=0,1/3 and m=2,3,4,6,8. The surface numerators in the receipt use denominator (2⁷3²)^m. At t=2 the two costs are respectively 0.016018141618 and 0.012856382618. Their difference tests dynamic flux changes even on a short time circle.

### Continuous SU(2) on the shared temporal walls

With only temporal plaquettes active, divide the shifted partition by a₀^{7m}, where a₀=2I₁(β)/β, β>0. Normalized link convolution has eigenvalue ρ_a=I_{a+1}(β)/I₁(β) on the (a+1)² matrix coefficients of twice-spin a. Integrating the temporal links projects onto vertex gauge invariants. On a fixed assignment of irreducibles to edges the multiplicity is the product of vertex intertwiner dimensions, by Peter–Weyl and independent vertex integration. At the four bivalent vertices this forces equality of labels along each outer path. At the two trivalent vertices the dimensions are both one exactly when the same triangle and parity conditions hold. SU(2) irreducibles are self-dual. Thus the normalized partition is

    Ẑ_m = Σ_{a,c≥0} Σ_{b=|a−c|, |a−c|+2,…,a+c} (ρ_a³ ρ_b ρ_c³)^m.

Each admissible ordered coloring contributes once, even if another coloring has the same eigenvalue. A single fundamental loop occurs in (a,b,c)=(1,1,0) or (0,1,1). With fundamental spins on both outer paths the shared edge can fuse to spin zero or spin one, yielding (1,0,1) and (1,2,1). This gives two distinct non-Abelian channels of eigenvalues ρ₁⁶ and ρ₁⁶ρ₂.

For a direct second evaluation, keep the endpoint gauges g,h unintegrated and use K_L(g,h)=Σ_a ρ_a^{Lm}χ_a(g)χ_a(h). Projecting on the bivalent vertices by character orthogonality gives one such factor per path. The partition is the double Haar integral of K₃(g,h)²K₁(g,h). Character integration at both vertices recovers the triangle sum. Numerically the code obtains the ρ's in the triangle sum by a positive Bessel series and in the vertex integral by one-variable Weyl integration of the original Wilson weight. It uses 64 and 96 sine-quadrature nodes per integration and retains labels 0 through 32. The two routes differ by at most 7.55×10⁻¹⁵ for β=1,4,12 and the listed short and double periods. These are floating checks. For example at β=4, t=2, Ẑ_t=1.078180487450 and κ=0.148036255346.

The analytic tail at m≥2 and β≤12 is also small. Positivity of the Bessel series gives ρ_a≤(β/2)^a/(a+1)! by comparing term k with the same term of I₁. Each ρ_a≤1. If q=6³³/34!, the sum of ρ_a^m for a>32 is ≤q²/(1−(6/35)²). Dropping triangle constraints and bounding any of the three possible omitted paths by this sum, the total omitted weight is below 3·34²·q²/(1−(6/35)²)<10⁻²². The same tail estimate applies to the true vertex integral after integration by character orthogonality. It does not bound quadrature roundoff. Coefficient and series conventions are in mathphysics@63b204f:Rust/lattice-gauge/src/character.rs:12 and :53.

For a uniform bound set α=asinh(3/(2β)), h=exp(−α). The successive Bessel ratio estimate in mathphysics@63b204f:docs/plans/yang-mills-mass-gap/notes/YM-R16-sheet-seed.md:13 gives ρ_a≤h^a. Specifically, I_{k+1}/I_k is the mean of x under density proportional to exp(βx)(1−x²)^{k−1/2}. Integrating the derivative of exp(βx)(1−x²)^{k+1/2} gives βE(1−x²)=(2k+1)Ex. Nonnegative variance then bounds the successive ratio by exp[−asinh((k+1/2)/β)] for k≥1. Write a=i+j, b=i+k, c=j+k. The admissible triples correspond bijectively to i,j,k≥0, with weighted length 3a+b+3c=4i+6j+4k. Thus

    Ẑ_m ≤ 1 / [(1−h^{4m})²(1−h^{6m})].

The code additionally checks the weaker choice h₀=exp[−asinh(1/β)] on the displayed rows. Either choice also works in the following estimates.

### Full spatial three-torus, finite positive spatial coupling

Restore all three temporal plaquette orientations with common coupling β>0. There are N=(2t)³ spatial vertices, E=3N spatial links and F=3N spatial plaquettes per time slice. Let P be the physical gauge projection, B the tensor product of all E normalized link convolutions restricted to the physical subspace, and V=exp(γΣ_p τ(U_p)) the spatial multiplier with τ=Re tr/2 and γ≥0. At γ=0 the top eigenvalue of B is 1 and simple. All nontrivial colorings have a coefficient strictly below 1.

Put y=exp(−tα) and z=(1+y)/(1−y)³−1=Σ_{a≥1}(a+1)²y^a. For one spin assignment, the dimension after projection is at most the unprojected product of (a+1)². A support with a degree-one vertex has multiplicity zero, since Haar averaging the one incident nontrivial irreducible projects to zero. Each nonempty connected component of any contributing support therefore contains a cycle. The periodic graph of side 2t≥4 is simple and has girth four, so each component contains at least four distinct edges. For any fixed support Q the sum of all colorings of precisely that support, including the dimensional upper bounds, is at most z^{|Q|}.

There are at most N·36^k connected k-edge sets. Choose a root vertex and double the edges of a connected set. The resulting multigraph has an Euler tour of length 2k starting at that root, with at most 6 choices per step. Every such set occurs as the edge support of at least one walk. Bound the sum over collections of admissible components by the product of (1+z^{|Q|}) over all connected edge sets with at least four edges. This adds overlapping sets with nonnegative weight. Subtracting the empty support and using 1+x≤exp(x) gives, for 36z<1,

    Tr(B^t)−1 ≤ exp[A]−1,       A=N(36z)⁴/(1−36z).

The exponent four and the linear spatial volume already occur for the isolated fundamental plaquette excitations. For side 2t>4 there are F four-edge cycles. At side four the 3(2t)² straight winding cycles also qualify. A rooted walk count in the evidence gives 240, 648 and 1,536 cycles at sides 4, 6 and 8.

The normalization per slice a₀^E cancels in κ. The physical transfer with spatial weights has the same nonzero spectrum as T=B^{1/2}VB^{1/2}, by the X*X and XX* factorization with X=V^{1/2}B^{1/2}. Testing T on the constant gives λ₀(T)≥∫V≥1: Jensen applies since each spatial plaquette contains four distinct Haar links and has zero mean half-trace. The form inequality T≤exp(γF)B and compact min–max give λ_j(T)≤exp(γF)λ_j(B), with multiplicity. Removing the leading eigenvalue in both lists gives

    s_t(T) ≤ exp(tγF)[exp(A)−1],       κ ≤ 2log(1+s_t(T)).

This adapts the finite-cube comparison in mathphysics@63b204f:docs/plans/yang-mills-mass-gap/notes/YM-R23-continuous-cube.md:11. If 4tα−tγF−log N→+∞, then y→0, z/y→4 and exp(tγF)A→0. The displayed bounds prove the sufficient condition in the result. Couplings may also vary by spatial plaquette with γF replaced by the sum of their absolute values, using the same couplings at every time slice.

A finite example takes t=128, β=5 and γ=1/(4F) in all spatial orientations. The following loose arithmetic already gives κ<2⁻³⁴. Here h≤h₀=(√26−1)/5<41/50. Because (41/50)⁷<1/4 and 128≥7·18, y<2⁻³⁶. For y≤1/32, z/y=(4−3y+y²)/(1−y)³<5, so 36z<2⁻²⁸. Since N=2²⁴, A<2⁻⁸⁷. Finally exp(32)<3³²<2⁵¹ and exp(A)−1≤2A for 0≤A≤1. This gives s_t<2⁻³⁵ and the stated cost. The Rust receipt checks the integer inequalities used here. This example concerns the entire continuous SU(2) transfer in that direction.

At γ=β growing as log t, the penalty tγF overwhelms the electric decay. The inequality V≤exp(γF) treats every slice as maximally aligned and loses cancellation of common bulk fluctuations between the short and double covers. An isotropic extension needs a volume-uniform estimate on the *relative excited spectrum* under magnetic reweighting. The earlier sheet window begins with only one temporal direction active. See mathphysics@63b204f:docs/plans/yang-mills-mass-gap/notes/YM-R18-anisotropic-window.md:5.

### Reproduction

From the repository root, with a scratch directory in BUILD, run

    P=docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R67b
    rustc --edition 2021 -D warnings -C overflow-checks=yes -O "$P/linked_tubes.rs" -o "$BUILD/linked_tubes"
    "$BUILD/linked_tubes" > "$BUILD/control.txt"
    cmp "$BUILD/control.txt" "$P/control.txt"

The receipt is in ledger/evidence/YM-R67b/control.txt relative to the plan directory. The run used rustc 1.97.1. The displayed decimal costs are rounded. Integer partition numerators carry the exact comparison.

## Not done / not checked

The spin-sum equality for the theta graph assumes zero spatial coupling. The Z₂ calculation checks the distinct positive-cap mechanism. The full-lattice upper bound includes positive magnetic coupling and all sectors, but its anisotropy selects a time direction. It supplies no common isotropic seed in all directions, physical scale setting, continuum construction, or mass-gap proof. Independent review and a kernel check of the operator inequalities are outstanding. The finite floating controls do not enclose quadrature error.

## Questions for the strategist

Can the comparison exp(tγF) be replaced by a relative estimate that charges only spatial plaquettes near a winding excitation after cancellation of the common bulk free energy? The two-square flux sum with caps provides a finite test of how changing time-slice flux affects such an estimate.
