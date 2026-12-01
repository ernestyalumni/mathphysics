# Uniform comparison in a shrinking transverse-coupling window

**Conjectured.** This is a paper argument for the full finite-box partition ratio in an anisotropic four-dimensional SU(2) Wilson model. The punctured-torus density and the periodic placement count have **reproduced** finite controls. Neither the full comparison nor its application to a continuum theory has a kernel check.

Let the short periodic box have time length n and three spatial lengths 2n. Double time at fixed spatial size, using identical couplings. Plaquettes in the time–first spatial plane have coupling β and those in the other five orientations have coupling λ. Use normalized Haar and Wilson factor exp(βa) or exp(λa), where a=Re tr(Uₚ)/2. Define κ(β,λ)=2 log Z_short−log Z_double. Let V=16n⁴ be the number of sites in the doubled geometry, K=⌊n/32⌋ and take even n tending to infinity. If β grows proportionally to log n, the proposed estimate is

    sup |κ(β,λ)−κ(β,0)| = O(exp(−c n)),
    0 ≤ λ ≤ (1/4) sqrt(K/(72V)).

The constants may depend on the two fixed comparison constants for β/log n. The [sheet estimate](YM-R16-sheet-seed.md) gives κ(β,0)→0. The proposed estimate therefore gives a seed below 1/80 eventually throughout this window. Every orientation can have strictly positive coupling. The transverse coupling still tends to zero as n⁻³ᐟ², while the isotropic target requires λ=β. This model does not identify a continuum four-dimensional Yang–Mills theory or its physical scale.

## Marginal on disjoint disks in one periodic sheet

A sheet has A plaquettes. Retain all edges in disjoint rectangular disks with disjoint vertex sets, total area a, boundaries gᵢ oriented consistently. Against the product of freely bounded Wilson disks, the periodic marginal on those edges has density

    D(g₁,…,g_h) = [1+Σ_{d≥2} r_d^(A−a) ∏ᵢ (χ_d(gᵢ)/d)] / H(A),
    r_d = I_d(β)/I₁(β),       H(A)=Σ_{d≥1} r_dᴬ.

Here r_d is a ratio to the trivial representation, different from the successive Bessel ratio in R16. To derive the formula, expand one face as Σ d b_d χ_d with b_d=2I_d(β)/β. Integrating a shared edge convolves two class kernels, giving b_d to the power of their combined area. Opening a spanning tree in the connected complement leaves a handle pair and a conjugation for each additional boundary. Haar conjugation averages a representation matrix to its trace times the identity divided by d. The handle commutator average is the identity divided by d²: integrate one generator by conjugation, then the other by Schur orthogonality. Including the original d and the remaining trace gives ∏ᵢ χ_d(gᵢ)/d with one divisor per boundary. The open disk with aᵢ faces contributes b₁ raised to aᵢ for its total mass. The product of all b₁ factors cancels on dividing by the torus partition. The same gluing with a free outer boundary projects onto the trivial label, so disjoint such disks in a free plane have exactly the product open-disk law. The formulas concern whole retained edge configurations. Boundary gauges at disjoint disks are integrated independently. SU(2) characters are real and invariant under inversion.

With u_B=Σ_{d≥2}r_dᴮ and |χ_d|≤d, the total variation distance is at most (u_{A−a}+u_A)/(2H(A))≤u_{A−a}. R16 gives u_B≤q_B/(1−q_B), q_B=exp[−B asinh(3/(2β))]. The number of separated retained disks does not multiply this bound on one sheet. For distinct independent sheets their TV bounds add by an independent maximal coupling or by telescoping the product laws. [Direct Q₈ handle and boundary integration](../ledger/evidence/YM-R18/check_disks.py) gives the exact density and normalization on all 584 boundary tuples across the one-, two- and three-hole controls. [Exact output](../ledger/evidence/YM-R18/disk-controls.tsv).

## Which cumulants can distinguish the boxes

Compare one doubled lattice with two independent short lattices. Both have V total sites and M=5V omitted plaquettes. At λ=0 all active sheets are independent and the remaining links have independent Haar law. In each geometry write S=Σ a_f over omitted faces and X=S/M. Each ordered k-tuple of insertions may repeat faces. To compare all its joint submoments use the following *one* reference law for the whole tuple.

On each coordinate circle in each connected lattice, mark the coordinate of each vertex of each selected face and also its two nearest neighbors, one on each side. A face marks at most four sites per axis, hence the union has size at most 4k per axis. Consecutive runs are disjoint and each face lies in a single Cartesian product of four runs. On each active sheet touched by an active edge take the rectangles from the time and first spatial runs in that sheet. Retain the needed rectangles as open disks; they have disjoint vertices and total area at most (4k)² per sheet. Each run used has at least three vertices. With k≤K these rectangles cannot wind. The complement of disjoint embedded disks on the torus is connected of genus one. Keep separate spectator edges independent Haar, sharing a variable when a face repeats or two faces use the same edge.

At most 2k sheets are needed. The marginal TV error for the entire tuple and therefore for each of its bounded product observables in the two geometries separately is controlled by

    δ_K = 2K u_{2n²−16K²},     |E(actual product)−E(reference product)| ≤ 2δ_K.

A face with no active edges adds no sheet. For β comparable to log n this gives δ_K≤exp(−c₀ n²/log n) eventually. All submoments in the cumulant may be compared with this same reference. Two distinct product boxes have disjoint spectator edges. If they can meet the same sheet, their active-coordinate rectangles are disjoint. The reference cumulant vanishes for a tuple occupying multiple boxes or independent short lattices, by independence between these groups of faces.

In a single product box the reference cumulant is a function only of the oriented tuple lifted to the integer lattice modulo translation. Fix the base vertex of its first positively oriented face. Every occupied axis lies in a run of length at most 4k<n/2. The displacement to each other base vertex is uniquely the signed displacement of magnitude less than half the period. Conversely reducing a single-run lift modulo any of the periods preserves its run and its ordered pattern. The complement has more than one unmarked site, so reducing modulo the period cannot create a new adjacency across it. Thus the sum of reference cumulants over ordered tuples in a connected box equals its volume times a common sum over lifts, including all choices of the first face orientation. The contribution from two independent short lattices is exactly the doubled-box sum. The [placement control](../ledger/evidence/YM-R18/check_lifts.py) tests this bijection through order three on a projected two-coordinate grid. [Counts](../ledger/evidence/YM-R18/lift-controls.tsv).

For a partition of k items into p blocks the product of its p submoments changes by at most 2pδ_K, since all moments are bounded in absolute value by one. Its joint cumulant multiplier has magnitude (p−1)!. The number of ordered set partitions is at most k!2^(k−1) by encoding a permutation and cuts. After summing over Mᵏ tuples and dividing by Mᵏ k!, the Taylor coefficients of log E exp(zX) for the two geometries consequently differ by at most 2^(k+1) δ_K, for 1≤k≤K. This estimate covers large separations and disconnected tuples in the *actual* periodic law. Only the reference cumulants vanish there.

## Returning to the positive partition functions

Write F,G for the two MGFs of X. On the complex disk |z|≤1/4, |F−1| and |G−1| are bounded by exp(1/4)−1. Their principal analytic logarithms exist there. The divided difference

    F−G = (log F−log G) × ∫₀¹ exp[t log F+(1−t)log G] dt

has second factor of magnitude at most exp(1/4). Cauchy's estimate and the previous coefficient bound give `|[zᵏ](F−G)|`≤4 exp(1/4) 4ᵏ δ_K up to order K. To evaluate the MGFs of S, substitute z=λM. Since λM=O(n^(5/2)), the sum of these first K errors is at most δ_K exp[O(n log n)].

For the higher coefficients work directly with the MGFs of S. Condition on every active link. Each omitted plaquette has conditional half-trace mean zero, since it contains a distinct independent Haar link appearing just once. Each of the 2V spectator links affects at most six omitted plaquettes by at most 2 apiece. The conditional bounded-differences estimate therefore gives E exp(tS)≤exp(36V t²) for real t of either sign. Explicitly, expose the independent links one by one. Each conditional martingale difference has mean zero and range width ≤12. The log MGF for a variable of width w has second derivative equal to a tilted variance ≤w²/4, hence its centered log MGF is at most t²w²/8. Iterate over the 2V links. The bound survives averaging over the active sheets, and |E exp(zS)|≤exp(36V |z|²) for complex z.

On radius R=sqrt(K/(72V)) the last bound is exp(K/2). For λ≤R/4 the tail past degree K of each actual MGF is at most exp(K/2)4^(−K−1)/(1−1/4). Both real MGFs are at least one by Jensen because ES=0. Their logarithms therefore differ by at most the absolute difference of the MGFs. That log difference (short pair minus doubled) equals exactly κ(β,λ)−κ(β,0). The low-order and tail estimates give the stated result.

**Review boundary.** This increasing-order argument needs all three inputs: a joint marginal on disjoint disks, cancellation after counting reference placements and a volume-uniform bound on the Taylor tail at the stated radius. A proof for each fixed Taylor order alone would not justify evaluation at positive transverse coupling. The coefficient in [R17](YM-R17-transverse-response.md) is positive even in boxes where the present comparison makes the total change small. Extrapolating this shrinking window to isotropy remains unjustified.

**Referee checks.** Kimi independently obtained the factor 1/d for each retained boundary and the single shared representation label. DeepSeek suggested applying Cauchy's estimate directly to the logarithm on the growing radius. That step needs a zero-free disk of that radius; the sub-Gaussian MGF estimate does not supply it. For example, the centered variable taking the values ±√V has MGF cosh(√V z), whose first imaginary zero is at distance π/(2√V). The argument above takes the high-order tail of the entire MGF and takes real logarithms only after truncation. These scoped checks do not constitute an independent review of the full result.

**Kernel-checked sublemma.** `YMFormal.bounded_product_difference` bounds the difference of two finite products of real numbers of magnitude at most one by the sum of their factor errors. Neon submitted a proof that passed the strict offline Lean check. Kimi and DeepSeek supplied unsuccessful terms. The separate placement review via Neon timed out. [Kernel receipt](../ledger/evidence/YM-R18/lean-audit.txt).
