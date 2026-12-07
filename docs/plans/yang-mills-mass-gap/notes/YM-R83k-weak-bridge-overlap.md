# Cost of observing a common active-sheet event on weakly coupled physical tori

## Result

The positive whole-sheet estimator of YM-R83j can have exponentially rare overlap even when its physical twist ratio has zero classical action rate. At any fixed box, for the untwisted and a purely temporal twist, each endpoint's good-event probability is exp(−βk+o(β)), where k is the size of the minimal dual sheet.
There is a separate joint bound under the untwisted physical Wilson measure on bounded-aspect growing dyadic four-tori. For any nonzero flux difference and β tending to infinity, the negative logarithm of the untwisted good-event probability divided by βk tends to **1**. A separate Haar-preserving comparison gives **0** for the limit of |log[Z(B′)/Z(B)]|/(βk) between any two closed flux sectors on these boxes. This includes logarithmic growth of β. It leaves both finite and divergent physical flux free energies below that bare-area scale possible.

## Labels

**Conjectured** for the original finite-box and co-growing proofs, pending independent review. **Reproduced** for the exact mixed-template reflection tests in a finite gauge model, the mod-two cochain/interior counts and the noncommuting finite ribbon replay.

## Evidence

### The fixed-box variational problem

Use the Wilson and active-set conventions of YM-R83j. Let Δ be the cocycle difference of two center signs B and B′. The good event G occurs exactly when the inactive plaquettes contain a cochain support D of a representative Δ+δz. For a given such D the conditional probability that all of D is inactive is the product of

    m_p(U)=exp[−2β((−1)^Bp τ(U_p))₊].

The unnormalized mass of this event thus has modified shifted action

    S_*(B,D;U) = Σ_{p∉D} [1−(−1)^Bp τ(U_p)]+Σ_{p∈D}[1+|τ(U_p)|].

There are finitely many D at fixed box. A finite union lies between the maximum probability of a constituent event and their sum. Compactness and full Haar support then give

    lim_{β→∞} −β⁻¹ log Pr_B(G) = min_{D∈[Δ],U} S_*(B,D;U) − min_U S_B(U).

The first term is common to both endpoints by the exact common-mass identity of YM-R83j (equivalently by link-sign change on each constituent event). Put W=∏Lᵢ and k=Σ_{i<j:Δᵢⱼ=1} W/(LᵢLⱼ), using the cohomology periods of Δ. For each marked orientation, every parallel coordinate (i,j) plane must contain at least one D face; there are W/(LᵢLⱼ) such planes. The canonical seam cocycle attains this support size. Since each forced inactive plaquette costs at least one, min S_*≥k.

For B=0 and a nonzero purely temporal difference Δ the common minimum equals k on every fixed rectangular box. Take spatial seam holonomies I on unmarked spatial axes, one fixed imaginary unit on all marked spatial axes, and a second pure imaginary unit on the temporal seam at angle π/4 to the first. All non-seam links are identity. All unmarked plaquette holonomies are identity, while the marked seam plaquettes have commutators of normalized trace 1−2sin²(π/4)=0. This attains k in S_* for the canonical D. The untwisted endpoint has zero minimum; the purely temporal twisted endpoint also has zero minimum by choosing *perpendicular* seam axes. Both good-event exponents are therefore k. This fixed-box calculation allows sizes one and two and singles out the order of limits.

### The neutral site-reflection inequality

The following argument instead concerns the joint growth of β and volume. Work with the untwisted, physically shifted, isotropic Wilson measure; assume every extent is a multiple of b and Lᵢ/b is even for a chosen integer b≥2. Tile the torus by closed b-blocks with disjoint interiors and an arbitrary translated origin. For any axis, reflection in a pair of antipodal site hyperplanes along tiling boundaries exchanges two halves. Conditional on the links lying in the two hyperplanes, the Haar variables of the open halves are independent. Every plaquette lies in a closed half and is either entirely in the boundary or belongs to just one of the two half actions. The neutral weight factors into the common boundary term and two reflected half weights, since plaquette traces are invariant under orientation reversal. Cauchy–Schwarz in the boundary integral gives, for nonnegative products of block functions,

    Z(left,right)² ≤ Z(left,reflected left) Z(reflected right,right).

Closed block functions may share boundary links because those links remain conditioned in this application.

For completeness choose a canonical identification of each block with a reference block by reflecting its coordinates on axes of odd block parity. Reflection in any tiling boundary changes the parity in the reflected axis and preserves the template label. For each local nonnegative template f with a positive fully disseminated expectation, let ‖f‖ be the (number of blocks)th root of the expectation of f assigned to all blocks in these reflected coordinates. For any finite collection of templates,

    E₀ ∏_x f_x ≤ ∏_x ‖f_x‖.

To prove it divide each template by its own norm and maximize the normalized expectation over all label assignments from that finite collection. Taking either reflected half of a maximizing assignment preserves the maximum by the previous Cauchy–Schwarz inequality. Start from one block of any label in the maximizer. Repeatedly retain a half containing a rectangular uniform patch, with the reflection plane on one end of that patch in the axis being grown. Reflection doubles its length until a full half-axis fits in the uniform patch; reflecting that half fills the axis. This preserves already filled directions. Repeat on all axes to obtain a monochromatic maximizing assignment. Its normalized expectation is one by definition. The full inequality follows. All templates below have positive fully disseminated mass.

### An all-volume bound for a prescribed inactive set

Let D be **any** fixed set of plaquettes. In each face's two transverse coordinates, retain it only if neither is a b-block boundary coordinate. Its full two-dimensional interior then belongs to a unique block; coincidence of its edges with parallel block boundaries is harmless. Uniform translation of the block origin retains each face with probability θ_b=(1−1/b)². Select a translation retaining at least θ_b |D|. Discarding other m_p≤1 gives an upper bound for Pr₀(D all inactive).

At each occupied block use its exact local template, the product of the retained m_p. If a template contains s faces, its full dissemination over N=W/b⁴ blocks selects exactly sN distinct plaquettes, by the unique-block condition and reflection symmetry of that condition. In the shifted action each selected face costs at least one and all others cost at least zero. The numerator of its fully normalized expectation is at most exp(−βsN).

For β≥1 restrict every neutral link to the angular ball θ≤1/(4√β) about identity. Its Haar probability is at least β^(−3/2)/(24π³), from (2/π)∫sin²θ dθ and sinθ≥2θ/π. The plaquette angle is at most 1/√β and its cost at most 1/(2β). There are 4W links and 6W plaquettes, so

    I₀ ≥ [K⁻¹ β⁻⁶]^W,     K=e³(24π³)⁴.

An occupied template norm is therefore at most exp(−βs+b⁴[log K+6 log β]); the empty template norm is exactly one. Multiplying the bounds and using at most one occupied block per retained face gives, whenever H_b=β−b⁴[log K+6 log β]>0,

    Pr₀(D all inactive) ≤ exp(−θ_b H_b |D|).

The cost b⁴ from the denominator is charged only to occupied blocks by reflection. A direct division of a whole-volume numerator by I₀ would charge that loss to the entire lattice and would not give the stated joint result.

### Counting the relevant dual components

If G occurs, the inactive set contains the dual closed two-chain of some representative D of Δ. Each connected component (dual plaquettes joined at a shared edge) is separately closed. Delete any component of zero homology and any linearly dependent collection of components having homology sum zero. The remaining selection has the same class, at most six components since dim H₂(T⁴,F₂)=6, and total size n≥k. Its dual cells are among the inactive plaquettes.

The dual face adjacency graph has degree at most 20 for the growing lattices. A rooted size-t connected set has count ≤binom(20t,t−1)≤(20e)^t, by the breadth-first encoding of YM-R83j. Ordered lists of at most six components of total size n consequently have count bounded by 6(6W)⁶(n+1)⁵(20e)^n: choose roots, a composition of n, then each rooted animal. This upper count need not test closedness or disjointness. Applying the fixed-set bound to every actual union yields

    Pr₀(G) ≤ 6(6W)⁶ Σ_{n=k}^{6W} (n+1)⁵ [20e exp(−θ_b H_b)]^n.

The elementary opposite bound Pr₀(G)≥exp(−2βk) follows by forcing the canonical size-k sheet inactive conditional on any configuration, with fresh independent activation uniforms.

For bounded-aspect dyadic growing tori with β→∞, keep any fixed b=2^j. It eventually divides all extents with even block counts, H_b/β→1, and log W=o(βk). The above sum gives liminf[−log Pr₀(G)/(βk)]≥θ_b. Let j tend to infinity to get the bound 1. The pointwise lower probability gives limsup≤2. Rectangular sequences admitting those same block divisibilities and negligible log W/(βk) satisfy the same conclusion. No growth assumption relates β to L beyond what is stated. The proof uses untwisted neutral site-reflection positivity; it does not give the same joint estimate in an arbitrary frustrated background.

Thus a whole-sheet sample from the neutral endpoint requires at least exp[(1−o(1))βk] independent draws in mean to observe this particular event. This can be exponentially more expensive than the per-toggle event probabilities of YM-R83j. Determining the scale of the physical partition ratio requires the additional comparison below.

### Matching co-growing upper exponent by a Haar-preserving local change

A local construction sharpens the preceding elementary upper exponent 2 to 1 for the untwisted reference on bounded-aspect growing dyadic boxes. It also yields a separate comparison for the *physical* partitions on the scale βk. Write L_min and L_max for the least and greatest extents, with L_max/L_min bounded and L_min→∞ throughout this section. It is enough to use dyadic boxes, so any fixed dyadic patch edge b eventually divides the transverse extents.

First control the local curvature used by the comparison. For any closed background B, YM-R83f gives a reference toron V with S_B(V)≤C on bounded-aspect boxes, with C independent of L and B: its cost is bounded by (π²/2)W Σ_{i<j}1/(LᵢLⱼ)². In independent angular balls of radius 1/(4√β) around those links, the signed plaquette chordal distance increases by at most 1/√β. Squaring the triangle inequality gives S_B(U)≤2C+6W/β there. The Haar ball probability used above implies

    −log I_B(β) ≤ 2βC + W [6 + 4 log(24π³) + 6 log β].

Since −log I_B is concave and vanishes at zero, β E_B S_B ≤ −log I_B. Within each plaquette orientation the mean signed curvature cost is translation independent: translating the closed B changes it by a center coboundary, absorbed by translating and changing link signs. Each single signed cost consequently has expectation at most E_B S_B/W. Define

    ε_L,β = 2C/W + [6 + 4 log(24π³) + 6 log β]/β.

It tends to zero jointly. In any fixed open rectangular patch, choose link signs trivializing the restriction of B (the patch is contractible) and gauge-fix a spanning tree. Every resulting chord Ũ is a based contractible Wilson loop of the sign-trivialized field. A finite plaquette filling, the chordal triangle inequality and Cauchy–Schwarz give E_B d(I,Ũ)≤C_patch √ε_L,β. The constant can depend on all patch dimensions, which are held fixed when taking the joint limit. This is an unconditional mean estimate under the original ensemble, with no assumption about its exterior-conditioned fields.

For one marked orientation (i,j), use its canonical targets p with xᵢ=xⱼ=0 and arbitrary transverse position. Choose an integer r≥1 and a b×b partition of the two transverse coordinates. For each transverse patch Q use the vertex set xᵢ∈{0,1}, xⱼ∈{0,…,r+1}, x_perp∈Q, with Q consisting of b sites on each side. The selected edges are only the i-links with xᵢ=0 and xⱼ=1,…,r. An internal spanning tree avoids all of them: connect vertices within each of the two i-layers by j and transverse links, then join the layers at j=0. Let g_x be its tree transport, using the sign-trivialized field in background B, so the internal transformed links g_x Ũ_raw g_y⁻¹ are close to I in the expectation just established.

Fix α∈{π/2,π} and, on a selected i-link at j=s, multiply the original link on the left by

    g_x⁻¹ exp[iσ₃ α(r+1−s)/r] g_x.

Leave other links untouched. All g_x are determined by unaffected tree links. Conditional on these original tree variables, the transformation of the original product Haar measure consists of independent left translations, with an explicit inverse obtained by negating the angles. This exact volume preservation is a property of Haar measure before reweighting; the proof does not assume that the Wilson measure is invariant under this change.

In the fixed tree frame, each internal modified plaquette is the ordered product of the prescribed phase links interleaved with original near-identity chord links. Its trace differs in mean absolute value from that of the phase-only plaquette by ≤C_{r,b}√ε_L,β, by the product chordal triangle inequality. The same bound holds for absolute trace. The target face at j=0 has angle −α in the phase-only field. The r return faces have angles α/r; all other internal faces have zero curvature. The return cost per target is ≤α²/(2r). The number of affected internal faces is at most C r per target, already absorbed in the fixed C_{r,b}. Across transverse patch boundaries use the unconditional bound 2 on the shifted action: there are at most 4r/b crossing faces per target (two ends on each transverse axis). All plaquette costs outside the affected ribbons agree with the original ones, except separately counted marked targets from discarded patches.

For several marked orientations take the same canonical representatives simultaneously. Discard any patch whose vertex set intersects a patch of a *different* marked orientation, together with its potential boundary neighbors if needed for the crossing accounting. The retained trees and modified links are then disjoint. For fixed r,b, a neighborhood of the two intersecting sheets has at least three constrained coordinates because the orientations differ. It has O_{r,b}(L_max) sites, or O_{r,b}(1) for complementary pairs. Enlarging by the fixed patch diameter preserves that bound. Thus only O_{r,b}(L_max) target faces are lost, out of k=Θ(L_min²). Give every lost target the worst-case extra action 2. Neighbor seams and cutoffs of the retained patches still obey the bound from their four individual edges. Finite-size boundary cases disappear once all extents exceed the fixed patch dimensions.

For an untwisted reference and the common event, force this one canonical D inactive and use α=π/2. At each retained target its bridge term 1+|τ| is 1 in the phase-only configuration. Subtracting the original nonnegative costs on affected plaquettes only improves the upper estimate. If F is the product change of variables and S_* is the modified action on canonical D, Jensen gives

    Pr₀(G) ≥ Pr₀(D inactive) = E₀ exp{−β[S_*(F(U))−S₀(U)]},
    limsup_{L,β→∞} −log Pr₀(G)/(βk) ≤ 1 + π²/(8r) + 8r/b.

Here the displayed limsup is along the chosen bounded-aspect dyadic family for each fixed r,b; the local mean errors and discarded fraction vanish along that family. First increase b through powers of two at fixed r, then let r→∞. Together with the independent chessboard lower bound this proves the *joint* estimate

    −log Pr₀(G)/(βk) → 1.

For the physical comparison Z(B′)/Z(B), represent Δ=B+B′ by the same canonical sheet and apply the identical ribbons with α=π in background B. At a retained target the *new signed physical* term is 1+τ in its sign-trivialized chart and its phase-only value is zero. All other estimates are unchanged with return cost π²/(2r). Haar preservation and Jensen now give

    limsup_{L,β→∞} −log[Z(B′)/Z(B)]/(βk) ≤ π²/(2r)+8r/b.

Repeat from B′ to B using its own signed local curvature estimate, then take b→∞ followed by r→∞. Therefore on this scale

    |log[Z(B′)/Z(B)]|/(βk) → 0.

This last conclusion concerns the actual joint-limit partition ratio, but only after division by the *bare coupling times dual area*. It allows a free energy of order k or any other o(βk) scale. By the exact common-mass ratio in YM-R83j, for the specific comparison between 0 and any B, Pr_B(G) has the same leading −log/(βk) limit 1 as Pr₀(G). The proof does not require reflection positivity of that twisted endpoint. None of these statements gives its neutral spectral gap.

The separate replay `ribbon_check.py` in the evidence directory verifies the exact inverse on 768 noncommuting finite-group links and counts all 16 targets, 16 returns and 16 boundary plaquettes on a nonconstant pure-gauge background with independent anchored frames. It also checks the phase increments exactly and the return-cost bound at four widths. The same exact test changes a neutral field into a prescribed single-sheet action and reverses a projectively flat single-sheet background, with zero target cost in each direction at angle π. Its output is in `ribbon-checks.txt`.

### Independent finite checks

From `docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R83k` run

    python3 chessboard_control.py
    python3 ribbon_check.py

The result is in `chessboard-checks.txt`. The first check uses a genuine periodic 2×2×2 finite Z₂ gauge integral at exp(−2β)=1/2. It enumerates all 16,384 distinct plaquette-curvature configurations from the link boundary map. Four block templates include a single face, two orientations, three orientations and the empty test. All 32 predetermined mixed assignments obey the full product of disseminated-template norms, strictly, by exact rational summation with all powers kept integral. The test checks the transverse flip of a local template under odd block parity. The second check constructs three cohomology classes on 4⁴, both with and without a deterministic link coboundary. Their support-area floors, and the exact average retained fraction 1/4 across the 16 translations of b=2, are checked by enumeration.

## Not done / not checked

The bounded-aspect dyadic joint result fixes the leading sampling-event exponent and gives a physical-ratio bound only on scale βk. The sign of a general frustrated free energy, its actual size on scale k or smaller, and its connection to neutral excitations remain open. The estimates are asymptotic and provide no Markov-chain mixing result. The continuous four-dimensional results use an analytic argument; the independent exact finite replays use finite gauge groups and fixed classical constructions. Cross-family review is pending.
