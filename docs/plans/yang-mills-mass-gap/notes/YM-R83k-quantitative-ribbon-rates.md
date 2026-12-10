# A quantitative twist free-energy bound on growing rectangular Wilson lattices

## Result

For two closed center backgrounds B,B′ in the four-dimensional isotropic SU(2) Wilson model, put Δ=B+B′ and k=Σ_{i<j:Δᵢⱼ=1} W/(N_iN_j). This is the total number of faces in the canonical dual sheet; W=∏N_i. Write L=min_i N_i. On bounded-aspect rectangular tori, uniformly in all closed backgrounds for sufficiently large β and L,

    |log[Z(B′)/Z(B)]|/(βk) ≤ C[β^(−1/6)+L^(−1/2)]          (Δ≠0).

The periods need not be dyadic. At logarithmic running β of order log L this gives O(k β^{5/6}) on the actual physical flux free energy. The estimate still allows a full area cost of order k. The center quotient required for a small temporal cover entropy is therefore unresolved in this regime.

The common-inactive-sheet event G from YM-R83j, for comparison of 0 and a prescribed nonzero flux, obeys on bounded-aspect dyadic tori

    |−log Pr(G)/(βk)−1| ≤ C[β^(−1/6)+L^(−1/3)]

at either endpoint. This describes the cost of sampling the whole-sheet estimator. Its order βk is substantially larger than the preceding bound on the physical free energy.

**Conjectured** for the quantitative paper argument pending independent review. **Reproduced** for the finite strip-fillings, boundary counts, and multiple-orientation discard geometry. The Haar-preserving local Wilson transformation and neutral chessboard input are the ones established in YM-R83k.

## Local frame with an explicit area bound

The all-background curvature estimate of `YM-R83d-uniform-plaquette-curvature.md` at mathphysics@0df688ba4f05045d6760d26dbb9b3818a1d6a4a7 gives ε=C(β⁻¹+W⁻¹) as an upper bound on the mean signed cost of each plaquette. This holds for rank four by a bounded-action reference field and the independent axial plaquette estimate, and for neutral or rank two with the W⁻¹ term omitted. Translation and a link-sign change make signed plaquettes equivalent within an orientation. This is an unconditional physical Wilson estimate.

For a single marked orientation (i,j), put the canonical sheet at x_i=x_j=0 by a change of link signs. Partition each transverse circle into integer segments of lengths between b and 2b for 1≤b≤L/4. For example, distribute the sites evenly over floor(N/b) intervals. For each pair Q of transverse segments use the vertices at x_i=0,1 and x_j=0,…,r+1 over Q, where 1≤r≤b. The patch is an open rectangular box, regardless of the periodic labels. Trivialize B there by link signs. In its spanning tree the path from the local root moves monotonically in the order i,j, then the two transverse axes. Its only i-link is the root link at j=0. In the two i-layers the remaining tree edges lead to all local vertices, and all links to be modified are outside the tree.

For a unit positive edge at x in this patch, its chord after tree gauge is a tree path followed by the edge and the reversed path to its terminal endpoint. Moving the edge left across the later directions of the root path fills it by at most ℓ=r+1+4b distinct plaquettes, in a strip of width one. This includes the i-chords across the layers. The Stokes product and Cauchy–Schwarz, using d(I,U)²=2(1−τ(U)) in chordal distance, give

    E d(I,U_chord)² ≤ 2 ℓ² ε.

An edge in the tree has zero such distance. The estimate applies under the original Wilson law before the change of variables. It is uniform even if r and b grow.

## Action estimate for a single sheet

Use the original ribbon transformation of YM-R83k. On each selected i-link with j=s in {1,…,r}, multiply on the left by the phase of angle α(r+1−s)/r about the third color axis in its tree frame. All unaffected tree links determine those frames, including the required center signs. Conditional on those tree links these are translations of the remaining individual Haar variables, so the transformation F preserves product Haar exactly.

For the physical comparison take α=π. Inside a patch the signed field in background B′ has phase-only plaquettes equal to I at the targets, with return angle π/r on r plaquettes per target and identity elsewhere. To compare the actual signed plaquette to its phase-only value, use the product triangle inequality for its four near-identity tree-frame link factors. The perturbed cost is at most twice the pure-phase cost plus four times the sum of squared distances of these link factors to identity. This uses d²/2 for the cost and holds at arbitrary underlying link values. Every target accounts for at most 6r affected internal faces and the total phase-only return cost is at most π²/(2r) per target. Thus the mean internal cost per target is at most C[r⁻¹+r(r+b)² ε].

Across transverse patch boundaries use the bound 2 per affected plaquette. For transverse circle lengths n₁,n₂ the number is at most r[n₁ floor(n₂/b)+n₂ floor(n₁/b)], hence at most 2rk/b for a single sheet of size k=n₁n₂. All unaffected costs cancel, and subtracting the previous nonnegative costs on affected faces only helps. Haar preservation and Jensen applied to

    Z(B′)/Z(B)=E_B exp{−β[S_B′(F(U))−S_B(U)]}

give one sign of the logarithmic estimate. Repeat from B′ for the other. To change several sheet components toggle them successively: the physical log ratios telescope exactly and the individual k values sum. Each intermediate background is closed and obeys the same curvature estimate. This avoids losses from overlapping patches in the physical ratio.

Take b comparable to min{β^{1/3},L} with b≤L/4, and take r comparable to √b, using integer parts. Then b³≤C min{β,W}. Each of 1/r, r/b, r(r+b)²ε is O(1/√b). This proves the headline physical bound.

## Rate for the common-inactive-sheet estimator

For the upper bound on −log Pr₀(G), force the canonical sheet inactive in the augmented activation law. This replaces the neutral cost by 1+|τ| at every target. Apply the preceding transformation with α=π/2. At each retained target the phase-only term is exactly one. The absolute trace there incurs a mean error O((r+b)√ε) by its Lipschitz bound. Return and other internal faces still admit the quadratic estimate above.

For simultaneous targets from several orientations one cannot telescope this *event*. Omit any patch which may meet another orientation's ribbon, allowing a one-site padding. In at least one transverse coordinate of the first sheet the other sheet restricts vertices to an interval of length at most r+4 near its origin. Discarding complete transverse segments touching that interval uses at most r+4+4b coordinates, since segment lengths are ≤2b. Summing over the finitely many orientation pairs gives a lost fraction O((r+b)/L) at bounded aspect. Retained supports are disjoint across orientations. Every discarded target has cost at most two, and patch boundaries for retained pieces are charged as above. Thus

    −log Pr₀(G)/(βk) ≤ 1+C[1/r+r/b+r(r+b)²ε+(r+b)√ε+(r+b)/L].

Choose b comparable to min{β^{1/3},L^{2/3}}, capped by L/4, and r comparable to √b. In addition to b³≤C min{β,W}, the choice gives b/L≤C/√b. This proves an upper error O(β^{-1/6}+L^{-1/3}) on all bounded-aspect rectangular tori.

For a matching lower estimate on the dyadic family, choose a chessboard block side b₀ that is a power of two, comparable to min{(β/log(eβ))^{1/5},L}, and at most L/2. Every block count is even. The established YM-R83k component count gives

    Pr₀(G) ≤ 6(6W)⁶ Σ_{n=k}^{6W}(n+1)⁵ [20e exp(−θ H)]^n,
    θ=(1−1/b₀)²,                H=β−b₀⁴(log K+6log β),

where K is absolute. For sufficiently large β,L the base is less than one half. Bounding (n+1)⁵ by (6W+1)⁵ and summing the geometric series gives lower rate 1−O[b₀⁻¹+b₀⁴log(eβ)/β+1/β+log(W)/(βk)]. The first two errors are O[(log(eβ)/β)^{1/5}+L⁻¹], which is O(β^{-1/6}+L⁻¹) as β grows. Bounded aspect gives k≥cL². Combining with the upper bound proves the neutral endpoint rate. The common-mass identity Z(0)Pr₀(G)=Z(B)Pr_B(G) and the independently bounded physical ratio give the same rate at the other endpoint.

The threshold and constants may depend on the prescribed aspect bound. The resulting quantitative error vanishes on logarithmic running without any condition on the ordering of β and L. It controls flux on the scale βk and estimator rarity. It gives no order-one free energy estimate, neutral correlation decay, or mass gap.

From `ledger/evidence/YM-R83k/` run `python3 ribbon_rates.py` and compare to `ribbon-rate-checks.txt`. The code constructs each width-one filling as a genuine plaquette boundary, checks boundary counts on transverse tori not divisible by b, and verifies that the six-orientation discard rule separates all retained supports on unequal periods. The original `ribbon_check.py` remains the noncommuting Haar-change control.
