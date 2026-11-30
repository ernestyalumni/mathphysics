# A wider transverse window from conditional plaquette integration

**Conjectured, with a paper derivation.** Use the boxes, couplings and cost of [R18](YM-R18-anisotropic-window.md). For β comparable to log n the proposed conclusion is that there are c₁,c₂>0 such that

    sup_{0≤λ≤c₁ n^(−3/8)} |κ(β,λ)−κ(β,0)| = O(exp(−c₂ n)).

The argument cancels the first three sheet-independent terms, then controls fluctuations of the Taylor coefficients through order seven by the joint density on disjoint planar disks. The constants here are asymptotic and may be small. The interval still shrinks to zero. The Wilson problem with all six couplings equal at weak bare coupling remains open.

## A uniform expansion conditional on the sheets

Fix every active link U and integrate the independent transverse links. For a subset S of the omitted plaquettes let Z_U(S,z)=E exp(z Σ_{f∈S}a_f). Make a graph on omitted faces using adjacency when they share a spectator link. Its maximum degree is at most 20 since a face has four edges and an edge in four dimensions belongs to six unoriented plaquettes. Expand the factors as 1+(exp(z a_f)−1). The expectation of a product over any chosen face set splits over its connected components in this graph. The activity of one connected subset γ is at most t raised to |γ| if t=exp(|z|)−1. The number of connected subsets of size m containing a fixed face is at most 80^(m−1): assign a deterministic rooted ordered spanning tree, choose its shape in at most 4^(m−1) ways and choose each next oriented neighbor from at most 20 options. The embedding determines the face set.

Delete a face v from S. In the terms selecting v pick its unique component γ and remove its closed neighborhood N[γ] from the remaining choices. Thus

    Z_U(S) = Z_U(S−v) + Σ_{γ⊆S connected, v∈γ} activity(γ) Z_U(S−N[γ]).

Induct over |S| with Z_U(∅)=1. Suppose every smaller one-face deletion ratio has modulus at least exp(−1/21). In the ratio of the last partition functions to Z_U(S−v) at most 21|γ| successive deletions remain. Their inverses cost at most exp(|γ|). Therefore the deletion ratio for S differs from one by at most e t/(1−80 e t). For |z|≤r=log(301/300) this is less than 1−exp(−1/21). The induction closes and each ratio has an analytic logarithm of magnitude ≤1/21 by the power series at one. Telescoping gives |log Z_U(S,z)|≤|S|/21, uniformly in the active links, β and box size. This statement is conditional; averaging complex zero-free functions need not preserve their zero-free region.

Let L(z,U)=log Z_U(all,z). Write its Taylor polynomial through degree seven as Σ_{m=1}⁷ zᵐ Σ_v h_{m,v}(U), with v a lattice site. For clarity, h_{m,v} is 1/m! times the sum of ordered joint conditional cumulants with the first face based at v. A disconnected tuple vanishes. All contributing faces are within a fixed radius R of v for m≤7, for example R=20. There are finitely many such ordered local patterns per site, their variables have magnitude at most one, and hence |h_{m,v}|≤B for an absolute finite B. They depend only on the active links within that box. At large n they have the same function in time-doubled and short boxes. Cauchy on |z|=r and the bound on L give a remainder bounded by C V |z|⁸ for |z|≤r/2, with V the total number of sites in the geometry under comparison.

For m≤3 each h_{m,v} is a constant independent of the active links. Indeed a spectator-connected pattern of at most three omitted faces cannot make a cycle of distinct active edges on one sheet, and independent site gauges set all its forest edges to identity. Gauge invariance of each conditional cumulant follows by a change of variables on the spectator links. This part of [R17](YM-R17-transverse-response.md) requires neither the fourth-order sign nor the cylinder contraction.

## Concentration of the four remaining local coefficients

Compute μₘ as the expectation of one h_{m,v} on independent freely bounded active-sheet rectangles containing its radius-R neighborhood. Enlarging these disks leaves their interior law unchanged by the free outer boundary calculation of R18. Thus μₘ is common across volumes, even though it depends on β. For m≤3 it is the constant itself. Put P(z)=V Σ_{m=1}⁷ μₘ zᵐ for either one doubled box or two independent short boxes, both of total volume V. Remove exp(P) from both normalized partition functions.

Color sites so no distinct centers of the same color lie within torus sup distance 8R+8. A greedy coloring uses at most Q=(16R+17)⁴ colors independent of n. Color each of two independent components separately if necessary. If the supports of two same-color centers touch the same sheet, their transverse coordinates are within 2R of one another. Consequently they are separated in an active coordinate by more than 8R+8. The active rectangles of side 2R+1 vertices around those centers are disjoint, as are the larger rectangles of radius 3R. The latter have nine times the plaquette area, so the retained rectangles use at most half the plaquettes on that sheet for all sufficiently large n. Disjoint small rectangles on every touched sheet therefore have joint density at most exp(εₙ) against their free product, with εₙ≤C n² u_{n²} from R18. This upper bound holds for an entire color. It controls expectations of nonnegative functions, including exponentials. There is no independence assumption between colors.

For each site set Y_v=Re Σ_{m=4}⁷ zᵐ(h_{m,v}−μₘ). Under the free disks for its color the Y_v are independent, centered, and have range width at most C B |z|⁴ for |z|≤1/2. An observable can use several disks on different sheets; the groups of disks used by different centers of the same color are disjoint. Apply Hölder with exponents Q to the Q color groups. For a single color the marginal density estimate and the scalar width bound on the log MGF give

    E exp(Q Σ_{v of color} Y_v) ≤ exp(εₙ + C Q² B² · (# sites of color) |z|⁸).

Take the Q-th roots, multiply the Q estimates, then include the conditional Taylor remainder. For either stripped entire function F(z)=exp(−P(z)) E_active Z_U(all,z) the result is

    |F(z)| ≤ exp(εₙ + C₀ V |z|⁸),       |z|≤r/2.

A lower estimate is needed on the positive real axis. For one site the difference between its periodic and free expectation is bounded by C_R B u_{2n²−C_R}, since only finitely many fixed-area rectangles occur. For real λ, Jensen applied to L(λ,U)−P(λ), including the two-sided remainder bound, yields

    F(λ) ≥ exp(−o(1) − C₀ V λ⁸),         0≤λ≤r/2.

Here the o(1) is uniform on that interval since V is only polynomial in n. Enlarge C₀ to cover both geometries. The real logarithm exists by positivity for every λ in this argument.

## Comparison of the large and small Taylor orders

Write G for the other stripped function. The low-order estimate in R18 was for MGFs of S/M, M=5V. Multiplying both by exp[−P(z/M)] preserves the form Cᵏ δ_K of the coefficient-difference bound for k≤K=⌊n/32⌋. Indeed this common factor has uniformly bounded modulus on |z|≤1/4, by |μₘ|≤B, M=5V and the finite degree. Multiply Taylor coefficients and use Cauchy's estimate there. Rescaling to λ yields at most δ_K exp[O(n log n)] for the sum of all low-order discrepancies, with δ_K≤exp(−c n²/log n).

Set Rₙ=(K/(2C₀V))^(1/8). Eventually Rₙ≤r/2. On |z|=Rₙ the upper bound is exp(εₙ+K/2). Cauchy's estimate bounds the tail after K of either entire stripped function at 0≤λ≤Rₙ/4 by exp(εₙ+K/2)4^(−K−1)/(1−1/4). Their positive real values are at least exp(−o(1)−K/(2·4⁸)). The real logarithm has Lipschitz constant at most the reciprocal of that lower bound between these values. The exponentially small discrepancy survives. The common polynomial P cancels on taking the log ratio, proving the proposed comparison on paper.

## Why a conditional zero-free disk alone is insufficient

Consider two environments with independent identically distributed bounded centered increments. One increment has values ±1/√2 with equal probability in environment zero. In environment one it is zero with probability one half and ±1 with probability one quarter each. Their one-increment MGFs are m₀(z)=cosh(z/√2) and m₁(z)=cosh²(z/2). The variances and all cumulants through order three agree. Each conditional V-increment MGF has a zero-free disk of fixed radius. In a half-and-half mixture the MGF is (m₀(z)ⱽ+m₁(z)ⱽ)/2. Since log m₁−log m₀=z⁴/96+O(z⁶), it attains iπ/V at complex arguments of order V^(−1/4). To see existence, factor the difference as z⁴ times a nonvanishing analytic function and take its local analytic fourth root; the resulting coordinate has nonzero derivative. The mixture thus has zeros approaching zero. The proof above uses actual Wilson sheet marginals to control the average and estimates the entire functions before taking real logs.

**Next unresolved estimate.** A volume-uniform zero-free radius and an extensive log bound *after* integrating the active sheets would give an n-independent transverse window by the same low-order comparison. Continuation from any such fixed small window to λ=β would still require further dynamics. The example identifies why a conditional estimate cannot alone justify this step.

## Isotropic strong-coupling control

There is a separate setting in which the conditional polymer argument applies directly to the *full* partition function. Start at zero coupling in every orientation and insert all six orientations at a common coupling β. Every link then has independent Haar law. The same degree-20 graph and deletion induction give a log bound of 6 times the number of sites divided by 21 for each full box on |β|≤r. The normalized partition at zero is one. Its log Taylor coefficients are sums of connected joint cumulants of plaquette half traces. A connected k-face tuple can be lifted relative to its first face by following shared edges, with each successive base displacement at most one per coordinate. For k≤⌊n/4⌋ the entire support has a unique lift modulo translation and no spurious identifications. For the short pair and doubled lattice, translation counting therefore cancels these coefficients. The sum of the separate Cauchy bounds for their difference is at most 12V/21 on the disk. At 0≤β≤r/2 this gives

    |κ| ≤ (12V/21) 2^(−⌊n/4⌋).

For example n=156 gives 2313441/234881024 < 1/80. This is an explicit full-trace seed at fixed, small isotropic coupling. It is a consistency check in the known strong-coupling regime. The proof uses bounded face weights and finite-range Haar independence and does not distinguish SU(2) from compact U(1) there. The proposed anisotropic weak-coupling result above uses the much stronger joint marginal of active sheets.

**Reproduced controls and scope of review.** The exact deletion-error bound is 11743/356560 < 1/22. The two-environment example has quartic log-MGF difference 1/96; its numerical zero checks approach the predicted modulus at the four registered volumes. Neon independently derived the deletion bound; Kimi confirmed the coloring argument provided the comparison uses the *joint* disk marginal for each sheet. A suggested branch ambiguity in the last real logarithm does not apply: at both real positive arguments the ordinary logarithm is single-valued, and the complex tail was taken on the entire functions. No full independent proof audit has been received. [Controls](../ledger/evidence/YM-R19/check_window.py) · [Output](../ledger/evidence/YM-R19/window-controls.txt).
