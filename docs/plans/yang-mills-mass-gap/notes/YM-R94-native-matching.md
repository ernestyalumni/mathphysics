# Native bare tuning, local distinguishability, and a fixed-window comparison

## Result

On the fundamental SU(2) Wilson specialization, each actual selected bare root can be recovered from the links in any open physical window, with a quantitative error independent of the exterior volume. Consequently, when two selected roots at cutoff N differ by much more than log(d_N)/d_N², their fine-link laws on that same physical window have total variation tending to one. Here d_N is the mesh denominator. The conclusion is conditional on that root difference. It does not assert that the selected roots differ.

There is a separate comparison for physical words which works without closeness of the bare roots. Keep the links on a one-layer collar of a common window and one scalar, the mean interior plaquette cost. At a fixed cutoff a single conditional Haar law suffices for both exterior volumes and both couplings. The coupling change at a fixed collar is exactly one-dimensional monotone transport. When averaged on the smaller-coupling row, its mean cost tends to zero uniformly, including along the actual logarithmic native tuning. On an embedded cube the mean transport cost is O(1/b) uniformly over every fixed collar along the native tuning. Its fixed-collar response is at least a constant times the inverse-coupling difference. The two conditional energy laws can still be distinguished in total variation. What this proves about a physical word depends on its conditional energy profile, its insertion coefficients, and the two collar laws.

## What is tuned

November citations in this section are relative to `OpenAI-YM-20261104@c1bb5a5566b2bad9d593980d470439f815895317:lean/`.

- `YM/FullVolume/Stage/Rods.lean:26–47` chooses, for each cutoff N and period index i, an arc and a preimage of the common level-zero coefficient. `YM/FullVolume/Arc.lean:58–73` identifies the top readout with the trial bare value and obtains coverage by continuity on the interval. `YM/FullVolume/Rods.lean:51–58` keeps the chosen arc, root and replay. The source explicitly qualifies monotonicity there. `YM/FullVolume/Cross.lean:30–53` keeps these objects on the run and defines its family. `YM/RG/History.lean:156–175,214–231` distinguishes the represented coarse coefficient from an observable of the measure. Other terms in the coarse represented density can vary.
- `YM/Source/Construction.lean:34–44` uses the finest coefficient b_i in the actual Wilson expectation. `YM/Gauge/MatrixGroup.lean:74–82,115–121` fixes the price from the defining trace; `YM/Wilson/Law.lean:24–30,55–59,87–100` fixes its normalized law. Below the defining representation is the two-dimensional SU(2) representation. `YangMills/CutoffTrajectory.lean:23–39` gives one denominator schedule and the shared bare interval centered at reference + 2·oneLoop·log(d_N). Thus b_i is of order log(d_N), uniformly in i at large N for the simple group. The exact source root is used throughout. No scale-setting rule is substituted.
- `YM/Source/Insertion.lean:73–92` applies the inverse terminal coefficient map before the bare initial cylinder. `YangMills/WilsonLattice.lean:49–77` multiplies the native insertions and evaluates their physically placed, mesh-weighted smears. Its limits are first in N at each suitable fixed period, then along the selected volume order. `YangMills/CorrelationHierarchy.lean:16–23` gives the finite local stencil. For compact physical tests with a strict common interior buffer, the corresponding words can be represented on one identified window at every sufficiently fine cutoff. Their coefficient maps may differ.
- The retained tuning bounds and the normalization-free connected action shape are detailed in mathphysics@97314fc:docs/plans/yang-mills-mass-gap/notes/YM-R77-action-shape-comparison.md:55–112. For the degree-four action token, ratios of connected smears can use one common bare action representative because the terminal ambiguity is affine with nonzero scale. Individual unnormalized words still carry their own insertion data.

The torus has one common side length in all four directions: `YM/Lattice/Site.lean:17–19,32–33`, `YM/Lattice/Scale.lean:32–34,60` and `YM/Wilson/Law.lean:24–30`. Translations and axis permutations act transitively on the plaquettes, preserve product Haar and preserve the action by `YM/Wilson/Law.lean:44–49`. Thus a single plaquette has the mean energy per plaquette. Integration uses the unmarked probability law in `Family.omega`; the cylinder is the integrand. The price is exactly one minus the real defining trace divided by the representation dimension, two in this specialization. The two Rods files above are distinct constructions in the pinned tree. Positivity of the one-loop constant for a simple group is proved in `YangMills/WilsonProof/NativeSupport/IssuedBank/OriginalOneLoop.lean:41–52`. Together with the bare interval and the growing denominator, this gives b≥1 eventually and uniformly over periods. At individual coarse cutoffs, use (2), (3) and their consequences only where b≥1.

## An exact measurement of each selected root

Write q∈S³ for one link. Conditional on all other links its Wilson density is proportional to exp(bA), where A=q·H and H is the sum of the six appropriately oriented unit staple quaternions. A is the sum of the six incident plaquette traces τ=tr/2. Set J=|H|²−A² and W(b)=bJ−3A. Both A and J are gauge invariant. The side length is at least three so the neighboring plaquettes each traverse this link once.

On the unit three-sphere, ΔA=−3A and |∇A|²=J. Integrating the divergence of exp(bA)∇A gives E[W(b) | other links]=0. Inserting W(b) into the same divergence gives

    E[W(b)² | other links] = E[(2bA+3)J | other links] ≤ 9|H|² ≤ 324.       (1)

Indeed bEJ=3EA≤3|H| and J≤|H|². The identities survive multiplication by *any* bounded spectator independent of this link, even when the spectator depends on the other staples. A separated native word has this property outside its fine stencils. For example E[FJ]=3E[FA]/b on each row with its own insertion coefficients. The Ward stencil itself has not been identified as a public token.

For a uniform denominator use f(b)=−log Z(b)/P for the shifted Wilson integral, P=6n⁴, on the periodic n⁴ torus. For b≥1 each Haar ball of angle b^(−1/2) has probability ≥b^(−3/2)/12 by integrating (2/π)sin²θ. On the product of these balls every plaquette costs at most 8/b. With 4n⁴ links, f(b)≤10+log b. Concavity and f(0)=0 give

    0 ≤ E(1−τ_p)=f′(b) ≤ (10+log b)/b.                                   (2)

This estimate is independent of n. It also gives a nonvanishing positive weighted denominator E[FA] for any real separated weight bounded above and below by positive constants at sufficiently large b.

Fix a nonempty open subcube of a physical window. Choose K parallel time links with an even subgrid in the three spatial directions, avoiding its boundary. Use every available time layer. No elementary plaquette contains two chosen links and K≥c d_N⁴ at large cutoff. Shrinking the subcube slightly avoids parity seams. The K errors in (1) have zero pairwise expectations: W_f is measurable off e for f≠e. Denote sample means over these links by bars. Define h=bar J/(3 bar A) on bar A≥3, and h=0 otherwise. Markov's inequality on 6−bar A, (1), and Chebyshev give for every ε>0

    Pr_b(|b h−1|>ε) ≤ B(b)+4/(K ε²),      B(b)=2(10+log b)/b.               (3)

Thus h estimates 1/b. The reciprocal where defined estimates b with absolute error O_P(b/√K) along the native rows: outside a set of probability B(b)→0, the relative error is tight after multiplication by √K. This uses no correlation-decay hypothesis.

At a fixed N, compare physical periods i,j containing this same subcube, with their own selected roots b_i,b_j. Threshold h halfway between the two inverse couplings. If δ=|b_i−b_j|>0, the fine-link marginal total variation satisfies

    TV ≥ 1−B(b_i)−B(b_j)−16(b_i²+b_j²)/(K δ²).                            (4)

The comparison uses the actual canonical marginals. Hence TV→1 on every sequence of such pairs with √K δ/(b_i+b_j)→∞. In particular, bounded-away-from-one TV would require absolute bare agreement on the order of log(d_N)/d_N². Neither coupling drift nor agreement of a physical observable directly gives that agreement. Conversely a locally measurable inverse temperature does not provide an invertible relationship between the selected coarse *readout* and the bare input.

## Rerouting through one ordered energy variable

Let I be the interior link set of a physical cube containing the tested stencils. Let ξ be the outer links in faces meeting I, excluding I itself. Let P_B count all faces meeting I and let u be their total shifted cost divided by P_B. There are O(d_N³) collar links and u∈[0,2]. At fixed ξ, define a conditional Haar kernel K(ξ,u;dU_I) by disintegrating the product interior Haar measure with respect to u. All spaces are finite products of compact metrizable spaces. Choose the joint version by disintegrating product Haar on I and its collar. At finite b the Wilson marginal has a strictly positive bounded density, so the same version works almost everywhere for both rows. For either volume and any b its marginal density on (I,ξ) has the form

    const · exp(−b P_B u) · Z_out(b,ξ).

All exterior dependence enters through ξ. In particular the likelihood ratio of the two window laws is measurable in (ξ,u). The two laws have exactly the same total variation as the two induced laws of (ξ,u), by integrating the absolute difference of the densities. This compression preserves the ultraviolet distinguishability in (4).

For an actual native representative F_i on I and its collar put g_i(ξ,u)=K F_i. Write γ_i for its collar law, and Q_i^ξ(v) for the quantile at probability v of the conditional u-law at b_i. This latter law is the common Haar u-law tilted by exp(−b_iP_Bu). It is well defined for both b at a γ_i-typical collar. Relabel the two rows at this N so b_p≤b_q. Denote the joint law of (ξ,u) on the hotter row p by π_p. The exact comparison is

    E_p F_p − E_q F_q
      = ∫(g_p−g_q)dπ_p
        + ∫ γ_p(dξ) ∫₀¹ [g_q(ξ,Q_p^ξ(v))−g_q(ξ,Q_q^ξ(v))] dv
        + ∫ (γ_p−γ_q)(dξ) ∫₀¹ g_q(ξ,Q_q^ξ(v)) dv.                         (5)

The first term carries changed source representatives. The last term carries *both* the change of exterior box and any coupling-induced change of its boundary law. Even on the same torus, it can be nonzero when the coupling changes.

The conditional likelihood ratio decreases in u for the colder row, so Q_q^ξ(v)≤Q_p^ξ(v). The quantile coupling attains the one-dimensional Wasserstein distance: its cost is the difference of means, which is also a lower bound for every coupling. By positivity and the choice of the hotter collar marginal,

    ∫ γ_p(dξ) W₁(law_p(u|ξ),law_q(u|ξ)) ≤ E_p u ≤ (10+log b_p)/b_p.          (6)

The first inequality in (6) holds for all finite b_p≤b_q. The last uses b_p≥1 and the cubic torus symmetry. Its upper bound is insensitive to b_q−b_p. Holding ξ and the representative g_q fixed, the middle term of (5) also equals the hotter-collar average of the integral from b_p to b_q of Cov_b(g_q,P_B u | ξ). Finite-volume differentiation under the integral gives this identity, with positive sign for the hotter-minus-colder order. For u itself the integrand is P_B Var_b(u | ξ). The transport formula changes the form of the response estimate; a word can still carry an extensive derivative.

For example, suppose the common representative's conditional profile obeys |g_q(ξ,u)−g_q(ξ,u′)|≤K_N |u−u′|^α for 0<α≤1 at almost every relevant collar and quantile pair. Then the middle term in (5) has absolute value ≤K_N[(10+log b_p)/b_p]^α. A smaller quantity can be tested directly by averaging the signed profile difference in (5). For a fixed pair of suitable physical periods, K_N=o((b_p/(10+log b_p))^α) suffices for this term to vanish in the full mesh limit. If this holds on each dyadic pair its contribution after each limsup_N is zero. This by itself bounds neither of the other two terms.

For u itself the profile is exactly u and (6) applies unconditionally. This window-averaged plaquette energy tends to zero in this convention. For a physically scaled action correlation the factor a_N^(−4) and the terminal map matter. For the normalized action shape of YM-R77, (5) can use its common bare field for each of the two raw means and the raw two-point function, recomputing the connected subtraction on each row. One must still control these profiles relative to the two reference correlations and bound the collar contribution. The source does not supply those estimates. This identifies a target weaker than comparing all fine-link marginals. It does not establish uniqueness of the separated hierarchy.

## A uniform fixed-collar energy and information bound

Take the embedded vertex cube {0,…,ℓ}⁴, ℓ≥2, with I all links having both endpoints in the cube. Assume its one-site enlargement embeds in each torus. The collar ξ consists of precisely the links outside I in a plaquette touching I. Every crossing plaquette meets I in a single tangential edge and contains no strictly interior vertex. This is the actual finite Wilson conditional specification for the window. Once ξ is fixed, product Haar on I with likelihood exp(−bH), H=P_B u, defines a common conditional law at every ξ, including arbitrary exceptional choices for a previously chosen disintegration. At fixed ξ the scalar energy is sufficient for changes of b.

Write P₀=6ℓ²(ℓ+1)² for the internal plaquettes, D=24ℓ(ℓ+1)² for crossing plaquettes, and P_B=P₀+D. For D choose an oriented coordinate plane, an outward side among its four sides, an internal tangential edge position, and the two other coordinates. The number of links in I is E=4ℓ(ℓ+1)³. A gauge forest descending in time from every strictly interior vertex to the base slice has (ℓ−1)⁴ edges. Gauge transformations at its strictly interior vertices preserve ξ. Conditional on the forest variables, the remaining original Haar links transform by left and right translations, leaving independent Haar links and fixing the forest to identity. Write M=E−(ℓ−1)⁴. Let k=3ℓ²(ℓ+1)² count internal plaquettes containing the time direction. Define

    Uℓ(b) = 2 [8P₀ + M log 12 + k log 3 + (3/2)(M−k) log b]/(bP_B) + 4D/P_B.

For every b≥1 and every ξ,

    E_b[u | ξ] ≤ Uℓ(b) = O(1/b + log(b)/(bℓ) + 1/ℓ).                       (8)

Indeed, let fξ(b)=−log ∫ exp(−bH) dHaar_I. For its upper bound, put the M free links in balls of angle b^(−1/2). Each internal plaquette costs at most 8/b and each crossing plaquette at most two. For its lower bound at b/2 discard all faces except the k internal temporal plaquettes in the original coordinates. Conditional on the temporal links and the spatial links at time zero, the plaquette holonomies arise layer by layer from fresh independent Haar top edges by left/right translations and inversion. They are independent Haar conditionally, so the resulting upper bound on the integral is z(b/2)^k. Here z(t)=E_Haar exp(−t(1−τ)) ≤ √(2/π) t^(−3/2), by bounding the Haar density of x=1−τ by (2√2/π)√x and integrating on the positive half-line. Thus z(b/2)≤3 b^(−3/2). Apply concavity, fξ′(b)≤2[fξ(b)−fξ(b/2)]/b. The count M−k=10ℓ³+3ℓ²+8ℓ−1 gives the stated order. The bounds concern the total normalized cost, uniformly including the boundary layer.

Take all time links above a larger checkerboard color among the (ℓ−1)³ strictly interior spatial vertices and at all ℓ time steps. This gives K=ℓ ceil((ℓ−1)³/2) with K/P_B→1/12. Distinct chosen links share no plaquette. Equation (1) and its orthogonality apply at **each fixed collar**. Because the six plaquettes of each star are distinct across stars, 6−Ā≤H/K pointwise. It follows that

    E_b[J̄ | ξ] = 3 E_b[Ā | ξ]/b ≥ (18/b) [1−P_B Uℓ(b)/(6K)]₊.

Here the positive part uses nonnegativity of J. The exact derivative of E_b[W̄(b)|ξ]=0 gives Cov_b(W̄(b),H|ξ)=E_b[J̄|ξ], because ∂_b W̄=J̄. The second moment of W̄ is ≤324/K. Cauchy–Schwarz now gives a lower bound on the Fisher information in the conditional scalar energy law, whose score is −H+E_b[H|ξ]:

    P_B Var_b(u | ξ) ≥ (K/P_B)b^(−2) [1−P_B Uℓ(b)/(6K)]₊².                 (9)

Differentiate the conditional mean of u, or integrate its ordered quantiles. If 1≤b≤b′ and v ranges over [b,b′], then at every ξ,

    (K/P_B) ∫ᵦᵇ′ [1−P_B Uℓ(v)/(6K)]₊² dv/v²
       ≤ W₁(law_b(u|ξ),law_b′(u|ξ)) ≤ Uℓ(b).                               (10)

For a fixed physical cube ℓ comparable with d_N and v comparable with log d_N, the bracket tends uniformly to one. Thus the lower bound is (1/12−o(1))(1/b−1/b′), and the upper bound is O(1/b). A fixed fractional retuning in this logarithmic range realizes order 1/b in both directions. The actual selected roots have the stronger relative little-o running of YM-R69b, so their ratio tends to one. For them the lower scale is |b−b′|/(bb′); a nonzero difference has not been established.

At a fixed collar the threshold test (3) holds with its exceptional probability B replaced by Bξ(b)=P_B Uℓ(b)/(3K), uniformly in ξ. Equation (4) follows with the same replacement. At that collar the conditional full-interior likelihood ratio depends only on u, so the induced scalar energy laws have exactly the same total variation. Consequently, if √K |b−b′|/(b+b′)→∞ in the logarithmic band, their conditional total variation tends to one **at every collar, uniformly**, while their conditional W₁ tends to zero. The poor total variation comparison can already occur inside a fixed boundary. Neither (9) nor (10) bounds the covariance of the normalized physical word with H or the drift of its terminal inverse map.

## A physical scale matched by observables

An exactly soluble example shows why the selected Wilson parameter, the value of a particular physical observable, and volume-independent calibration have different content. On a two-dimensional periodic Z₂ Wilson lattice let u₀=tanh b. A contractible loop enclosing A of the S plaquettes has expectation W_A=(u₀^A+u₀^(S−A))/(1+u₀^S). This follows by the two complementary surfaces in the character expansion. YM-R69b already records exact blocking for this model. Here use three distinct physical areas to eliminate the volume term:

    (W_{A+k}+W_{A−k})/(2W_A) = (z+z⁻¹)/2,       z=u₀^k,    0<k≤min(A,S−A). (7)

The two terms of W_A are geometric sequences with reciprocal step factors, proving (7). Choose k=d² along square refinements with spacing 1/d, so the area increment is fixed in physical units. For z∈[2/5,3/5] the derivative magnitude of (z+z⁻¹)/2 is ≥8/9. This physical calibrator is uniformly invertible in z with inverse Lipschitz constant 9/8. At z=1/2, A=3k, tori S=9k and 16k have calibrator 5/4, but middle-loop values 8/57 and 8200/65537. Calibrating the middle loop alone at 8/57 would change z on the larger torus: W_A increases strictly in z for 0<A<S, as follows by writing cosh((S/2−A)t)/cosh(St/2) with t=−log u₀. The calculation holds at every refinement. It is a comparison of two measured prescriptions, not an implementation of the November selector.

A four-dimensional candidate is the analogous ratio of a positive reflected connected action correlation C(s) at three physical time separations. The common action scale cancels. For a self-adjoint one-slice observable or reflected slab admitting the positive spectral form C(s)=∫e^(−sE)dμ(E) over the separated range, define K_h(s)=[C(s+h)+C(s−h)]/[2C(s)]. Its value is the mean of cosh(hE) in the s-tilted measure. The five-separation diagnostic

    K_{2h}(s)−2K_h(s)²+1 = 2 Var_s(cosh(hE))

follows from cosh(2x)=2cosh²(x)−1. The same identity applies to thermal transitions of either sign if the inserted spectral weights are nonnegative. A multi-mode correlation depends on the observable and separation. An inverse slope in the actual bare parameter, a common cutoff limit and a link to the retained arc are additional requirements; the exact two-dimensional identity supplies none of them.

## Evidence and checks

The exact checker first verifies both single-link identities in (1) through order 24 using the independent quaternion moment formula E_Haar A^(2j)=|H|^(2j)Catalan(j)/4^j at |H|²=20. Next it enumerates the three transverse Z₂ link signs at every site on the periodic 4-by-1-by-1-by-1 and 5-by-1-by-1-by-1 Wilson tori. After summing out the x-links, each transverse component is a periodic nearest-neighbor chain. Six interior links and six collar links give a nonconstant u. Direct full-state sums agree exactly with (5), including three nonzero terms with a changed source, and every conditional CDF verifies the ordered cost identity. The two original wall weights 1/2 and 1/3 use b below one, with w=exp(−2b). A second exact run at 1/9 and 1/16 is in b≥1 and gives three nonzero terms again. These finite sums test the decomposition.

An independent compact SU(2) check pins the exterior of K plaquette-disjoint time-link stars to identity. Each remaining link has density proportional to exp(6bX), X=tr(U)/2. Then u=1−mean X, W₁ from b=1 to b=2 is ρ(12)−ρ(6), and P_B Var(u) at b=3/2 is 6 Var₉ X, where ρ(t)=E_t X. Direct Haar moment-series bounds give 0.11512305282 and 0.10363831777 respectively, to the displayed rounding. They also verify the midpoint covariance identity directly using the third moment and bound the lower estimates in (9) and (10) with the exact star mean replacing the pressure bound. These are pinned star conditionals of the four-dimensional Wilson law. The geometry of the full cube, including the forest, distinct star incidences and independent temporal faces, is separately enumerated for ℓ=2,3,4,5. Finally an independent even-parity plaquette sum recovers (7) at each of the three areas on both tori. Run `python3 -B ledger/evidence/YM-R94/native_matching.py` from the plan directory. The output is in `ledger/evidence/YM-R94/native-matching.txt`.

One algebraic qualification in a related two-dimensional heat-kernel comparison: if x=e^(−3v/4), d=e^(−3u/4), and Δ=1/4+3e^(−2u)/4−d², its numerator has expansion d+(Δ+d²)x+O(e^(−2v)), and denominator 1+dx+O(e^(−2v)). The quotient is d+Δx−dΔx²+O(e^(−2v)). This expansion is for the heat-kernel gluing ratio with outer spin weights exp(−j(j+1)v), inner weights exp(−j′(j′+1)u) and the fundamental fusion factors (2j′+1)/(2(2j+1)) at j′=j±1/2. Writing y=exp(−u/2), Δ=1/4+3y⁴/4−y³ decreases strictly to zero at y=1, so dropping the x² term leaves a nonzero term exactly of order exp(−3v/2) for u>0. This qualification preserves the leading volume dependence.

## Labels and not done

**Source-claims** for the named November declarations. **Conjectured** under the program convention for the paper deductions (1)–(7), including their applications to selected rows. **Reproduced** for the named finite controls. Independent review reproduced the original finite identities and identified their coupling domain. The fixed-collar estimates (8)–(10) are new paper deductions awaiting independent review. The selected roots and inverse terminal matrices are named, not numerically evaluated. There is no action-profile or collar-law estimate for a nontrivial normalized continuum word at the required native tuning. Neither a physical scale selected by November shooting nor cross-volume uniqueness has been established.
