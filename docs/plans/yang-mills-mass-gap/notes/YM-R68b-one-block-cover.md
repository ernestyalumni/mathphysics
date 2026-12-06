# YM-R68b. What commutes with a torus cover in one block step?

## Result

For the November block, the coarse law conditional on a fixed periodic fine field factors across sheets above any coarse subgraph on which the cover is trivial. This applies to an actual pair of permitted cubic steps. For independent fine fields the corresponding local estimate reduces to a comparison of their fine-collar laws.

A translation-invariant four-dimensional Wilson model with only one active plaquette orientation passes this conditional compatibility test and violates the rectangular seed. One local length-three block moves **eight ninths** of its log partition defect into a field-independent factor. The finite-group example gives exact rational masses. A separate SU(2) argument establishes the fixed-box obstruction at sufficiently large coupling. The four-dimensional isotropic running-coupling estimate remains open.

## Labels

- **Cited.** The pinned source defines the cubic step, product tags, normalized link noises, and single-geometry mass preservation.
- **Conjectured** under the program's truth standard. The conditional cover lemma, collar corollary, Wilson blocking formulas and SU(2) extension below have paper derivations and await review.
- **Reproduced.** Exact finite interior-link sums, row-transfer traces, raw-link sums, face-subset sums and a winding-tag control are recorded in `ledger/evidence/YM-R68b/control.txt`.

## Evidence

### The actual block and its output on a subgraph

Source pin in every location below is `OpenAI-YM-20261104@c1bb5a5566b2bad9d593980d470439f815895317`. Paths and line numbers are relative to that checkout.

| Source | What enters the calculation |
| --- | --- |
| `lean/YM/Lattice/Site.lean:19`, `lean/YM/Lattice/Subdivision.lean:17–25`, `lean/YM/Lattice/Path.lean:222–223` | One period in four coordinates, coarse-to-fine embedding by multiplication, and expansion by coordinate wrap. |
| `lean/YM/RG/Patch.lean:44–55,93–115,123–149,151–179` | Finite patch, paths, site mass and frame, bond predictor and mass, and the branch hypotheses. |
| `lean/YM/RG/Block.lean:17–46,48–74` | Step with fine side equal to the coarse side times the block factor. Product over physical site tags and then over edge tags. Independent translated penalty densities. The push takes an unnormalized input. |
| `lean/YM/RG/Block.lean:118–131,141–150,192–203`, `lean/YM/RG/Push.lean:37–44` | Normalizations conditional on a fine configuration, and the Fubini identity for an integrable input on one geometry. |
| `lean/YM/Wilson/Law.lean:55–59,74–89` | Native fine prior is product probability Haar. The physical law includes its own partition denominator. |
| `lean/YM/Lattice/Scale.lean:60`, `lean/YM/RG/History.lean:79–82,111–125,149–150,156–174,214–240` | Calendar geometry and one-box control; volume scalar, channels, gas, transfer, period-sharing of the path, and within-history partition equality. |

Fix a step, gauge group, the same penalty parameter β on the boxes being compared, and the source's `Patch.Branches` hypotheses. For a set H of positive coarse edges, let S(H) contain their endpoints. Write mₓ(t) for the frame mass at x, bₑ(r|tₓ,tᵧ) for the bond mass, Qₑ for the prediction and h for the normalized single-link penalty density, all evaluated at the fixed fine U. The conditional output law restricted to H is

\[
 M_H(U;dV_H)=
 \sum_{t\text{ on }S(H)}\prod_{x\in S(H)}m_x(t_x)
 \prod_{e=(x,y)\in H}
 \left[\sum_r b_e(r\mid t_x,t_y)
 h(V_e Q_e(U,t_x,t_y,r)^{-1})\,dV_e\right].
 \tag{1}
\]

Here \(dV_e\) is probability Haar. To derive (1), integrate every output edge outside H. Right Haar invariance makes each omitted noise integral one. Sum its bond tag at fixed endpoint tags. Its mass sums to one for every connector. The retained factors depend only on tags at S(H), so all remaining site tags outside S(H) sum out. A repeated vertex uses the same tag, including when an edge is a loop. Consequently subgraphs with disjoint vertex sets have independent outputs conditional on U.

Let \(\pi_c,\pi_f\) reduce coordinates on the two scales of a torus cover of degree d. They intertwine the two coarse-to-fine embeddings because multiplication by the same block factor commutes with reduction. Take \(U_D=\pi_f^*U_B\). Expanding it at any lifted site gives *the same function on the infinite lattice* as expanding \(U_B\) at its projected site. All frames, connectors, tag weights and edge penalties agree for matching endpoint and edge tags. This also handles the minimizer choices since the arguments handed to the same choice function are equal.

Suppose every closed walk in H has zero deck displacement. Lifting from a chosen root of each component identifies its inverse image with d vertex-disjoint copies. Applying (1) on these copies gives the joint law
\[
       M_{\pi_c^{-1}H}(\pi_f^*U_B)=M_H(U_B)^{\otimes d}.
       \tag{2}
\]
Any tree works, even one crossing the periodic cut. A permitted cubic instance compares \((c,f)\) and \((2c,2f)\) with the same patch and kernel. The size equation doubles on both sides, the branch obligation is period-independent, and the cover degree is \(2^4\). This is a statement about `StepData`. A rectangular doubling in only one coordinate requires the corresponding extension to vector periods. The graph calculation gives that extension a test independent of the history construction.

The zero-displacement condition has content. On a three-edge circle let site tags be iid fair signs and output \(V_{xy}=t_xt_y\epsilon_{xy}\), with independent edge noises of mean \(1/2\). The base loop has mean product \(1/8\). Its three-edge lift on the six-edge double ends at a different vertex and has mean product zero. The complete six-edge loop has mean product \(1/64\). This finite factorized tag kernel checks the need to identify endpoints before asserting a sheet product.

For a stronger local consequence, let C comprise the fine links needed for the two endpoint patches and connector paths of edges in H. The routes and score involve finitely many such links. On the minimizing branch `frame_unique` identifies the minimizer for configurations agreeing on these links. Assume the d copies of this entire footprint are disjoint and project isomorphically. The conditional map from their configurations to their output is a product of copies of one Markov kernel. For any native fine probability laws \(\nu_D,\nu_B\), restriction and Markov contraction give
\[
 \left\|(\nu_D K_D)|_{\pi_c^{-1}H}
              -((\nu_B K_B)|_H)^{\otimes d}\right\|_{\rm TV}
 \le
 \left\|\nu_D|_{\pi_f^{-1}C}-(\nu_B|_C)^{\otimes d}\right\|_{\rm TV}.
 \tag{3}
\]
Identify the copies by the lifts used in (2) and use the same TV convention on both sides. For independent Haar priors the right side vanishes. For Wilson laws this is a local probability comparison. Multiplication of an unnormalized input by any positive constant leaves its normalized probability law invariant. The constant is still present in its mass. In particular the pullback diagonal has native measure zero for a nontrivial cover and non-atomic Haar.

### A local block that transfers a known fraction of the defect into the volume scalar

Take a periodic square Z₂ gauge field with a plaquette factor \(1+aU_p\), \(0<a<1\). It is a Wilson factor divided by \(\cosh\beta\), \(a=\tanh\beta\); the omitted per-face constants cancel in the cover ratio. Tile each plane by b-by-b plaquettes and take the product of fine links along each straight coarse edge as the coarse variable X. Conditional on all perimeter links of one block, expand in subsets of its plaquettes. The Haar integral at each interior link forces neighboring plaquettes to have the same membership. The only surviving choices are empty and full. The result is \(1+q X_p\), \(q=a^{b^2}\). Straight edge paths are disjoint as sets of fine links, hence their products have independent Haar prior. The perimeter calculation therefore yields the complete coarse density relative to that prior.

Append independent positive coarse-link noise with density \(1+\eta V_eX_e\), \(0<\eta<1\). Summing X gives the full active-plane density
\[
     F_\eta(V)=\sum_{S\subseteq F}q^{|S|}\eta^{|\partial S|}V_{\partial S},
     \qquad V_{\partial S}=\prod_{e\in\partial S}V_e .
     \tag{4}
\]
Indeed a perimeter link in \(\partial S\) selects its noise factor's linear term, and every other link selects its constant term. Integrating V again leaves only empty and full surfaces, giving \(Z(A)=1+q^A\) for a connected closed plane of A coarse plaquettes. The degree-two purity of one plane is
\[
    P(A)=\frac{1+q^{2A}}{(1+q^A)^2}.
\]
The second term in Z is the wrapping surface. At \(q=\eta=1/2\) the \(2\times2\) torus and its \(2\times4\) double give purity \(257/289\), with cost at least \(32/289>1/45\) by \(-\log x\ge1-x\).

Now assign the same positive coupling to all (0,1) plaquettes of a four-dimensional torus and zero to the five other orientations. All transverse planes use disjoint active links. With b=3, put \(a=2^{-1/9}\) so \(q=1/2\), and block all four coordinates by the same straight-path prescription followed by the same noise. Compare the fine one-short-side box \(B=(6,12,12,12)\) with \(D=(12,12,12,12)\), doubling axis 0. The coarse boxes are \((2,4,4,4)\) and \((4,4,4,4)\). The active plane has eight coarse plaquettes on B and sixteen on D. There are 144 independent fine planes. For each fixed coarse transverse site, coarse active links sample just one of nine fine planes. The eight untouched planes integrate to \(Z(A)^8\); the inactive transverse links have independent Haar prior, and integrating their independent noise leaves that prior unchanged. The unnormalized output density is exactly
\[
   [Z(A)^8]^{16}\prod_{j=1}^{16} F_{\eta,j}(V).
\]
This also exhibits a possible vacuum contribution per coarse site \(8\log Z(A)/A\). Its geometry dependence comes from integrating wrapping surfaces in unused transverse planes, despite periodic local couplings. Defining \(\kappa=2\log Z_B-\log Z_D\), the complete purity and its cost satisfy
\[
 \frac{Z_D}{Z_B^2} =
 \left(\frac{65537}{66049}\right)^{144},
 \qquad
 \kappa \ge \frac{73728}{66049}>\frac1{45}.
\]
The discarded planes contribute exponent 128 and the retained planes 16. In this explicit decomposition, the discarded scalar accounts for \(128/144=8/9\) of the log cost. The split depends on the representation of the coarse density. The total cost is invariant. This block has singleton tag spaces and exactly normalized edge noise. Its predictor is straight transport. At a pulled-back fine input the predictors agree at every pair of lifted edges and the output noises are independent over *all* edges. Thus (2) holds for this model even for winding edge sets, after any consistent indexing of their edge fibers. The November predictor instead uses frames and bond tags. The example tests the inference from local conditional compatibility and normalization to a seed.

### The native SU(2) Wilson plane also obstructs that inference

The earlier `YM-R16-sheet-seed.md` gives the SU(2) torus character formula, bounds the stack's transverse multiplicity, and shows that its cost tends to zero along logarithmic running on increasing boxes. The fixed-box argument here isolates what a normalized block can deduce without such a scale estimate.

The same stack can use \(k_\beta(g)=\exp(\beta\chi_{1/2}(g)/2)\) on active plaquettes. Write \(k_\beta=\sum_j d_j a_j\chi_j\), \(a_j=d_j^{-1}\int k_\beta\chi_j\,dg\), \(d_j=2j+1\), with \(j=0,\tfrac12,\ldots\). All \(a_j\ge0\). Indeed the exponential series is a positive combination of tensor powers of the fundamental character, and each tensor power decomposes into nonnegative integer multiplicities. Evaluating at the identity gives \(\sum d_j^2a_j=e^\beta\), which justifies uniform absolute summation. Also \(a_j\le a_0\) by \(|\chi_j|\le d_j\).

On a closed periodic plane of A fine faces, expand the characters and integrate the edge matrices. Each shared link forces matching representation labels and contributes \(1/d_j\) by Schur orthogonality. Connectedness makes the label common to all faces. The contraction gives one free dimension factor per vertex. Thus the dimension exponent is \(F-E+V=0\) and \(Z_A=\sum_j a_j^A\). This argument applies to the regular periodic grids used here, with distinct adjacent faces. It gives
\[
 \frac{Z_{2A}}{Z_A^2}\le\frac{a_0^A}{\sum_j a_j^A}
          \le \frac{1}{1+(a_{1/2}/a_0)^A}.
\]
The ratio \(a_{1/2}/a_0\) is the mean of \(\chi_{1/2}/2\) under density \(k_\beta/a_0\). Its limit as \(\beta\to\infty\) is one: the continuous function has a unique maximum of one at the identity, and every neighborhood of the identity has positive Haar measure. Comparing the exterior with a smaller neighborhood having strictly greater trace shows exponential suppression outside. Thus, at any fixed A, some finite β gives \((a_{1/2}/a_0)^A>1/2\) and \(-\log P>\log(3/2)\). The anisotropic stack multiplies that log cost by the number of independent planes. Every normalized geometry-by-geometry blocking preserves this native cost. This argument uses a compact connected non-Abelian gauge group and a bare Wilson factor; the inactive orientations remain essential to the calculation.

### What the isotropic construction would need

Write the unnormalized blocked density as \(e^{v_X|X|}\widehat F_X\), using coarse sites for volume and \(\widehat Z_X=\int\widehat F_X\). For compatible B and D at the *same bare coupling* with \(|D|=2|B|\), rectangular mass-preserving transfers would give at every common scale
\[
 \kappa_{\rm fine}
 =2|B|(v_B-v_D)+2\log\widehat Z_B-\log\widehat Z_D .
 \tag{5}
\]
Mass preservation transports the original defect exactly. A sufficient new assertion is a joint bound on the terms in (5) by \(1/45\) uniformly along the physical sequence for all four short directions. One concrete strategy is to allocate a scalar-error budget \(2|B|\,|v_B-v_D|\) and bound the remaining winding contribution to \(2\log\widehat Z_B-\log\widehat Z_D\) with the remaining budget. Joint cancellations are allowed by (5). The pinned history shares the `path` field over its period index. Its `partition_eq` proves equality along one cubic trajectory. Neither field supplies a comparison of the complete unnormalized densities on these rectangular pairs.

### Replay

From this plan directory run

```sh
python3 ledger/evidence/YM-R68b/block_cover_check.py
```

The output in `ledger/evidence/YM-R68b/control.txt` includes both perimeter signs after exact integration of all 4,096 interior-link states of an open block, a row-transfer trace on widths four and heights two/four, the raw coarse-link sums on two closed tori, and the independently summed face-subset polynomial at three output configurations. The exact row transfer sums both layers of horizontal links via the trace and all inter-row vertical link choices. No fitted or Monte Carlo parameters enter these computations.

## Not done / not checked

The graph identities have no Lean implementation in this work. The rectangular November history and a quantitative bound for the isotropic bare running action are open. The SU(2) calculation uses exact harmonic analysis on decoupled planes and has no numerical check here. Independent review should check the minimizer footprint, the sheet-lift hypotheses, and the assignment of the field-independent factor.

## Resume here

The first constructive target is a common rectangular block and paired effective representation on a single physical doubling. Carry the field-independent masses of both boxes through that step. Test cancellation of the explicitly tracked wrapping terms before estimating their absolute values. Equation (5) states the finite-volume quantity the construction must control.
