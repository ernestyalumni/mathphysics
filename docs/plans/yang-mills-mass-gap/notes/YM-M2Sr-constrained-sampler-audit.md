# YM-M2Sr — Independent review of the M2 conditional Wilson sampler

Reviewed YM-M2S at 788693c0, including the registered validation design and stored validation output. **Verdict: changes.** The equilibrium equivalence of chart G and frozen paths H, local heat-bath algebra, two-dimensional character formulas, and registered geometry checks survive. The reported finite-sweep comparisons are empirical, and the claimed downward direction of the finite-sweep estimator is not guaranteed for the systematic scan in the sampler. The stronger copy-to-copy diagnostic below has a proved direction. M2 production remains outside this review.

## Labels

- **Verified by this review:** Haar disintegration giving G/H equilibrium equivalence for gauge-invariant observables, the exact geometry table by an independent count, and the character identities of C1 and C3. Stationarity of the ideal one-link updates (in exact arithmetic) follows from the conditional law.
- **Reproduced by the original author, inspected here:** A1–A4, B, C1–C3, D1/D3, E, and the F/F2 numerical results. The original F test failed in one of the registered comparisons. I have not independently replayed the Monte Carlo.
- **New elementary checks:** a systematic Gibbs counterexample to the generic bias direction, the exact copy-to-copy expectation, a closed-form geometry count, and the leading cubical strong-coupling contribution.

## Evidence

### E1. Chart and frozen-path conditionings agree at equilibrium

I read `Rust/lattice-gauge/examples/ym_m2s_sampler.rs:163–293` at the reviewed commit, especially `to_rooted` and `chart_constraint`. The parent of a non-root site removes its lowest set parity bit. Let the frame at each root be the identity and put (b_v=b_{operatorname{parent}(v)}U_{operatorname{parent}(v),a(v)}), where (a(v)) is that bit index. Put (widetilde U_e=b_xU_e b_y^{-1}). This agrees with the code, and all tree links become the identity. Conversely, the frames and the non-tree values reconstruct every original link. Product Haar measure in the original links becomes product Haar in the non-root frames and the non-tree values. This follows successively along the tree from left invariance of Haar, then by independent left and right multiplication on each remaining link. The Wilson weight is gauge invariant, so it depends on (widetilde U) only.

The first half of every straight coarse link is a root-to-midpoint tree edge. Its second half is a non-tree edge whose transformed value is exactly the two-link path product (W), because both coarse endpoints have identity frames. The distinct paths have distinct midpoint frames, and no fine link belongs to two straight coarse paths. Chart conditioning G fixes (W) for each coarse link outside T, leaving the other chart coordinates under the same Wilson tilt. Conditioning H freezes both original path links. This fixes the corresponding midpoint frame and (W). All remaining frame coordinates are independent Haar and drop out of any gauge-invariant test. Hence the pushforward of H to the chart is exactly G, for each fixed exterior product and compatible path-link pair (using the continuous positive conditional densities on the finite product group). The equality holds at every finite nonnegative coupling, every fitting geometry, and for all gauge-invariant observables, including (g_P) and its products. It follows directly from the measure, without a large-sweep comparison or a hypothesis of gauge mixing.

The mask in `Geom::chart_constraint` sets precisely tree edges and the second halves of fixed coarse links to non-free; `path_frozen` sets precisely both halves of the fixed paths to non-free. `to_rooted` checks the gauge identities before substituting identity and exact computed W. This substitution makes its separately printed "prescribed minus direct" residual zero by construction, as disclosed. The nontrivial pre-substitution check is the 1e-11 discrepancy test at lines 251–262. Gauge transformation preserves coarse plaquette traces because the root frames are identity; the result also follows from gauge invariance.

### E2. Local transition and Haar checks

I read `ym_m2s_sampler.rs:386–423,748–801,1083–1383`, `Rust/lattice-gauge/src/wilson.rs:100–128`, and `Rust/lattice-gauge/src/su2.rs:63–124`. In a given fixed-link fiber, each plaquette containing an updated link contains it once, so the local conditional law is (e^{eta a_0(UW)}dU/Z(W)) with W the six-staple sum in four dimensions. The upper and lower staple products in `Lattice::staple` have the required orientations. For (W=kv), (k>0), (vin SU(2)), right translation (U=Xv^{-1}) gives (e^{eta k a_0(X)}dX).

For the Kennedy–Pendleton sampler, write (a=eta k>0). The proposed scalar (lambda^2) at lines 90–98 of su2.rs is the sum of an exponential variate and (C^2) times a second independent exponential variate, divided by (2a), with (C=cos(2pi U)) from an independent uniform U. Since (C^2) has the Beta(1/2,1/2) law, the beta-gamma identity makes the second term Gamma(1/2,1), so the sum is Gamma(3/2,1). Acceptance is (sqrt{1-lambda^2}) on the interval [0,1]. Thus (x_0=1-2lambda^2) has density proportional to (sqrt{1-x_0^2}e^{a x_0}). The remaining three components are uniform on their sphere. The over-relaxation map (Umapsto v^{-1}U^{-1}v^{-1}) is a Haar-preserving involution preserving the local trace. Therefore each ideal link update preserves the conditional law, as does any deterministic composition of such updates.

Strict algorithmic exactness has two numerical qualifications. `heat_bath_impl` uses Haar if (a<10^{-12}), including nonzero a. This is exact at a=0, approximate otherwise. For one such draw the target/Haar density ratio lies between (e^{-2a}) and (e^{2a}), so the TV error is at most (e^{2a}-1); it is very small per update but no cumulative or stationary perturbation bound was supplied. Binary64 rounding and reunitarization also distinguish the implementation from ideal Haar and group arithmetic.

At (eta=0), G has independent Haar on all its free chart links by E1, and F/H are independent Haar on their free links directly. An ideal one-sweep update resamples each free link independently. In any ordinary fine plaquette containing at least one free link, conditioning on the other links leaves a product with one Haar factor or its inverse. Thus its trace has mean zero and second moment 1/4, as does the single-link mark in A2. In fact every fine plaquette of the chart with all coarse links frozen has a free link for this tree convention: for a plane (mu<
u), the two (
u)-edges have base parities differing by bit (mu). One has that lower bit set and hence can be neither tree nor prescribed. This independently explains why the unchanged-plaquette part of A1 had no instances.

For F/H a path in T has at least one resampled link, while G has its free prescribed value. In every R plaquette a coarse link in T occurs once (coarse side at least two). Distinct coarse paths use disjoint fine links. Consequently at zero coupling its trace in each of F/G/H is conditionally Haar, so its mean is zero and conditional variance is exactly 1/4. Post-sweep copies are independent of the outer configuration given the respective fixed values, which proves A4's null. A2's faulty frozen link instead has product of marks equal to its initial squared trace and therefore expectation 1/4. The test and its negative control probe the intended constraint.

`sweep` touches precisely the entries of the mask's free list, and `check_fixed` checks all others against the input bits. Check B inspects fixed links after every sweep, plus the forest identities, prescribed coarse products, and the changed/free mask after the first sweep. This is a genuine integrity check, though it does not test equilibration. The code's norm and proximity tests should explicitly reject nonfinite values if used as production guards (comparisons to a NaN otherwise return false). The registered parameter values are within the integer field widths of the stream and records; production readers should independently verify finite values, the complete set and uniqueness of records, exact header geometry, and monotone checkpoint order. The current quick-look parser/summary is expressly not that reader.

### E3. Independent closed-form reproduction of the geometry

I read `ClassData::new`, lines 326–377, and the lattice indexing and plaquette orientation in `Rust/lattice-gauge/src/torus.rs`. In four dimensions put (n'=2m), let (e_iin{0,1}) be the cube offset along axis i and (k=sum e_i). A coarse path in direction i touches the fine cube for (m+e_i) possible parallel starts and m possible starts in each transverse direction. Thus
[
 |T|=(4m+k)m^3.
]
In a coarse plane (mu,
u), for fixed transverse coordinates in the cube, write (B_i) for the coarse coordinate interval whose even fine sites lie in the cube (length m), (A_i) for the touching path-start interval (length (m+e_i)), and (B'_i=B_icup(B_i-1)) (length (m+1)). Then (A_isubseteq B'_i), and the R positions in the plane form ((A_mu	imes B'_
u)cup(B'_mu	imes A_
u)). Their count is (m^2+2m+e_mu+e_
u-e_mu e_
u). Multiplying by m² transverse choices and summing over the six planes gives
[
 |R|=m^2igl[6(m^2+2m)+3k-	binom{k}{2}igr].
]

For each tile of two fine positions per coordinate, let (c_i) count the positions in the cube and (d_i) count positions one step before its left boundary. A fine plaquette is touched precisely when its base p, p+e_mu or p+e_
u lies in the fine cube. In a transverse fitting plane the number of touched fine plaquettes in a coarse tile is (c_mu c_
u+d_mu c_
u+c_mu d_
u).

If an axis offset is even, its enlarged interval has one incoming tile with (c,d)=(0,1) and m interior tiles (2,0). If it is odd, its low and high tiles have (1,1) and (1,0), with m−1 mid tiles (2,0). Counting only R tiles gives the following histogram by pair of parities in the two active directions. This is a separate counting derivation from the program's explicit fine-plaquette loops.

| parity pair | u=0 | u=1 | u=2 | u=3 |
|---|---:|---:|---:|---:|
| 00 | m² | 0 | 2m | 0 |
| 01 | m² | 0 | 2m−1 | 2 |
| 11 | m²−1 | 1 | 2m | 1 |

Multiply by m² for transverse positions and respectively by (inom{4-k}{2},k(4-k),inom{k}{2}) for the plane choices. The resulting ten tuples reproduce the registered table:

| n' | k | T | R | u counts 0,1,2,3 |
|---|---:|---:|---:|---|
| 2 | 0 | 4 | 18 | 6,0,12,0 |
| 2 | 1 | 5 | 21 | 6,0,9,6 |
| 2 | 2 | 6 | 23 | 5,1,8,9 |
| 2 | 3 | 7 | 24 | 3,3,9,9 |
| 2 | 4 | 8 | 24 | 0,6,12,6 |
| 4 | 0 | 64 | 192 | 96,0,96,0 |
| 4 | 1 | 72 | 204 | 96,0,84,24 |
| 4 | 2 | 80 | 212 | 92,4,80,36 |
| 4 | 3 | 88 | 216 | 84,12,84,36 |
| 4 | 4 | 96 | 216 | 72,24,96,24 |

The selected class-0 plaquette at the incoming μ tile has u=2, at both interior tiles u=0, and the class-4 high/high tile has u=3. These checks use the registered geometries, with enough separation from torus wrapping that enlarged intervals have no duplicate coordinates.

### E4. Two-dimensional exact conditional expressions

I read `exact::{b,b1,b2,torus_moments,block_moments}`, lines 896–948, and `v_c_conditional2d`, lines 1505–1637, as well as `Rust/lattice-gauge/src/character.rs:48–91`. The coefficient of the SU(2) character of dimension n in (e^{eta a_0(U)}) is (n b_n), (b_n=2I_n(eta)/eta). Orthogonality of representation matrices yields
[
 int chi_n(AU)chi_m(U^{-1}B)dU=delta_{nm}chi_n(AB)/n.
]
For a rectangular disk of A fine plaquettes with the entire boundary fixed, successive gluing gives (Z(V;{eta_p})=sum_n nchi_n(V)prod_{p=1}^A b_n(eta_p)). A derivative in one plaquette coupling inserts its trace. Derivatives twice in the same coupling and once in each of two distinct couplings insert respectively its squared trace and their product. Dividing the partition derivatives by Z (rather than taking a second derivative of log Z) gives exactly C3's raw second moments and correlations. In the rooted 2D chart each cell has its boundary links fixed to the two straight path halves, and the internal links of distinct cells are disjoint. One of its four internal links is a tree edge, leaving three free. With one shared coarse link free, adjacent cells merge through its free second half (the first remains a removable tree edge). The strip in C3 is two adjacent cells on side six, has non-wrapping disk geometry, and its six-link coarse boundary product in the code has the stated orientation. Other cells remain conditionally independent. For side four the two-cell cells themselves are disks; fixed boundary paths are sufficient even when adjacent coarse sites occur on a side-two coarse torus. No global torus holonomy integration is missing from these fully conditioned disks.

For an unconditioned 2D periodic torus, link integrations force equal representation labels on every face. The factors (n^{V_{mathrm{sites}}-E_{mathrm{links}}+F_{mathrm{plaquettes}}}=n^0) yield (sum_nprod_p b_n(eta_p)). The same derivatives yield C1.

Finally (I'_n=I_{n+1}+nI_n/eta), (I'_{n+1}=I_n-(n+1)I_{n+1}/eta). With (ho=I_{n+1}/I_n), this gives (ho'=1-ho^2-(2n+1)ho/eta), precisely the derivative expressions in the code. The series sums to n=80 are numerical approximations, not exact evaluations in floating point; the tail is negligible at the registered (etale3). For example the factorial-series bound (I_n(eta)le(eta/2)^n e^{eta^2/[4(n+1)]}/n!) holds termwise, and the differentiated series has at most polynomial n factors (differentiate the nonnegative powers). Combined with (|chi_n(V)|le n) and the positive disk partition lower bound (e^{-eta A}), this controls all the omitted numerator and denominator terms rapidly on these fixtures. The special limiting character expression at (cos	heta=pm1) has the correct sign (n(pm1)^{n-1}).

### E5. What the failed finite-sweep comparison means

The two ideal chains are stationary for the respective equal coarse-invariant equilibrium laws, but their sweep transition kernels are different. H updates non-root off-path coordinates including many tree links of G; the induced transition on invariant observables can act on several chart links at once via changed frames. G updates just its chart coordinates. Different relaxation rates are therefore plausible. The stored F failure and supplementary F2 results are consistent with a larger initial correlation for G. For class 0, (eta=2.4), original (V_O) at s=30 is 0.167732(G) vs 0.181346(H), paired z=5.50; (V_{CC}) is 0.174521 vs 0.184622. F2 (separate seed, supplementary) gives (V_O(G)) 0.171407, 0.180139, 0.183438, 0.186219 at s=30,60,120,240, whereas H gives 0.185582, 0.184029, 0.185011, 0.183499. These support the relaxation explanation in the tested observables. The statistics do not prove exact mixing at s=240 or at any finite s, or diagnose the specific gauge-coordinate correlations causing slow relaxation. The F verdict remains failed.

**Finite-sweep bias requires an important correction.** Suppose the outer configuration is truly distributed by the Wilson law, I is one of the conditioning records, (K) is the stationary conditional one-composite Markov operator and (f=g-mathbb E[gmid I]). Then
[
 mathbb E[V_O(s)mid I]=|f|_I^2-langle f,K^s fangle_I .
]
The systematic scan is a product of individual reversible projections, possibly with interspersed over-relaxations. That product need not be self-adjoint or positive. Nonnegative autocorrelation and downward bias of (V_O(s)) do not follow from stationarity.

Independent exact counterexample: take a jointly Gaussian centered pair X,Y with unit variances and correlation 1/2. Update X conditional on Y, then Y conditional on the new X. Each update is an exact heat-bath projection and the chain is stationary. For (g=X-Y), (Kg=Y/4), (mathrm{Var}(g)=1), and (langle g,Kgangle=-1/8), giving (V_O(1)=9/8>1). For s positive, (K^s g=4^{-s}Y) and the covariance stays negative. Truncating g to a sufficiently large finite interval preserves the strict negative sign at any fixed s by L² continuity. This is a counterexample to the generic systematic-Gibbs inference, without a claim that the particular SU(2) observable has a negative covariance.

A useful existing diagnostic is the copy-to-copy estimator (V_{CC}) in `summarize` (lines 634–667). Given the outer start U and I, the two inner copies are independent draws from the transition law (K^s(U,cdot)). Conditional stationarity then gives the exact identity
[
 mathbb E[V_{CC}(s)mid I]=|f|_I^2-|K^s f|_I^2.
]
Thus its expectation is always below the true conditional variance and nondecreasing with s, since K is an L² contraction. All these identities integrate over I. They explain why (V_{CC}) offers a monotone lower diagnostic for mixing even for nonreversible sweeps. They also show why agreement of two consecutive checkpoints, or of (V_O) and (V_{CC}), cannot by itself bound the unobserved residual for a slow mode. The registered criterion is an empirical gate. The ordering (V_mathcal Fle V_mathcal G) holds for exact equilibrium conditional variances by nested conditioning, but does not follow for either pair of finite-sweep estimators. A lower bound on the exact averaged ratio needs a certified lower estimate of the G variance and a certified upper estimate of the F variance, or equivalent rigorous mixing bounds. The finite-sample measured ratio alone cannot certify such a lower bound. A palindromic heat-bath composite followed by its reversed scan would make the operator positive self-adjoint, restoring a nonnegative (V_O) bias in the ideal algorithm without changing its invariant law; this still would not supply an equilibration rate.

### E6. Small-coupling scope and statistical reporting

The series of D1 is correct. The numerical statement in the validation design D2 that the 4D correction to (I_2/I_1) is below (10^{-9}) at (eta=0.05) is not supported by an (O(eta^5)) term. In particular, the elementary fundamental-representation cube surface has normalized weight (2^{6-12+8}(I_2/I_1)^6=4u^6) with (u=I_2/I_1). Four cubes meet a fixed plaquette in d=4, so differentiating this contribution in the plaquette's own coupling gives (16u^5u'), whose leading coefficient is (eta^5/256), about (1.22cdot 10^{-9}) at the stated coupling. This checks an actual contribution and its scale, without claiming a certified remainder bound. The D3 Monte Carlo errors are much larger, so its stated agreement does not resolve the correction.

The 4.5-standard-error family gate is a useful empirical regression rule, not a demonstrated probability guarantee when batches can be autocorrelated. The outer sequence in F/F2 used ten outer updates between configurations; `summary` computes independent-configuration SEs. Before relying on the production M2 interpretation, measure the autocorrelation of the outer per-configuration difference sums and use an appropriate blocked paired SE. The reduction should retain both same-start independent-copy and outer-copy diagnostics and handle shared outer starts, classes, copies, and checkpoints as one configuration cluster. The class average is a ratio of sums weighted by (m_k) and |R_k| (or equivalently their per-plaquette sums); it is not an unweighted average of quick-look class ratios.

## Not done / not checked

I inspected all cited source locations and the pinned validation receipt but ran no sampler or build. The desktop was under memory pressure during the review. The hand counts, character derivation, local transition derivation, and exact projection counterexample are independent of the Monte Carlo implementation. There is no independent numerical replication of the original tests here.

No M2 production or pilot was authorized or launched as part of this review. In particular no rate of mixing for N=8 or 12 at large coupling is known, and no rigorous finite-sweep systematic-error enclosure or physical M2 value is established. The registered F comparison remains failed.

## Resume here

Use H as the equilibrium conditioning if the PI resumes this design. Its equality with G for invariant observables is an exact measure identity, independent of the F2 comparison. Before production register a pilot at the actual sizes/couplings, clarify empirical versus certified claims, retain (V_{CC}) and (V_O) at several checkpoints, verify the outer autocorrelation and implement a strict independent reducer. If claim scope requires a mathematical lower bound on the ratio rather than a spectral/mixing estimate, derive a directional finite-sweep error control or use an exact conditional computation first. No physical mass-gap conclusion follows from this sampler audit.
