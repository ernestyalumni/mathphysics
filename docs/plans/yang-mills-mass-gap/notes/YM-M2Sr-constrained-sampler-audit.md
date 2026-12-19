# YM-M2Sr — Independent review of the M2 conditional Wilson sampler

Reviewed YM-M2S at 2392f374, its validation design, and stored validation output. **Verdict: changes.** The equilibrium equivalence of chart G and frozen paths H, local heat-bath algebra, two-dimensional character formulas, and registered geometry checks survive. The reported finite-sweep comparisons are empirical. The claimed downward direction of the finite-sweep estimator is not guaranteed for the systematic scan in the sampler. The copy-to-copy diagnostic below has a proved direction. M2 production remains outside this review.

## Labels

- **Verified by this review:** Haar disintegration giving G/H equilibrium equivalence for invariant observables, the geometry table by independent counting, and C1/C3 character identities. Stationarity of ideal one-link updates follows from their conditional law in exact arithmetic.
- **Reproduced by the original author, inspected here:** A1–A4, B, C1–C3, D1/D3, E, and F/F2. The original F test failed on one registered comparison. I have not independently replayed the Monte Carlo.
- **New elementary checks:** a systematic Gibbs counterexample to the generic bias direction, the exact copy-to-copy expectation, a closed-form geometry count, and the leading cubical strong-coupling contribution.

## Evidence

### E1. Chart and frozen-path conditionings agree at equilibrium

I read Rust/lattice-gauge/examples/ym_m2s_sampler.rs:163–293 at the reviewed commit, especially to_rooted and chart_constraint. The parent of a non-root site removes its lowest set parity bit. Let the frame at each root be the identity and put \(b_v=b_{\operatorname{parent}(v)}U_{\operatorname{parent}(v),a(v)}\), where \(a(v)\) is that bit index. Put \(\widetilde U_e=b_xU_e b_y^{-1}\). All tree links become identity. Conversely, the frames and non-tree values reconstruct every original link. Product Haar in the original links becomes product Haar in the non-root frames and non-tree values, successively along the tree by left invariance, then by independent left and right multiplication on the remaining links. The Wilson weight is invariant, so depends on \(\widetilde U\) only.

The first half of every straight coarse link is a root-to-midpoint tree edge. Its second half is a non-tree edge whose transformed value is exactly the path product \(W\), since both coarse endpoints have identity frames. The paths have distinct midpoint frames and no fine link belongs to two paths. Chart G fixes \(W\) for each coarse link outside T. H freezes both original path links, hence fixes the corresponding midpoint frame and \(W\). All remaining frames are independent Haar and drop out of every gauge-invariant test. Thus the pushforward of H to the chart equals G for each fixed exterior product and compatible path-link pair (using continuous positive conditional densities on the finite product group). This holds for every finite nonnegative coupling, every fitting geometry, and all gauge-invariant observables, including the joint law of the \(g_P\).

The masks implement exactly these constraints. The forest identities and prescribed W are checked before they are substituted at lines 251–262; the separately printed prescribed-minus-direct residual is zero by construction, as disclosed. The pre-substitution discrepancy check at 1e-11 is nontrivial. Coarse plaquette trace invariance also follows from the identity frames at roots.

### E2. Local transition and Haar checks

I read ym_m2s_sampler.rs:386–423,748–801,1083–1383, Rust/lattice-gauge/src/wilson.rs:100–128, and Rust/lattice-gauge/src/su2.rs:63–124. Each plaquette containing an updated link contains it once, so the local conditional law is \(e^{\beta a_0(UW)}dU/Z(W)\) with W the six-staple sum in four dimensions. The upper and lower staple products in Lattice::staple have the correct orientations. For \(W=kv\), \(k>0\), \(v\in SU(2)\), right translation \(U=Xv^{-1}\) gives \(e^{\beta k a_0(X)}dX\).

For the Kennedy–Pendleton sampler write \(a=\beta k>0\). The proposal \(\lambda^2\) at su2.rs:90–98 is the sum of an exponential variate and \(C^2\) times a second independent exponential variate, divided by \(2a\), with \(C=\cos(2\pi U)\) from an independent uniform U. Since \(C^2\) has the Beta(1/2,1/2) law, the beta-gamma identity makes that second term Gamma(1/2,1). The sum is Gamma(3/2,1). Acceptance is \(\sqrt{1-\lambda^2}\) on [0,1]. Thus \(x_0=1-2\lambda^2\) has density proportional to \(\sqrt{1-x_0^2}e^{a x_0}\). The other components are uniform on their sphere. Over-relaxation \(U\mapsto v^{-1}U^{-1}v^{-1}\) is a Haar-preserving involution preserving the local trace. Every ideal single-link update preserves the conditional law, as does a deterministic composition.

Strict algorithmic exactness has two numerical qualifications. The implementation uses Haar if \(a<10^{-12}\), including nonzero a. This is exact at a=0, approximate otherwise. For such a draw the target/Haar density ratio is between \(e^{-2a}\) and \(e^{2a}\), giving TV error at most \(e^{2a}-1\) per update, with no cumulative/stationary perturbation estimate supplied. Binary64 rounding and reunitarization also distinguish implementation from ideal arithmetic.

At \(\beta=0\), G has independent Haar on its free chart links by E1, F/H directly. An ideal one-sweep update resamples every free link independently. Any plaquette containing a free link has a Haar factor even conditional on other links; its trace has mean zero and second moment 1/4. In fact every fine plaquette of the all-coarse-fixed chart has a free link for this tree convention. For a plane \(\mu<\nu\), the two \(\nu\)-edges have base parities differing by bit \(\mu\). One has that lower bit set and can be neither tree nor prescribed. This independently explains why the unchanged-plaquette part of A1 had no instances.

For F/H a path in T has at least one resampled link and for G its prescribed value is free. Distinct coarse paths use disjoint fine links, and a coarse link in an R plaquette occurs once at coarse side at least two. The plaquette trace in each conditioning is therefore conditionally Haar at zero coupling and has conditional variance exactly 1/4. Post-sweep copies are independent of the outer configuration given the record, proving A4's null. A2's faulty frozen link has product of marks equal to its initial squared trace, hence expectation 1/4.

The sweep touches only the free list, check_fixed checks all others against input bits, and B inspects fixed links, forest identities, coarse products, and changed/free mask. This is a genuine integrity check with no equilibration implication. Norm and proximity guards should explicitly reject nonfinite values as production checks (comparisons to NaN otherwise return false). Production readers should independently verify finite values, complete and unique records, exact header geometry, and monotone checkpoint order. The current quick-look parser/summary is expressly separate from that reader.

### E3. Independent closed-form reproduction of the geometry

ClassData::new, lines 326–377, and Rust/lattice-gauge/src/torus.rs give the indexing and plaquette orientation. In four dimensions put \(n'=2m\), let \(e_i\in\{0,1\}\) be the cube offset along axis i and \(k=\sum e_i\). A coarse path in direction i touches the cube at \(m+e_i\) parallel starts and m starts in each transverse direction. Thus
\[
 |T|=(4m+k)m^3.
\]
For a plane \(\mu,\nu\), at fixed transverse coordinates within the cube, write \(B_i\) for the coarse interval whose even fine sites are in the cube (length m), \(A_i\) for the touching path-start interval (length \(m+e_i\)), and \(B'_i=B_i\cup(B_i-1)\) (length \(m+1\)). Then \(A_i\subseteq B'_i\), and R is \((A_\mu\times B'_\nu)\cup(B'_\mu\times A_\nu)\). Its count is \(m^2+2m+e_\mu+e_\nu-e_\mu e_\nu\). Multiplying by m² transverse choices and summing over six planes gives
\[
 |R|=m^2\bigl[6(m^2+2m)+3k-\tbinom{k}{2}\bigr].
\]
For each tile of two fine positions per axis, let \(c_i\) count positions in the cube and \(d_i\) count positions one step before its left boundary. A fine plaquette is touched precisely when its base p, p+e_\mu or p+e_\nu lies in the cube. In a transverse fitting plane the number of touched fine plaquettes in the coarse tile is \(c_\mu c_\nu+d_\mu c_\nu+c_\mu d_\nu\).

For even offset the enlarged interval has one incoming tile (c,d)=(0,1) and m interior tiles (2,0). For odd offset low and high tiles have (1,1) and (1,0), with m−1 mid tiles (2,0). Counting R tiles gives the following histogram by pair of parities in the two active directions, independently of the explicit source loops.

| parity pair | u=0 | u=1 | u=2 | u=3 |
|---|---:|---:|---:|---:|
| 00 | m² | 0 | 2m | 0 |
| 01 | m² | 0 | 2m−1 | 2 |
| 11 | m²−1 | 1 | 2m | 1 |

Multiply by m² for transverse positions and respectively by \(\binom{4-k}{2},k(4-k),\binom{k}{2}\) for plane choices. The ten resulting tuples reproduce the registered table.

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

The selected class-0 plaquette at the incoming μ tile has u=2, at both interior tiles u=0, and class-4 high/high tile u=3. The registered geometries have enough separation to avoid duplicate coordinates in enlarged intervals.

### E4. Two-dimensional exact conditional expressions

I read exact::{b,b1,b2,torus_moments,block_moments}, lines 896–948, v_c_conditional2d, lines 1505–1637, and Rust/lattice-gauge/src/character.rs:48–91. The coefficient of the SU(2) character of dimension n in \(e^{\beta a_0(U)}\) is \(nb_n\), \(b_n=2I_n(\beta)/\beta\). Matrix-element orthogonality gives
\[
 \int \chi_n(AU)\chi_m(U^{-1}B)dU=\delta_{nm}\chi_n(AB)/n.
\]
For a rectangular disk of A fine plaquettes with its boundary fixed, successive gluing gives \(Z(V;\{\beta_p\})=\sum_n n\chi_n(V)\prod_{p=1}^A b_n(\beta_p)\). Derivatives in one plaquette coupling insert its trace; twice in the same coupling and once in each of two distinct couplings insert respectively its squared trace and their product. Dividing partition derivatives by Z gives C3's raw second moments and correlations.

In the rooted 2D chart each cell's boundary links are fixed to the two straight path halves, internal links of distinct cells are disjoint, and one of the four internal links is a tree edge, leaving three free. With one shared coarse link free, adjacent cells merge through its free second half (the first remains a removable tree edge). The C3 strip is two adjacent cells on side six, a non-wrapping disk, and its six-link coarse boundary in code has the stated orientation. Other cells remain conditionally independent. At side four each individual cell is a disk despite the side-two coarse torus. No global torus holonomy integration is missing from fully conditioned disks.

For the unconditioned 2D periodic torus, link integrations force equal representation labels on every face, and the factor \(n^{V_{\mathrm{sites}}-E_{\mathrm{links}}+F_{\mathrm{plaquettes}}}=n^0\) gives \(\sum_n\prod_p b_n(\beta_p)\). The same derivatives yield C1.

The identities \(I'_n=I_{n+1}+nI_n/\beta\), \(I'_{n+1}=I_n-(n+1)I_{n+1}/\beta\) give \(\rho'=1-\rho^2-(2n+1)\rho/\beta\) for \(\rho=I_{n+1}/I_n\), exactly the derivative expressions of the code. Sums to n=80 are numerical approximations; the tail is negligible at the registered \(\beta\le3\). The bound \(I_n(\beta)\le(\beta/2)^n e^{\beta^2/[4(n+1)]}/n!\) holds termwise, and differentiated positive series incur at most polynomial n factors. Together with \(|\chi_n(V)|\le n\) and the disk partition lower bound \(e^{-\beta A}\), this controls every discarded numerator and denominator rapidly on these fixtures. The limiting expression at \(\cos\theta=\pm1\) has correct sign \(n(\pm1)^{n-1}\).

### E5. What the failed finite-sweep comparison means

The stationary equilibrium invariant-observable laws coincide while transition kernels differ. H updates non-root off-path coordinates including tree links of G; the transition on chart variables can change several links at once via changed frames. G updates only its chart coordinates. Different relaxation rates are plausible. Stored results support larger initial correlation for G on the tested observables. At class 0 and \(\beta=2.4\), original \(V_O\) at s=30 is 0.167732(G) vs 0.181346(H), paired z=5.50. \(V_{CC}\) is 0.174521 vs 0.184622. F2 (separate seed, supplementary) gives \(V_O(G)\) 0.171407, 0.180139, 0.183438, 0.186219 at s=30,60,120,240; H gives 0.185582, 0.184029, 0.185011, 0.183499. These do not prove equilibration at s=240 or diagnose the specific slow coordinate. The F verdict remains failed.

**Finite-sweep bias requires correction.** Suppose the outer configuration actually follows the Wilson law, I is the conditioning record, \(K\) the stationary conditional one-composite Markov operator, and \(f=g-\mathbb E[g\mid I]\). Then
\[
 \mathbb E[V_O(s)\mid I]=\|f\|_I^2-\langle f,K^s f\rangle_I .
\]
The systematic scan is a product of individual reversible projections, possibly with over-relaxations. That product need not be self-adjoint or positive. Nonnegative autocorrelation and downward bias of \(V_O(s)\) do not follow from stationarity.

Independent exact counterexample: take jointly Gaussian centered X,Y of unit variances and correlation 1/2. Update X conditional on Y, then Y conditional on the new X. Each update is an exact heat-bath projection and the chain stationary. For \(g=X-Y\), \(Kg=Y/4\), \(\mathrm{Var}(g)=1\), and \(\langle g,Kg\rangle=-1/8\), giving \(V_O(1)=9/8>1\). For positive s, \(K^s g=4^{-s}Y\) and the covariance stays negative. Truncating g to a sufficiently large finite interval preserves the strict negative sign at any fixed s by L² continuity. This refutes the generic systematic-Gibbs inference, without a claim that the particular SU(2) observable has a negative covariance.

A useful existing diagnostic is \(V_{CC}\), the copy-to-copy estimator in summarize (lines 634–667). Given the outer start U and I, the two copies are independent draws from \(K^s(U,\cdot)\). Stationarity gives
\[
 \mathbb E[V_{CC}(s)\mid I]=\|f\|_I^2-\|K^s f\|_I^2.
\]
Its expectation is always below the true conditional variance and nondecreasing with s by L² contraction. The identities integrate over I. Agreement at consecutive checkpoints, or of \(V_O\) and \(V_{CC}\), cannot by itself bound the unobserved residual of a slow mode. Ordering \(V_\mathcal F\le V_\mathcal G\) holds for equilibrium variances by nested conditioning but does not follow for either pair of finite-sweep estimators. A lower bound on the theoretical averaged ratio needs a certified lower estimate of G variance and upper estimate of F variance, or equivalent rigorous mixing bounds. The finite-sample ratio alone cannot certify such a lower bound. A forward heat-bath scan followed by its reverse would make the composite positive self-adjoint, restoring nonnegative \(V_O\) bias in the ideal algorithm while preserving its equilibrium law, still without supplying a mixing rate.

### E6. Small-coupling scope and statistical reporting

D1's series is correct. The validation design D2 assertion that the 4D correction to \(I_2/I_1\) is below \(10^{-9}\) at \(\beta=0.05\) does not follow from \(O(\beta^5)\). The elementary fundamental-representation cube has normalized weight \(2^{6-12+8}(I_2/I_1)^6=4u^6\), \(u=I_2/I_1\). Four cubes meet a fixed plaquette in d=4. Differentiating this contribution in that plaquette's coupling gives \(16u^5u'\), leading coefficient \(\beta^5/256\), about \(1.22\cdot10^{-9}\) at the stated coupling. This checks an actual contribution and its scale without claiming a remainder enclosure. D3's MC errors are much larger and cannot resolve this correction.

The 4.5-standard-error family gate is an empirical regression rule; batches may be autocorrelated, so coverage needs a separate justification. Outer configurations in F/F2 used ten updates of separation and summary computes independent-configuration SEs. For M2 measure autocorrelation of the outer per-configuration difference sums and use a blocked paired error. Retain both copy-to-copy and outer-copy diagnostics and treat a shared outer start, classes, copies, and checkpoints as one configuration cluster. The class average is a ratio of sums with weights \(m_k\) and \(|R_k|\) (or per-plaquette sums); an unweighted average of quick-look class ratios would be incorrect.

## Not done / not checked

I inspected pinned source locations and the validation receipt but ran no sampler/build. Desktop memory was under pressure. The hand counts, character derivation, transition derivation, and projection counterexample are independent of the Monte Carlo implementation. No second numerical replication of the original tests was done here.

No M2 production or pilot was launched. No rate of mixing for the registered larger lattices, rigorous finite-sweep systematic-error enclosure, or physical M2 value is established. The registered F comparison remains failed.

## Resume here

If the PI resumes M2, use H as the equilibrium conditioning because equality with G for invariant observables is an exact measure identity. Register a pilot at actual sizes/couplings, clarify estimate versus bound, retain \(V_{CC}\) and \(V_O\) at several checkpoints, verify outer autocorrelation and implement the strict independent reducer. A mathematical lower bound on the ratio needs directional finite-sweep error control or exact conditional computation. No physical mass-gap conclusion follows from the sampler audit.
