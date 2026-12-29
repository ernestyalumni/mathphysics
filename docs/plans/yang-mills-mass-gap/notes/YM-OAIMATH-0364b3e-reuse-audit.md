# What the December OpenAI math release can contribute to the Yang–Mills program

Audit date: 2026-12-28. Read-only upstream snapshot: OAIMATH at
`0364b3e06d1c3b91010358658966a9ae79491f15`. The revision used by older
work packets remains the one in [SOURCES.md](../SOURCES.md).

## Result

The audit found no result in this snapshot that supplies a finite-box seed for
four-dimensional SU(2) Wilson theory on the native coupling trajectory, or
establishes a gap in its continuum vacuum. The closest proof templates are the
two-dimensional \(O(n)\) site-spin papers in family 215. The closest directly
reusable formal statements are finite trace inequalities, conditional entropy
identities, and positive quadrature estimates.

For the current Wilson route, the order of work is to match the observable and
physical scale, find a bound for the actual Wilson box, and then apply the
appropriate growth criterion. The released planar results help design the
second step. The generic Lean results can help check algebra used in it.
[November construction](YM-O10-november-submission.md) ·
[Native growth](YM-R134-one-unit-growth.md) ·
[Diagonal criterion](YM-R138b-diagonal.md)

## Coverage and evidence

The audit inventoried the tracked snapshot and screened the 382 numbered
families in `overview.tex` across all 17 subject headings. It counted 764
preprint PDF links in `CONTENTS.md`, consistent with the README. This includes the path with a literal parenthesis at line 8240. The Git tree
contains 13,383 paths under `preprints/`, 257,583 under `lean/`,
and 474 Comparator JSON configurations. These counts include variants and
support files. They measure catalog coverage. The evidence below comes from
focused reads of theorem statements, assumptions, selected proofs and Lean
bodies. No upstream proof was independently replayed in Lean.

An independent source sweep checked direct Yang–Mills candidates and the delta
from the historical pin. A formal-method reader checked reusable declarations.
A contrarian reader checked candidate transfers against Wilson counterexamples
and the finite trace criterion. Astra separately checked the closest candidate
families. The reading split was posted to Kimi on the shared tracker
(`local:13`, comment `3434`).

Family 215's five manuscript trees, Comparator target and solution paths are
unchanged from the historical pin. The delta review also used December 19
first parent `25d68c071b`. December's additions include classical
four-dimensional gauge geometry, discussed below. See
`OAIMATH@0364b3e:history.md:5–22` and `OAIMATH@0364b3e:overview.tex`.

In the tables, **reuse** means a specific conditional application is identified,
**template** means the proof architecture is worth following with new Wilson
estimates, and **defer** means the existing result is outside the current
proof route. The labels refer to this program. The rest of the catalog was
screened, with no claim about unreviewed proofs.

## Family 215

The links for all five papers are grouped at
`OAIMATH@0364b3e:CONTENTS.md:4959–5012`. Paper claims and the
Comparator endpoint are distinct evidence.

| Source | Use in this program | Hypothesis to check before transfer |
|---|---|---|
| *Exponential decay in two-dimensional classical \(O(n)\) models*, Theorem 1.1 | **Template.** Uniform spatial bounds over finite free subgraphs at fixed \(n\ge3\) and fixed inverse temperature, with ferromagnetic edge strengths in \([0,\beta]\). | The variables are \(S^{n-1}\) site spins connected by pair energies. Local gauge invariance and plaquette interactions change both the observables and the positivity argument. |
| *Sharp mass bounds for the two-dimensional \(O(4)\) model* and *Exact mass asymptotics for the two-dimensional \(O(4)\) lattice model* | **Template.** Separate the matching of couplings from bounds on transfer sectors. The sharp bounds use full traces and box doubling. The exact asymptotics paper uses polynomial observables to identify the one-spin and full spectral edges, including singlets. | The action called Wilson in the paper is the \(S^3\) nearest-neighbor **site-spin** action. The full-edge upgrade uses ferromagnetic pairing and a covariance inequality for polynomials of site spins. Find a Wilson replacement on gauge-invariant slice observables and retain all relevant sector multiplicities. |
| *The canonical massive continuum limit of the two-dimensional \(O(3)\) model* and *An isolated particle pole for the two-dimensional \(O(3)\) spin field* | **Template.** Fix native units by convergent observables and separately prove control of the terminal matching region. The pole proof is downstream of the constructed spin field. | The paper's \(S^2\) spin susceptibility and second-moment normalization depends on that field's short-distance behavior. For the grade-four Yang–Mills trace, first construct an observable scale with a finite, nondegenerate continuum reading and a native matching statement. |

Exact source anchors at the audit pin:

- `lean/docs/215.md:3–15` and `lean/ComparatorChallenges/ClassicalON.lean:46–54`
  give the finite free-boundary spin proposition. The Comparator challenge
  intentionally contains a placeholder. Read the proof in
  `lean/OAI/Probability/ClassicalON/Main.lean:19–42` and the challenge,
  solution and allowed axioms in `lean/ComparatorChallenges/ClassicalON.json`.
- `preprints/Exact-mass-asymptotics-for-the-two-dimensional-O4-lattice-model-October-5-2026/build/sections/01-introduction.tex:13–66`
  and `build/sections/02-wilson.tex:20–29,66–81,142–162,358–402` relative to that manuscript root.
  Read Propositions 2.2–2.3 for the correlation-to-spectrum step and its
  assumptions. For the earlier paper's full traces and box doubling see
  `preprints/Sharp-mass-bounds-for-the-two-dimensional-O4-model-September-23-2026/build/sections/introduction.tex:95–135,173–177,253–266`.
- `preprints/The-canonical-massive-continuum-limit-of-the-two-dimensional-O3-model-October-4-2026/build/sections/introduction.tex:40–80,95–124`
  defines the spin normalization and states the continuum claims. The two
  \(O(3)\) papers and the two \(O(4)\) mass papers are paper-level evidence
  for this audit. The Comparator statement covers the finite spin correlation
  result alone.

A fixed-cutoff Wilson analogue of the separating algebra can start from gauge
averages of matrix coefficients on a finite slice. Density at each cutoff is
only the starting point. The estimates used to read the edge or control the
native trace must carry through the changing cutoff, observables and volume.
[Earlier planar reading](YM-R01-n1-digest.md) ·
[Wilson comparison reading](YM-R06-tomboulis-ito-seiler.md)

## Reusable finite lemmas

Paths in this table are relative to `OAIMATH@0364b3e`. The audit
read proof bodies. It did not check import closure or portability from that
release's Lean 4.34.1 to the November construction's Lean 4.32.0.

| Declaration or module | Candidate use and preconditions |
|---|---|
| `lean/OAI/Probability/BinarySweep/MatrixBounds/TraceConvex.lean:198`, `trace_diagonal_sandwich`; `MatrixBounds/BlockTrace.lean:133`, `weighted_block_trace_holder` | **Reuse.** Bounds for closed finite transfer products with normalized nonnegative diagonals, contraction matrices, and nonnegative powers summing to one, or an even weighted block cycle. Reduce to a finite positive transfer representation first and account for the weight normalizations. |
| `lean/OAI/Probability/BinarySweep/GridBounds/ProjectionSplitting.lean:25`, `schatten_projection_split`; `FiniteLaws/LinearEvenMoment.lean:52`, `linear_trace_holder` | **Reuse.** Organize overlaps and Schatten norms in finite matrix trials. Projection splitting retains the overlap terms. Their smallness remains a separate estimate. |
| `lean/OAI/Probability/PosteriorReplicas/Information/ConditionalKL.lean:18`, `klDiv_kernel_prod_decomposition`; `Information/ConditionalPiKL.lean:37,58` | **Reuse.** Track the common history law and add the marginal KL defects when the proposed product differs from the true product of conditional marginals. Check the kernel, finiteness and measurability hypotheses. |
| `lean/OAI/Probability/InvariantIsing/Core/KernelRelativeEntropy.lean:56,63`; `Core/KernelProductEntropy.lean:13,25`; `Core/TiltedRelativeEntropy.lean:30` | **Reuse.** Chain rule, pushforward, independent continuation and Gibbs-tilt entropy. Supply the required domination, integrability and measurable kernel. Spin-specific parts of the surrounding development are unnecessary. |
| `lean/OAI/MeasureTheory/CompactFactors/RelativeCenters.lean:169`, `condDistrib_equivariant`; `CompactFactors/Kernels.lean:622`, `RelativeProduct.law_eq_mixture` | **Reuse.** Conditional symmetry and two conditional copies. The equivariance statement is almost everywhere for each fixed element. For a simultaneous group identity use an appropriate version or work with integrated Haar identities. |
| `lean/OAI/Probability/ClassicalON/GibbsDerivative.lean:34`, `hasDerivAt_exponentialMean`; `ClassicalON/GibbsCovariance.lean:16`, `doubled_covariance_identity` | **Reuse.** Differentiate compact continuous Gibbs integrals and express covariances with independent copies. Verify the compact Haar model and the action normalization. The analytic identity supplies no Wilson sign or magnitude bound by itself. |
| `lean/OAI/Analysis/PlanarPacking/Quadrature.lean:336,364`, `analytic_taylor_error`, `positive_quadrature_error` | **Reuse.** Error accounting after a positive rule is available. The cited lemma uses Lebesgue interval mass. If a positive rule has weights summing to the Haar cell mass and is exact on \(p\) on a Haar cell and \(\|f-p\|_\infty\le\epsilon\), the integration error is at most \(2\epsilon\) times the cell mass. The flat interval Fejér rule at line 238 needs a separate angular Haar realization. |
| `lean/OAI/Probability/SwitchChain/WeightedConditionalVariance.lean:272`, `centered_variance_le_of_eigenvalue_bound`; `lean/OAI/Probability/BinarySweep/MatrixBounds/SparsePinching.lean:82` | **Reuse when a finite trial is available.** Convert a certified centered Gram bound to a conditional variance estimate, with positive key masses. The separate pinching inequality assumes PSD and a symmetric block-neighbor degree bound. An actual signed Wilson covariance or Gram bound remains the input. |

## Transfer checks for the native Wilson proof

1. **Check the finite trace estimate in the matched geometry.** For the
   short box \(B_{\rm sh}\) and cube \(B_{\rm cu}\) in the trace criterion,
   \(|B_{\rm cu}|=2|B_{\rm sh}|\). Let \(e_B=\log Z_W(B)-
   \log Z_{\rm ref}(B)-b|B|\) after matching boundary conditions and parameters.
   With \(K=2\log Z(B_{\rm sh})-\log Z(B_{\rm cu})\), the comparison is exactly
   \(K_W-K_{\rm ref}=2e_{\rm sh}-e_{\rm cu}\). If the reference clears the
   cutoff by \(\delta\), a directed upper bound on this combination by
   \(\delta\) suffices. Bounds \(2|e_{\rm sh}|+|e_{\rm cu}|\le\delta\) are
   another sufficient input. Convergence of pressure per site still allows
   errors much larger than this absolute budget.
   [Native criterion and attachment](YM-R138b-diagonal.md)
2. **Keep track of excited-state weights.** The test spectrum with ground
   eigenvalue 1 and \(\lfloor e^{m\gamma}\rfloor\) copies of \(e^{-\gamma}\)
   has a fixed elementary gap \(\gamma>0\). For the \(m\)-th member,
   \(Z_m\to2\), \(Z_{2m}\to1\), and \(2\log Z_m-\log Z_{2m}\to2\log2\).
   It falsifies an inference from a gap bound alone to a uniform trace seed.
3. **Preserve the actual signed experiment.** An approximation to a pair of
   marginal channels alone can miss the sign: for independent fair signs
   \(S,X\), \(X\) and \(SX\) each hide \(S\), and their pair determines it.
   For a joint-law replacement compare the laws of \((S,\text{reading})\).
   With \(G=\mathbb E[\mathbb E(S\mid\text{reading})^2]\), the identity
   \(G=\sup_{|f|\le1}\mathbb E(2Sf-f^2)\) gives
   \(|G_P-G_Q|\le4\,\mathrm{TV}(P,Q)\) by the range of the objective.
4. **Check positivity before using spin pairings.** In the conditional
   center-lift Wilson model, a plaquette sign is a product of four edge
   signs and has coupling proportional to \(\operatorname{Re}U_f\) at
   chosen lifts. An oriented abelian cube with face angles
   \((\pi,-\pi/5,-\pi/5,-\pi/5,-\pi/5,-\pi/5)\) has zero total angle
   and one negative face trace. Such a closed real face assignment on the
   cube is a curl, hence realizable with commuting SU(2) links. Changing
   lifts leaves the product of the six face-trace signs invariant. This
   gives an open set of configurations where a lift choice cannot make
   all these couplings ferromagnetic. It tests the proposed positivity
   reduction, with no inference about the Wilson continuum gap.
5. **Calibrate the actual field at nonzero physical separation.** For a
   separated trace asymptotic \(T(x)\sim A|x|^{-8}/\log^2(1/|x|)\), the
   four-dimensional moments \(I_j=\int_{\epsilon\le|x|\le R}|x|^j
   \operatorname{Re}T(x)\,dx\) with fixed \(R\) have
   \(I_2/(8I_0)\sim\epsilon^2/4\) by radial integration. The ordinary
   spin second-moment prescription therefore tracks the artificial
   lower cutoff for this trace. Favor smearing or differences at nonzero
   separation, then check a native limit and independently hold out a
   test for the candidate box. A ruler fixes a length and supplies neither
   an interface estimate nor a trace bound.
   [November source hypotheses](YM-O10-november-submission.md)

### A separated trace scale to test

Astra's annulus comparison follows the constant-physics idea using separated
readings. Write radii as dimensionless numbers in fixed source units. Choose
a smooth radial cutoff \(\chi\) that is one through 1 and zero from 2 onward,
and use
\[
G(r)=\int |x|^4\big[\chi(|x|/r)-\chi(|x|/r^2)\big]\operatorname{Re}T(x)\,d^4x.
\]
Under the uniform separated trace asymptotic in check 5 with \(A>0\),
\(G(r)\sim C/\log(1/r)\) for \(C=\pi^2 A\). The radial integral uses
\(\int_{r^2}^{r}dt/[t\log^2(1/t)]=1/[2\log(1/r)]\).
Differentiation acts on the two smooth weights. Their two boundary
contributions give \(dG/d\log r\sim C/\log^2(1/r)\), so for large fixed
\(a\) the target \(3C/(4a)\) has a unique crossing on
\([e^{-2a},e^{-a}]\). This uses a continuum trace in specified units. A
native Wilson calibration would also need convergence of the actual lattice
readings and their derivatives on that fixed bracket. Use separate readings
to test the finite seed after matching.

## Sources to defer for the present route

| Family or subject | Reason to stop at the present read |
|---|---|
| #270 BFSS matrix quantum mechanics | Dimensional reduction to \(0+1\) dimensions and a supersymmetric matrix setting. Normal-fermion energy and a kernel statement have different endpoints from a bound on the full four-dimensional spectral edge. See `CONTENTS.md:6806–6824`, `lean/OAI/MathematicalPhysics/BFSS/Core.lean:93–114`, `GroundLine.lean:102` and `GroundEnergy.lean:213` in the same directory. |
| #282 four-dimensional scale and conformal symmetry | Assumes an existing Poincaré- and dilation-invariant QFT and field hypotheses. Exact dilation symmetry of the theory is different from a short-distance law along a massive flow. See `CONTENTS.md:7061–7070` and the manuscript's `build/sections/01-introduction.tex:15–31,58–88`. |
| #381 polynomial monopole degrees and four-manifold topology | Classical equations and topology on closed four-manifolds. The gauge group is a central quotient of SU(2)^4 with spinor matter. The associated Comparator endpoint concerns smooth topology. See `CONTENTS.md:9299–9319`, `preprints/Polynomial-monopole-degrees-and-infinitely-many-exotic-four-spheres-December-4-2026/build/D-eq.tex:5–43`, `lean/docs/381.md:12–22`, and `lean/OAI/Geometry/SmoothPoincare.lean:70–79`. |
| #119 product noise, #229 Potts reconstruction, #236 tree Ising, #227 SK and #234 dense Ising | Product sign, tree branch, or dense mean-field assumptions. A useful comparison needs the original Wilson conditioning and a joint signed error budget. A proof for the reference channel alone leaves that budget open. |
| #216 XY, #218 Ising, #223 FK/SLE and #233 Ashkin–Teller | Planar spin or random-cluster critical phenomena. They may suggest test observables. Their model and limit do not imply a four-dimensional gauge invariant transfer estimate. |
| #265 entanglement area law, #268 Haldane, #269 Laughlin and #271 Heisenberg thermodynamics | Area-law input in #265 already assumes a uniform gap of a two-dimensional quantum spin Hamiltonian. The other systems have different Hamiltonians and state spaces. Revisit only if a precise theorem is needed for a separate comparator. |
| #093 Euclidean log-concave distributions | Euclidean log-concavity and its functional inequalities require different hypotheses from a Haar model with Wilson staples. A relaxation bound for a sampler also has a different operator from the physical transfer. |

## Resume here

- For a mathematical bound, start with the actual signed interface experiment
  or the short/cube trace contrast at matched running coupling. Write down a
  numerical pass threshold and an absolute error allowance before importing
  any reference model.
- For formalization, select one already-stated finite Wilson identity and
  use the declarations above only after its variables and measure satisfy
  their hypotheses. The compact Gibbs derivative and conditional-product KL
  are the shortest candidates. Verify imports and replay on a compatible
  Lean toolchain when that is the task.
- For scale calibration, keep a native observable reading, the proof of its
  convergence and the physical pass test as separate pieces of evidence.
  Compare candidate calibrations on separated points before attempting a
  full continuum transplant.
- For future releases, diff family 215's preprint and Comparator paths and
  look for direct four-dimensional pure-gauge statements with native
  parameters and explicit boundary conditions. Consult the deferred entries
  before repeating the broad search. Use the pinned Git object with
  `git show <revision>:<path>` when a working tree moves.

No Wilson seed, continuum mass-gap proof, numerical lattice run, or independent
Lean verification was produced in this audit.
