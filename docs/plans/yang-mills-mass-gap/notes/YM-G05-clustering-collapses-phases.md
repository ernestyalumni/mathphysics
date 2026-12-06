# YM-G05. The short-side seed selects one vacuum phase within a continuum limit

## Result

Under the short-side seed, the November construction admits a continuum limit whose public space of vacuum characters consists of one point. Its phase measure is the Dirac probability at its selected character. The conditional energy gap holds in that same hierarchy. The proof uses the scalar vacuum subtraction inside the existing lattice-to-continuum argument.

There is also a test phrased entirely in terms of the public Wilson correlations. A reconstructed hierarchy with its observable phase law has a single phase if and only if two far-separated copies of each separated word factorize, with the first copy reflected and adjointed. This statement concerns one hierarchy. Comparing different choices of continuum limit remains open.

## Labels

**Kernel-checked, conditional on the stated inputs.** The seed implication on the mixed chamber, the Dirac law, the public two-copy characterization, and the joint existence statement are the declarations printed in the [verification receipt](../ledger/evidence/YM-G05/lean-audit.txt). The Wilson seed along the chosen volume sequence is **conjectured**. Independent review of these new declarations is pending.

## Evidence

### What carries through the seed proof

Fix a compact gauge group admitted by the November existence theorem with simple Lie algebra. For each positive integer physical length $L$, the construction in the companion selects a strictly increasing volume request $p(k)$ with periods $2\cdot2^{K+k+1}L$. Suppose that for all sufficiently large $k$, and at each such $k$ for all sufficiently fine meshes $N$, the coupling is nonnegative and the directional short-side cost at length $L$ is at most $1/45$ in **all four directions**. The fine-mesh threshold may depend on $k$. This is a premise on partition functions. It is the only additional hypothesis of the conditional clause in the public existence corollary. [Seed and period definitions](../ledger/evidence/YM-R56/WilsonSeedBand.lean) · [Volume and mesh quantifiers](../ledger/evidence/YM-O10/SeedForms.lean)

Let $C$ be the Osterwalder–Schrader chamber of the **mixed** limiting table of a compatible extraction, $\Omega$ its normalized empty word, and $E(t)$ its heat semigroup. Write $q=44/45$. The Wilson recurrence gives the rectangle estimates at time scale $L$. On finite sums of smeared words the rectangle proof gives an inequality centered at the *scalar* vacuum mean. The extension to the actual chamber gives
$$
  \operatorname{Re}\langle v,E(2L)v\rangle-|\langle\Omega,v\rangle|^2
  \le q^2\big(\|v\|^2-|\langle\Omega,v\rangle|^2\big).
$$
These are existing steps in the proof of the energy band. In particular they hold before selection of a character. [Rectangle-to-source estimate](../ledger/evidence/YM-R48/RectangleBand.lean) · [Extension to chamber vectors](../ledger/evidence/YM-R30/SmearedWords.lean)

If $u$ is heat-fixed, let $v=u-\langle\Omega,u\rangle\Omega$. It is heat-fixed and orthogonal to $\Omega$, so the inequality gives $\|v\|^2\le q^2\|v\|^2$ and hence $v=0$. The vacuum compression algebra now acts on the line $\mathbb C\Omega$. Every element acts by a scalar, and every unital complex character agrees on those scalars. The resolution identifies its phase points injectively with such characters and already supplies a selected point. Its probability measure is therefore the Dirac measure at that point. In the November public hierarchy the character type, measure and selected character are exactly these data. [Ground line and character injectivity](../ledger/evidence/YM-R26/ChamberGap.lean) · [Public Wilson-seed specialization](../ledger/evidence/YM-G05/SeedCollapse.lean)

The public existence statement chooses the refined hierarchy once, retaining its continuum-limit evidence and both conditional conclusions together. For every $b<\log(45/44)/L$, the energy measure of a vacuum-orthogonal vector vanishes on $p_0\le b$ in the returned theory and in each sector of the stated reconstruction. The proof uses the published hierarchy of the extracted final record and the period companion of YM-O10. Two separate existential statements would allow different witnesses. [Joint theorem](../ledger/evidence/YM-G05/PhaseExistence.lean) · [Spectral conclusion](../ledger/evidence/YM-O10/GapForm.lean)

### The two-copy variance in the public hierarchy

Fix one separated finite Wilson word $w$. Write $s(\chi)$ for its reading in character $\chi$, $m$ for its mixed reading, and $\nu$ for the phase measure. Reconstruction gives $m=\int s\,d\nu$, continuity of $s$, and full support of the probability $\nu$. Compactness of the character space supplies integrability of the products below. For the two-word train use the actual Euclidean adjoint of the first word (reversed order, reflected sites and reflected tokens), and translate the second copy by $n$ units in Euclidean time. Its **mixed** reading $M_n$ has the public phase-law limit
$$
     \lim_{n\to\infty} M_n=\int\overline{s(\chi)}s(\chi)\,d\nu(\chi).
$$
The mesh and volume limits have already been taken to form the hierarchy. The clustering hypothesis on this one word is $M_n\to\bar m m$. Uniqueness of the limit, the barycenter identity, and probability normalization give
$$
 \begin{aligned}
  \int |s-m|^2\,d\nu
  &=\int |s|^2\,d\nu
    -m\int\overline{s}\,d\nu-\bar m\int s\,d\nu+|m|^2\\
  &= |m|^2-m\bar m-\bar m m+|m|^2=0 .
 \end{aligned}
$$
If $s(\chi)\ne m$ at any point, continuity supplies an open neighborhood on which $|s-m|^2$ is bounded below by a positive constant. Full support would make its integral positive. Thus $s(\chi)=m$ for every character. Applying this argument to each word in turn and using the phase law's injectivity of the character signatures identifies all characters. This reasoning needs no countable intersection of word-dependent full-measure sets. Conversely, on a single-point phase space the barycenter equals the selected reading, and the same train identity gives factorization. [Two-copy equivalence](../ledger/evidence/YM-G05/PhaseClustering.lean)

The source declarations opened for this calculation are in $\mathrm{LEAN2}$ at the [repository's November pin](../SOURCES.md). The public hierarchy and its normalization, support, continuity and mixture fields are in `lean/YangMills/CorrelationHierarchy.lean`, lines 24–40 and 124–134. The adjoint, train, moment and separation properties are in `lean/YangMills/Phases.lean`, lines 24–48. The identification of public characters with the mixed chamber resolution is in `lean/YangMills/WilsonProof/Hierarchy.lean`, lines 13–23. The implementation instantiates the public phase law in `lean/Solution/PhaseObservable.lean`, lines 17–22.

### Checks and a scope control

From the evidence directory, run `bash check.sh PACKAGES O10_REPLAY` with the compiled packages and a verified November replay. The checker compiles the four G05 modules into a fresh directory in the offline Lean image, treats warnings as errors, and inspects their axiom reports. It reuses the existing November dependencies. [Checker](../ledger/evidence/YM-G05/check.sh) · [November dependency replay](../ledger/evidence/YM-O10/README.md)

A two-state example shows the logical distinction between one phase in each limit and agreement between limits. Alternate the two positive transfer matrices $\mathrm{diag}(1,1/100)$ and $\mathrm{diag}(1/100,1)$ on a fixed space. Both have purity $10001/10201$ at one period and hence cost $\log(10201/10001)\le 200/10001<1/45$. Each has a single ground line, while the vacuum expectation of the fixed first-coordinate projection alternates between 1 and 0. This finite spectral example tests the inference from purity and simplicity alone. The Wilson construction places additional constraints on families.

## Not done / not checked

The seed has no cutoff-uniform proof. The existence statement retains a selected refinement of a dyadic request. Equality of the limiting correlation tables produced by different volume requests, different refinements, or different bare-coupling tunings requires a comparison across those choices. No such comparison enters the single-phase proof. The G05 check reuses compiled dependencies and does not repeat the 9,997-module November build.

## Resume here

Review the joint theorem's quantifiers and the identifications of the mixed chamber, public character type and phase measure. For uniqueness across extractions, the first separate target is a bound comparing the same normalized Wilson observable in two tuned volume rows that tends to zero as both volumes grow.
