# YM-G05. The short-side seed selects one vacuum phase within a continuum limit

## Result

For each admitted group with simple Lie algebra there exists a Wilson construction realizing the November specification with the following property. Fix a positive integer physical length $L$ and one axis. If the periodic partition ratio reaches the stated threshold at arbitrarily fine cutoffs in each of infinitely many compatible volume rows, some strictly increasing volume request yields a continuum hierarchy with one vacuum character, its Dirac phase law, and a positive spectral gap above the vacuum. The proof uses the scalar vacuum subtraction inside the existing lattice-to-continuum argument.

For a reconstructed hierarchy with its observable phase law, let $m(w)$ be the unselected continuum reading of a separated Wilson word $w$. The hierarchy has a single phase if and only if the mixed reading of the reflected and adjointed first copy followed by a far-translated second copy tends to $|m(w)|^2$ for every such word. This statement concerns one hierarchy. Comparing different choices of continuum limit remains open.

## Labels

**Kernel-checked, conditional on the stated inputs.** The seed implication on the mixed chamber, the Dirac law, the public two-copy characterization, the one-axis periodic ratio criterion, and the joint existence statements are the declarations printed in the [axiom report](../ledger/evidence/YM-G05/lean-audit.txt). The periodic purity premise on infinitely many compatible rows and infinitely many cutoffs in each is **conjectured**.

## Evidence

### What carries through the seed proof

Fix a group admitted by the November existence theorem with simple Lie algebra, one positive integer physical length $L$, and one lattice axis. Let $P_i$ be the physical period in row $i$, $d_N$ the inverse mesh width, $t=Ld_N$, and $\beta_{Ni}$ the coupling of the family in this existential statement. The proof uses the family of the period companion. The final theorem does not expose its name as an equality, so applying a bound proved specifically for that family needs an identification of the witness. Write $Z_{\rm cube}$ for the ordinary periodic Wilson partition function on a cube of side $2t$ in all four directions, and $Z_{\rm short}$ for the same integral with the specified axis shortened to $t$. Both use the same coupling and normalized product Haar measure. Define $\mathcal P_{Ni}=Z_{\rm cube}/Z_{\rm short}^2$. The sufficient estimate is
$$
  \forall i_0\ \exists i\ge i_0,\ j\ge0:\quad
  P_i=2^{j+1}L,\qquad
  \forall N_0\ \exists N\ge N_0:\quad
  \mathcal P_{Ni}\ge e^{-1/45}.
$$
All indices are natural numbers. The bare intervals of the constructed trajectory imply $\beta_{Ni}\ge0$. The short-side cost on the chosen axis is $-\log \mathcal P_{Ni}$. Axis-permutation invariance makes it the same on every axis. Thus the scalar inequality at one regulator is equivalent to the four simultaneous directional inequalities there. [One-axis equivalence and joint theorem](../ledger/evidence/YM-G05/PeriodicSeed.lean) · [Axis permutation of the Wilson integral](../ledger/evidence/YM-R57/IsotropicBox.lean)

Choose a strictly increasing request $p$ from the compatible rows witnessing this estimate. Every further volume refinement of $p$ retains it. For the resulting mixed table $S$, the public smeared convergence proof carries ordered convergence along the **full cutoff sequence** at those refined volumes. The fused filter maps the iterated filter (volume first, cutoff second) to the regulator indices. If the good pairs failed to recur in that filter, eventually in the volume every sufficiently fine cutoff would violate the seed. This contradicts the good cutoffs in the selected rows. Applying the rectangle proof with that full-cutoff order and the same $S$ preserves the reconstruction and vacuum characters of the returned hierarchy. The cutoff subsequences may therefore depend on the row. The original eventual-seed theorem on the preassigned dyadic request also follows. [Public construction and filter argument](../ledger/evidence/YM-G05/PhaseExistence.lean) · [Original volume and mesh formulation](../ledger/evidence/YM-O10/SeedForms.lean)

In the pinned November source, the full-cutoff premise is the type of `wilsonLimit` in `LEAN2@c1bb5a5:lean/YangMills/WilsonProof/NativeSupport/HierarchyBridge.lean:29`. The original refinement supplies this premise for its selected table in `LEAN2@c1bb5a5:lean/Comparators/Existence/Solution.lean:42` and uses it at line 58. The order of the two filters and the index map are specified in `LEAN2@c1bb5a5:lean/YM/Extraction/Inherited.lean:27`. The two-sided bare interval is specified in `LEAN2@c1bb5a5:lean/YangMills/CutoffTrajectory.lean:38`. [Source register](../SOURCES.md)

Let $C$ be the Osterwalder–Schrader chamber of the **mixed** limiting table of a compatible extraction, $\Omega$ its normalized empty word, and $E(t)$ its heat semigroup. Write $q=44/45$. The Wilson recurrence gives the rectangle estimates at time scale $L$. On finite sums of smeared words the rectangle proof gives an inequality centered at the *scalar* vacuum mean. The extension to the actual chamber gives
$$
  \operatorname{Re}\langle v,E(2L)v\rangle-|\langle\Omega,v\rangle|^2
  \le q^2\big(\|v\|^2-|\langle\Omega,v\rangle|^2\big).
$$
These are existing steps in the proof of the energy band. In particular they hold before selection of a character. [Rectangle-to-source estimate](../ledger/evidence/YM-R48/RectangleBand.lean) · [Extension to chamber vectors](../ledger/evidence/YM-R30/SmearedWords.lean)

If $u$ is heat-fixed, let $v=u-\langle\Omega,u\rangle\Omega$. It is heat-fixed and orthogonal to $\Omega$, so the inequality gives $\|v\|^2\le q^2\|v\|^2$ and hence $v=0$. The vacuum compression algebra now acts on the line $\mathbb C\Omega$. Every element acts by a scalar, and every unital complex character agrees on those scalars. The resolution identifies its phase points injectively with such characters and already supplies a selected point. Its probability measure is therefore the Dirac measure at that point. In the November public hierarchy the character type, measure and selected character are exactly these data. [Ground line and character injectivity](../ledger/evidence/YM-R26/ChamberGap.lean) · [Public Wilson-seed specialization](../ledger/evidence/YM-G05/SeedCollapse.lean)

The public existence statement chooses the refined hierarchy once, retaining its continuum-limit evidence and both conditional conclusions together. For every $b<\log(45/44)/L$, the energy measure of a vacuum-orthogonal vector vanishes on $p_0\le b$ in the returned theory. For each such $b$, there exists a phase reconstruction of that hierarchy in which the same exclusion holds in every sector. The proof uses the published hierarchy of the extracted final record and the period companion of YM-O10. Two separate existential statements would allow different witnesses. [Joint theorem](../ledger/evidence/YM-G05/PhaseExistence.lean) · [Spectral conclusion](../ledger/evidence/YM-O10/GapForm.lean)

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

From the evidence directory, run `bash check.sh PACKAGES O10_REPLAY` with the compiled packages and a verified November replay. The checker compiles five G05 modules and the existing R57 axis-permutation proof into a fresh directory in the offline Lean image, treats warnings as errors, and inspects every requested axiom report. It reuses the existing November dependencies. The independent replay ran on December 6, 2026, from 02:15:41 to 02:16:50 UTC in the offline Lean 4.32.0 container. It compiled into a fresh output directory against the compiled packages and the verified November replay. It exited successfully and its 22 axiom reports matched the saved audit. [Checker](../ledger/evidence/YM-G05/check.sh) · [November dependency replay](../ledger/evidence/YM-O10/README.md)

For an index-level check of the two quantifiers, suppose that the good cutoffs in row $i$ are $N=2^i(2m+1)$ for $m\ge0$. Each row has arbitrarily fine good cutoffs even though two distinct rows never share one. Conversely, a single diagonal $N=i$ meets arbitrarily large pairs of indices while the good set misses the iterated tail $N>i$. These examples concern filters alone. A sequence $\mathcal P_{Ni}=e^{-1/45}-1/(N+2)$ also illustrates why equality of a row's limit with the threshold need not witness the inequality.

A two-state example shows the logical distinction between one phase in each limit and agreement between limits. Alternate the two positive transfer matrices $\mathrm{diag}(1,1/100)$ and $\mathrm{diag}(1/100,1)$ on a fixed space. Both have purity $10001/10201$ at one period and hence cost $\log(10201/10001)\le 200/10001<1/45$. Each has a single ground line, while the vacuum expectation of the fixed first-coordinate projection alternates between 1 and 0. This finite spectral example tests the inference from purity and simplicity alone. The Wilson construction places additional constraints on families.

## Not done / not checked

No proof that the periodic ratio meets the threshold with the stated recurrence is known here. The final one-axis theorem returns a strictly increasing request. The preceding frequent-rows theorem also records that each requested row is dyadic and recurrent. The proof uses that stronger witness. Equality of the limiting correlation tables produced by different volume requests, different refinements, or different bare-coupling tunings requires a comparison across those choices. No such comparison enters the single-phase proof. The G05 check reuses compiled dependencies and does not repeat the 9,997-module November build.

## Resume here

Review the two nested recurrence quantifiers, the full-cutoff order for the same mixed table, and the identifications of the public character type and measure. The analytic target is a lower bound on the periodic purity for arbitrarily large compatible volume rows and arbitrarily fine cutoffs in each at a single fixed physical length. For uniqueness across extractions, the first separate target is a bound comparing the same normalized Wilson observable in two tuned volume rows that tends to zero as both volumes grow.
