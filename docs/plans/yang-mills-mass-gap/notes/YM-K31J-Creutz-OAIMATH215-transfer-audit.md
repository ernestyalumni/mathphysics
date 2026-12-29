# YM-K31J: Creutz and OAIMATH family 215 transfer audit

## Status and scope

**Paper/source audit completed; no native Wilson certificate was found.** The selected sources
provide useful spectral, scaling and approximation templates, but no new good-pin contraction,
static bad-boundary estimate, finite Wilson seed, or continuum mass-gap theorem for four-dimensional
SU(2) Wilson theory.

This is a complementary audit to the broader OAIMATH inventory in
`YM-OAIMATH-0364b3e-reuse-audit.md` at mathphysics commit
`2f4c2b6e52041c60ceb1c4189beea8e751af6bdd`. It does not repeat that inventory's all-family screen
or general Lean-lemma catalogue. It independently checks family 215, the cited Creutz review, and a
small set of nearby methods against the actual Wilson hypotheses.

Sources are pinned to:

* OAIMATH `0364b3e06d1c3b91010358658966a9ae79491f15`;
* Michael Creutz, *Confinement, Chiral Symmetry, and the Lattice*, Acta Physica Slovaca 61(1)
  (2011), DOI `10.2478/v10155-011-0001-y`, local source `pub200.pdf`;
* mathphysics base `76a75868fcbb69dd489de96d4c086662801faf65`.

Bounded read-only researchers supplied source maps. Two initial wide reads timed out and supplied no
evidence; their replacements read explicitly bounded excerpts. The coordinator independently checked
the central quantifiers, displayed formulas, Lean endpoint and continuum interfaces. No complete
line-by-line verification of the long preprints is claimed. No Lean build, import-wide axiom audit,
numerical run or external-paper verification was performed. Unformalized OAIMATH papers remain
subject to that repository's warning that research outputs vary in verification stage and may contain
errors.

## 1. Main transfer verdict

The closest mathematical object is the two-dimensional \(O(4)\) model because \(S^3\simeq SU(2)\) as
a manifold and group. That identification does **not** identify the statistical theories:

| Question | Family 215 | Actual target |
|---|---|---|
| Dimension | two-dimensional classical lattice; one spatial transfer direction | four-dimensional classical lattice; three spatial dimensions |
| Variables | spins at sites | SU(2) matrices on oriented links |
| Reference/action | Haar spins and ferromagnetic nearest-neighbor pair weights | Haar links and plaquette traces, with local gauge invariance |
| Typical observable | spin components and polynomial local fields | gauge-invariant loops, holonomies and slice observables |
| Spectral result | spin two-point decay, or a separately proved full transfer gap | full vacuum-complement Hamiltonian gap, with controlled physical units |
| Continuum issue | constructed \(O(3)\) limit or conditional \(O(4)\) interface | no analogous Wilson continuum construction supplied |

Consequently, a spin correlation bound cannot simply be evaluated on SU(2)-valued links and called a
Wilson gap. A valid transfer must first construct a map of configurations, interactions, reflection
planes and observable algebras, then prove that the required estimates and volumes survive that map.
No such map was found.

## 2. Source-by-source classification

The columns **paper**, **formal**, and **transfer** deliberately separate three kinds of evidence.

| Source | Paper claim inspected | Formal status at the pin | Transfer verdict |
|---|---|---|---|
| Creutz sections 2 and 4 | Transfer matrix for a nonrelativistic particle; Wilson-action and gauge-invariance background; an axial-gauge reduction of 2D gauge theory to a 1D spin chain | none inspected | **Reference/checklist only.** Section 4.3 sketches a transfer matrix for that special 2D reduction, but constructs no 4D Wilson transfer operator and proves no gap. |
| Creutz section 6 | Running coupling, renormalized-coupling schemes and holding a physical scale fixed as the cutoff changes | none inspected | **Scaling checklist.** Does not prove convergence, a surviving gap or confinement. |
| Creutz remaining sections | Strong-coupling motivation, topology, fermions and numerical methods | none inspected | **Mostly background.** Section 13 warns that modified/admissibility actions require a new reflection-positivity proof. |
| *Exponential decay in two-dimensional classical \(O(n)\) models* | Uniform exponential decay of the spin inner-product correlation for fixed \(n\ge3\), fixed interaction bound and arbitrary finite free subgraphs | the registered `ClassicalON.main` formalizes this finite-volume statement | **Finite-spin method only.** It is not an infinite-volume or full-spectrum theorem and does not transfer literally to plaquette gauge theory. |
| *Sharp mass bounds for the two-dimensional \(O(4)\) model* | Two-sided large-\(\beta\) asymptotic order for the full periodic-state transfer gap; separate all-temperature positive lower bound; conditional physical/continuum interface | not part of `ClassicalON.main` | **Proof template and scaling interface.** The full trace/sector upgrade and quaternion arguments are model-specific. |
| *Exact mass asymptotics for the two-dimensional \(O(4)\) lattice model* | Exact large-\(\beta\) mass prefactor using block RG, rectangle comparison, Bethe input and quaternion helicity matching | not part of `ClassicalON.main` | **Matching checklist; mostly nontransferable mechanism.** Bethe integrability and the detailed RG trajectory are 2D/model-specific. |
| *The canonical massive continuum limit of the two-dimensional \(O(3)\) model* | Constructed continuum spin field with OS reconstruction and a positive mass, under its detailed proved inputs | not part of `ClassicalON.main` | **Continuum-construction template.** Its block/source estimates are not Wilson estimates. |
| *An isolated particle pole for the two-dimensional \(O(3)\) spin field* | An isolated atom in the spin field's spectral measure, with a gap to the rest of that measure | not part of `ClassicalON.main` | **Visibility/counting template only.** It is not a theorem that every massive field has a particle pole. |
| Nearby log-Sobolev, SK, 2D area-law, Haldane and percolation papers | Results for Euclidean log-concave laws, mean-field spins, 2D quantum Hamiltonians, quantum chains and independent percolation | not audited | **No direct transfer.** Only general functional-inequality, dual-trace or exploration architectures merit later hypothesis-first consideration. |

### 2.1 What the finite \(O(n)\) theorem actually says

At `lean/docs/215.md`, `ComparatorChallenges/ClassicalON.lean` and
`OAI/Probability/ClassicalON/Main.lean`, the statement is: for each fixed \(n\ge3\) and \(\beta>0\),
there are \(A,m\) with \(m>0\) such that, for every finite square-lattice subgraph with free boundary
and every nonnegative nearest-neighbor strength bounded by \(\beta\),
\[
 0\le \langle q_x\cdot q_y\rangle\le A e^{-m|x-y|_2}.
\]
The displayed formal `ExponentialDecay` does not separately assert `0 < A`, but the proof chooses
\(A=4n>0\). The constants may depend on \(n\) and \(\beta\); uniformity is over the finite graphs,
edge strengths and sites. There is no infinite-volume quantifier, no uniqueness claim and no transfer
spectral-gap claim in this declaration.

`Main.lean` reduces \(n=3+k\) to the three-component connection estimate and coordinate block bounds.
The `ComparatorChallenges/ClassicalON.lean` placeholder `sorry` is intentional. The registered JSON
points instead to `OAI.ClassicalON.main` and permits only `propext`, `Quot.sound` and
`Classical.choice`. A textual search found no `sorry`, `axiom` or `admit` in the solution directory.
These are source-level checks, not a kernel replay.

### 2.2 Spin decay is not the full gap

The sharp \(O(4)\) paper explicitly supplies additional work to pass from spin correlations to the
full transfer spectrum. Its finite-graph sector comparison controls covariances of even and odd spin
monomials differently, using ferromagnetic pairing, conditional rotators and association. Its full
trace argument includes all sectors and multiplicities. Those inputs are absent from the Lean
`ClassicalON.main` statement and are not automatic for Wilson loops.

For Wilson theory, gauge averaging of matrix coefficients on finite slices is a possible way to build
a dense local algebra, but density at fixed cutoff is only the first step. One must still prove the
trace/covariance estimates through changing cutoff and volume. A single torelon or Wilson-loop channel
can miss the lowest state by momentum, winding, parity, charge conjugation or simply zero overlap.

## 3. Reusable abstract statements—and their exact limits

### 3.1 Transfer eigenvalue ratio

Creutz's quantum-mechanical discussion gives the familiar spectral inference. **If** an exact
normalized positive transfer operator satisfies \(T=e^{-aH}\), has normalized vacuum eigenvalue
\(\lambda_0=1\), and \(\lambda_1=\|T|_{\rm vac^\perp}\|\), then
\[
 \inf\sigma(H|_{\rm vac^\perp})=a^{-1}\log(\lambda_0/\lambda_1).
\]
This identity is model-independent. Creutz does not supply the required gauge operator or spectral
ordering. In a finite periodic chain, temporal length is not the infinite-spatial-volume limit.

### 3.2 Full-trace doubling

The sharp \(O(4)\) introduction gives a genuinely general finite-spectrum identity. For positive
transfer eigenvalues \(\lambda_j\), put
\[
 s_n=\sum_{j\ge2}(\lambda_j/\lambda_1)^n.
\]
Then \(s_{2n}\le s_n^2\), whenever the sums are finite. More generally, for normalized summable
\(x_j\in[0,1]\) with some \(x_j=1\),
\[
 1\le \sum_jx_j^{2n}\le\sum_jx_j^n.
\]
Thus trace doubling can improve purity and retain excited-state multiplicities. This is reusable only
after constructing the positive Wilson transfer representation and controlling the rectangular
partition functions. A low-lying sector visible to one loop does not replace the full trace.

### 3.3 Uniform cutoff bounds are not continuum convergence

The sharp \(O(4)\) physical-units section chooses \(a_N=\ell_{\rm ref}L^{-N}\) and obtains, on its
special terminal-coupling family,
\[
 \frac{\log2}{M_0\ell_{\rm ref}}
 \le m_{{\rm phys},N}
 \le \frac{\log8}{\ell_{\rm ref}}.
\]
The paper explicitly says this requires neither convergence of the measures nor convergence of the
mass sequence. It is a useful warning against calling bounded cutoff masses a constructed continuum
mass.

Its conditional lower-gap proposition retains \(a_j\downarrow0\), positive transfer contractions, and
\(\liminf_jm_j/a_j\ge m_*>0\). It also requires a dense \(D\subset\Omega^\perp\) such that every
\(u\in D\) has approximants \(u_j\perp\Omega_j\), \(\|u_j\|\to\|u\|\), and integers \(n_j(t)\)
satisfying \(a_jn_j(t)\to t\) and
\[
 \langle u_j,T_j^{n_j(t)}u_j\rangle\to\langle u,e^{-t\mathsf H}u\rangle
 \quad(t\ge0).
\]
These hypotheses give \(\sigma(\mathsf H)\subset\{0\}\cup[m_*,\infty)\) and
\(\ker\mathsf H=\mathbb C\Omega\). Alternatively, for each \(u\) in a dense subset, let
\(v_j\perp\Omega_j\), fix \(s>0\), and define
\(C_j(t)=\langle v_j,T_j^{\lfloor t/a_j\rfloor}v_j\rangle\). If
\(C_j(s+r)\to\langle u,e^{-r\mathsf H}u\rangle\) for \(r\ge0\), including \(r=0\), the same
quadratic-form bound follows. No separate bound on \(\|v_j\|\), or on an unnormalized
field-renormalization constant, is needed.

For an **upper** gap bound, one needs surviving nonvacuum trials, not merely nonzero total limiting
norm or bounded energy. In the source's sufficient condition, centered \(f,g\) have norms at most one,
some \(d\ge\ell_{\rm ref}\) has convergent separated mixed correlations, and
\(\langle f,e^{-d\mathsf H}g\rangle\ge1/8\). Cauchy--Schwarz then yields
\(m_{\rm cont}\le(\log8)/\ell_{\rm ref}\). These requirements refine, but do not replace, the
partial-isometry and vacuum-projection requirements already recorded in YM-K31D.

### 3.4 Lower gap, visible mass and isolated pole are different

Let \(m_{\rm full}=\inf\sigma(H|\Omega^\perp)\), and for nonzero \(v\in\Omega^\perp\) with spectral
measure \(\mu_v\) let \(m_v=\inf\operatorname{supp}\mu_v\). Then \(m_{\rm full}\le m_v\). A lower
bound \(H|\Omega^\perp\ge m>0\) gives \(m_v\ge m_{\rm full}\ge m\), but does not make \(m_v\) an atom.

In the \(O(3)\) paper, internal symmetry centers the one-field vectors and the strictly positive
reflection norm gives \(\rho\ne0\). Thus, for \(\mathcal M=\{\sqrt{s}:s\in\operatorname{supp}\rho\}\)
and \(m_\rho=\inf\mathcal M\), one has \(0<m_\rho<\infty\). The proof then uses momentum-resolved
measures with nonzero factors \(\widehat h(p)\) and \(G(E)\), iterated lattice convergence including
the \(n=0\) total-mass bound, continuous-test approximation, separated dispersion graphs, and
\(\mathcal N_{N,w}(u)\), counting **all** transfer energies with multiplicity. This proves finiteness
in \([m_\rho,5m_\rho/4]\); hence \(m_\rho\) is isolated and \(\rho(\{m_\rho^2\})>0\).

A Wilson transfer consequently requires centered vectors generated by reflection-positive smeared
observables, nonzero norm, stable measure and norm convergence, nonzero form factors, dispersion
control, and an all-sector low-state count. Positive smeared observables alone do not suffice. The
visible atom makes \(m_\rho\) an actual Hamiltonian eigenvalue and gives \(m_{\rm full}\le m_\rho\),
but neither \(m_{\rm full}=m_\rho\) nor a gap to the next full-Hamiltonian threshold follows. The
\(O(3)\) parity, cluster visibility, planar counting and one-spatial-dimensional momentum estimates
are not portable hypotheses. An isolated pole of one observable neither implies nor is implied by a
full vacuum-complement gap without additional hypotheses: the pole leaves other sectors uncontrolled,
while a full gap does not make the spectral bottom an atom or ensure overlap for a prescribed
observable.

### 3.5 Exact prefactors require regulator matching

The exact \(O(4)\) source separates three contributions:

* the Bethe/Brownian-transfer calculation supplies the numerical mass prefactor;
* Wilson RG and rectangle comparison control the trajectory and errors without supplying that number;
* quaternion helicity matching fixes the finite coupling shift.

The source emphasizes why \(b=\beta+O(1)\) is insufficient for an exact prefactor: an unspecified
bounded additive shift changes \(e^{-\pi b}\) by an unknown order-one factor. Likewise, knowing only
\(\log\xi_{\rm lat}/\beta\to\pi\) does not determine the half-logarithmic prefactor needed to convert
to physical units. This is a general bookkeeping lesson for native Wilson scale calibration, not a
Wilson mass formula.

## 4. Creutz audit

### 4.1 Useful content

Section 6.1 states the correct constant-physics question: vary the cutoff while holding a physical
quantity fixed; in the quarkless theory a glueball mass could provide the scale. Section 6.4 requires
a renormalized coupling to be an observable with a finite continuum limit and normalization
\(g_r=g+O(g^3)\), while allowing different physical schemes. This supports three checklist items:

1. specify the native observable and units before choosing \(\beta(a)\);
2. distinguish scheme constants from a physical mass;
3. prove convergence or explicit cutoff-uniform bounds rather than infer them from perturbative RG.

Section 4.3 also sketches the axial-gauge reduction of two-dimensional gauge theory to a
one-dimensional spin model and sketches the corresponding transfer matrix. This is a special exact
solvability observation in 2D. It supplies neither the 4D link-transfer Hilbert space nor a spectral
gap for the Wilson plaquette action.

The Markov-chain discussion in section 5 supplies only the elementary \(L^1\) nonexpansion, not a
spectral gap or a convergence rate. Stationarity and reachability alone do not imply convergence;
periodicity is a standard counterexample. Strong-coupling confinement does not solve the weak-coupling
continuum problem.

Section 13's hard-plaquette/admissibility discussion warns that a topology-preserving action
restriction may destroy reflection positivity. The review does not prove that assertion, so reference
[98] must be checked before reliance. The safe general conclusion is that any modified Wilson action
needs its own reflection-positivity and transfer construction.

### 4.2 Apparent printed algebraic errata

The printed/extracted equations (6.9)--(6.13) contain two apparent inconsistencies. With
\(\beta(g)=\beta_0g^3+\beta_1g^5+O(g^7)\) and \(d\log a=dg/\beta(g)\),
\[
 d\log a=\left[\frac1{\beta_0g^3}-\frac{\beta_1}{\beta_0^2g}+O(g)\right]dg.
\]
Integration therefore gives the term \(-(\beta_1/\beta_0^2)\log g\), consistently with (6.11), not
the sign printed in (6.10). Also, if \(g'=g+cg^3+O(g^5)\), direct substitution into the one-loop
Lambda expression gives
\[
 \log(\Lambda'/\Lambda)=c/\beta_0+O(g^2),
\]
not \(c/(2\beta_0)\) as printed in (6.13). These are classified as **apparent source errata**, pending
an external erratum or primary-reference check. They do not affect asymptotic freedom or the present
transfer verdict, but the displayed formulas should not be copied blindly into numerical calibration.

## 5. Nearby methods triage

This was a bounded theorem-introduction screen, not a proof audit.

* **Dimension-free log-Sobolev for subgaussian log-concave laws:** functional inequalities and Herbst
  concentration are general, but centered Euclidean log-concavity and subgaussianity are not Wilson
  hypotheses. A compact-group version with cutoff-tracked constants would be new work. Concentration
  alone gives neither a transfer gap nor a continuum limit.
* **High-temperature Sherrington--Kirkpatrick spectral gap:** stochastic localization is a possible
  architecture, but GOE, TAP/Onsager and dense mean-field inputs have no local plaquette analogue.
* **Two-dimensional entanglement area law:** the gap is assumed, the quantum Hamiltonian is 2D with
  finite local dimension, and entanglement area law is not Wilson-loop confinement.
* **Periodic spin-one Haldane gap:** dual thermal/spatial partition functions and purity doubling are
  the closest architecture. Wilson theory would need both positive representations, moment comparison
  and a finite seed. A vacuum gap also would not by itself settle charged flux-sector questions.
* **Critical cubic percolation:** adaptive exploration and hyperedge inequalities require independent
  increasing connectivity variables. They do not supply interacting continuous-link or holonomy
  estimates.

No nearby result justifies reopening the rejected six-plaquette good set or substituting a spin model
for the actual Wilson measure.

## 6. References worth checking, without claiming their contents

The family-215 bibliographies point to the following external works. These are **leads reported by the
manuscripts**, not sources independently read in this audit:

1. Osterwalder--Seiler, *Gauge field theories on a lattice* (1978): direct lattice-gauge RP background.
2. Ba\l aban, *Renormalization group approach to lattice gauge field theories I* (1987), and the 1985
   variational/background-field paper: highest-priority possible RG method sources.
3. Fr\"ohlich--Israel--Lieb--Simon, reflection positivity I--II: chessboard and RP framework.
4. Osterwalder--Schrader I--II: reconstruction, including the corrected linear-growth condition used
   by the \(O(3)\) paper.
5. Hasenfratz--Niedermayer, *Perfect lattice action for asymptotically free theories* (1994): block
   transformations, by analogy only.
6. Dybalski--Stottmeister--Tanimoto: cited for a small-field \(S^3\simeq SU(2)\) variational block
   step; this remains a site-spin predecessor, not a Wilson gauge theorem.

The Bethe-ansatz and 2D nonlinear-sigma references are important for the family-215 proofs but have
no demonstrated 4D Wilson transfer. Citation alone supplies no missing hypothesis.

## 7. Failed transfers and stopping rule

The following proposed shortcuts fail at the hypothesis level:

* replace links by site spins because both take values in \(S^3\);
* infer a full transfer gap from the Lean spin-correlation theorem;
* infer an isolated particle pole from a positive Hamiltonian gap and nonzero overlap;
* call uniform finite-cutoff physical bounds a continuum construction;
* use a leading exponential or bounded coupling shift to claim an exact physical prefactor;
* import a modified action while assuming Wilson reflection positivity automatically survives;
* treat a Monte Carlo sampler gap as the physical transfer gap;
* use typical thermal starts or a spin-model numerical observation as a Wilson worst-case bound.

**Stop rule satisfied:** every selected source is classified, the timed-out wide reads were either
replaced by bounded source reads or excluded, and no new actionable Wilson certificate emerged. The
next useful work is native: formulate a finite Wilson trace/sector estimate or a dense gauge-invariant
continuum approximation, and prove its actual hypotheses. Further broad reading of the same sources
has diminishing returns.

## 8. Recommended handoff to the acting PI

1. Retain the finite trace-doubling identities as candidate formal lemmas, but prove the Wilson
   positive representation and finite seed first.
2. Add the full-gap/visible-spectral-bottom/isolated-pole distinction to continuum and torelon
   statements.
3. For any continuum proposition, state separately: (i) the running schedule and a volume-uniform
   direct gap, or controlled block contraction with bounded physical duration; (ii) passage to
   infinite-volume operators; (iii) the continuum Hamiltonian, semigroup and vacuum invariance;
   (iv) partial-isometry, strong vacuum-projection and fixed-time semigroup approximation as in
   YM-K31D; and (v) local-algebra vacuum-complement density only where that separate inference is
   used. Upper-gap claims additionally require surviving nonvacuum trials with norm and separated
   mixed-correlation control, or another explicit energy-control argument.
4. Use a native separated gauge-invariant observable for scale calibration; do not copy the \(O(3)\)
   spin second-moment normalization.
5. For a native finite-volume target, prove GLUE4 \(R_T<1\) with worst-case starts and its
   common-part/redrawn-exterior coupling; or GLUE8s (G') with \(\theta<1\) and all-finite-set static
   domination (D), or (F) modulo gauge with (D_E). RP/chessboard domination additionally requires
   (NL), a pressure lower bound, and the all-volume or covariant-representative quantifier identified
   in YM-K31H. These give fixed-cutoff, volume-uniform conclusions only; continuum use requires
   bounded physical cell size and item 3. An alternative is a finite all-sector trace/doubling
   certificate with an explicit threshold and matched running coupling, retaining every sector and
   multiplicity. One-box stationary rarity alone is excluded by GLUE4 Proposition 3.
6. Check Balaban and Osterwalder--Seiler in the original literature before starting an RG transfer.
7. Treat the two Creutz formulas as apparent errata and verify an external erratum before using them.

This audit makes no change to the open status of the four-dimensional \(\mathbb R^4\) problem.

## 9. Adversarial review record

Four bounded adversarial lanes were assigned. The Creutz reviewer independently derived both
algebraic inconsistencies and caught the omitted special 2D axial-gauge transfer-matrix sketch. The
continuum reviewer required the dense centered/norm hypotheses, mixed-correlation upper bound, and
the all-sector counting and non-implication between a visible pole and a full gap. The integration
reviewer required the surviving-nonvacuum-trial wording, full K31D approximation hypotheses, and the
explicit native Wilson targets. All three returned **CORRECTIONS NEEDED**; their corrections are
incorporated above. The timed-out Lean-scope lane was replaced by a narrower source comparison, which
returned **ACCEPT** for the family-215 rows and sections 2.1--2.2. The coordinator also checked the
comparator, solution and documentation directly. A shorthand trace formula cited by the integration
reviewer could not be located in the pinned K31D note and was not adopted; item 8.5 states only the
verified all-sector requirement. This is internal adversarial review, not external or cross-family
certification.
