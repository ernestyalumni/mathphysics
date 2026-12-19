# YM-W34r — Independent review of the gauge-forest ceiling

Reviewed commits: W3 `aed37caa`, W4 `1d90fd13`. Verdict: **accept with scope clarification**. The beta normalization, the counting obstruction, and all requested period-two exact decisions agree. The proposed forest-to-block-variable locality step remains open.

## 1. Normalization and the one-link method

I read the source Hexagon v7 introduction (main.tex:1667–1684), Theorems 1–3 (1710–1778), Lemma 9 and its proof (2288–2324), and Lemma 117 (9187–9247); I also reviewed the W3 use of R428c D/D2's one-link identity and the W4 source comparison.

The source starts with Wilson exponent N beta ReTr and conventional exponent beta_W ReTr/N. Consequently beta_W=4 beta for SU(2), and the coefficient in conventional units is beta_W/4. The original source's 2/9, 1/3 and 0.348 ranges refer to beta_W. The W3 one-link conditional specification with staple sum beta_W times six unit quaternions indeed has radial parameter at most 6 beta_W. Gauge fixing selected links to identity preserves this statement.

The finite-box conditional integration and Hilbert-Schmidt estimates in R428c do not give the required chain-response inequality: a second conditioning step acts on the nonlinear normalized staple field and its Bessel ratio, instead of a representation matrix of a single remaining variable. A new uniform estimate would be needed to count each staple as one influence. W3's negative conclusion about that transfer is justified. It does not rule out a different block argument or improved coefficient bound.

## 2. Paper count

W4 Lemma 1: at a coarse site a fixed link belongs to one coarse path and touches exactly one coarse endpoint. The mean number incident there is four. Pairs in different directions are partners, while at most floor(n/2) pairs of the n incident fixed links are collinear. The function binomial(n,2)-floor(n/2) is discretely convex, so the mean is at least four pairs per coarse site, with no double counting across the coarse sites. Lemma 2 follows by counting edges in finite boxes and using periodicity, giving f<=1. Six plaquettes per link and six plaquettes per site then show that a covering forest would have exactly one fixed link per plaquette, contradicted by Lemma 1.

For Theorem 3', the free-to-fixed incidences have density 18 f-2 p, while K<=12 needs at least 6(4-f). The two inequalities are inconsistent with f<=1 and p>=1/4. This verifies the nonexistence at arbitrary periods.

For Proposition 5, a periodic component containing a coarse vertex must be finite under C4'. Otherwise some two of its vertices have the same residue in a period cell. The corresponding nonzero period translation sends that component to itself, and translates the coarse vertex to a distinct coarse vertex in the component. This violates C4'. The number of coarse-root components per period cell is the number of coarse sites. A finite tree contributes one fewer edge than vertices. The root-free periodic components have edge density at most their vertex density by the corresponding finite-box count. Thus f<=15/16. The mean free degree is (72-36 f+2 p)/(4-f), decreasing in f and increasing in p, so it is at least 620/49. The symmetric partner matrix (with periodic multiplicities) has spectral radius at least the mean row sum by the Rayleigh quotient of the constant vector. It follows that the prescribed worst-case coefficient matrix cannot have spectral radius below one at beta_W>=4/(620/49)=49/155. Analogous counting with all eight coarse-path links inert yields the stated second mean lower bound 172/15.

This is a ceiling for the fixed-link gauges with the specified coefficient matrix. It does not establish a lower bound on every actual conditional influence in each such gauge. The source's triple-block proof uses its specific line field and the ten outside partners; it cannot be invoked in W4's class without a new argument.

## 3. Independent period-two exact search

I implemented the search from W4 E1 without opening the author's search program. Registration e2f085078, frozen source 2d3dab847, code and output in ledger/evidence/YM-W34r. Link class is 4*x+axis for binary site x. The 96 plaquette classes each have four edges, every link class occurs in six plaquettes, and every weighted partner row sums to 18. The matrix is symmetric. Parallel partners can fold to the same class with multiplicity two.

The search recursively fixes or excludes each undecided off-path link, rejecting branches only by forest monotonicity, the 15-link bound, or insufficient possible fixed-partner incidences for the degree constraints. When an already excluded link has exactly the requisite possible number of inert partner incidences, all available partners must be selected. All choices of the four path halves are equivalent under reflections of individual coordinates, so all searches fix the first link. The wider forest condition is checked using integer lifted coordinates on the quotient: a component with one nonzero-winding cycle lifts to a tree, while a component with two or more independent cycles has a nontrivial commutator with zero winding. A component containing the coarse vertex may have no winding cycle. These checks are complete for the periodic C4 and C4' conditions.

| Constraint | Exact exclusion | Nodes | Feasible | Nodes |
|---|---|---:|---|---:|
| C4, K | <=14 | 1,124,835 | 15 | 21 |
| C4', K | <=14 | 2,472,491 | 15 | 12 |
| C4, K' | <=14 | 7,322,489 | 15 | 12 |
| C4', K' | <=13 | 8,772,203 | 14 | 191 |

The separate exact-cover recursion gives eight covers and zero satisfying C1, matching the source and W4. All successful witnesses are printed and checked against every weighted degree and the quotient-lift forest condition. No case timed out. The predicted decisions in the independent registration all hold. The executable used integer counts and bit masks; no floating-point operations enter these decisions. The period-four search and the reported weighted spectral-radius optimization were outside this independent search and remain as qualified in W4.

## 4. What transfers to the Wilson block route

With the proposed forest gauge and its compatible specification, the coefficient matrix on free links does give the stated free-partner contraction and the analogous conditioned-marks count. The proof needs to bridge from the gauge-fixed specification to the precise fine/coarse exterior algebras. In a finite rooted tree gauge the variable for a link near a face may depend on tree links farther into the cube. For example a root and an exterior endpoint in the same tree on opposite sides of the face make the transformed link depend on links on the interior side; a cube exterior in original variables is not automatically an exterior of the same cube in forest variables. The distance estimate in W2 cannot simply be taken unchanged. The wider class additionally has winding obstructions on finite tori.

W4 already lists these gaps. Its proposed 4/15 and weighted 0.296 for the block-variable hypotheses must remain conditional until these steps are proved; the single-link combinatorial bound itself is exact. No extension of the averaged Wilson split beyond 2/9 is certified by this review.

## 5. Decision

Accept W3's normalization and scoped negative assessment, and W4 Lemmas 1–2, Theorem 3' and Proposition 5 with the coefficient-matrix scope. Independently reproduce all exact period-two decisions. The open locality and finite-torus steps preclude relying on the proposed enlarged Wilson block-variable range.
