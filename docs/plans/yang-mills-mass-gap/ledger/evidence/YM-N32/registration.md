# YM-N32 — Registered exact block-variance tensor control on an open Z2 four-cube

## Question and scope

The physical weak block Poincare input in W5/R552az (6) requires control of all invariant observables. A finite tensor computation of return weights for a few observables cannot certify this inequality. This packet develops an exact small finite gauge quotient as a control for a conditional projection and variational block-gap implementation. The group is Z2, a single open four-dimensional unit hypercube, 16 vertices, 32 oriented positive edges, 24 elementary faces. No continuum or SU(2) assertion.

## Geometry and conditional projection

Represent link configurations by GF(2) bits. A spanning tree of 15 edges is gauged to zero by vertex switches. The remaining 17 bits enumerate each gauge orbit once. Face syndromes give the number d(x) of negative plaquettes. For rational defect weight r=exp(-2 beta) the probability is proportional to r^d. At a vertex v use the block of all outgoing positive links, including the empty top block. A gauge-invariant function of the fixed exterior links factors through the exterior cycle syndromes. Consequently the heat-bath conditional mean of an invariant function groups all physical states with the same exterior cycle syndromes and averages using r^d. For Haar weight r=1 this is the orthogonal projection onto cycle characters with support disjoint from that block.

For a real observable f, E_v=E[Var(f|outside block v)], D=sum_v E_v, V=Var(f) under the full exact law. D/V is an upper bound on the invariant heat-bath spectral gap of sum_v(I-P_v). Do not infer a lower bound from a finite trial span. Use a face character f=+1/-1, the sum of all 24 face characters, and an explicitly bounded basis of all distinct face and pair-face characters for future adaptive Ritz comparison. Absolute units are one unit rate per vertex.

## Frozen predictions and gates

1. Haar r=1: exact cycle basis diagonal. Every nonzero cycle uses at least three distinct edge base vertices. A face uses three. Hence the full gauge-invariant gap equals 3, each isolated face has D/V=3, and every nonzero centered linear combination of individual face characters has 3 as well. The two-base exclusion follows because two incomparable vertices have at most one common outgoing neighbor, adjacent vertices cannot have a common outgoing neighbor, and the hypercube contains no triangles. Check by independent enumeration of all physical Fourier characters.
2. On the all-field oracle, #orbits=2^17=131072 and face syndromes injective: a zero-curvature 1-cochain is a coboundary on this contractible cube. At each block, each exterior syndrome class has equal size at r=1; count 2^(rank deleted exterior cycles) classes.
3. At r=1,1/2,1/4,1/10 compute exact rational D/V for one face and all-face sum. Direct full-orbit grouping and a separately written reader using face-syndrome transitions must agree exactly after rational reduction. Test all vertex orientations. Positive beta predictions: permutation-related faces give equal ratios; E_v=0 for a face that reads no edge of v. Every D/V is in [0,15] (15 nonempty updates). No unregistered monotonicity claim.
4. In a GPU implementation the integer histogram of (v, exterior class, d, f values, total face sum) and the CPU integer oracle must agree exactly before contraction. Bounds on count and signed moment fit chosen integer types. Unknown, mismatched, unresolved or ill-conditioned instances remain reported. Measure the eigensolver residual separately if attempting full gap. A variational upper bound has its original scope regardless of residual convergence.

## Compute plan

Use one niced CPU for source/oracle development, then small actual CPU/GPU registered runs only after independent reviewer/reducer is frozen. GPU kernel is a projection histogram on gauge quotient (a discrete positive tensor contraction): assign independent orbit blocks, eliminate exterior cycle constraints, accumulate integer coefficient polynomials, reduce with exact rational arithmetic. First use 2D and 3D open cells as synthetic checks and the 4D single cube as main case. A separate model family should reconstruct cycles from the full edge incidence instead of reusing primary tree basis. For SU(2) extension, replace parity syndromes by physical exterior invariant contractions, retain all intersection intertwiners, and treat any representation truncation with proven ordered conditional error. This extension is an open task.

Do not launch on a claimed device before the existing program's claim/release and measurement rules. A run at this geometry can inform numerical testing of the conditional variance target and cannot establish a physical weak Poincare constant.
