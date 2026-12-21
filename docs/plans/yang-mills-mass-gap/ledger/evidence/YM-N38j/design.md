# N38j paper-only proposed registration

No acquisition before N38i's independent check and new source freezes.
Use the N38i input data, isotropic coupling 11949/5000 and tail d.
Do not extend or resume the prior Cartesian run.

A. Exact symbolic conversion:

- Input features.csv and states.csv with the pinned N38e digests.
  Verify all 47 state indices, including constant feature F0=1,
  and all 1838 Cartesian term keys including signed integer
  real coefficients. Each per-chord exponent sum equals the
  corresponding outer-path twice-spin label.
- Enumerate weighted multidegree-matching invariant monomials in
  a_1,a_2,a_3, g_11,g_12,g_13,g_22,g_23,g_33,T, with T exponent
  at most one. Choose lexicographic generator-exponent and pivot
  order for the primary solver. Use exact rational linear algebra.
- Write a complete feature-to-invariant dictionary of rational
  coefficients, keyed by state and ten nonnegative exponents.
  Expand each dictionary independently back to Cartesian
  monomials and require equality of every signed coefficient.
  Predicted all 47 feature identities; any mismatch or missing
  state halts the downstream test. Independent checker may
  verify all primary identities, which does not require it to
  choose the same solution of an underdetermined system.
- Record the number of retained invariant terms per feature,
  the signed P polynomial terms after unit-norm/triple-square
  reduction, and operation counts. No count prediction.

B. Proposed directed test (freeze complete source and exact
traversal separately before launching):

- Construct P with the same N39d Gram and Bessel intervals as
  N38i. Use exact constant identities, both signs of off-diagonal
  covariance contributions, and combined polynomial terms.
  Keep interval coefficients after exact sphere substitutions.
- Variables a1,a2,a3,b12,b13,b23 in [-1,1]^6, two orientation
  signs. Only discard a box if its directed upper normalized
  Gram determinant is strictly negative. Intersect non-exterior
  determinant ranges with [0,1].
- Evaluate the dependence-preserving univariate factor bounds
  in YM-N38j Section 3, using exact endpoints, stationary
  magnitude square and outward integer/dyadic square root.
  Evaluate the dot and determinant powers, then the signed
  coefficient and sum. Nonnegative lower endpoint is PASS
  for that leaf. An interval that includes negative numbers
  remains unresolved or is subdivided. Never infer a negative
  exact value from a failed lower enclosure.
- The source must specify node, depth, wall and memory caps,
  tie order, output and certificate-checking procedure.
  Proposed initial cap of 12000 nodes / depth36 / 240s / 512 MiB
  on a single niced CPU is comparable to N38i. These are plan
  parameters only pending actual independent frozen sources.
- Complete two-chart prefix coverage and independent verified
  positivity of every pass leaf are required for global PASS.
  A partial tree is UNRESOLVED. No additional adaptive grids
  in the same registration.

No code generated and no data measured in this paper-only stage.

## Stage A source freeze

Primary exact symbolic conversion source `convert.py` was frozen
at 91340c3e4. Command:

    python3 -B convert.py N38E_DIRECTORY OUTPUT_CSV

Output header (preserve leading-zero Cartesian source labels by
reading them as strings):

    state,a1,a2,a3,g11,g12,g13,g22,g23,g33,T,coefficient

The ten invariant exponent fields are nonnegative integers in
that order; T's exponent is at most one. The coefficient field
is a canonical exact rational string. Keys are sorted by state
and then exponent tuple, with no duplicates. The determinant
orientation is the ordinary determinant with rows equal to
w1,w2,w3 in the three retained spatial quaternion coordinates.
Every dictionary is exactly re-expanded before any output is
written. The independent checker may verify these dictionaries
directly using different polynomial arithmetic and need not
reproduce the pivot solver or its choice of generators.
One niced CPU, address-space cap 256 MiB, wall cap 60 seconds.
Use a fresh resource sample and record the claim/release.
The original input digests remain pinned. No Stage A run
or Stage B code was performed at this freeze.
